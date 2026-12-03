/*******************************************/
/* AtomEye: making a configuration that    */
/* has just been read ready to be shown.   */
/*******************************************/

#include "A.h"
#ifdef USE_CUI
#include "cui.h"
#endif
/* the next frame of a file is built while this one is looked at  */
/* (not in the browser, where there are no threads)               */
#if defined(HAVE_EXTXYZ) && !defined(__EMSCRIPTEN__)
#define FRAME_AHEAD
#endif

/* The frame on show, and with it the auxiliary properties that the */
/* names of Atoms.h (CONFIG_auxiliary[], ...) stand for.            */
void frame_show (Frame *f)
{
    frame = f;
    CONFIG_aux_shared = f->aux;
} /* end frame_show() */


/* Everything outside a frame that what is made of it at load depends */
/* on: two frames built from the same file with the same of these are  */
/* the same.                                                           */
typedef struct
{
    int format, small_cell_err_handler;
    int rcut_patch_top;
    Rcut_patch rcut_patch[RCUT_PATCH_MAX];
    GeoSettings geo;
} BuildSettings;

static void build_settings
(int format, int small_cell_err_handler, BuildSettings *b)
{
    int k;
    b->format = format;
    b->small_cell_err_handler = small_cell_err_handler;
    b->rcut_patch_top = rcut_patch_top;
    for (k=0; k<rcut_patch_top; k++) b->rcut_patch[k] = rcut_patch[k];
    geo_settings (&b->geo);
    return;
} /* end build_settings() */


/* The atoms, cell and properties of a frame are in place: work out all  */
/* that follows from them and does not depend on a window. That is the   */
/* chemical species, the neighbour list with the cutoffs patched so far, */
/* the cell's inverse, volume and centre, and the coordination numbers   */
/* (with the other geometric measures, once they have been asked for).   */
/* Nothing is used but the frame and the settings, and nothing printed   */
/* but to the streams given, so that a frame that is not on show can be  */
/* built by a thread of its own; b->geo is left as geo_measures_loaded() */
/* wants it. The arguments are those of config_build().                  */
static void frame_build
(Frame *frame, BuildSettings *b, FILE *species, bool newline, FILE *nl_info,
 double *nl_seconds)
{
    int i, j, k;
    V3 tmp;
#ifdef USE_CUI
    double start;
#endif
    for (k=0; k<frame->aux->num; k++)
        if (*blank_advance(frame->aux->name[k])==EOS)
            sprintf(frame->aux->name[k], "auxiliary%d", k);
    rebind_ct (Config_of(frame), "", frame->ct, &frame->tp, species);
    if (newline) cr();
    Neighborlist_Recreate_Form (Config_of(frame), frame->ct, frame->N);
    /* Everything is assumed to be under PBC except overflow */
    /* error treatment is different for PDB and CFG.         */
    /* CFG would always fold; whereas if the PDB has no      */
    /* CRYST1 tag, a bounding box H[][] would be used that   */
    /* is so large that the PBC is in reality detached. If   */
    /* the PDB does have CRYST1 tag but still overflows, the */
    /* above still happens. Only when there is CRYST1 tag    */
    /* and all atoms are rigorously inside the orthogonal    */
    /* box can that really tight PBC be achieved. In effect  */
    /* the s-bounds check for PDB files is a test of whether */
    /* the author means seriously about his CRYST1 tags.     */
    if (b->format == CONFIG_CFG_LOADED)
        frame->N->s_overflow_err_handler =
            NEIGHBORLIST_S_OVERFLOW_ERR_HANDLER_FOLD_INTO_PBC;
    else
        frame->N->s_overflow_err_handler =
            NEIGHBORLIST_S_OVERFLOW_ERR_HANDLER_BOUNDING_BOX;
    frame->N->small_cell_err_handler = b->small_cell_err_handler;
    for (i=0; i<frame->ct->t; i++)
        for (j=i; j<frame->ct->t; j++)
            for (k=0; k<b->rcut_patch_top; k++)
                if ( ( ( (b->rcut_patch[k].Zi == frame->ct->Z[i]) &&
                         (b->rcut_patch[k].Zj == frame->ct->Z[j]) ) ||
                       ( (b->rcut_patch[k].Zi == frame->ct->Z[j]) &&
                         (b->rcut_patch[k].Zj == frame->ct->Z[i]) ) ) )
                    NEIGHBOR_TABLE(frame->N->rcut,frame->ct,i,j) =
                        NEIGHBOR_TABLE(frame->N->rcut,frame->ct,j,i) =
                        b->rcut_patch[k].rcut;
#ifdef USE_CUI
    start = cui_wtime();
#endif
    Neighborlist_Recreate (Config_of(frame), nl_info, frame->ct, &frame->tp,
                           frame->N);
#ifdef USE_CUI
    if (nl_seconds) *nl_seconds = cui_wtime() - start;
#else
    if (nl_seconds) *nl_seconds = 0;
#endif
    /* H[][] may have been modified in Neighborlist_Recreate() */
    M3InV (frame->H, frame->HI, frame->volume);
    frame->lengthscale = cbrt(frame->volume);
    V3ASSIGN (0.5,0.5,0.5,tmp);
    V3mM3 (tmp, frame->H, frame->cm);
    frame_geo_measures (frame, &b->geo);
    Free(frame->s1); Free(frame->mass);
    return;
} /* end frame_build() */


#ifdef FRAME_AHEAD
/* The frames of an Extended XYZ file are built into Frames of their  */
/* own and kept, as many as fit a budget of memory, and what is put   */
/* on show is a copy. A kept frame is never changed, so it is what a  */
/* load would give however often and from whichever side it is come   */
/* back to, whatever has been done to the copy on show meanwhile.     */
/* While one frame is looked at, another thread builds those that     */
/* steps like the last would show next, nearest first, for as long as */
/* there is room; a step to one of them has only to copy it. (One     */
/* thread, as building a frame uses all the processors already: more  */
/* would only keep the nearest frame waiting for the others.) What a  */
/* build would print is kept with the frame and printed when it is    */
/* shown. All kept frames are of one file and built with one set of   */
/* settings: when either changes they are forgotten.                  */
/*                                                                    */
/* Everything in "kept" is under kept.lock. The thread holds it only  */
/* to choose a frame and to hand one in, not while it builds. Loads   */
/* are by a window's thread holding the viewer's lock, so there is    */
/* one of them at a time.                                             */
#define KEPT_AHEAD_MAX 64
typedef struct
{
    long long offset;     /* of the frame in the file */
    Frame *f;
    /* what the reader said, the species, the neighbour list's remarks */
    char *out[3];
    double nl_seconds;
    GeoSettings geo;      /* the measures' settings, as built */
    size_t bytes;         /* 0: has what frame_copy() cannot copy */
} Kept;

static struct
{
    pthread_mutex_t lock;
    pthread_cond_t changed;  /* a frame handed in, or wanted, or forgotten */
    int started;             /* the thread exists */
    int valid;               /* fname and settings are those of the frames */
    char fname[MAX_FILENAME_SIZE];
    BuildSettings settings;
    unsigned generation;     /* of fname and settings: goes up with them */
    Kept *frame;
    int n, n_alloc;
    size_t bytes, budget, last_bytes;
    long long here;          /* the frame on show: the far ones go first */
    long long want[KEPT_AHEAD_MAX];  /* to build, nearest first */
    int n_want;
    long long building;      /* what the thread is on, or -1 */
} kept = {PTHREAD_MUTEX_INITIALIZER, PTHREAD_COND_INITIALIZER, 0, 0, "",
          {0}, 0, NULL, 0, 0, 0, 0, 0, -1, {0}, 0, -1};
/* what config_build() has yet to print of the frame just put on show */
static struct
{
    int pending;
    char *out[2];
    double nl_seconds;
    GeoSettings geo;
} shown = {0};
/* told to frame_read() and so known before the frame is asked for */
static int ahead_small_cell_err_handler;
/* the last load was of an Extended XYZ file */
static int ahead_stepping = 0;

static bool build_settings_same (BuildSettings *a, BuildSettings *b)
{
    int k;
    if ( (a->format != b->format) ||
         (a->small_cell_err_handler != b->small_cell_err_handler) ||
         (a->rcut_patch_top != b->rcut_patch_top) ) return (FALSE);
    for (k=0; k<a->rcut_patch_top; k++)
        if ( (a->rcut_patch[k].Zi != b->rcut_patch[k].Zi) ||
             (a->rcut_patch[k].Zj != b->rcut_patch[k].Zj) ||
             (a->rcut_patch[k].rcut != b->rcut_patch[k].rcut) )
            return (FALSE);
    for (k=0; k<MAX_GEO_MEASURES; k++)
        if (a->geo.should_evaluate[k] != b->geo.should_evaluate[k])
            return (FALSE);
    return ( (a->geo.shear_strain_subtract_mean ==
              b->geo.shear_strain_subtract_mean) &&
             (a->geo.central_symm_neighbormax ==
              b->geo.central_symm_neighbormax) );
} /* end build_settings_same() */

/* How much memory the kept frames may take [bytes]: what the     */
/* environment says in megabytes (ATOMEYE_FRAME_CACHE_MB; 0 keeps */
/* one frame ahead and no more), or a quarter of the memory that  */
/* is free now, and 2 GB at most.                                 */
static size_t kept_budget (void)
{
    char *said = getenv("ATOMEYE_FRAME_CACHE_MB"), line[256];
    double megabytes = 1024, kilobytes;
    FILE *fp;
    if (said && (sscanf(said, "%lf", &megabytes) == 1) && (megabytes >= 0))
        return ((size_t)(megabytes * 1024 * 1024));
    megabytes = 1024;  /* where the system does not say */
    if ((fp = fopen("/proc/meminfo", "r")))
    {
        while (fgets(line, sizeof(line), fp))
            if (sscanf(line, "MemAvailable: %lf", &kilobytes) == 1)
                megabytes = kilobytes / 1024 / 4;
        fclose (fp);
    }
    if (megabytes > 2048) megabytes = 2048;
    return ((size_t)(megabytes * 1024 * 1024));
} /* end kept_budget() */

/* All of a frame but its balls, cylinders and arrows */
static void frame_config_free (Frame *f)
{
    int k;
    Free (f->symbol);
    Free (f->mass);
    Free (f->s);
    Free (f->s1);
    for (k=0; k<CONFIG_MAX_AUXILIARY; k++) Free (f->aux->data[k]);
    Free (f->tp);
    Neighborlist_Free (f->N);
    for (k=0; k<MAX_GEO_MEASURES; k++) Free (f->geo[k]);
    Free (f->coordination);
    return;
} /* end frame_config_free() */

/* The memory a built frame takes, or 0 if it has something that */
/* frame_copy() does not copy (no frame built here has).         */
static size_t frame_bytes (Frame *f)
{
    Neighborlist *N = f->N;
    size_t np = f->np, bytes = sizeof(Frame);
    int k, t2 = SQUARE(f->ct->t);
    if ( f->mass || f->s1 || N->dx || N->binbindx || N->bindx || N->mybin ||
         N->sa || N->maxtether2 || N->stack || (N->idx == NULL) ||
         (N->list != N->idx + np + 1) ) return (0);
    bytes += np * (SYMBOL_SIZE + DIMENSION*sizeof(double) + sizeof(Tp));
    if (f->coordination) bytes += np * sizeof(short);
    for (k=0; k<CONFIG_MAX_AUXILIARY; k++)
        if (f->aux->data[k]) bytes += np * sizeof(double);
    for (k=0; k<MAX_GEO_MEASURES; k++)
        if (f->geo[k]) bytes += np * sizeof(double);
    bytes += (np + 1 + N->idx[np]) * sizeof(int);
    bytes += 3 * t2 * sizeof(double) + f->ct->t * sizeof(int);
    return (bytes);
} /* end frame_bytes() */

/* Put a kept frame on show in place of the present one, whose balls, */
/* cylinders and arrows stay as a load in place would have left them. */
/* The kept frame is copied, or with "take" given up to be the one on */
/* show.                                                              */
static void frame_show_kept (Frame *f, bool take)
{
    Frame old = *frame;
    Neighborlist *N = frame->N;
    int k, np = f->np, t2 = SQUARE(f->ct->t);
    frame_config_free (&old);
    *frame = *f;
    frame->B[0] = old.B[0];
    frame->C[0] = old.C[0];
    frame->arrows[0] = old.arrows[0];
    frame->CylinderAtoms = old.CylinderAtoms;
    frame->bonds_due = old.bonds_due;
    if (take) return;
    CLONE (f->symbol, SYMBOL_SIZE*np, char, frame->symbol);
    CLONE (f->s, DIMENSION*np, double, frame->s);
    for (k=0; k<CONFIG_MAX_AUXILIARY; k++)
        if (f->aux->data[k])
            CLONE (f->aux->data[k], np, double, frame->aux->data[k]);
    CLONE (f->tp, np, Tp, frame->tp);
    CLONE (f->N->rcut, t2, double, N->rcut);
    CLONE (f->N->rlist, t2, double, N->rlist);
    CLONE (f->N->rlist2, t2, double, N->rlist2);
    CLONE (f->N->neighbormax, f->ct->t, int, N->neighbormax);
    /* (the list is in the same block as its index) */
    CLONE (f->N->idx, np + 1 + f->N->idx[np], int, N->idx);
    N->list = N->idx + np + 1;
    for (k=0; k<MAX_GEO_MEASURES; k++)
        if (f->geo[k]) CLONE (f->geo[k], np, double, frame->geo[k]);
    if (f->coordination)
        CLONE (f->coordination, np, short, frame->coordination);
    return;
} /* end frame_show_kept() */

static void kept_free (Kept *k)
{
    int i;
    if (k->f)
    {
        frame_config_free (k->f);
        free (k->f);
    }
    for (i=0; i<3; i++) free (k->out[i]);
    return;
} /* end kept_free() */

/* All that was written to a temporary file, as a string; it is closed */
static char *kept_output (FILE *out)
{
    long size;
    char *text;
    if (out == NULL) return (NULL);
    size = ftell (out);
    text = (char *) malloc (size + 1);
    rewind (out);
    if (text) text[fread (text, 1, size, out)] = EOS;
    fclose (out);
    return (text);
} /* end kept_output() */

/* Read the frame at offset of fname and build it with the settings  */
/* given, into *k: TRUE if that worked. An error that would end the  */
/* program gives the frame up instead: the load that then reads the  */
/* frame in the ordinary way reports it. The auxiliary properties    */
/* that this thread's readers fill are meanwhile the new frame's.    */
static bool kept_build
(char *fname, long long offset, BuildSettings *b, unsigned generation,
 Kept *k)
{
    FILE *out[3];
    jmp_buf failed, *caught = pe_catch;
    ConfigAuxiliary *aux = CONFIG_aux_mine;
    volatile bool ok = FALSE;
    unsigned now;
    int i;
    memset (k, 0, sizeof(Kept));
    k->offset = offset;
    k->f = (Frame *) calloc (1, sizeof(Frame));
    for (i=0; i<3; i++) out[i] = tmpfile();
    if (k->f && out[0] && out[1] && out[2])
    {
        CONFIG_aux_mine = k->f->aux;
        pe_catch = &failed;
        if (setjmp(failed) == 0)
        {
            Config_extxyz_load_at (fname, offset, out[0], Config_of(k->f));
            /* (is it still worth building?) */
            pthread_mutex_lock (&kept.lock);
            now = kept.generation;
            pthread_mutex_unlock (&kept.lock);
            if (now == generation)
            {
                frame_build (k->f, b, out[1], FALSE, out[2], &k->nl_seconds);
                ok = TRUE;
            }
        }
        pe_catch = caught;
        CONFIG_aux_mine = aux;
    }
    for (i=0; i<3; i++) k->out[i] = kept_output (out[i]);
    if (ok && k->out[0] && k->out[1] && k->out[2])
    {
        k->geo = b->geo;
        k->bytes = frame_bytes (k->f);
        return (TRUE);
    }
    kept_free (k);
    return (FALSE);
} /* end kept_build() */

/* (the rest with kept.lock held) */

static Kept *kept_find (long long offset)
{
    int i;
    for (i=0; i<kept.n; i++)
        if (kept.frame[i].offset == offset) return (kept.frame + i);
    return (NULL);
} /* end kept_find() */

static void kept_remove (Kept *k)
{
    kept.bytes -= k->bytes;
    *k = kept.frame[--kept.n];
    return;
} /* end kept_remove() */

#define KEPT_FAR(offset) llabs((offset) - kept.here)

/* The kept frame furthest from the one on show */
static Kept *kept_furthest (void)
{
    int i;
    Kept *away = NULL;
    for (i=0; i<kept.n; i++)
        if ( (away == NULL) ||
             (KEPT_FAR(kept.frame[i].offset) > KEPT_FAR(away->offset)) )
            away = kept.frame + i;
    return (away);
} /* end kept_furthest() */

/* Keep *k, whose frame is then the kept frames': the furthest go to */
/* make room, but one frame is kept whatever its size.               */
static void kept_add (Kept *k)
{
    Kept *away;
    if (kept.n == kept.n_alloc)
    {
        kept.n_alloc = 2*kept.n_alloc + 8;
        kept.frame = (Kept *) realloc (kept.frame, kept.n_alloc*sizeof(Kept));
        if (kept.frame == NULL) pe ("kept_add: out of memory.\n");
    }
    kept.frame[kept.n++] = *k;
    kept.bytes += k->bytes;
    kept.last_bytes = k->bytes;
    while ((kept.bytes > kept.budget) && (kept.n > 1))
    {
        away = kept_furthest();
        kept_free (away);
        kept_remove (away);
    }
    return;
} /* end kept_add() */

static void kept_forget (void)
{
    int i;
    for (i=0; i<kept.n; i++) kept_free (kept.frame + i);
    kept.n = kept.n_want = 0;
    kept.bytes = 0;
    kept.valid = 0;
    kept.generation++;
    return;
} /* end kept_forget() */

/* The next frame for the thread to build, or -1: the nearest wanted */
/* one that is not kept, if there is room for it, or if it is nearer */
/* than a kept one that can go.                                      */
static long long kept_next (void)
{
    int i;
    long long offset;
    Kept *away = kept_furthest();
    for (i=0; i<kept.n_want; i++)
        if (!kept_find (offset = kept.want[i]))
            return ( ((kept.n == 0) ||
                      (kept.bytes + kept.last_bytes <= kept.budget) ||
                      (KEPT_FAR(away->offset) > KEPT_FAR(offset))) ?
                     offset : -1 );
    return (-1);
} /* end kept_next() */

static void *kept_thread (void *arg)
{
    /* (copies: these are the loading thread's to change meanwhile) */
    static char fname[MAX_FILENAME_SIZE];
    static BuildSettings settings;
    unsigned generation;
    long long offset;
    bool ok;
    Kept k;
    pthread_mutex_lock (&kept.lock);
    while (1)
    {
        if ((offset = kept_next()) < 0)
        {
            pthread_cond_wait (&kept.changed, &kept.lock);
            continue;
        }
        kept.building = offset;
        strcpy (fname, kept.fname);
        settings = kept.settings;
        generation = kept.generation;
        pthread_mutex_unlock (&kept.lock);
        ok = kept_build (fname, offset, &settings, generation, &k);
        pthread_mutex_lock (&kept.lock);
        kept.building = -1;
        if (ok && (generation == kept.generation)) kept_add (&k);
        else
        {
            if (ok) kept_free (&k);
            /* (not to be tried again and again) */
            if (generation == kept.generation) kept.n_want = 0;
        }
        pthread_cond_broadcast (&kept.changed);
    }
    return (NULL);
} /* end kept_thread() */

/* Config_extxyz_ahead: a load is about to read the frame at offset of */
/* fname. Put it on show from the kept frames, building it first if it */
/* is not among them, print what its reader said to info and return 1; */
/* 0 leaves the reading to the caller. With fname NULL the file has    */
/* changed, or the program is about to end: forget the frames and wait */
/* for the thread to have finished with the one it is on.              */
static int frame_ahead_take (char *fname, long long offset, FILE *info)
{
    BuildSettings now;
    unsigned generation;
    Kept *k, built;
    bool take;
    int i;
    pthread_mutex_lock (&kept.lock);
    if (fname == NULL)
    {
        kept_forget();
        while (kept.building >= 0)
            pthread_cond_wait (&kept.changed, &kept.lock);
        pthread_mutex_unlock (&kept.lock);
        return (0);
    }
    /* (what Config_Load() returns for an Extended XYZ file) */
    build_settings (CONFIG_CFG_LOADED, ahead_small_cell_err_handler, &now);
    if ( !kept.valid || strcmp(fname, kept.fname) ||
         !build_settings_same (&now, &kept.settings) )
    {
        kept_forget();
        snprintf (kept.fname, sizeof(kept.fname), "%s", fname);
        kept.settings = now;
        kept.valid = 1;
        if (kept.budget == 0) kept.budget = kept_budget();
    }
    kept.here = offset;
    /* the thread is on this very frame: wait for it */
    while (kept.building == offset)
        pthread_cond_wait (&kept.changed, &kept.lock);
    if ((k = kept_find (offset)) == NULL)
    { /* (the thread may go on with others meanwhile) */
        generation = kept.generation;
        pthread_mutex_unlock (&kept.lock);
        if (!kept_build (fname, offset, &now, generation, &built))
            return (0);
        pthread_mutex_lock (&kept.lock);
        kept_add (&built);
        k = kept_find (offset);
    }
    /* a frame that is not to stay, there being room for no other, or */
    /* that cannot be copied, is given up to be the one on show       */
    take = (k->bytes == 0) || (2*k->bytes > kept.budget);
    frame_show_kept (k->f, take);
    if (info) fputs (k->out[0], info);
    shown.pending = 1;
    for (i=0; i<2; i++)
    {
        free (shown.out[i]);
        shown.out[i] = strdup (k->out[i+1]);
    }
    shown.nl_seconds = k->nl_seconds;
    shown.geo = k->geo;
    if (take)
    {
        free (k->f);
        k->f = NULL;
        kept_free (k);
        kept_remove (k);
    }
    pthread_mutex_unlock (&kept.lock);
    return (1);
} /* end frame_ahead_take() */

/* Have the frames built that steps like the last would show next */
static void frame_ahead_plan (void)
{
    char fname[MAX_FILENAME_SIZE];
    long long want[KEPT_AHEAD_MAX];
    pthread_t thread;
    int i, n = Config_extxyz_next (fname, sizeof(fname), want, KEPT_AHEAD_MAX);
    /* frames that are fetched from another computer as they are asked */
    /* for: only the next two, as each is a wait for whoever wants     */
    /* another, and costs what the connection costs                    */
    if ( (n > 2) && Config_extxyz_partial &&
         Config_extxyz_partial (fname, NULL, NULL) ) n = 2;
    pthread_mutex_lock (&kept.lock);
    if ((n > 0) && (!kept.valid || strcmp(fname, kept.fname))) n = 0;
    for (i=0; i<n; i++) kept.want[i] = want[i];
    kept.n_want = n;
    if ((n > 0) && !kept.started &&
        (pthread_create (&thread, NULL, kept_thread, NULL) == 0))
    {
        pthread_detach (thread);
        kept.started = 1;
    }
    pthread_cond_broadcast (&kept.changed);
    pthread_mutex_unlock (&kept.lock);
    return;
} /* end frame_ahead_plan() */
#endif /* FRAME_AHEAD */


/* Read fname into the frame on show: CONFIG_LOAD(), whose value this */
/* returns, for a frame that config_build() will then be called for   */
/* with the same small_cell_err_handler.                              */
int frame_read (char *fname, int small_cell_err_handler)
{
#ifdef FRAME_AHEAD
    ahead_small_cell_err_handler = small_cell_err_handler;
    Config_extxyz_ahead = &frame_ahead_take;
    ahead_stepping = (Config_extxyz_name_end(fname) != NULL);
    shown.pending = 0;
    if (!ahead_stepping)
    { /* another kind of file: the frames kept are in the way */
        pthread_mutex_lock (&kept.lock);
        kept_forget();
        pthread_mutex_unlock (&kept.lock);
    }
#endif
    return (CONFIG_LOAD (fname, Config_Aapp_to_Alib));
} /* end frame_read() */


/* The atoms, cell and properties of the frame on show are in place      */
/* (from a file by frame_read(), or handed over by Config_load_arrays()) */
/* and frame_build() is due, unless the frame is a copy of one that was  */
/* built and kept: then what that would have printed is printed.         */
/*                                                                       */
/* "format" is what CONFIG_LOAD() returned: atoms outside the cell are   */
/* folded back into it for Ju Li's CFG and get a bounding box otherwise. */
/* The species report goes to "species" and what the neighbour list says */
/* of itself to "nl_info", either of which may be NULL; "newline" puts   */
/* an empty line between the two. The seconds the neighbour list took    */
/* are left in *nl_seconds if that is not NULL.                          */
void config_build (int format, int small_cell_err_handler, FILE *species,
                   bool newline, FILE *nl_info, double *nl_seconds)
{
    BuildSettings now;
#ifdef FRAME_AHEAD
    if (shown.pending)
    {
        shown.pending = 0;
        if (species) fputs (shown.out[0], species);
        if (newline) cr();
        if (nl_info) fputs (shown.out[1], nl_info);
        if (nl_seconds) *nl_seconds = shown.nl_seconds;
        geo_measures_loaded (&shown.geo);
    }
    else
#endif
    {
        build_settings (format, small_cell_err_handler, &now);
        frame_build (frame, &now, species, newline, nl_info, nl_seconds);
        geo_measures_loaded (&now.geo);
    }
#ifdef FRAME_AHEAD
    if (ahead_stepping) frame_ahead_plan();
    ahead_stepping = 0;
#endif
    return;
} /* end config_build() */
