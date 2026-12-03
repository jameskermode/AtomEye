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
/* Stepping through a file, the frame that the same step would show   */
/* next is read and built by another thread while this one is looked  */
/* at, into a Frame of its own, with the settings as they are when it */
/* starts and with what it would print kept in files. The step then   */
/* has only to put that frame on show, if it is the frame asked for   */
/* and the settings are still the same; otherwise it is thrown away.  */
/* One frame at most is ahead. All of this but frame_ahead_thread()   */
/* is run by whoever loads, holding the viewer's lock.                */
static struct
{
    int running;     /* started, and not yet joined */
    int cancel;      /* will not be wanted (under ahead_lock) */
    int ok;          /* built: its thread's to set, read once joined */
    int taken;       /* on show, and config_build() has yet to print */
    pthread_t thread;
    char fname[MAX_FILENAME_SIZE];
    long long offset;  /* of the frame in the file */
    BuildSettings settings;  /* as they were when it started */
    GeoSettings geo;         /* and those of the measures, as built */
    Frame *f;
    /* what the reader says, the species, the neighbour list's remarks */
    FILE *out[3];
    double nl_seconds;
} ahead = {0};
static pthread_mutex_t ahead_lock = PTHREAD_MUTEX_INITIALIZER;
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

/* Write what was kept in *out to "to" (NULL: nowhere), and close it */
static void ahead_print (FILE **out, FILE *to)
{
    char buf[4096];
    size_t got;
    if (*out == NULL) return;
    if (to)
    {
        rewind (*out);
        while ((got = fread(buf, 1, sizeof(buf), *out)) > 0)
            fwrite (buf, 1, got, to);
    }
    fclose (*out);
    *out = NULL;
    return;
} /* end ahead_print() */

static void *frame_ahead_thread (void *arg)
{
    int cancel;
    jmp_buf failed;
    /* (a copy: the measures set their own, and ahead.settings is */
    /* what the frame asked for is compared with meanwhile)       */
    BuildSettings mine = ahead.settings;
    /* this thread's readers fill the frame's own auxiliary properties, */
    /* and an error on it gives the frame up instead of the program:    */
    /* the load that then reads the frame itself reports it             */
    CONFIG_aux_mine = ahead.f->aux;
    pe_catch = &failed;
    if (setjmp(failed) == 0)
    {
        Config_extxyz_load_at
            (ahead.fname, ahead.offset, ahead.out[0], Config_of(ahead.f));
        /* (read: is it still worth building?) */
        pthread_mutex_lock (&ahead_lock);
        cancel = ahead.cancel;
        pthread_mutex_unlock (&ahead_lock);
        if (!cancel)
        {
            frame_build (ahead.f, &mine, ahead.out[1], FALSE,
                         ahead.out[2], &ahead.nl_seconds);
            ahead.geo = mine.geo;
            ahead.ok = 1;
        }
    }
    pe_catch = NULL;
    CONFIG_aux_mine = NULL;
    return (NULL);
} /* end frame_ahead_thread() */

/* Config_extxyz_ahead: a load is about to read the frame at offset of */
/* fname. If that is the one ahead, put it on show in place of the     */
/* present one, whose balls, cylinders and arrows it takes over as a   */
/* load in place would have left them, print what its reader said to   */
/* info and return 1. If not, or fname is NULL, throw it away.         */
static int frame_ahead_take (char *fname, long long offset, FILE *info)
{
    int k, found;
    BuildSettings now;
    Frame *f = ahead.f;
    if (!ahead.running) return (0);
    found = fname && (strcmp(fname, ahead.fname) == 0) &&
        (offset == ahead.offset);
    if (found)
    {
        build_settings
            (ahead.settings.format, ahead_small_cell_err_handler, &now);
        found = build_settings_same (&now, &ahead.settings);
    }
    pthread_mutex_lock (&ahead_lock);
    if (!found) ahead.cancel = 1;
    pthread_mutex_unlock (&ahead_lock);
    pthread_join (ahead.thread, NULL);
    ahead.running = 0;
    found = found && ahead.ok;
    if (found)
    {
        frame_config_free (frame);
        f->B[0] = frame->B[0];
        f->C[0] = frame->C[0];
        f->arrows[0] = frame->arrows[0];
        f->CylinderAtoms = frame->CylinderAtoms;
        f->bonds_due = frame->bonds_due;
        *frame = *f;
        ahead_print (&ahead.out[0], info);
        ahead.taken = 1;
    }
    else
    {
        frame_config_free (f);
        for (k=0; k<3; k++) ahead_print (&ahead.out[k], NULL);
    }
    free (f);
    ahead.f = NULL;
    return (found);
} /* end frame_ahead_take() */

/* Start on the frame that a step like the last would show next */
static void frame_ahead_start (void)
{
    int k;
    if ( ahead.running ||
         !Config_extxyz_next (ahead.fname, sizeof(ahead.fname),
                              &ahead.offset) ) return;
    /* (what Config_Load() returns for an Extended XYZ file) */
    build_settings
        (CONFIG_CFG_LOADED, ahead_small_cell_err_handler, &ahead.settings);
    ahead.cancel = ahead.ok = 0;
    ahead.f = (Frame *) calloc (1, sizeof(Frame));
    for (k=0; k<3; k++) ahead.out[k] = tmpfile();
    if ( ahead.f && ahead.out[0] && ahead.out[1] && ahead.out[2] &&
         (pthread_create (&ahead.thread, NULL,
                          frame_ahead_thread, NULL) == 0) )
        ahead.running = 1;
    else
    {
        for (k=0; k<3; k++) ahead_print (&ahead.out[k], NULL);
        free (ahead.f);
        ahead.f = NULL;
    }
    return;
} /* end frame_ahead_start() */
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
    /* (the reader of another format will not ask for it) */
    if (!ahead_stepping) frame_ahead_take (NULL, 0, NULL);
#endif
    return (CONFIG_LOAD (fname, Config_Aapp_to_Alib));
} /* end frame_read() */


/* The atoms, cell and properties of the frame on show are in place      */
/* (from a file by frame_read(), or handed over by Config_load_arrays()) */
/* and frame_build() is due, unless the frame is one that was built      */
/* ahead: then what that would have printed is printed.                  */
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
    if (ahead.taken)
    {
        ahead.taken = 0;
        ahead_print (&ahead.out[1], species);
        if (newline) cr();
        ahead_print (&ahead.out[2], nl_info);
        if (nl_seconds) *nl_seconds = ahead.nl_seconds;
        geo_measures_loaded (&ahead.geo);
    }
    else
#endif
    {
        build_settings (format, small_cell_err_handler, &now);
        frame_build (frame, &now, species, newline, nl_info, nl_seconds);
        geo_measures_loaded (&now.geo);
    }
#ifdef FRAME_AHEAD
    if (ahead_stepping) frame_ahead_start();
    ahead_stepping = 0;
#endif
    return;
} /* end config_build() */
