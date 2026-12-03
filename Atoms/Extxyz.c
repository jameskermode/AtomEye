/*************************************************/
/* Atoms: Extended XYZ reader                    */
/*                                               */
/* Reads (multi-frame) Extended XYZ files using  */
/* the C API of https://github.com/libAtoms/extxyz */
/* instead of QUIP's libAtoms.                   */
/*                                               */
/* Filenames can carry a frame suffix, e.g.      */
/*   traj.xyz:first    traj.xyz:last             */
/*   traj.xyz:forward  traj.xyz:backward:10      */
/*   traj.xyz:45       traj.xyz:reload           */
/*************************************************/

#include "Atoms.h"

#ifdef HAVE_EXTXYZ

#include <ctype.h>
#include <limits.h>
#include <sys/stat.h>
#include <cleri/cleri.h>
#include "extxyz_kv_grammar.h"
#include "extxyz.h"
/* a second thread counts the frames of a large file (not in the browser, */
/* where there are no threads)                                            */
#ifndef __EMSCRIPTEN__
#define EXTXYZ_THREADS
#include <pthread.h>
#endif

/* Margin added around the atoms when the file has no Lattice [A] */
#define EXTXYZ_NO_LATTICE_MARGIN 10.0
#define EXTXYZ_FNAME_SIZE 1024
/* Loading a frame also counts the frames after it when less than this */
/* much of the file is left to read for that [bytes]                   */
#define EXTXYZ_SCAN_EAGER (16L*1024*1024)

/* Index of frame start offsets for the most recently opened file, so */
/* that stepping through a trajectory does not rescan it every time.  */
static struct
{
    char *fname;
    time_t mtime;
    off_t size;
    int n_frame;     /* frames found so far, whole ones */
    int n_alloc;
    long long *offset; /* where each of them starts */
    long long next;    /* where the search for more goes on */
    int complete;    /* the file has been read to its end */
} extxyz_index = {NULL, 0, 0, 0, 0, NULL, 0, 0};

static cleri_grammar_t *extxyz_grammar = NULL;

/* Current frame; kept between calls for "forward" and "backward" */
static int extxyz_frame = 0;


/* Forget the index if fname is another file, or has changed */
#ifdef EXTXYZ_THREADS
/* The rest of a large file is searched for frames by a second thread,  */
/* started when a load stops short of the end of the file, so that the  */
/* number of frames is known a little later without anything having     */
/* waited for it. It keeps what it finds to itself; the index takes it  */
/* over when it has finished (extxyz_count_collect()). The index itself */
/* belongs to the thread that loads configurations.                     */
static struct
{
    int running;       /* started, and not yet joined */
    int stop, done;    /* asked to give up; finished (atomic) */
    pthread_t thread;
    char *fname;
    long long from;    /* where it began: the start of a frame */
    long long *offset; /* the frames it found */
    int n_frame, n_alloc;
} extxyz_count = {0};

static void *extxyz_count_thread (void *arg)
{
    FILE *fp = extxyz_fopen(extxyz_count.fname, "rb");
    long long start;
    if (fp && (extxyz_fseek64(fp, extxyz_count.from, SEEK_SET) == 0))
        while ( !__atomic_load_n(&extxyz_count.stop, __ATOMIC_RELAXED) &&
                (extxyz_skip_frame (fp, NULL, &start) == 1) )
        {
            if (extxyz_count.n_frame == extxyz_count.n_alloc)
            {
                long long *more;
                extxyz_count.n_alloc = (extxyz_count.n_alloc == 0) ?
                    1024 : 2*extxyz_count.n_alloc;
                more = (long long *) realloc
                    (extxyz_count.offset,
                     extxyz_count.n_alloc*sizeof(long long));
                if (more == NULL)
                { /* give up: the frames are then counted when asked for */
                    __atomic_store_n(&extxyz_count.stop, 1, __ATOMIC_RELAXED);
                    break;
                }
                extxyz_count.offset = more;
            }
            extxyz_count.offset[extxyz_count.n_frame++] = start;
        }
    else __atomic_store_n(&extxyz_count.stop, 1, __ATOMIC_RELAXED);
    if (fp) extxyz_fclose(fp);
    __atomic_store_n(&extxyz_count.done, 1, __ATOMIC_RELEASE);
    return (NULL);
} /* end extxyz_count_thread() */

/* Start counting from where the index has got to */
static void extxyz_count_start (char *fname, long long from)
{
    if (extxyz_count.running) return;
    extxyz_count.fname = strdup(fname);
    if (extxyz_count.fname == NULL) return;
    extxyz_count.from = from;
    extxyz_count.offset = NULL;
    extxyz_count.n_frame = extxyz_count.n_alloc = 0;
    extxyz_count.stop = extxyz_count.done = 0;
    if (pthread_create (&extxyz_count.thread, NULL,
                        extxyz_count_thread, NULL) == 0)
        extxyz_count.running = 1;
    else free (extxyz_count.fname);
    return;
} /* end extxyz_count_start() */

/* End it: at once and to no effect (the file is another one now, or  */
/* has changed) if `keep` is 0. Otherwise, if it has finished, or     */
/* after waiting for it if `wait` is not 0, the frames it found are   */
/* returned in *offset (to be freed) and counted in *n_frame; -1 if   */
/* it is still at work or found nothing to rely on.                   */
static int extxyz_count_end (int keep, int wait, long long **offset)
{
    int n_frame = -1;
    if (!extxyz_count.running) return (-1);
    if (!keep) __atomic_store_n(&extxyz_count.stop, 1, __ATOMIC_RELAXED);
    else if (!wait &&
             !__atomic_load_n(&extxyz_count.done, __ATOMIC_ACQUIRE))
        return (-1);
    pthread_join (extxyz_count.thread, NULL);
    extxyz_count.running = 0;
    free (extxyz_count.fname);
    if (keep && !extxyz_count.stop)
    {
        n_frame = extxyz_count.n_frame;
        *offset = extxyz_count.offset;
    }
    else free (extxyz_count.offset);
    extxyz_count.offset = NULL;
    return (n_frame);
} /* end extxyz_count_end() */
#endif /* EXTXYZ_THREADS */


#ifdef EXTXYZ_THREADS
static int extxyz_ahead_take
(char *fname, long long offset, int *nat, DictEntry **xinfo,
 DictEntry **arrays);
#endif

static void extxyz_index_check (char *fname)
{
    struct stat st;
    if (stat(fname, &st) != 0)
        pe ("Config_load_extxyz: cannot stat \"%s\".\n", fname);
    if ( extxyz_index.fname && !strcmp(extxyz_index.fname, fname) &&
         (extxyz_index.mtime == st.st_mtime) &&
         (extxyz_index.size == st.st_size) )
        return;
#ifdef EXTXYZ_THREADS
    extxyz_count_end (0, 0, NULL);
    extxyz_ahead_take (NULL, 0, NULL, NULL, NULL);
#endif
    free (extxyz_index.fname);
    free (extxyz_index.offset);
    extxyz_index.fname = strdup(fname);
    extxyz_index.mtime = st.st_mtime;
    extxyz_index.size = st.st_size;
    extxyz_index.n_frame = 0;
    extxyz_index.n_alloc = 0;
    extxyz_index.offset = NULL;
    extxyz_index.next = 0;
    extxyz_index.complete = 0;
    return;
} /* end extxyz_index_check() */


/* Go on finding frames from where the last call stopped, until `want` */
/* of them are known or the file ends. What is left of the file is     */
/* read as well if it is little (EXTXYZ_SCAN_EAGER), so that the       */
/* number of frames of an ordinary file is always known.               */
static void extxyz_index_add (long long start)
{
    if (extxyz_index.n_frame == extxyz_index.n_alloc)
    {
        extxyz_index.n_alloc = (extxyz_index.n_alloc == 0) ?
            64 : 2*extxyz_index.n_alloc;
        extxyz_index.offset = (long long *) realloc
            (extxyz_index.offset, extxyz_index.n_alloc*sizeof(long long));
        if (extxyz_index.offset == NULL)
            pe ("Config_load_extxyz: out of memory.\n");
    }
    extxyz_index.offset[extxyz_index.n_frame++] = start;
    return;
} /* end extxyz_index_add() */

#ifdef EXTXYZ_THREADS
/* Take over what the counting thread found, if it has finished, or */
/* after waiting for it. It began at the start of a frame, so the   */
/* frames it found beyond what is known here are the rest of them.  */
static void extxyz_count_collect (int wait)
{
    long long *offset = NULL;
    int i, n_frame = extxyz_count_end (1, wait, &offset);
    if (n_frame < 0) return;
    for (i=0; i<n_frame; i++)
        if (offset[i] >= extxyz_index.next) extxyz_index_add (offset[i]);
    free (offset);
    extxyz_index.next = extxyz_index.size;
    extxyz_index.complete = 1;
    return;
} /* end extxyz_count_collect() */
#endif

static void extxyz_index_extend (char *fname, int want)
{
    FILE *fp = NULL;
    long long start;
    int found;
#ifdef EXTXYZ_THREADS
    extxyz_count_collect (0);
    /* all of them are asked for: the other thread is on its way there */
    if (!extxyz_index.complete && (want == INT_MAX))
        extxyz_count_collect (1);
#endif
    while (!extxyz_index.complete)
    {
        if ( (extxyz_index.n_frame >= want) &&
             ((long long)extxyz_index.size - extxyz_index.next >
              EXTXYZ_SCAN_EAGER) )
            break;
        if (fp == NULL)
        {
            /* binary mode: offsets into a file read in text mode cannot */
            /* be trusted on Windows; lines ending in CR LF are read all */
            /* the same                                                  */
            fp = extxyz_fopen(fname, "rb");
            if (fp == NULL)
                pe ("Config_load_extxyz: cannot open \"%s\".\n", fname);
            if (extxyz_fseek64(fp, extxyz_index.next, SEEK_SET) != 0)
                pe ("Config_load_extxyz: cannot seek in \"%s\".\n", fname);
        }
        /* (libextxyz: one frame, by its lines alone) */
        found = extxyz_skip_frame (fp, NULL, &start);
        if (found != 1)
        { /* the end, or a last frame that is not all there (yet) */
            extxyz_index.complete = 1;
            break;
        }
        extxyz_index_add (start);
        extxyz_index.next = extxyz_ftell64(fp);
    }
    if (fp) extxyz_fclose(fp);
#ifdef EXTXYZ_THREADS
    if (!extxyz_index.complete)
        extxyz_count_start (fname, extxyz_index.next);
#endif
    return;
} /* end extxyz_index_extend() */

#define extxyz_index_all(fname) extxyz_index_extend(fname, INT_MAX)


/* Where frame k starts, or -1 if the file has no such frame. To load */
/* a frame the file is read only as far as that frame starts: the     */
/* frames before it are skipped, and the frame itself, with all after */
/* it, is left alone unless little of the file remains. So a large    */
/* configuration is not read twice, once to count the frames (one)    */
/* and once to load it.                                               */
static long long extxyz_frame_offset (char *fname, int k)
{
    FILE *fp;
    long long offset = -1;
    int c;
    if (k < 0) return (-1);
    extxyz_index_extend (fname, k);
    if (k < extxyz_index.n_frame) return (extxyz_index.offset[k]);
    if (extxyz_index.complete || (k > extxyz_index.n_frame)) return (-1);
    /* the frames before it are known and the rest of the file is not: */
    /* it starts where they end, after any blank lines, if there is    */
    /* anything there (to load it will tell whether it is a frame)     */
    fp = extxyz_fopen(fname, "rb");
    if (fp == NULL)
        pe ("Config_load_extxyz: cannot open \"%s\".\n", fname);
    if (extxyz_fseek64(fp, extxyz_index.next, SEEK_SET) != 0)
        pe ("Config_load_extxyz: cannot seek in \"%s\".\n", fname);
    while (((c = getc(fp)) != EOF) && isspace(c));
    if (isdigit(c)) offset = extxyz_ftell64(fp) - 1;
    extxyz_fclose(fp);
    if (offset < 0) extxyz_index.complete = 1;
    return (offset);
} /* end extxyz_frame_offset() */


/* Number of columns of a per-atom array (scalars are stored as vectors) */
#define EXTXYZ_NCOLS(e) (((e)->nrows == 0) ? 1 : (e)->ncols)


/* Load the frame starting at the current position of fp */
#define EXTXYZ_READ(fp,nat,xinfo,arrays,error_message) \
    extxyz_read_ll_opts(extxyz_grammar,fp,nat,xinfo,arrays,NULL,error_message,1,1)

#ifdef EXTXYZ_THREADS
/* While a frame is looked at, the one that stepping on in the same    */
/* direction would load is read by another thread, so that the step    */
/* does not wait for the file. Only the reading: what is made of a     */
/* frame goes into the one configuration there is. One frame at most   */
/* is kept. libextxyz is never in use by two threads at once: a load   */
/* waits for the thread to finish before it does anything else.        */
static struct
{
    int running;       /* started, and not yet joined */
    pthread_t thread;
    char *fname;
    long long offset;  /* of the frame in the file */
    int ok, nat;
    DictEntry *xinfo, *arrays;
    char error_message[1024];
} extxyz_ahead = {0};

static void *extxyz_ahead_thread (void *arg)
{
    FILE *fp = extxyz_fopen(extxyz_ahead.fname, "rb");
    extxyz_ahead.ok = 0;
    if (fp && (extxyz_fseek64(fp, extxyz_ahead.offset, SEEK_SET) == 0))
        extxyz_ahead.ok = EXTXYZ_READ
            (fp, &extxyz_ahead.nat, &extxyz_ahead.xinfo, &extxyz_ahead.arrays,
             extxyz_ahead.error_message);
    if (fp) extxyz_fclose(fp);
    return (NULL);
} /* end extxyz_ahead_thread() */

/* The frame at `offset` of fname, if that is the one that was read   */
/* ahead: 1, and it is the caller's to free. Whatever else was read   */
/* ahead is thrown away (fname NULL: all of it).                      */
static int extxyz_ahead_take
(char *fname, long long offset, int *nat, DictEntry **xinfo,
 DictEntry **arrays)
{
    int found;
    if (!extxyz_ahead.running) return (0);
    pthread_join (extxyz_ahead.thread, NULL);
    extxyz_ahead.running = 0;
    found = extxyz_ahead.ok && fname &&
        (strcmp(fname, extxyz_ahead.fname) == 0) &&
        (offset == extxyz_ahead.offset);
    if (found)
    {
        *nat = extxyz_ahead.nat;
        *xinfo = extxyz_ahead.xinfo;
        *arrays = extxyz_ahead.arrays;
    }
    else if (extxyz_ahead.ok)
    {
        free_dict (extxyz_ahead.xinfo);
        free_dict (extxyz_ahead.arrays);
    }
    free (extxyz_ahead.fname);
    extxyz_ahead.xinfo = extxyz_ahead.arrays = NULL;
    return (found);
} /* end extxyz_ahead_take() */

static void extxyz_ahead_start (char *fname, long long offset)
{
    if (extxyz_ahead.running || (offset < 0)) return;
    if (extxyz_grammar == NULL)
        extxyz_grammar = compile_extxyz_kv_grammar();
    extxyz_ahead.fname = strdup(fname);
    if (extxyz_ahead.fname == NULL) return;
    extxyz_ahead.offset = offset;
    extxyz_ahead.xinfo = extxyz_ahead.arrays = NULL;
    if (pthread_create (&extxyz_ahead.thread, NULL,
                        extxyz_ahead_thread, NULL) == 0)
        extxyz_ahead.running = 1;
    else free (extxyz_ahead.fname);
    return;
} /* end extxyz_ahead_start() */
#endif /* EXTXYZ_THREADS */

/* Stop the threads that count frames and read ahead, and wait for    */
/* them: before the program ends, so that it is not left to whichever */
/* of them happens to finish last to end it.                          */
void Config_extxyz_threads_end (void)
{
#ifdef EXTXYZ_THREADS
    extxyz_count_end (0, 0, NULL);
    extxyz_ahead_take (NULL, 0, NULL, NULL, NULL);
#endif
    return;
} /* end Config_extxyz_threads_end() */


/* Load the frame starting at the current position of fp or, if fp is */
/* NULL, the frame that has been read into xinfo and arrays already.  */
static void extxyz_load_frame
(FILE *fp, int nat, DictEntry *xinfo, DictEntry *arrays,
 char *fname, FILE *info, Alib_Declare_Config)
{
    int i, j, n, n_property = 0, n_entry = 0, width;
    DictEntry *e;
    Config_property *property, *p, *pos = NULL;
    char error_message[1024] = "", *strbuf = NULL, *str;
    char errmsg[CONFIG_PROPERTY_ERRMSG_SIZE];
    double lattice[3][3], x, lo[3], hi[3], shift[3] = {0,0,0};
    bool have_lattice = FALSE;

    if (extxyz_grammar == NULL)
        extxyz_grammar = compile_extxyz_kv_grammar();

    /* (the atoms' lines are split at white space and each field    */
    /* checked, not matched against a regular expression: that is    */
    /* quick only where PCRE2 can compile it to machine code, which  */
    /* it cannot in WebAssembly, where it took 3.5 s of the 3.8 s    */
    /* for a million atoms)                                          */
    if (fp && !EXTXYZ_READ(fp, &nat, &xinfo, &arrays, error_message))
        pe ("Config_load_extxyz: error reading \"%s\":\n%s\n",
            fname, error_message);

    for (e=arrays; e; e=e->next) n_entry++;
    property = (Config_property *) calloc(MAX(n_entry,1), sizeof(*property));
    if (property == NULL) pe ("Config_load_extxyz: out of memory.\n");

    /* Wrap the extxyz arrays without copying. Integer and logical data */
    /* are both int [], real data is double [], both row-major.         */
    for (e=arrays; e; e=e->next)
    {
        p = property + n_property;
        snprintf (p->name, sizeof(p->name), "%s", e->key);
        p->ncols = EXTXYZ_NCOLS(e);
        p->data = e->data;
        if (e->data_t == data_f) p->type = CONFIG_PROPERTY_REAL;
        else if ((e->data_t == data_i) || (e->data_t == data_b))
            p->type = CONFIG_PROPERTY_INT;
        else if ((e->data_t == data_s) && (p->ncols == 1) &&
                 !strcmp(e->key, "species"))
        {
            p->type = CONFIG_PROPERTY_STR;
            if (e->n_in_row < 0)
                /* one contiguous buffer of fixed-width NUL-padded cells */
                p->width = -e->n_in_row;
            else
            { /* array of C strings: only the symbol is needed */
                width = SYMBOL_SIZE;
                strbuf = (char *) calloc(nat, width);
                if (strbuf == NULL) pe ("Config_load_extxyz: out of memory.\n");
                for (n=0; n<nat; n++)
                {
                    str = ((char **)e->data)[n];
                    for (i=0; (i<width-1) && str[i]; i++)
                        strbuf[n*width+i] = str[i];
                }
                p->width = width;
                p->data = strbuf;
            }
        }
        else continue;   /* other string properties are not used */
        if (!strcmp(p->name, "pos")) pos = p;
        n_property++;
    }

    /* Lattice is a 3x3 matrix whose columns are the cell vectors, */
    /* lattice[i][] is the i-th cell vector.                       */
    for (e=xinfo; e; e=e->next)
        if ( !strcmp(e->key, "Lattice") && (e->nrows == 3) &&
             (e->ncols == 3) &&
             ((e->data_t == data_f) || (e->data_t == data_i)) )
        {
            for (i=0; i<3; i++)
                for (j=0; j<3; j++)
                    lattice[i][j] = (e->data_t == data_f) ?
                        ((double *)e->data)[3*j+i] :
                        (double)((int *)e->data)[3*j+i];
            have_lattice = TRUE;
        }
    if ( (!have_lattice) && pos && (pos->ncols == 3) &&
         (pos->type != CONFIG_PROPERTY_STR) )
    { /* no cell: use the bounding box plus a margin */
        Fprintf(info, "Config_load_extxyz: no Lattice, using bounding box "
                "with %g A margin\n", EXTXYZ_NO_LATTICE_MARGIN);
        for (j=0; j<3; j++) { lo[j] = 0; hi[j] = 0; }
        for (n=0; n<nat; n++)
            for (j=0; j<3; j++)
            {
                x = (pos->type == CONFIG_PROPERTY_REAL) ?
                    ((double *)pos->data)[3*n+j] :
                    (double)((int *)pos->data)[3*n+j];
                if ((n == 0) || (x < lo[j])) lo[j] = x;
                if ((n == 0) || (x > hi[j])) hi[j] = x;
            }
        for (i=0; i<3; i++)
            for (j=0; j<3; j++) lattice[i][j] = 0;
        for (j=0; j<3; j++)
        {
            lattice[j][j] = hi[j] - lo[j] + EXTXYZ_NO_LATTICE_MARGIN;
            shift[j] = EXTXYZ_NO_LATTICE_MARGIN/2 - lo[j];
        }
    }

    if (Config_load_arrays(nat, lattice, shift, n_property, property,
                           errmsg, info, Config_Alib_to_Alib) != 0)
        pe ("Config_load_extxyz: \"%s\" has %s.\n", fname, errmsg);

    free (strbuf);
    free (property);
    free_dict (xinfo);
    free_dict (arrays);
    return;
} /* end extxyz_load_frame() */


/* Load one frame of an Extended XYZ file. On return fname is */
/* rewritten as "file.xyz:frame" with the frame actually loaded. */
void Config_load_extxyz_filename (char *fname, FILE *info, Alib_Declare_Config)
{
    char buf[EXTXYZ_FNAME_SIZE], fmt[32], *framestr, *nfname;
    int n_frame, inc, requested;
    long long offset;
    FILE *fp;
    int nat = 0, ahead = 0, previous_frame = extxyz_frame, same_file;
    DictEntry *xinfo = NULL, *arrays = NULL;

    strncpy (buf, fname, sizeof(buf)-1);
    buf[sizeof(buf)-1] = EOS;
    nfname = buf;
    framestr = Config_extxyz_frame_separator (buf);
    if (framestr != NULL) *framestr++ = EOS;
    else framestr = "first";

    same_file = extxyz_index.fname && (strcmp(extxyz_index.fname, nfname) == 0);
    extxyz_index_check (nfname);
    same_file = same_file && (extxyz_index.n_alloc > 0);  /* and unchanged */
    if (sscanf(framestr, "%d", &requested) == 1)
    {
        if ((offset = extxyz_frame_offset(nfname, requested)) < 0)
        {
            extxyz_index_all (nfname);
            if (extxyz_index.n_frame == 0)
                pe ("Config_load_extxyz: no frames found in \"%s\".\n",
                    nfname);
            pe ("Config_load_extxyz: frame should be in range "
                "0 <= frame <= %d\n", extxyz_index.n_frame-1);
        }
        extxyz_frame = requested;
    }
    else if (strstr(framestr, "first"))
        extxyz_frame = 0;
    else if (strstr(framestr, "last"))
    {
        extxyz_index_all (nfname);
        extxyz_frame = extxyz_index.n_frame-1;
    }
    else if (strstr(framestr, "forward"))
    {
        if (sscanf(framestr, "forward:%d", &inc) != 1) inc = 1;
        extxyz_frame += inc;
        /* past the last one: back to the first */
        if (extxyz_frame_offset(nfname, extxyz_frame) < 0) extxyz_frame = 0;
    }
    else if (strstr(framestr, "backward"))
    {
        if (sscanf(framestr, "backward:%d", &inc) != 1) inc = 1;
        if ((extxyz_frame -= inc) <= -1)
        { /* before the first one: on to the last */
            extxyz_index_all (nfname);
            extxyz_frame = extxyz_index.n_frame-1;
        }
    }
    else if (strstr(framestr, "reload"))
    {
        if (extxyz_frame_offset(nfname, extxyz_frame) < 0)
        {
            extxyz_index_all (nfname);
            extxyz_frame = extxyz_index.n_frame-1;
        }
        Fprintf(info, "Config_load_extxyz: reloaded file, remaining at "
                "frame %d\n", extxyz_frame);
    }
    else
        pe ("Config_load_extxyz: unknown framestr %s\n", framestr);

    offset = extxyz_frame_offset (nfname, extxyz_frame);
    if (offset < 0)
        pe ("Config_load_extxyz: no frames found in \"%s\".\n", nfname);
    /* the number of frames, or of those found so far in a large file */
    n_frame = MAX(extxyz_index.n_frame, extxyz_frame+1);
    if (extxyz_index.complete)
        Fprintf(info, "Config_load_extxyz: reading from \"%s\" frame %d "
                "of %d\n", nfname, extxyz_frame, n_frame);
    else
        Fprintf(info, "Config_load_extxyz: reading from \"%s\" frame %d "
                "(the frames after it have not been counted yet)\n",
                nfname, extxyz_frame);

#ifdef EXTXYZ_THREADS
    ahead = extxyz_ahead_take (nfname, offset, &nat, &xinfo, &arrays);
#endif
    if (ahead)
        extxyz_load_frame (NULL, nat, xinfo, arrays, nfname, info,
                           Config_Alib_to_Alib);
    else
    {
        fp = extxyz_fopen(nfname, "rb");
        if (fp == NULL)
            pe ("Config_load_extxyz: cannot open \"%s\".\n", nfname);
        if (extxyz_fseek64(fp, offset, SEEK_SET) != 0)
            pe ("Config_load_extxyz: cannot seek in \"%s\".\n", nfname);
        extxyz_load_frame (fp, 0, NULL, NULL, nfname, info,
                           Config_Alib_to_Alib);
        extxyz_fclose (fp);
    }
#ifdef EXTXYZ_THREADS
    /* stepping through the file: the frame after this one the same way */
    if (same_file && (extxyz_frame != previous_frame))
    {
        inc = (extxyz_frame > previous_frame) ? 1 : -1;
        if (extxyz_frame + inc >= 0)
            extxyz_ahead_start
                (nfname, extxyz_frame_offset (nfname, extxyz_frame + inc));
    }
#endif

    /* nfname points into buf, so build the new name before copying */
    snprintf (fmt, sizeof(fmt), "%%s:%%0%dd",
              (n_frame > 1) ? (int)ceil(log10((double)n_frame)) : 1);
    sprintf (fname, fmt, nfname, extxyz_frame);
    return;
} /* end Config_load_extxyz_filename() */

#endif /* HAVE_EXTXYZ */
