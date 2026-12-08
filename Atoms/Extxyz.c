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
    long mtime_ns;  /* and the fraction of a second, where known */
    off_t size;
    int n_frame;     /* frames found so far, whole ones */
    int n_alloc;
    long long *offset; /* where each of them starts */
    long long next;    /* where the search for more goes on */
    int complete;    /* the file has been read to its end */
} extxyz_index = {NULL, 0, 0, 0, 0, 0, NULL, 0, 0};

/* (one for each thread that reads: a grammar holds the buffers its */
/* regular expressions match into)                                  */
static __thread cleri_grammar_t *extxyz_grammar = NULL;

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


/* A file of which only the frames that are asked for are here: the  */
/* copy of one on another computer, which is large and far away      */
/* (A3/remote.c). Where its frames start is asked of whoever gets    */
/* them, as most of the copy is empty, and a frame is fetched before */
/* it is read.                                                       */
/* Is fname such a file? Then its size, and a number that changes    */
/* when the file it is a copy of does, are given if asked for.       */
int (*Config_extxyz_partial)
(const char *fname, long long *size, long long *stamp) = NULL;
/* The frames that start at `from` or after it, at most max: how    */
/* many (-1 if they could not be asked for), with where they start  */
/* in offset[], where to go on from in *next, and whether those     */
/* were the last in *complete.                                      */
int (*Config_extxyz_partial_index)
(const char *fname, long long from, int max, long long *offset,
 long long *next, int *complete) = NULL;
/* Have the frame that starts at offset here, or with length > 0     */
/* just so many bytes from offset on: 0 if they cannot be got; *at   */
/* is where in fname they are, which is not where they are in the    */
/* file it is a copy of. Any thread may ask.                         */
int (*Config_extxyz_partial_fetch)
(const char *fname, long long offset, long long length, long long *at) = NULL;
#define EXTXYZ_PARTIAL(fname) \
    (Config_extxyz_partial && Config_extxyz_partial (fname, NULL, NULL))

/* (reading ahead: see below) */
extern int (*Config_extxyz_ahead) (char *fname, long long offset, FILE *info);
static long long extxyz_next_offset = -1;
static int extxyz_next_frame = 0, extxyz_next_step = 1;

/* Is the index that of fname, with the file as it was? If not it is */
/* forgotten, with all that was being done for the file it was of.   */
/* The fraction of a second of the time a file was last written [ns]: */
/* a file that is written again and again with frames of one size,    */
/* several times a second, is to be seen to have changed, as what was */
/* read of it may be kept (Config_extxyz_ahead).                      */
#if defined(__APPLE__)
#define EXTXYZ_MTIME_NS(st) ((long)(st).st_mtimespec.tv_nsec)
#elif defined(_WIN32)
#define EXTXYZ_MTIME_NS(st) 0L
#else
#define EXTXYZ_MTIME_NS(st) ((long)(st).st_mtim.tv_nsec)
#endif

static int extxyz_index_check (char *fname)
{
    struct stat st;
    long long size, stamp;
    if (Config_extxyz_partial && Config_extxyz_partial (fname, &size, &stamp))
    { /* (the copy here changes with each frame that is fetched) */
        st.st_size = size;
        st.st_mtime = 0;
    }
    else if ((size = Config_arrays_shared_size (fname)) >= 0)
    { /* shared memory: a new one each time, by its name */
        st.st_size = size;
        st.st_mtime = 0;
        stamp = 0;
    }
    else
    {
        if (stat(fname, &st) != 0)
            pe ("Config_load_extxyz: cannot stat \"%s\".\n", fname);
        stamp = EXTXYZ_MTIME_NS(st);
    }
    if ( extxyz_index.fname && !strcmp(extxyz_index.fname, fname) &&
         (extxyz_index.mtime == st.st_mtime) &&
         (extxyz_index.mtime_ns == (long) stamp) &&
         (extxyz_index.size == st.st_size) )
        return (1);
#ifdef EXTXYZ_THREADS
    extxyz_count_end (0, 0, NULL);
#endif
    if (Config_extxyz_ahead) Config_extxyz_ahead (NULL, 0, NULL);
    extxyz_next_offset = -1;
    free (extxyz_index.fname);
    free (extxyz_index.offset);
    extxyz_index.fname = strdup(fname);
    extxyz_index.mtime = st.st_mtime;
    extxyz_index.mtime_ns = (long) stamp;
    extxyz_index.size = st.st_size;
    extxyz_index.n_frame = 0;
    extxyz_index.n_alloc = 0;
    extxyz_index.offset = NULL;
    extxyz_index.next = 0;
    extxyz_index.complete = 0;
    return (0);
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
    int found, lammps = (Config_lammps_name_end (fname) != NULL);
    if (Config_arrays_name_end (fname))
    { /* so does the table of frames of AtomEye arrays */
        long long k, frames, *offset = NULL;
        if (extxyz_index.complete) return;
        frames = Config_arrays_frames (fname, &offset);
        for (k=0; k<frames; k++) extxyz_index_add (offset[k]);
        free (offset);
        extxyz_index.next = extxyz_index.size;
        extxyz_index.complete = 1;
        return;
    }
    if (Config_netcdf_name_end (fname))
    { /* its header says where they all are */
        long long k, frames, each;
        if (extxyz_index.complete) return;
        frames = Config_netcdf_frames (fname, &start, &each);
        for (k=0; k<frames; k++) extxyz_index_add (start + k*each);
        extxyz_index.next = extxyz_index.size;
        extxyz_index.complete = 1;
        return;
    }
    if (EXTXYZ_PARTIAL(fname))
    { /* as many as are wanted and one more, which is frame "want" */
        long long some[256];
        int i, n, complete;
        while ( !extxyz_index.complete && (extxyz_index.n_frame <= want) )
        {
            n = Config_extxyz_partial_index
                (fname, extxyz_index.next,
                 (int) MIN(256LL, (long long)want + 1 - extxyz_index.n_frame),
                 some, &start, &complete);
            if (n < 0)
                pe ("Config_load_extxyz: the frames of \"%s\" could not be "
                    "asked for.\n", fname);
            for (i=0; i<n; i++) extxyz_index_add (some[i]);
            extxyz_index.next = start;
            extxyz_index.complete = complete;
            if (n == 0) break;
        }
        return;
    }
#ifdef EXTXYZ_THREADS
    /* (the thread that counts frames knows only Extended XYZ ones) */
    if (!lammps)
    {
        extxyz_count_collect (0);
        /* all of them are asked for: the other thread is on its way */
        if (!extxyz_index.complete && (want == INT_MAX))
            extxyz_count_collect (1);
    }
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
        found = lammps ? Config_lammps_skip_frame (fp, &start) :
            extxyz_skip_frame (fp, NULL, &start);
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
    if (!extxyz_index.complete && !lammps)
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
    if (extxyz_index.complete || (k > extxyz_index.n_frame) ||
        EXTXYZ_PARTIAL(fname)) return (-1);
    /* the frames before it are known and the rest of the file is not: */
    /* it starts where they end, after any blank lines, if there is    */
    /* anything there (to load it will tell whether it is a frame)     */
    fp = extxyz_fopen(fname, "rb");
    if (fp == NULL)
        pe ("Config_load_extxyz: cannot open \"%s\".\n", fname);
    if (extxyz_fseek64(fp, extxyz_index.next, SEEK_SET) != 0)
        pe ("Config_load_extxyz: cannot seek in \"%s\".\n", fname);
    while (((c = getc(fp)) != EOF) && isspace(c));
    if (isdigit(c) || ((c == 'I') && Config_lammps_name_end (fname)))
        offset = extxyz_ftell64(fp) - 1;
    extxyz_fclose(fp);
    if (offset < 0) extxyz_index.complete = 1;
    return (offset);
} /* end extxyz_frame_offset() */


/* How many frames have been found in the file that was read last, */
/* and whether those are all it has                                */
int Config_extxyz_frames (int *complete)
{
    if (complete) *complete = extxyz_index.complete;
    return (extxyz_index.fname ? extxyz_index.n_frame : 0);
} /* end Config_extxyz_frames() */


/* Is fname (with no frame after it) a file of one frame and no more? */
/* Such a file may be one of a numbered sequence of files, which is   */
/* then stepped through as its frames would be.                       */
int Config_extxyz_one_frame (char *fname)
{
    struct stat st;
    if (stat(fname, &st) != 0) return (0);
    extxyz_index_check (fname);
    return ( (extxyz_frame_offset (fname, 0) >= 0) &&
             (extxyz_frame_offset (fname, 1) < 0) );
} /* end Config_extxyz_one_frame() */


/* Number of columns of a per-atom array (scalars are stored as vectors) */
#define EXTXYZ_NCOLS(e) (((e)->nrows == 0) ? 1 : (e)->ncols)


/* Load the frame starting at the current position of fp */
#define EXTXYZ_READ(fp,nat,xinfo,arrays,error_message) \
    extxyz_read_ll_opts(extxyz_grammar,fp,nat,xinfo,arrays,NULL,error_message,1,1)

/* While a frame is looked at, the ones that stepping on in the same */
/* direction would show can be made ready by other threads. That is  */
/* the application's to do, as it knows what is to be made of a      */
/* frame; what it needs for it is here. A load notes which frames    */
/* would be next (Config_extxyz_next()), asks before reading whether */
/* the application has put the frame in place itself                 */
/* (Config_extxyz_ahead; fname NULL tells it to forget what it has   */
/* of the file, which has changed, and to let its threads finish),   */
/* and Config_extxyz_load_at() is the reading, which any number of   */
/* threads may do at once.                                           */
int (*Config_extxyz_ahead) (char *fname, long long offset, FILE *info) = NULL;

/* The frames that steps like the last one would show next, nearest */
/* first: how many of them, at most max, with the file in           */
/* fname[size] and where each starts in offset[]. 0 if the last     */
/* load was not a step through a file. Beyond the first only frames */
/* whose place in the file is known already are given: nothing is   */
/* read to find more.                                               */
int Config_extxyz_next (char *fname, int size, long long *offset, int max)
{
    int n, k;
    if ((extxyz_next_offset < 0) || (extxyz_index.fname == NULL) ||
        ((int)strlen(extxyz_index.fname) >= size) || (max < 1)) return (0);
    strcpy (fname, extxyz_index.fname);
    offset[0] = extxyz_next_offset;
    for (n=1; n<max; n++)
    {
        k = extxyz_next_frame + n*extxyz_next_step;
        if ((k < 0) || (k >= extxyz_index.n_frame)) break;
        offset[n] = extxyz_index.offset[k];
    }
    return (n);
} /* end Config_extxyz_next() */

/* Stop the thread that counts frames and those that read ahead, and  */
/* wait for them: before the program ends, so that it is not left to  */
/* whichever of them happens to finish last to end it.                */
void Config_extxyz_threads_end (void)
{
#ifdef EXTXYZ_THREADS
    extxyz_count_end (0, 0, NULL);
#endif
    if (Config_extxyz_ahead) Config_extxyz_ahead (NULL, 0, NULL);
    return;
} /* end Config_extxyz_threads_end() */


/* Load the frame of fname that starts at offset. Nothing of the index */
/* is used, so that a thread other than the one that loads may do it.   */
void Config_extxyz_load_at
(char *fname, long long offset, FILE *info, Alib_Declare_Config)
{
    int i, j, n, n_property = 0, n_entry = 0, width, nat = 0;
    DictEntry *e, *xinfo = NULL, *arrays = NULL;
    FILE *fp;
    Config_property *property, *p, *pos = NULL;
    char error_message[1024] = "", *strbuf = NULL, *str;
    char errmsg[CONFIG_PROPERTY_ERRMSG_SIZE];
    double lattice[3][3], x, lo[3], hi[3], shift[3] = {0,0,0};
    bool have_lattice = FALSE;

    if (Config_netcdf_name_end (fname))
    {
        Config_netcdf_load_at (fname, offset, info, Config_Alib_to_Alib);
        return;
    }
    if (Config_arrays_name_end (fname))
    {
        Config_arrays_load_at (fname, offset, info, Config_Alib_to_Alib);
        return;
    }
    if (Config_lammps_name_end (fname))
    {
        Config_lammps_load_at (fname, offset, info, Config_Alib_to_Alib);
        return;
    }
    if (extxyz_grammar == NULL)
        extxyz_grammar = compile_extxyz_kv_grammar();
    if ( EXTXYZ_PARTIAL(fname) &&
         !Config_extxyz_partial_fetch (fname, offset, 0, &offset) )
        pe ("Config_load_extxyz: the frame of \"%s\" could not be "
            "fetched.\n", fname);
    fp = extxyz_fopen(fname, "rb");
    if (fp == NULL)
        pe ("Config_load_extxyz: cannot open \"%s\".\n", fname);
    if (extxyz_fseek64(fp, offset, SEEK_SET) != 0)
        pe ("Config_load_extxyz: cannot seek in \"%s\".\n", fname);

    /* (the atoms' lines are split at white space and each field    */
    /* checked, not matched against a regular expression: that is    */
    /* quick only where PCRE2 can compile it to machine code, which  */
    /* it cannot in WebAssembly, where it took 3.5 s of the 3.8 s    */
    /* for a million atoms)                                          */
    if (!EXTXYZ_READ(fp, &nat, &xinfo, &arrays, error_message))
        pe ("Config_load_extxyz: error reading \"%s\":\n%s\n",
            fname, error_message);
    extxyz_fclose (fp);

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
} /* end Config_extxyz_load_at() */


/* Load one frame of an Extended XYZ file. On return fname is */
/* rewritten as "file.xyz:frame" with the frame actually loaded. */
void Config_load_extxyz_filename (char *fname, FILE *info, Alib_Declare_Config)
{
    char buf[EXTXYZ_FNAME_SIZE], fmt[32], *framestr, *nfname;
    int n_frame, inc, requested, step = 0;
    long long offset;
    int previous_frame = extxyz_frame, same_file;

    strncpy (buf, fname, sizeof(buf)-1);
    buf[sizeof(buf)-1] = EOS;
    nfname = buf;
    framestr = Config_extxyz_frame_separator (buf);
    if (framestr != NULL) *framestr++ = EOS;
    else framestr = "first";

    same_file = extxyz_index_check (nfname);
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
        extxyz_frame += (step = inc);
        /* past the last one: back to the first */
        if (extxyz_frame_offset(nfname, extxyz_frame) < 0) extxyz_frame = 0;
    }
    else if (strstr(framestr, "backward"))
    {
        if (sscanf(framestr, "backward:%d", &inc) != 1) inc = 1;
        step = -inc;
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

    /* (the frame may be there already: see Config_extxyz_ahead) */
    if ( !(Config_extxyz_ahead &&
           Config_extxyz_ahead (nfname, offset, info)) )
        Config_extxyz_load_at (nfname, offset, info, Config_Alib_to_Alib);
    /* stepping through the file: the frame after this one the same way, */
    /* which is as many frames on again if this was a step of several    */
    extxyz_next_offset = -1;
    if (same_file && (extxyz_frame != previous_frame))
    {
        inc = (extxyz_frame > previous_frame) ? 1 : -1;
        if ( (strstr(framestr, "forward") || strstr(framestr, "backward")) &&
             (inc*step > 0) )
            inc = step;
        if (extxyz_frame + inc >= 0)
        {
            extxyz_next_frame = extxyz_frame + inc;
            extxyz_next_step = inc;
            extxyz_next_offset =
                extxyz_frame_offset (nfname, extxyz_next_frame);
        }
    }

    /* nfname points into buf, so build the new name before copying */
    snprintf (fmt, sizeof(fmt), "%%s:%%0%dd",
              (n_frame > 1) ? (int)ceil(log10((double)n_frame)) : 1);
    sprintf (fname, fmt, nfname, extxyz_frame);
    return;
} /* end Config_load_extxyz_filename() */

#endif /* HAVE_EXTXYZ */
