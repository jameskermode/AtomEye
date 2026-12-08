/**********************************************************************/
/* AtomEye arrays: configurations and trajectories as numbers         */
/*                                                                     */
/* A program that has the atoms already (Python, with ASE Atoms) gives  */
/* them as the arrays they are, not as text: in a block of shared       */
/* memory, "shm:NAME" (a POSIX shared memory object, or a named file    */
/* mapping on Windows, as Python's multiprocessing.shared_memory makes  */
/* them), or in a file of the same layout, "NAME.aeb" (what the browser */
/* viewer is given; one can be written to disk as well).                */
/*                                                                     */
/* The layout begins with lines of text, the last of them "end":       */
/*                                                                     */
/*   AtomEye arrays 1                                                  */
/*   endian little                   (or big; may be left out)         */
/*   frames K OFFSET                 (a trajectory: see below)         */
/*   end                                                               */
/*                                                                     */
/* A single configuration has no "frames" line: it is one frame, the   */
/* block itself. A frame is lines of text, then its arrays:            */
/*                                                                     */
/*   atoms N                                                           */
/*   lattice a1 a2 a3 b1 b2 b3 c1 c2 c3      the cell, a row an edge   */
/*   property NAME TYPE COLUMNS OFFSET       for each array            */
/*   end                                                               */
/*                                                                     */
/* TYPE is R (doubles) or I (32-bit integers), N by COLUMNS, row by    */
/* row, OFFSET bytes from where the frame begins, a multiple of 8.     */
/* They are what Config_load_arrays() takes: "pos" and "species" or    */
/* "Z" are needed, and the rest become auxiliary properties. In a      */
/* trajectory, OFFSET of the "frames" line is where K 64-bit integers  */
/* are, each where a frame begins. Lines that are not understood (a    */
/* title) are passed over.                                             */
/*                                                                     */
/* A trajectory is shown through what shows the frames of an Extended  */
/* XYZ file (Extxyz.c: "shm:NAME:3", stepping, reading ahead). Shared  */
/* memory stays mapped while it is shown, so that the program that     */
/* made it may let its name go as soon as the first frame is read. A   */
/* file is read a frame at a time.                                     */
/*                                                                     */
/* James Kermode's fork of AtomEye, 2026.                              */
/**********************************************************************/

#include "Atoms.h"
#include <limits.h>
#include <pthread.h>
#ifdef HAVE_EXTXYZ
#include <cleri/cleri.h>
#include "extxyz.h"
#endif

#if defined(__EMSCRIPTEN__)
#define SHARED_NONE
#elif defined(_WIN32)
#include <windows.h>
#else
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

/* "shm:NAME": NAME, or NULL if fname is not such a name */
const char *Config_shared_name (const char *fname)
{
    return ( (fname && !strncmp(fname, "shm:", 4) && fname[4]) ?
             fname + 4 : NULL );
} /* end Config_shared_name() */


/* Map the block of shared memory NAME to be read: where it is, with */
/* its size in s->size; NULL, with what is wrong in err, if it       */
/* cannot be.                                                        */
const void *Config_shared_open
(const char *name, ConfigShared *s, char *err, size_t errsize)
{
    memset (s, 0, sizeof(*s));
#if defined(SHARED_NONE)
    snprintf (err, errsize, "there is no shared memory here");
    return (NULL);
#elif defined(_WIN32)
    {
        MEMORY_BASIC_INFORMATION info;
        HANDLE mapping = OpenFileMappingA (FILE_MAP_READ, FALSE, name);
        if (mapping == NULL)
        {
            snprintf (err, errsize, "no shared memory %s", name);
            return (NULL);
        }
        s->base = MapViewOfFile (mapping, FILE_MAP_READ, 0, 0, 0);
        if ( (s->base == NULL) ||
             !VirtualQuery(s->base, &info, sizeof(info)) )
        {
            if (s->base) UnmapViewOfFile (s->base);
            CloseHandle (mapping);
            memset (s, 0, sizeof(*s));
            snprintf (err, errsize, "shared memory %s cannot be mapped", name);
            return (NULL);
        }
        s->handle = (void *) mapping;
        s->size = (size_t) info.RegionSize;
        return (s->base);
    }
#else
    {
        char path[256];
        struct stat st;
        int fd;
        snprintf (path, sizeof(path), "/%s", name);
        fd = shm_open (path, O_RDONLY, 0);
        if (fd < 0)
        {
            snprintf (err, errsize, "no shared memory %s", name);
            return (NULL);
        }
        if ( (fstat(fd, &st) != 0) || (st.st_size <= 0) )
        {
            close (fd);
            snprintf (err, errsize, "shared memory %s is empty", name);
            return (NULL);
        }
        s->base = mmap (NULL, (size_t) st.st_size, PROT_READ, MAP_SHARED,
                        fd, 0);
        close (fd);
        if (s->base == MAP_FAILED)
        {
            s->base = NULL;
            snprintf (err, errsize, "shared memory %s cannot be mapped", name);
            return (NULL);
        }
        s->size = (size_t) st.st_size;
        return (s->base);
    }
#endif
} /* end Config_shared_open() */


void Config_shared_close (ConfigShared *s)
{
#if defined(_WIN32)
    if (s->base) UnmapViewOfFile (s->base);
    if (s->handle) CloseHandle ((HANDLE) s->handle);
#elif !defined(SHARED_NONE)
    if (s->base) munmap (s->base, s->size);
#endif
    memset (s, 0, sizeof(*s));
    return;
} /* end Config_shared_close() */




/* Where the name of a source of AtomEye arrays ends (before any       */
/* ":frame"), or NULL if fname is not one: "shm:NAME" or "NAME.aeb".   */
char *Config_arrays_name_end (char *fname)
{
    char *p, *end = NULL;
    if (Config_shared_name (fname))
    {
        end = strchr (fname+4, ':');
        return (end ? end : fname + strlen(fname));
    }
    for (p=fname; (p=strchr(p, '.')) != NULL; p++)
        if ( !strncasecmp(p, ".aeb", 4) && ((p[4] == EOS) || (p[4] == ':')) )
            end = p + 4;
    return (end);
} /* end Config_arrays_name_end() */


/*********************************************************************/
/* Blocks of shared memory, mapped once and kept: several threads    */
/* (reading ahead) may use one, and the one shown most lately stays  */
/* mapped after the others go, until another is asked for.           */
/*********************************************************************/

#define ARR_MAPS 4
#define ARR_NAME_SIZE 1024
static struct
{
    char name[256];
    ConfigShared map;
    int refs;
    unsigned long long used;
} arr_maps[ARR_MAPS];
static pthread_mutex_t arr_maps_lock = PTHREAD_MUTEX_INITIALIZER;
static unsigned long long arr_maps_clock = 0;

/* (under the lock) let go of every block not in use but the newest */
static void arr_maps_tidy (void)
{
    int i, newest = -1;
    for (i=0; i<ARR_MAPS; i++)
        if ( arr_maps[i].map.base &&
             ((newest < 0) || (arr_maps[i].used > arr_maps[newest].used)) )
            newest = i;
    for (i=0; i<ARR_MAPS; i++)
        if ( arr_maps[i].map.base && (i != newest) && (arr_maps[i].refs == 0) )
        {
            Config_shared_close (&arr_maps[i].map);
            arr_maps[i].name[0] = EOS;
        }
    return;
} /* end arr_maps_tidy() */

static ConfigShared *arr_map_get (const char *name, char *err, size_t errsize)
{
    int i, slot = -1;
    ConfigShared m;
    pthread_mutex_lock (&arr_maps_lock);
    for (i=0; i<ARR_MAPS; i++)
        if (arr_maps[i].map.base && !strcmp(arr_maps[i].name, name))
        {
            arr_maps[i].refs++;
            arr_maps[i].used = ++arr_maps_clock;
            pthread_mutex_unlock (&arr_maps_lock);
            return (&arr_maps[i].map);
        }
    if (Config_shared_open (name, &m, err, errsize) == NULL)
    {
        pthread_mutex_unlock (&arr_maps_lock);
        return (NULL);
    }
    for (i=0; i<ARR_MAPS; i++)
        if (arr_maps[i].map.base == NULL) { slot = i; break; }
    if (slot < 0)
    {
        Config_shared_close (&m);
        snprintf (err, errsize, "too many blocks of shared memory in use");
        pthread_mutex_unlock (&arr_maps_lock);
        return (NULL);
    }
    snprintf (arr_maps[slot].name, sizeof(arr_maps[slot].name), "%s", name);
    arr_maps[slot].map = m;
    arr_maps[slot].refs = 1;
    arr_maps[slot].used = ++arr_maps_clock;
    arr_maps_tidy ();
    pthread_mutex_unlock (&arr_maps_lock);
    return (&arr_maps[slot].map);
} /* end arr_map_get() */

static void arr_map_put (ConfigShared *m)
{
    int i;
    pthread_mutex_lock (&arr_maps_lock);
    for (i=0; i<ARR_MAPS; i++)
        if ( (&arr_maps[i].map == m) && (arr_maps[i].refs > 0) )
            arr_maps[i].refs--;
    arr_maps_tidy ();
    pthread_mutex_unlock (&arr_maps_lock);
    return;
} /* end arr_map_put() */


/* A load of fname is beginning: blocks not in use and not fname's are */
/* let go (another configuration or file is to be shown).              */
void Config_arrays_keep_only (const char *fname)
{
    const char *name = Config_shared_name (fname);
    size_t n = 0;
    int i;
    if (name) n = strcspn (name, ":");
    pthread_mutex_lock (&arr_maps_lock);
    for (i=0; i<ARR_MAPS; i++)
        if ( arr_maps[i].map.base && (arr_maps[i].refs == 0) &&
             !(name && (strlen(arr_maps[i].name) == n) &&
               !strncmp(arr_maps[i].name, name, n)) )
        {
            Config_shared_close (&arr_maps[i].map);
            arr_maps[i].name[0] = EOS;
        }
    pthread_mutex_unlock (&arr_maps_lock);
    return;
} /* end Config_arrays_keep_only() */


/*********************************************************************/
/* A source of arrays, open: bytes are asked for where they are      */
/*********************************************************************/

#ifdef HAVE_EXTXYZ
#define ARR_FOPEN(name)    extxyz_fopen (name, "rb")
#define ARR_SEEK(fp,at)    extxyz_fseek64 (fp, at, SEEK_SET)
#define ARR_SEEK_END(fp)   extxyz_fseek64 (fp, 0, SEEK_END)
#define ARR_TELL(fp)       extxyz_ftell64 (fp)
#else
#define ARR_FOPEN(name)    fopen (name, "rb")
#define ARR_SEEK(fp,at)    fseek (fp, (long)(at), SEEK_SET)
#define ARR_SEEK_END(fp)   fseek (fp, 0, SEEK_END)
#define ARR_TELL(fp)       ((long long) ftell (fp))
#endif

typedef struct
{
    char name[ARR_NAME_SIZE];  /* without ":frame" */
    ConfigShared *map;             /* shared memory, or */
    FILE *fp;                      /* a file */
    long long size;
} ArrSource;

static int arr_open (char *fname, ArrSource *a, char *err, size_t errsize)
{
    char *end = Config_arrays_name_end (fname);
    size_t n = end ? (size_t)(end - fname) : strlen(fname);
    memset (a, 0, sizeof(*a));
    snprintf (a->name, sizeof(a->name), "%.*s", (int) n, fname);
    if (Config_shared_name (a->name))
    {
        a->map = arr_map_get (a->name + 4, err, errsize);
        if (a->map == NULL) return (0);
        a->size = (long long) a->map->size;
        return (1);
    }
    a->fp = ARR_FOPEN (a->name);
    if (a->fp == NULL)
    {
        snprintf (err, errsize, "cannot open \"%s\"", a->name);
        return (0);
    }
    if ( (ARR_SEEK_END(a->fp) != 0) || ((a->size = ARR_TELL(a->fp)) < 0) )
    {
        fclose (a->fp);
        snprintf (err, errsize, "cannot tell the size of \"%s\"", a->name);
        return (0);
    }
    return (1);
} /* end arr_open() */

static void arr_close (ArrSource *a)
{
    if (a->map) arr_map_put (a->map);
    if (a->fp) fclose (a->fp);
    a->map = NULL;
    a->fp = NULL;
    return;
} /* end arr_close() */

/* n bytes from `at` on: where they are, in *owned too if they had to */
/* be read into memory of their own (which the caller frees); NULL if */
/* they are not all there.                                            */
static const void *arr_bytes (ArrSource *a, long long at, size_t n,
                              void **owned)
{
    *owned = NULL;
    if ( (at < 0) || (at + (long long) n > a->size) ) return (NULL);
    if (a->map) return ((const char *) a->map->base + at);
    if ( (*owned = malloc(MAX(n, 1))) == NULL ) return (NULL);
    if ( (ARR_SEEK(a->fp, at) != 0) ||
         (fread(*owned, 1, n, a->fp) != n) )
    {
        free (*owned);
        *owned = NULL;
        return (NULL);
    }
    return (*owned);
} /* end arr_bytes() */

/* The lines of text from `at` on, up to and with "end": a string of */
/* its own (freed by the caller), or NULL.                            */
static char *arr_header (ArrSource *a, long long at)
{
    size_t n = 4096;
    while (1)
    {
        void *owned;
        size_t have = (size_t) MIN((long long) n, a->size - at);
        const char *p = (at < a->size) ? arr_bytes (a, at, have, &owned) : NULL;
        char *text, *q;
        if (p == NULL) return (NULL);
        text = (char *) malloc (have + 1);
        if (text) memcpy (text, p, have);
        free (owned);
        if (text == NULL) return (NULL);
        text[have] = EOS;
        for (q=text; (q=strstr(q, "end")) != NULL; q++)
            if ( ((q == text) || (q[-1] == '\n')) &&
                 ((q[3] == '\n') || (q[3] == '\r')) )
            {
                q[3] = EOS;
                return (text);
            }
        free (text);
        if ( (have < n) || (n >= (64 << 20)) ) return (NULL);
        n *= 4;
    }
} /* end arr_header() */

static int arr_little_endian (void)
{
    const int one = 1;
    return (*(const char *) &one == 1);
} /* end arr_little_endian() */

/* The frames of an open source: how many (-1 with err if it is not */
/* one), with where each begins in *offset (malloc'ed) if asked.     */
static long long arr_frames
(ArrSource *a, long long **offset, char *err, size_t errsize)
{
    char *text = arr_header (a, 0), *line, word[16];
    long long k = -1, table = -1, i;
    int version = 0;
    if (offset) *offset = NULL;
    if ( (text == NULL) || (sscanf(text, "AtomEye arrays %d", &version) != 1) ||
         (version != 1) )
    {
        free (text);
        snprintf (err, errsize, "\"%s\" does not begin \"AtomEye arrays 1\" "
                  "and end its header with \"end\"", a->name);
        return (-1);
    }
    for (line=text; line; line = strchr(line, '\n') ? strchr(line, '\n')+1 : NULL)
    {
        if (sscanf(line, "%15s", word) != 1) continue;
        if (!strcmp(word, "endian"))
        {
            if (sscanf(line, "endian %15s", word) != 1) continue;
            if ( (!strcmp(word, "little")) != arr_little_endian() )
            {
                free (text);
                snprintf (err, errsize, "\"%s\" is %s-endian, this computer "
                          "is not", a->name, word);
                return (-1);
            }
        }
        else if (!strcmp(word, "frames") &&
                 ( (sscanf(line, "frames %lld %lld", &k, &table) != 2) ||
                   (k < 0) || (table < 0) || (table % 8) ) )
        {
            free (text);
            snprintf (err, errsize, "\"%s\": a \"frames\" line that is not "
                      "\"frames COUNT OFFSET\"", a->name);
            return (-1);
        }
    }
    free (text);
    if (k < 0)
    { /* one configuration: the block is its one frame */
        if (offset && ((*offset = (long long *) malloc (sizeof(long long))) != NULL))
            (*offset)[0] = 0;
        return (1);
    }
    if (offset)
    {
        void *owned;
        const void *p = arr_bytes (a, table, (size_t) k * 8, &owned);
        if ( (p == NULL) ||
             ((*offset = (long long *) malloc(MAX(k,1) * 8)) == NULL) )
        {
            free (owned);
            snprintf (err, errsize, "\"%s\": its table of %lld frames is not "
                      "all there", a->name, k);
            return (-1);
        }
        memcpy (*offset, p, (size_t) k * 8);
        free (owned);
        for (i=0; i<k; i++)
            if ( ((*offset)[i] < 0) || ((*offset)[i] >= a->size) ||
                 ((*offset)[i] % 8) )
            {
                free (*offset);
                *offset = NULL;
                snprintf (err, errsize, "\"%s\": frame %lld is not where its "
                          "table says", a->name, i);
                return (-1);
            }
    }
    return (k);
} /* end arr_frames() */


/* The frames of the source fname: how many, and where each begins in */
/* *offset (malloc'ed, the caller frees). For Extxyz.c, which shows   */
/* them as it shows the frames of an Extended XYZ file.               */
long long Config_arrays_frames (char *fname, long long **offset)
{
    ArrSource a[1];
    char err[ARR_NAME_SIZE+128];
    long long k;
    if (!arr_open (fname, a, err, sizeof(err)))
        pe ("Config_load_arrays: %s.\n", err);
    k = arr_frames (a, offset, err, sizeof(err));
    arr_close (a);
    if (k < 0) pe ("Config_load_arrays: %s.\n", err);
    return (k);
} /* end Config_arrays_frames() */


/* For Extxyz.c, which notices a file that has changed: the size of */
/* the source, if it is shared memory, or -1 (a file: stat() it).    */
long long Config_arrays_shared_size (char *fname)
{
    ArrSource a[1];
    char err[ARR_NAME_SIZE+128];
    long long size;
    if (!Config_shared_name (fname)) return (-1);
    if (!arr_open (fname, a, err, sizeof(err)))
        pe ("Config_load_arrays: %s.\n", err);
    size = a->size;
    arr_close (a);
    return (size);
} /* end Config_arrays_shared_size() */


#define ARR_PE(...) { arr_close (a); for (i=0; i<n_property; i++) \
                      free (owned[i]); free (owned); free (property); \
                      free (text); pe (__VA_ARGS__); }

/* Load the frame of the source fname that begins at `offset`. Any */
/* thread may.                                                      */
void Config_arrays_load_at
(char *fname, long long offset, FILE *info, Alib_Declare_Config)
{
    ArrSource a[1];
    Config_property *property = NULL;
    void **owned = NULL;
    char err[ARR_NAME_SIZE+128], errmsg[CONFIG_PROPERTY_ERRMSG_SIZE],
        word[16], pname[CONFIG_PROPERTY_NAME_SIZE], type, *text = NULL, *line;
    double lattice[3][3];
    long long nat = -1, at, bytes;
    int n_property = 0, n_alloc = 0, cols, have_lattice = 0, i;

    if (!arr_open (fname, a, err, sizeof(err)))
        pe ("Config_load_arrays: %s.\n", err);
    if ((text = arr_header (a, offset)) == NULL)
        ARR_PE ("Config_load_arrays: \"%s\" has no frame at %lld that ends "
                "its lines with \"end\".\n", a->name, offset);
    for (line=text; line; line = strchr(line, '\n') ? strchr(line, '\n')+1 : NULL)
    {
        if (sscanf(line, "%15s", word) != 1) continue;
        if (!strcmp(word, "atoms"))
        {
            if (sscanf(line, "atoms %lld", &nat) != 1)
                ARR_PE ("Config_load_arrays: \"%s\": %.60s\n", a->name, line);
        }
        else if (!strcmp(word, "lattice"))
        {
            if (sscanf(line, "lattice %lf %lf %lf %lf %lf %lf %lf %lf %lf",
                       &lattice[0][0], &lattice[0][1], &lattice[0][2],
                       &lattice[1][0], &lattice[1][1], &lattice[1][2],
                       &lattice[2][0], &lattice[2][1], &lattice[2][2]) != 9)
                ARR_PE ("Config_load_arrays: \"%s\": %.60s\n", a->name, line);
            have_lattice = 1;
        }
        else if (!strcmp(word, "property"))
        {
            const void *p;
            if ( (sscanf(line, "property %63s %c %d %lld", pname, &type, &cols,
                         &at) != 4) || ((type != 'R') && (type != 'I')) ||
                 (cols < 1) || (at < 0) || (at % 8) )
                ARR_PE ("Config_load_arrays: \"%s\": %.60s\n", a->name, line);
            if ( (nat < 0) || (nat > INT_MAX) )
                ARR_PE ("Config_load_arrays: \"%s\": a property before the "
                        "number of atoms\n", a->name);
            if (n_property == n_alloc)
            {
                n_alloc = n_alloc ? 2*n_alloc : 16;
                property = (Config_property *) realloc
                    (property, n_alloc * sizeof(Config_property));
                owned = (void **) realloc (owned, n_alloc * sizeof(void *));
                if ( (property == NULL) || (owned == NULL) )
                    ARR_PE ("Config_load_arrays: out of memory.\n");
            }
            bytes = nat * cols * ((type == 'R') ? 8 : 4);
            p = arr_bytes (a, offset + at, (size_t) bytes, &owned[n_property]);
            if (p == NULL)
                ARR_PE ("Config_load_arrays: \"%s\": property %s goes past the "
                        "end\n", a->name, pname);
            memset (property + n_property, 0, sizeof(Config_property));
            snprintf (property[n_property].name, CONFIG_PROPERTY_NAME_SIZE,
                      "%s", pname);
            property[n_property].type = (type == 'R') ?
                CONFIG_PROPERTY_REAL : CONFIG_PROPERTY_INT;
            property[n_property].ncols = cols;
            property[n_property].data = (void *) p;
            n_property++;
        }
    }
    if ( (nat < 0) || !have_lattice )
        ARR_PE ("Config_load_arrays: \"%s\" gives no %s for the frame at "
                "%lld.\n", a->name, have_lattice ? "number of atoms" :
                "lattice", offset);
    i = Config_load_arrays ((int) nat, lattice, NULL, n_property, property,
                            errmsg, info, Config_Alib_to_Alib);
    if (i != 0)
        ARR_PE ("Config_load_arrays: \"%s\" has %s.\n", a->name, errmsg);
    arr_close (a);
    for (i=0; i<n_property; i++) free (owned[i]);
    free (owned);
    free (property);
    free (text);
    return;
} /* end Config_arrays_load_at() */


/* The first frame of the source fname, where frames are not stepped */
/* through (a viewer built without Extended XYZ)                     */
void Config_load_shared (char *fname, FILE *info, Alib_Declare_Config)
{
    long long *offset = NULL, at;
    Config_arrays_frames (fname, &offset);
    at = offset ? offset[0] : 0;
    free (offset);
    Config_arrays_load_at (fname, at, info, Config_Alib_to_Alib);
    return;
} /* end Config_load_shared() */
