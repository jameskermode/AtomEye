/**********************************************************************/
/* Configurations and numbers in shared memory                         */
/*                                                                     */
/* A program that has the atoms already (Python, with an ASE Atoms)    */
/* puts them in a block of shared memory and names it "shm:NAME": a    */
/* POSIX shared memory object, or a named file mapping on Windows, as  */
/* Python's multiprocessing.shared_memory makes them. Nothing is       */
/* written to a file, and the numbers are those of the program, not a  */
/* decimal rendering of them.                                          */
/*                                                                     */
/* As a configuration ("A shm:NAME", "load_config shm:NAME") the block  */
/* begins with lines of text that say what is in it:                  */
/*                                                                     */
/*   AtomEye arrays 1                                                  */
/*   atoms N                                                           */
/*   lattice a1 a2 a3 b1 b2 b3 c1 c2 c3      the cell, a row an edge   */
/*   title TEXT                              (may be left out)         */
/*   property NAME TYPE COLUMNS OFFSET       for each array            */
/*   end                                                               */
/*                                                                     */
/* TYPE is R (doubles) or I (32-bit integers), N by COLUMNS, row by    */
/* row, at OFFSET bytes from the start of the block, which is a        */
/* multiple of 8. They are what Config_load_arrays() takes: "pos" and  */
/* "species" or "Z" are needed, and the rest become auxiliary          */
/* properties. The arrays are read where they are and copied once,     */
/* into the configuration.                                             */
/*                                                                     */
/* James Kermode's fork of AtomEye, 2026.                              */
/**********************************************************************/

#include "Atoms.h"
#include <limits.h>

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


#define SHARED_PE(...) { Config_shared_close (sh); free (property); \
                         pe (__VA_ARGS__); }

/* Load the configuration in the block of shared memory "shm:NAME" */
void Config_load_shared (char *fname, FILE *info, Alib_Declare_Config)
{
    ConfigShared sh[1];
    Config_property *property = NULL;
    const char *name = Config_shared_name (fname), *text, *line, *end;
    char err[256], errmsg[CONFIG_PROPERTY_ERRMSG_SIZE], word[16],
        pname[CONFIG_PROPERTY_NAME_SIZE], type;
    double lattice[3][3];
    long long nat = -1, offset, bytes;
    int version = 0, n_property = 0, n_alloc = 0, cols, have_lattice = 0, i;

    if (name == NULL) pe ("Config_load_shared: \"%s\" is no shm:NAME.\n", fname);
    text = (const char *) Config_shared_open (name, sh, err, sizeof(err));
    if (text == NULL) pe ("Config_load_shared: %s.\n", err);
    end = text + sh->size;
    if ( (sscanf(text, "AtomEye arrays %d", &version) != 1) || (version != 1) )
        SHARED_PE ("Config_load_shared: shared memory %s does not begin "
                   "\"AtomEye arrays 1\".\n", name);
    /* the lines of the header, each ended by a newline */
    for (line = text; ; )
    {
        const char *nl = memchr (line, '\n', (size_t)(end - line));
        char buf[1024];
        size_t len;
        if (nl == NULL)
            SHARED_PE ("Config_load_shared: shared memory %s has no \"end\" "
                       "line.\n", name);
        len = MIN ((size_t)(nl - line), sizeof(buf) - 1);
        memcpy (buf, line, len);
        buf[len] = EOS;
        line = nl + 1;
        if (sscanf(buf, "%15s", word) != 1) continue;
        if (!strcmp(word, "end")) break;
        else if (!strcmp(word, "atoms"))
        {
            if (sscanf(buf, "atoms %lld", &nat) != 1)
                SHARED_PE ("Config_load_shared: %s: \"%s\"\n", name, buf);
        }
        else if (!strcmp(word, "lattice"))
        {
            if (sscanf(buf, "lattice %lf %lf %lf %lf %lf %lf %lf %lf %lf",
                       &lattice[0][0], &lattice[0][1], &lattice[0][2],
                       &lattice[1][0], &lattice[1][1], &lattice[1][2],
                       &lattice[2][0], &lattice[2][1], &lattice[2][2]) != 9)
                SHARED_PE ("Config_load_shared: %s: \"%s\"\n", name, buf);
            have_lattice = 1;
        }
        else if (!strcmp(word, "property"))
        {
            if ( (sscanf(buf, "property %63s %c %d %lld", pname, &type, &cols,
                         &offset) != 4) || ((type != 'R') && (type != 'I')) ||
                 (cols < 1) || (offset < 0) || (offset % 8) )
                SHARED_PE ("Config_load_shared: %s: \"%s\"\n", name, buf);
            if (nat < 0)
                SHARED_PE ("Config_load_shared: %s: a property before the "
                           "number of atoms\n", name);
            bytes = nat * cols * ((type == 'R') ? 8 : 4);
            if (offset + bytes > (long long) sh->size)
                SHARED_PE ("Config_load_shared: %s: property %s goes past the "
                           "end of the block\n", name, pname);
            if (n_property == n_alloc)
            {
                n_alloc = n_alloc ? 2*n_alloc : 16;
                property = (Config_property *) realloc
                    (property, n_alloc * sizeof(Config_property));
                if (property == NULL) SHARED_PE ("Config_load_shared: out of "
                                                 "memory.\n");
            }
            memset (property + n_property, 0, sizeof(Config_property));
            snprintf (property[n_property].name, CONFIG_PROPERTY_NAME_SIZE,
                      "%s", pname);
            property[n_property].type = (type == 'R') ?
                CONFIG_PROPERTY_REAL : CONFIG_PROPERTY_INT;
            property[n_property].ncols = cols;
            property[n_property].data = (void *)(text + offset);
            n_property++;
        }
        /* (title and anything else: not for here) */
    }
    if ( (nat < 0) || (nat > INT_MAX) || !have_lattice )
        SHARED_PE ("Config_load_shared: %s gives no %s.\n", name,
                   have_lattice ? "number of atoms" : "lattice");
    i = Config_load_arrays ((int) nat, lattice, NULL, n_property, property,
                            errmsg, info, Config_Alib_to_Alib);
    Config_shared_close (sh);
    free (property);
    if (i != 0)
        pe ("Config_load_shared: shared memory %s has %s.\n", name, errmsg);
    return;
} /* end Config_load_shared() */
