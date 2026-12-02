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
    long *offset;    /* where each of them starts */
    long next;       /* where the search for more goes on */
    int complete;    /* the file has been read to its end */
} extxyz_index = {NULL, 0, 0, 0, 0, NULL, 0, 0};

static cleri_grammar_t *extxyz_grammar = NULL;

/* Current frame; kept between calls for "forward" and "backward" */
static int extxyz_frame = 0;


/* Skip the rest of a line of any length, or all of it; with first, */
/* its start is copied there (size nfirst). Returns 0 at the end of */
/* the file before any character. fgets looks for the end of the    */
/* line a block at a time, which getc does not.                     */
static int extxyz_skip_line (FILE *fp, char *first, int nfirst)
{
    char block[4096];
    size_t len;
    int got = 0;
    if (first) first[0] = EOS;
    while (fgets(block, sizeof(block), fp))
    {
        len = strlen(block);
        if (first && !got)
        {
            strncpy (first, block, nfirst-1);
            first[nfirst-1] = EOS;
        }
        got = 1;
        if ((len > 0) && (block[len-1] == '\n')) break;
        /* a NUL character in the line would end up here as well: go on */
    }
    return (got);
} /* end extxyz_skip_line() */


/* Skip one frame without reading what is in it: the line with the   */
/* number of atoms, the comment line and a line for each atom.       */
/* Returns 1 if all of them were there, 0 at the end of the file (or */
/* at anything that is not a frame), -1 for a frame that is cut      */
/* short. Blank lines before the frame are passed over; *start is    */
/* where the frame itself starts.                                    */
static int extxyz_skip_frame (FILE *fp, long *start)
{
    char buf[64];
    int nat, i;
    while (1)
    {
        *start = extxyz_ftell(fp);
        if (!extxyz_skip_line(fp, buf, sizeof(buf))) return (0);
        if (sscanf(buf, "%d", &nat) == 1) break;
        /* tolerate blank lines, stop at anything else */
        for (i=0; buf[i] && isspace((unsigned char)buf[i]); i++);
        if (buf[i] != EOS) return (0);
    }
    for (i=0; i<nat+1; i++)
        if (!extxyz_skip_line(fp, NULL, 0)) return (-1);
    return (1);
} /* end extxyz_skip_frame() */


/* Forget the index if fname is another file, or has changed */
static void extxyz_index_check (char *fname)
{
    struct stat st;
    if (stat(fname, &st) != 0)
        pe ("Config_load_extxyz: cannot stat \"%s\".\n", fname);
    if ( extxyz_index.fname && !strcmp(extxyz_index.fname, fname) &&
         (extxyz_index.mtime == st.st_mtime) &&
         (extxyz_index.size == st.st_size) )
        return;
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
static void extxyz_index_extend (char *fname, int want)
{
    FILE *fp = NULL;
    long start;
    int found;
    while (!extxyz_index.complete)
    {
        if ( (extxyz_index.n_frame >= want) &&
             ((long)extxyz_index.size - extxyz_index.next >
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
            if (extxyz_fseek(fp, extxyz_index.next, SEEK_SET) != 0)
                pe ("Config_load_extxyz: cannot seek in \"%s\".\n", fname);
        }
        found = extxyz_skip_frame (fp, &start);
        if (found != 1)
        { /* the end, or a last frame that is not all there (yet) */
            extxyz_index.complete = 1;
            break;
        }
        if (extxyz_index.n_frame == extxyz_index.n_alloc)
        {
            extxyz_index.n_alloc = (extxyz_index.n_alloc == 0) ?
                64 : 2*extxyz_index.n_alloc;
            extxyz_index.offset = (long *) realloc
                (extxyz_index.offset, extxyz_index.n_alloc*sizeof(long));
            if (extxyz_index.offset == NULL)
                pe ("Config_load_extxyz: out of memory.\n");
        }
        extxyz_index.offset[extxyz_index.n_frame++] = start;
        extxyz_index.next = extxyz_ftell(fp);
    }
    if (fp) extxyz_fclose(fp);
    return;
} /* end extxyz_index_extend() */

#define extxyz_index_all(fname) extxyz_index_extend(fname, INT_MAX)


/* Where frame k starts, or -1 if the file has no such frame. To load */
/* a frame the file is read only as far as that frame starts: the     */
/* frames before it are skipped, and the frame itself, with all after */
/* it, is left alone unless little of the file remains. So a large    */
/* configuration is not read twice, once to count the frames (one)    */
/* and once to load it.                                               */
static long extxyz_frame_offset (char *fname, int k)
{
    FILE *fp;
    char buf[64];
    long offset = -1;
    int nat;
    if (k < 0) return (-1);
    extxyz_index_extend (fname, k);
    if (k < extxyz_index.n_frame) return (extxyz_index.offset[k]);
    if (extxyz_index.complete || (k > extxyz_index.n_frame)) return (-1);
    /* the frames before it are known and the rest of the file is not: */
    /* it starts where they end, if a number of atoms is there         */
    fp = extxyz_fopen(fname, "rb");
    if (fp == NULL)
        pe ("Config_load_extxyz: cannot open \"%s\".\n", fname);
    if (extxyz_fseek(fp, extxyz_index.next, SEEK_SET) != 0)
        pe ("Config_load_extxyz: cannot seek in \"%s\".\n", fname);
    while (1)
    {
        offset = extxyz_ftell(fp);
        if (!extxyz_skip_line(fp, buf, sizeof(buf))) { offset = -1; break; }
        if (sscanf(buf, "%d", &nat) == 1) break;
        for (nat=0; buf[nat] && isspace((unsigned char)buf[nat]); nat++);
        if (buf[nat] != EOS) { offset = -1; break; }
    }
    extxyz_fclose(fp);
    if (offset < 0) extxyz_index.complete = 1;
    return (offset);
} /* end extxyz_frame_offset() */


/* Number of columns of a per-atom array (scalars are stored as vectors) */
#define EXTXYZ_NCOLS(e) (((e)->nrows == 0) ? 1 : (e)->ncols)


/* Load the frame starting at the current position of fp */
static void extxyz_load_frame
(FILE *fp, char *fname, FILE *info, Alib_Declare_Config)
{
    int i, j, n, nat, n_property = 0, n_entry = 0, width;
    DictEntry *xinfo = NULL, *arrays = NULL, *e;
    Config_property *property, *p, *pos = NULL;
    char error_message[1024] = "", *strbuf = NULL, *str;
    char errmsg[CONFIG_PROPERTY_ERRMSG_SIZE];
    double lattice[3][3], x, lo[3], hi[3], shift[3] = {0,0,0};
    bool have_lattice = FALSE;

    if (extxyz_grammar == NULL)
        extxyz_grammar = compile_extxyz_kv_grammar();

    if (!extxyz_read_ll(extxyz_grammar, fp, &nat, &xinfo, &arrays, NULL,
                        error_message))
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
    long offset;
    FILE *fp;

    strncpy (buf, fname, sizeof(buf)-1);
    buf[sizeof(buf)-1] = EOS;
    nfname = buf;
    framestr = Config_extxyz_frame_separator (buf);
    if (framestr != NULL) *framestr++ = EOS;
    else framestr = "first";

    extxyz_index_check (nfname);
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
                "(the frames after it have not been counted)\n",
                nfname, extxyz_frame);

    fp = extxyz_fopen(nfname, "rb");
    if (fp == NULL)
        pe ("Config_load_extxyz: cannot open \"%s\".\n", nfname);
    if (extxyz_fseek(fp, offset, SEEK_SET) != 0)
        pe ("Config_load_extxyz: cannot seek in \"%s\".\n", nfname);
    extxyz_load_frame (fp, nfname, info, Config_Alib_to_Alib);
    extxyz_fclose (fp);

    /* nfname points into buf, so build the new name before copying */
    snprintf (fmt, sizeof(fmt), "%%s:%%0%dd",
              (n_frame > 1) ? (int)ceil(log10((double)n_frame)) : 1);
    sprintf (fname, fmt, nfname, extxyz_frame);
    return;
} /* end Config_load_extxyz_filename() */

#endif /* HAVE_EXTXYZ */
