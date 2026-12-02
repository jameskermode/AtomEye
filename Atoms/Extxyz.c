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

/* Index of frame start offsets for the most recently opened file, so */
/* that stepping through a trajectory does not rescan it every time.  */
static struct
{
    char *fname;
    time_t mtime;
    off_t size;
    int n_frame;
    long *offset;
} extxyz_index = {NULL, 0, 0, 0, NULL};

static cleri_grammar_t *extxyz_grammar = NULL;

/* Current frame; kept between calls for "forward" and "backward" */
static int extxyz_frame = 0;


/* The file in large blocks, for the pass that finds where the frames */
/* start: one character at a time (getc) took most of the time of     */
/* loading a large configuration.                                     */
#define EXTXYZ_SCAN_BLOCK (1<<18)
typedef struct
{
    FILE *fp;
    char *block;
    size_t n;     /* characters in the block */
    size_t at;    /* next one to be read */
    long start;   /* offset in the file of the first */
} extxyz_scan;

static int extxyz_scan_fill (extxyz_scan *sc)
{
    sc->start += (long) sc->n;
    sc->n = fread (sc->block, 1, EXTXYZ_SCAN_BLOCK, sc->fp);
    sc->at = 0;
    return (sc->n > 0);
} /* end extxyz_scan_fill() */

/* Read one line of arbitrary length; return 0 at EOF before any char. */
/* If first!=NULL, copy the start of the line into it (size nfirst).   */
static int extxyz_skip_line (extxyz_scan *sc, char *first, int nfirst)
{
    int n = 0, k, found = 0;
    char *nl;
    size_t len;
    while (!found)
    {
        if ((sc->at == sc->n) && !extxyz_scan_fill(sc)) break;
        nl = (char *) memchr (sc->block+sc->at, '\n', sc->n-sc->at);
        if (nl) { len = (size_t)(nl - (sc->block+sc->at)) + 1; found = 1; }
        else len = sc->n - sc->at;
        if (first)
            for (k=0; (k < (int)len) && (n+k < nfirst-1); k++)
                first[n+k] = sc->block[sc->at+k];
        if (len > (size_t)(INT_MAX/2 - n)) n = INT_MAX/2;
        else n += (int) len;
        sc->at += len;
    }
    if (first) first[MIN(n,nfirst-1)] = EOS;
    return (n > 0);
} /* end extxyz_skip_line() */


/* (Re)build the frame index for fname if it is new or has changed */
static void extxyz_build_index (char *fname)
{
    struct stat st;
    FILE *fp;
    char buf[64];
    int nat, i, nalloc = 0;
    long pos;
    extxyz_scan sc[1];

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
    extxyz_index.offset = NULL;

    /* binary mode: offsets into a file read in text mode cannot be    */
    /* trusted on Windows; lines ending in CR LF are read all the same */
    fp = extxyz_fopen(fname, "rb");
    if (fp == NULL)
        pe ("Config_load_extxyz: cannot open \"%s\".\n", fname);
    sc->fp = fp;
    sc->n = sc->at = 0;
    sc->start = 0;
    sc->block = (char *) malloc(EXTXYZ_SCAN_BLOCK);
    if (sc->block == NULL)
        pe ("Config_load_extxyz: out of memory.\n");
    while (1)
    {
        pos = sc->start + (long) sc->at;
        if (!extxyz_skip_line(sc, buf, sizeof(buf))) break;
        if (sscanf(buf, "%d", &nat) != 1)
        { /* tolerate trailing blank lines, stop at anything else */
            for (i=0; buf[i] && isspace((unsigned char)buf[i]); i++);
            if (buf[i] == EOS) continue;
            break;
        }
        /* comment line + nat atom lines must all be present */
        for (i=0; i<nat+1; i++)
            if (!extxyz_skip_line(sc, NULL, 0)) break;
        if (i < nat+1) break;
        if (extxyz_index.n_frame == nalloc)
        {
            nalloc = (nalloc == 0) ? 64 : 2*nalloc;
            extxyz_index.offset = (long *)
                realloc(extxyz_index.offset, nalloc*sizeof(long));
            if (extxyz_index.offset == NULL)
                pe ("Config_load_extxyz: out of memory.\n");
        }
        extxyz_index.offset[extxyz_index.n_frame++] = pos;
    }
    free (sc->block);
    extxyz_fclose(fp);
    return;
} /* end extxyz_build_index() */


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
    FILE *fp;

    strncpy (buf, fname, sizeof(buf)-1);
    buf[sizeof(buf)-1] = EOS;
    nfname = buf;
    framestr = Config_extxyz_frame_separator (buf);
    if (framestr != NULL) *framestr++ = EOS;
    else framestr = "first";

    extxyz_build_index (nfname);
    n_frame = extxyz_index.n_frame;
    if (n_frame == 0)
        pe ("Config_load_extxyz: no frames found in \"%s\".\n", nfname);

    if (sscanf(framestr, "%d", &requested) == 1)
    {
        if ((requested < 0) || (requested >= n_frame))
            pe ("Config_load_extxyz: frame should be in range "
                "0 <= frame <= %d\n", n_frame-1);
        extxyz_frame = requested;
    }
    else if (strstr(framestr, "first"))
        extxyz_frame = 0;
    else if (strstr(framestr, "last"))
        extxyz_frame = n_frame-1;
    else if (strstr(framestr, "forward"))
    {
        if (sscanf(framestr, "forward:%d", &inc) != 1) inc = 1;
        if ((extxyz_frame += inc) >= n_frame) extxyz_frame = 0;
    }
    else if (strstr(framestr, "backward"))
    {
        if (sscanf(framestr, "backward:%d", &inc) != 1) inc = 1;
        if ((extxyz_frame -= inc) <= -1) extxyz_frame = n_frame-1;
    }
    else if (strstr(framestr, "reload"))
    {
        if (extxyz_frame >= n_frame) extxyz_frame = n_frame-1;
        Fprintf(info, "Config_load_extxyz: reloaded file, remaining at "
                "frame %d/%d\n", extxyz_frame, n_frame);
    }
    else
        pe ("Config_load_extxyz: unknown framestr %s\n", framestr);

    Fprintf(info, "Config_load_extxyz: reading from \"%s\" frame %d of %d\n",
            nfname, extxyz_frame, n_frame);

    fp = extxyz_fopen(nfname, "rb");
    if (fp == NULL)
        pe ("Config_load_extxyz: cannot open \"%s\".\n", nfname);
    if (extxyz_fseek(fp, extxyz_index.offset[extxyz_frame], SEEK_SET) != 0)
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
