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


/* Read one line of arbitrary length; return 0 at EOF before any char. */
/* If first!=NULL, copy the start of the line into it (size nfirst).   */
static int extxyz_skip_line (FILE *fp, char *first, int nfirst)
{
    int c, n = 0;
    while ((c = getc(fp)) != EOF)
    {
        if (first && (n < nfirst-1)) first[n] = (char) c;
        n++;
        if (c == '\n') break;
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

    fp = extxyz_fopen(fname, "r");
    if (fp == NULL)
        pe ("Config_load_extxyz: cannot open \"%s\".\n", fname);
    while (1)
    {
        pos = extxyz_ftell(fp);
        if (!extxyz_skip_line(fp, buf, sizeof(buf))) break;
        if (sscanf(buf, "%d", &nat) != 1)
        { /* tolerate trailing blank lines, stop at anything else */
            for (i=0; buf[i] && isspace((unsigned char)buf[i]); i++);
            if (buf[i] == EOS) continue;
            break;
        }
        /* comment line + nat atom lines must all be present */
        for (i=0; i<nat+1; i++)
            if (!extxyz_skip_line(fp, NULL, 0)) break;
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
    extxyz_fclose(fp);
    return;
} /* end extxyz_build_index() */


static DictEntry *extxyz_find (DictEntry *dict, char *key)
{
    for (; dict; dict=dict->next)
        if (!strcmp(dict->key, key)) return(dict);
    return(NULL);
} /* end extxyz_find() */


/* Number of columns of a per-atom array (scalars are stored as vectors) */
#define EXTXYZ_NCOLS(e) (((e)->nrows == 0) ? 1 : (e)->ncols)

/* Element (i,j) of a per-atom integer, logical or real array as double */
static double extxyz_value (DictEntry *e, int i, int j)
{
    int k = i * EXTXYZ_NCOLS(e) + j;
    if (e->data_t == data_f) return(((double *)e->data)[k]);
    return((double)((int *)e->data)[k]);
} /* end extxyz_value() */


/* Per-atom strings are either one contiguous buffer of fixed-width, */
/* NUL-padded cells (n_in_row < 0) or an array of C strings.         */
static char *extxyz_string (DictEntry *e, int i)
{
    if (e->n_in_row < 0)
        return((char *)e->data + (size_t)i * (size_t)(-e->n_in_row));
    return(((char **)e->data)[i]);
} /* end extxyz_string() */


/* Like Search_atom_by_symbol() but returns 0 instead of aborting */
static int extxyz_search_symbol (char *sym)
{
    int j;
    for (j=1; j<=MENDELEYEV_MAX; j++)
        if (!strcasecmp(sym, ATOM_SYMBOL(j))) return(j);
    return(0);
} /* end extxyz_search_symbol() */


/* Load the frame starting at the current position of fp */
static void extxyz_load_frame
(FILE *fp, char *fname, FILE *info, Alib_Declare_Config)
{
    int i, j, n, nat, ncols, have_atom_types = 0;
    DictEntry *xinfo = NULL, *arrays = NULL, *e, *pos;
    char error_message[1024] = "", sym[SYMBOL_SIZE];
    M3 g;
    double x[3], sp[3], lo[3], hi[3], shift[3] = {0,0,0};

    if (extxyz_grammar == NULL)
        extxyz_grammar = compile_extxyz_kv_grammar();

    if (!extxyz_read_ll(extxyz_grammar, fp, &nat, &xinfo, &arrays, NULL,
                        error_message))
        pe ("Config_load_extxyz: error reading \"%s\":\n%s\n",
            fname, error_message);

    pos = extxyz_find(arrays, "pos");
    if ( (pos == NULL) || (EXTXYZ_NCOLS(pos) != 3) ||
         ((pos->data_t != data_f) && (pos->data_t != data_i)) )
        pe ("Config_load_extxyz: \"%s\" has no 3-column \"pos\" property.\n",
            fname);

    Config_free_auxiliary();
    Fprintf(info, "Config_load_extxyz: got %d atoms\n", nat);
    *np = nat;
    Config_realloc (Config_Alib_to_Alib);

    /* Lattice is a 3x3 matrix whose columns are the cell vectors, */
    /* H is a 3x3 matrix whose rows are the cell vectors.          */
    e = extxyz_find(xinfo, "Lattice");
    if ( e && (e->nrows == 3) && (e->ncols == 3) &&
         ((e->data_t == data_f) || (e->data_t == data_i)) )
    {
        for (i=0; i<3; i++)
            for (j=0; j<3; j++)
                H[i][j] = extxyz_value(e, j, i);
    }
    else
    { /* no cell: use the bounding box plus a margin */
        Fprintf(info, "Config_load_extxyz: no Lattice, using bounding box "
                "with %g A margin\n", EXTXYZ_NO_LATTICE_MARGIN);
        for (j=0; j<3; j++) { lo[j] = 0; hi[j] = 0; }
        for (n=0; n<nat; n++)
            for (j=0; j<3; j++)
            {
                x[j] = extxyz_value(pos, n, j);
                if ((n == 0) || (x[j] < lo[j])) lo[j] = x[j];
                if ((n == 0) || (x[j] > hi[j])) hi[j] = x[j];
            }
        M3ZERO(H);
        for (j=0; j<3; j++)
        {
            H[j][j] = hi[j] - lo[j] + EXTXYZ_NO_LATTICE_MARGIN;
            shift[j] = EXTXYZ_NO_LATTICE_MARGIN/2 - lo[j];
        }
    }
    if (M3DETERMINANT(H) == 0)
        pe ("Config_load_extxyz: \"%s\" has a singular Lattice.\n", fname);
    M3inv (H,g);

    for (n=0; n<nat; n++)
    {
        /* Convert to fractional coordinates; no velocities */
        for (j=0; j<3; j++) x[j] = extxyz_value(pos, n, j) + shift[j];
        V3mulM3 (x,g,sp);
        V3EQV (sp, &((*s)[DIMENSION*n]));
        V3ZERO (&((*s1)[DIMENSION*n]));
    }

    /* Atom types: prefer "species", fall back to atomic numbers "Z" */
    e = extxyz_find(arrays, "species");
    if (e && (e->data_t == data_s) && (EXTXYZ_NCOLS(e) == 1))
    {
        for (n=0; n<nat; n++)
        {
            strncpy (sym, extxyz_string(e,n), SYMBOL_SIZE-1);
            sym[SYMBOL_SIZE-1] = EOS;
            safe_symbol (sym, SYMBOL(n));
        }
        have_atom_types = 1;
    }
    else
    {
        e = extxyz_find(arrays, "Z");
        if (e && (e->data_t == data_i) && (EXTXYZ_NCOLS(e) == 1))
        {
            for (n=0; n<nat; n++)
            {
                i = ((int *)e->data)[n];
                if ((i < 0) || (i > MENDELEYEV_MAX)) i = 0;
                safe_symbol (ATOM_SYMBOL(i), SYMBOL(n));
            }
            have_atom_types = 1;
        }
    }
    if (!have_atom_types)
        pe ("Config_load_extxyz: \"%s\" contains neither a \"species\" "
            "nor a \"Z\" property.\n", fname);

    /* Set the mass from the symbol */
    for (n=0; n<nat; n++)
        (*mass)[n] = ATOM_MASS_IN_AMU(extxyz_search_symbol(SYMBOL(n)));

    /* Integer, logical and real properties become auxiliary properties. */
    /* Vector properties map to one auxiliary per column: force0, ...    */
    for (e=arrays; e; e=e->next)
    {
        if (e == pos) continue;
        if ( (e->data_t != data_f) && (e->data_t != data_i) &&
             (e->data_t != data_b) ) continue;
        ncols = EXTXYZ_NCOLS(e);
        for (j=0; j<ncols; j++)
        {
            if (CONFIG_num_auxiliary == CONFIG_MAX_AUXILIARY)
            {
                Fprintf(info, "Config_load_extxyz: Warning "
                        "CONFIG_MAX_AUXILIARY = %d exceeded, skipping "
                        "remaining properties\n", CONFIG_MAX_AUXILIARY);
                goto AUX_PROPS_DONE;
            }
            if (ncols == 1)
                snprintf (CONFIG_auxiliary_name[CONFIG_num_auxiliary],
                          TERMSIZE, "%s", e->key);
            else
                snprintf (CONFIG_auxiliary_name[CONFIG_num_auxiliary],
                          TERMSIZE, "%s%d", e->key, j);
            REALLOC (Config_load_extxyz,
                     CONFIG_auxiliary[CONFIG_num_auxiliary], nat, double);
            for (n=0; n<nat; n++)
                CONFIG_auxiliary[CONFIG_num_auxiliary][n] =
                    extxyz_value(e, n, j);
            CONFIG_num_auxiliary++;
        }
    }
  AUX_PROPS_DONE:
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
    framestr = buf;
    nfname = strsep(&framestr, ":");
    if (framestr == NULL) framestr = "first";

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

    fp = extxyz_fopen(nfname, "r");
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
