/**********************************************************************/
/* LAMMPS text dumps                                                   */
/*                                                                     */
/* What "dump atom" and "dump custom" write: for each frame            */
/*   ITEM: TIMESTEP / the step                                         */
/*   ITEM: NUMBER OF ATOMS / how many                                  */
/*   ITEM: BOX BOUNDS pp pp pp            xlo xhi, ylo yhi, zlo zhi    */
/*     or BOX BOUNDS xy xz yz pp pp pp    with the tilt third on each  */
/*     or BOX BOUNDS abc origin           ax ay az ox, and b, c        */
/*   ITEM: ATOMS id type x y z ...        a line for each atom         */
/* and maybe other items (TIME, UNITS) of one line. Frames differ in   */
/* length, so they are found as those of an Extended XYZ file are, and */
/* stepped through in the same way (Extxyz.c).                         */
/*                                                                     */
/* The positions are x y z, xu yu zu, xs ys zs or xsu ysu zsu, in that */
/* order of preference, and taken to be in A. The element is the      */
/* "element" column if there is one; else the types are named by       */
/* ATOMEYE_LAMMPS_TYPES ("Fe C": type 1 is Fe, type 2 is C), or found   */
/* from a "mass" column, or else type t is shown as element t. Atoms   */
/* are put in the order of their ids, which LAMMPS does not keep from  */
/* frame to frame. Every other column becomes an auxiliary property.   */
/*                                                                     */
/* James Kermode's fork of AtomEye, 2026.                              */
/**********************************************************************/

#include "Atoms.h"

#ifdef HAVE_EXTXYZ

#include <ctype.h>
#include <math.h>
#include <cleri/cleri.h>
#include "extxyz.h"

#define LMP_LINE   65536
#define LMP_SYMBOL 8

typedef struct
{
    long long timestep, nat;
    int box;               /* 0 none, 1 orthogonal, 2 tilted, 3 abc origin */
    double b[3][4];        /* the lines of BOX BOUNDS                       */
    char cols[LMP_LINE];   /* what follows "ITEM: ATOMS"                    */
    char line[LMP_LINE];   /* (room to read a line in)                      */
} LmpHead;
/* (on the heap: a thread's stack, WebAssembly's above all, is small) */


/* Whether fname is the name of a LAMMPS dump: where its name ends  */
/* (before any ":frame"), or NULL. ".lammpstrj", ".lammpsdump" and   */
/* ".dump" in any case, and "dump.<anything>", as LAMMPS's examples  */
/* name them, unless the name says it is something else.             */
char *Config_lammps_name_end (char *fname)
{
    static const char *ext[] = {".lammpstrj", ".lammpsdump", ".dump", NULL};
    static const char *other[] = {".xyz", ".extxyz", ".nc", ".cfg", ".pdb",
                                  ".gz", ".bz2", ".zip", ".png", ".jpg",
                                  ".eps", ".idx", ".aeb", NULL};
    char *p, *base, *end = NULL;
    size_t n;
    int i;
    for (p=fname; (p=strchr(p, '.')) != NULL; p++)
        for (i=0; ext[i]; i++)
        {
            n = strlen(ext[i]);
            if ( !strncasecmp(p, ext[i], n) &&
                 ((p[n] == EOS) || (p[n] == ':')) )
                end = p + n;
        }
    if (end) return (end);
    for (base=p=fname; *p; p++)
        if ((*p == '/') || (*p == '\\')) base = p + 1;
    if ( strncasecmp(base, "dump.", 5) || (base[5] == EOS) ||
         (base[5] == ':') ) return (NULL);
    for (p=base+4; (p=strchr(p, '.')) != NULL; p++)
        for (i=0; other[i]; i++)
            if (!strncasecmp(p, other[i], strlen(other[i]))) return (NULL);
    end = strchr(base+5, ':');
    return (end ? end : base + strlen(base));
} /* end Config_lammps_name_end() */


/* The next line of fp into buf[size], without its end of line; a */
/* line too long for it is cut short. 0 at the end of the file.   */
static int lmp_line (FILE *fp, char *buf, int size)
{
    int len, c;
    if (fgets(buf, size, fp) == NULL) return (0);
    len = (int) strlen(buf);
    if ( (len == size-1) && (buf[len-1] != '\n') )
        while (((c = getc(fp)) != EOF) && (c != '\n'));
    while ( (len > 0) && ((buf[len-1] == '\n') || (buf[len-1] == '\r')) )
        buf[--len] = EOS;
    return (1);
} /* end lmp_line() */

static int lmp_blank (const char *s)
{
    for (; *s; s++) if (!isspace((unsigned char)*s)) return (0);
    return (1);
} /* end lmp_blank() */

/* "ITEM: name..." (any space after the colon): what follows the */
/* name, or NULL if the line is not that item                    */
static char *lmp_item (char *line, const char *name)
{
    size_t n = strlen(name);
    if (strncmp(line, "ITEM:", 5)) return (NULL);
    line += 5;
    while (*line == ' ') line++;
    if (strncmp(line, name, n)) return (NULL);
    return (line + n);
} /* end lmp_item() */


/* Read the header of the frame at the current place in fp, as far */
/* as "ITEM: ATOMS" and that line: NULL, with where the frame       */
/* starts in *start, or what is wrong. "" is the end of the file    */
/* before a frame has started.                                      */
static const char *lmp_head (FILE *fp, LmpHead *h, long long *start)
{
    char *line = h->line, *rest;
    long long at;
    int i, n, began = 0;
    h->timestep = -1;
    h->nat = -1;
    h->box = 0;
    h->cols[0] = EOS;
    while (1)
    {
        at = extxyz_ftell64(fp);
        if (!lmp_line(fp, line, LMP_LINE))
            return (began ? "ends before its ITEM: ATOMS" : "");
        if (!began)
        {
            if (lmp_blank(line)) continue;
            if (!lmp_item(line, "TIMESTEP"))
                return ("has no ITEM: TIMESTEP where a frame should start");
            *start = at;
            began = 1;
        }
        if (strncmp(line, "ITEM:", 5))
            return ("has a line that is not an ITEM where one should be");
        if (lmp_item(line, "TIMESTEP"))
        {
            if (!lmp_line(fp, line, LMP_LINE) ||
                (sscanf(line, "%lld", &h->timestep) != 1))
                return ("has no number after ITEM: TIMESTEP");
        }
        else if (lmp_item(line, "NUMBER OF ATOMS"))
        {
            if (!lmp_line(fp, line, LMP_LINE) ||
                (sscanf(line, "%lld", &h->nat) != 1) || (h->nat < 0))
                return ("has no number after ITEM: NUMBER OF ATOMS");
        }
        else if ((rest = lmp_item(line, "BOX BOUNDS")))
        {
            if (strstr(rest, "abc")) h->box = 3;
            else if (strstr(rest, "xy")) h->box = 2;
            else h->box = 1;
            for (i=0; i<3; i++)
            {
                h->b[i][2] = h->b[i][3] = 0;
                if (!lmp_line(fp, line, LMP_LINE)) return ("ends in its BOX BOUNDS");
                n = sscanf(line, "%lf %lf %lf %lf", &h->b[i][0], &h->b[i][1],
                           &h->b[i][2], &h->b[i][3]);
                if (n < ((h->box == 1) ? 2 : (h->box == 2) ? 3 : 4))
                    return ("has a line of BOX BOUNDS with too few numbers");
            }
        }
        else if ((rest = lmp_item(line, "ATOMS")))
        {
            if (h->nat < 0) return ("has ITEM: ATOMS before NUMBER OF ATOMS");
            snprintf (h->cols, sizeof(h->cols), "%s", rest);
            return (NULL);
        }
        else if (!lmp_line(fp, line, LMP_LINE))
            return ("ends after an ITEM");  /* TIME, UNITS: one line */
    }
} /* end lmp_head() */


/* Skip n lines of fp. 0 if the file ends first; a last line without */
/* an end of line counts.                                            */
static int lmp_skip_lines (FILE *fp, long long n)
{
    char *block = (char *) malloc (65536);
    long long at;
    size_t got, i;
    int open_line = 0;
    while (n > 0)
    {
        at = extxyz_ftell64(fp);
        got = (block == NULL) ? 0 : fread(block, 1, 65536, fp);
        if (got == 0)
        {
            free (block);
            return ( (n == 1) && open_line );
        }
        for (i=0; i<got; i++)
            if ( (block[i] == '\n') && (--n == 0) )
            {
                extxyz_fseek64(fp, at + (long long) i + 1, SEEK_SET);
                free (block);
                return (1);
            }
        open_line = (block[got-1] != '\n');
    }
    free (block);
    return (1);
} /* end lmp_skip_lines() */


/* Find the frame at the current place in fp and go past it: 1, with */
/* where it starts in *start, or 0 at the end of the file or before  */
/* a frame that is not all there (yet).                              */
int Config_lammps_skip_frame (FILE *fp, long long *start)
{
    LmpHead *h = (LmpHead *) malloc (sizeof(LmpHead));
    int found = 0;
    if ( h && (lmp_head(fp, h, start) == NULL) )
        found = lmp_skip_lines(fp, h->nat);
    free (h);
    return (found);
} /* end Config_lammps_skip_frame() */


/* The element of each type: from ATOMEYE_LAMMPS_TYPES, else NULL */
static int lmp_types (char (*name)[LMP_SYMBOL], int max)
{
    const char *env = getenv("ATOMEYE_LAMMPS_TYPES"), *p;
    int n = 0, k;
    if ( (env == NULL) || (*env == EOS) ) return (0);
    for (p=env; *p && (n < max); )
    {
        while (*p && (isspace((unsigned char)*p) || (*p == ','))) p++;
        if (*p == EOS) break;
        for (k=0; *p && !isspace((unsigned char)*p) && (*p != ','); p++)
            if (k < LMP_SYMBOL-1) name[n][k++] = *p;
        name[n++][k] = EOS;
    }
    return (n);
} /* end lmp_types() */

/* the element whose mass is nearest m [amu] */
static int lmp_element_of_mass (double m)
{
    int i, best = 1;
    for (i=2; i<=MENDELEYEV_MAX; i++)
        if ( fabs(ATOM_MASS_IN_AMU(i) - m) < fabs(ATOM_MASS_IN_AMU(best) - m) )
            best = i;
    return (best);
} /* end lmp_element_of_mass() */

typedef struct { double id; long long i; } LmpOrder;
static int lmp_by_id (const void *a, const void *b)
{
    double x = ((const LmpOrder *)a)->id, y = ((const LmpOrder *)b)->id;
    return ( (x < y) ? -1 : (x > y) ? 1 : 0 );
} /* end lmp_by_id() */

static int lmp_find (int ncol, char **col, const char *name)
{
    int j;
    for (j=0; j<ncol; j++) if (!strcmp(col[j], name)) return (j);
    return (-1);
} /* end lmp_find() */

#define LMP_PE(...) { if (fp) extxyz_fclose(fp); pe (__VA_ARGS__); }

/* Load the frame of fname that starts at offset. Nothing is kept */
/* between calls, so any thread may.                              */
void Config_lammps_load_at
(char *fname, long long offset, FILE *info, Alib_Declare_Config)
{
    static const char *xyz[4][3] = {{"x","y","z"}, {"xu","yu","zu"},
                                    {"xs","ys","zs"}, {"xsu","ysu","zsu"}};
    LmpHead *h = (LmpHead *) malloc (sizeof(LmpHead));
    FILE *fp = NULL;
    const char *wrong;
    char *p, *q, *col[CONFIG_MAX_AUXILIARY+64], *symbols = NULL;
    char (*types)[LMP_SYMBOL] = NULL, errmsg[CONFIG_PROPERTY_ERRMSG_SIZE];
    double *v = NULL, *pos = NULL, *aux = NULL, lattice[3][3], origin[3],
        shift[3], lo, hi, tilt[3], mn, mx;
    int *Z = NULL, *bad = NULL, ncol = 0, c[3] = {-1,-1,-1}, scaled = 0,
        idcol, typecol, elemcol, masscol, ntypes = 0, i, j, k, n_property, t;
    long long nat, a, b, start;
    LmpOrder *order = NULL;
    Config_property *property = NULL;

    if (h == NULL) pe ("Config_load_lammps: out of memory.\n");
    fp = extxyz_fopen(fname, "rb");
    if (fp == NULL) LMP_PE ("Config_load_lammps: cannot open \"%s\".\n", fname);
    if (extxyz_fseek64(fp, offset, SEEK_SET) != 0)
        LMP_PE ("Config_load_lammps: cannot seek in \"%s\".\n", fname);
    if ((wrong = lmp_head(fp, h, &start)) != NULL)
        LMP_PE ("Config_load_lammps: \"%s\" %s.\n", fname,
                *wrong ? wrong : "has no frame there");
    nat = h->nat;
    if (nat < 1) LMP_PE ("Config_load_lammps: \"%s\" has a frame of no atoms.\n", fname);

    /* the columns, with names fit to be those of properties */
    for (p=h->cols; *p && (ncol < CONFIG_MAX_AUXILIARY+64); )
    {
        while (isspace((unsigned char)*p)) p++;
        if (*p == EOS) break;
        col[ncol++] = p;
        while (*p && !isspace((unsigned char)*p)) p++;
        if (*p) *p++ = EOS;
    }
    for (j=0; j<ncol; j++)   /* c_s[2] is c_s_2 */
    {
        for (q=p=col[j]; *p; p++)
            if (*p == '[') *q++ = '_';
            else if (*p != ']') *q++ = *p;
        *q = EOS;
    }
    for (k=0; k<4; k++)
    {
        for (i=0; i<3; i++) c[i] = lmp_find(ncol, col, xyz[k][i]);
        if ((c[0] >= 0) && (c[1] >= 0) && (c[2] >= 0)) break;
    }
    if (k == 4)
        LMP_PE ("Config_load_lammps: \"%s\" has no positions: x y z, xu yu "
                "zu, xs ys zs or xsu ysu zsu.\n", fname);
    scaled = (k >= 2);
    idcol = lmp_find(ncol, col, "id");
    typecol = lmp_find(ncol, col, "type");
    elemcol = lmp_find(ncol, col, "element");
    masscol = lmp_find(ncol, col, "mass");
    if ( (elemcol < 0) && (typecol < 0) )
        LMP_PE ("Config_load_lammps: \"%s\" has neither an element nor a "
                "type column.\n", fname);

    /* the atoms: their lines are read in one piece, and then taken */
    /* apart on as many threads as there are                         */
    {
        size_t room = 1 << 20, have = 0, got;
        long long *at, from, cut = -1, found = 0;
        char *text = (char *) malloc (room + 1);
        at = (long long *) malloc ((size_t)(nat + 1) * sizeof(long long));
        v = (double *) malloc ((size_t)nat * ncol * sizeof(double));
        bad = (int *) calloc (ncol, sizeof(int));
        if (elemcol >= 0) symbols = (char *) calloc ((size_t)nat, LMP_SYMBOL);
        if ( (text == NULL) || (at == NULL) || (v == NULL) || (bad == NULL) ||
             ((elemcol >= 0) && (symbols == NULL)) )
            LMP_PE ("Config_load_lammps: out of memory.\n");
        at[0] = 0;
        while (found < nat)
        {
            if (have == room)
            {
                room *= 2;
                if ((text = (char *) realloc (text, room + 1)) == NULL)
                    LMP_PE ("Config_load_lammps: out of memory.\n");
            }
            from = (long long) have;
            got = fread (text + have, 1, room - have, fp);
            if (got == 0)
            { /* a last line without an end of line */
                if ( (have > 0) && (text[have-1] != '\n') &&
                     (found == nat-1) )
                {
                    text[have] = '\n';
                    at[++found] = (long long) ++have;
                }
                break;
            }
            have += got;
            for (; (from < (long long) have) && (found < nat); from++)
                if (text[from] == '\n') at[++found] = from + 1;
        }
        text[have] = EOS;
        extxyz_fclose (fp);
        fp = NULL;
        if (found < nat)
            pe ("Config_load_lammps: \"%s\" ends after %lld of the %lld atoms "
                "of the frame of step %lld.\n", fname, found, nat,
                h->timestep);
        for (a=1; a<=nat; a++) text[at[a]-1] = EOS;   /* one string each */
#pragma omp parallel for private(j, p, q, k) schedule(static)
        for (a=0; a<nat; a++)
        {
            char *e;
            p = text + at[a];
            for (j=0; j<ncol; j++)
            {
                while (isspace((unsigned char)*p)) p++;
                if (*p == EOS)
                {
#pragma omp critical (lmp_cut)
                    if ( (cut < 0) || (a < cut) ) cut = a;
                    break;
                }
                for (q=p; *q && !isspace((unsigned char)*q); q++);
                if (j == elemcol)
                {
                    k = (int) MIN(q-p, LMP_SYMBOL-1);
                    memcpy (symbols + a*LMP_SYMBOL, p, k);
                    v[a*ncol+j] = 0;
                }
                else
                {
                    v[a*ncol+j] = strtod (p, &e);
                    if (e != q) bad[j] = 1;   /* (all threads write 1) */
                }
                p = q;
            }
        }
        free (text);
        free (at);
        if (cut >= 0)
            pe ("Config_load_lammps: \"%s\": the line of atom %lld of step "
                "%lld has fewer than its %d columns.\n", fname, cut+1,
                h->timestep, ncol);
    }
    for (i=0; i<3; i++)
        if (bad[c[i]])
            pe ("Config_load_lammps: \"%s\": column %s is not all numbers.\n",
                fname, col[c[i]]);

    /* in the order of the ids */
    order = (LmpOrder *) malloc ((size_t)nat * sizeof(LmpOrder));
    if (order == NULL) pe ("Config_load_lammps: out of memory.\n");
    for (a=0; a<nat; a++)
    {
        order[a].id = (idcol >= 0) ? v[a*ncol+idcol] : (double) a;
        order[a].i = a;
    }
    if (idcol >= 0)
    { /* ids 1 to nat, as they mostly are, give each atom its place */
        long long id;
        for (a=0; a<nat; a++) order[a].id = -1;
        for (a=0; a<nat; a++)
        {
            id = (long long) v[a*ncol+idcol];
            if ( (id < 1) || (id > nat) || (order[id-1].id >= 0) ||
                 ((double) id != v[a*ncol+idcol]) ) break;
            order[id-1].id = (double) id;
            order[id-1].i = a;
        }
        if (a < nat)
        { /* other ids: sorted */
            for (a=0; a<nat; a++)
            {
                order[a].id = v[a*ncol+idcol];
                order[a].i = a;
            }
            qsort (order, (size_t)nat, sizeof(LmpOrder), lmp_by_id);
        }
    }

    /* the cell, with its origin */
    M3ZERO (lattice);
    V3ZERO (origin);
    if (h->box == 1)
        for (i=0; i<3; i++)
        {
            origin[i] = h->b[i][0];
            lattice[i][i] = h->b[i][1] - h->b[i][0];
        }
    else if (h->box == 2)
    { /* the bounds are of the box that holds the tilted cell */
        for (i=0; i<3; i++) tilt[i] = h->b[i][2];   /* xy, xz, yz */
        mn = MIN(MIN(0., tilt[0]), MIN(tilt[1], tilt[0]+tilt[1]));
        mx = MAX(MAX(0., tilt[0]), MAX(tilt[1], tilt[0]+tilt[1]));
        lo = h->b[0][0] - mn;
        hi = h->b[0][1] - mx;
        origin[0] = lo;
        lattice[0][0] = hi - lo;
        lo = h->b[1][0] - MIN(0., tilt[2]);
        hi = h->b[1][1] - MAX(0., tilt[2]);
        origin[1] = lo;
        lattice[1][0] = tilt[0];
        lattice[1][1] = hi - lo;
        origin[2] = h->b[2][0];
        lattice[2][0] = tilt[1];
        lattice[2][1] = tilt[2];
        lattice[2][2] = h->b[2][1] - h->b[2][0];
    }
    else if (h->box == 3)
        for (i=0; i<3; i++)
        {
            for (j=0; j<3; j++) lattice[i][j] = h->b[i][j];
            origin[i] = h->b[i][3];
        }
    else
        pe ("Config_load_lammps: \"%s\" has no BOX BOUNDS in the frame of "
            "step %lld.\n", fname, h->timestep);

    /* positions, relative to the origin */
    pos = (double *) malloc ((size_t)nat * 3 * sizeof(double));
    if (pos == NULL) pe ("Config_load_lammps: out of memory.\n");
    for (a=0; a<nat; a++)
    {
        b = order[a].i;
        for (i=0; i<3; i++)
            if (scaled)
                pos[3*a+i] = v[b*ncol+c[0]]*lattice[0][i] +
                    v[b*ncol+c[1]]*lattice[1][i] + v[b*ncol+c[2]]*lattice[2][i];
            else pos[3*a+i] = v[b*ncol+c[i]] - origin[i];
    }
    V3ZERO (shift);

    /* what they are */
    property = (Config_property *) calloc (ncol + 2, sizeof(Config_property));
    if (property == NULL) pe ("Config_load_lammps: out of memory.\n");
    n_property = 0;
    snprintf (property[n_property].name, CONFIG_PROPERTY_NAME_SIZE, "pos");
    property[n_property].type = CONFIG_PROPERTY_REAL;
    property[n_property].ncols = 3;
    property[n_property++].data = pos;
    if (elemcol >= 0)
    {
        char *sorted = (char *) malloc ((size_t)nat * LMP_SYMBOL);
        if (sorted == NULL) pe ("Config_load_lammps: out of memory.\n");
        for (a=0; a<nat; a++)
            memcpy (sorted + a*LMP_SYMBOL, symbols + order[a].i*LMP_SYMBOL,
                    LMP_SYMBOL);
        free (symbols);
        symbols = sorted;
        snprintf (property[n_property].name, CONFIG_PROPERTY_NAME_SIZE,
                  "species");
        property[n_property].type = CONFIG_PROPERTY_STR;
        property[n_property].ncols = 1;
        property[n_property].width = LMP_SYMBOL;
        property[n_property++].data = symbols;
    }
    else
    {
        types = (char (*)[LMP_SYMBOL]) calloc (256, LMP_SYMBOL);
        Z = (int *) malloc ((size_t)nat * sizeof(int));
        if ( (types == NULL) || (Z == NULL) )
            pe ("Config_load_lammps: out of memory.\n");
        ntypes = lmp_types (types, 256);
        if ( (ntypes == 0) && (masscol < 0) )
            Fprintf (info, "Config_load_lammps: type t is shown as element "
                     "t; set ATOMEYE_LAMMPS_TYPES (\"Fe C\": type 1 is Fe, "
                     "2 is C) to name them\n");
        { /* each name looked up once */
            int typeZ[256], lastZ = 0;
            double lastm = -1;
            for (t=1; t<=ntypes; t++)
            {
                for (k=MENDELEYEV_MAX; k>0; k--)
                    if (!strcasecmp(types[t-1], ATOM_SYMBOL(k))) break;
                if (k == 0)
                    Fprintf (info, "Config_load_lammps: ATOMEYE_LAMMPS_TYPES "
                             "names type %d \"%s\", which is no element\n",
                             t, types[t-1]);
                typeZ[t-1] = k;
            }
            for (a=0; a<nat; a++)
            {
                b = order[a].i;
                t = (int) v[b*ncol+typecol];
                if ( (t >= 1) && (t <= ntypes) ) Z[a] = typeZ[t-1];
                else if (masscol >= 0)
                {
                    if (v[b*ncol+masscol] != lastm)
                    {
                        lastm = v[b*ncol+masscol];
                        lastZ = lmp_element_of_mass(lastm);
                    }
                    Z[a] = lastZ;
                }
                else Z[a] = t;
            }
        }
        snprintf (property[n_property].name, CONFIG_PROPERTY_NAME_SIZE, "Z");
        property[n_property].type = CONFIG_PROPERTY_INT;
        property[n_property].ncols = 1;
        property[n_property++].data = Z;
    }
    /* the rest, as auxiliary properties, one after the other in aux */
    for (k=0, j=0; j<ncol; j++)
        if ( (j != c[0]) && (j != c[1]) && (j != c[2]) && (j != elemcol) &&
             !bad[j] ) k++;
    aux = (double *) malloc ((size_t)nat * MAX(k,1) * sizeof(double));
    if (aux == NULL) pe ("Config_load_lammps: out of memory.\n");
    for (k=0, j=0; j<ncol; j++)
    {
        if ( (j == c[0]) || (j == c[1]) || (j == c[2]) || (j == elemcol) )
            continue;
        if (bad[j])
        {
            Fprintf (info, "Config_load_lammps: column %s is not all numbers, "
                     "and is left out\n", col[j]);
            continue;
        }
        for (a=0; a<nat; a++) aux[k*nat+a] = v[order[a].i*ncol+j];
        snprintf (property[n_property].name, CONFIG_PROPERTY_NAME_SIZE, "%s",
                  col[j]);
        property[n_property].type = CONFIG_PROPERTY_REAL;
        property[n_property].ncols = 1;
        property[n_property++].data = aux + (size_t)k*nat;
        k++;
    }
    Fprintf (info, "Config_load_lammps: step %lld, %lld atoms\n",
             h->timestep, nat);
    if (Config_load_arrays ((int) nat, lattice, shift, n_property, property,
                            errmsg, info, Config_Alib_to_Alib) != 0)
        pe ("Config_load_lammps: \"%s\" has %s.\n", fname, errmsg);

    free (v); free (bad); free (order); free (pos); free (aux);
    free (symbols); free (types); free (Z); free (property); free (h);
    return;
} /* end Config_lammps_load_at() */

#endif /* HAVE_EXTXYZ */
