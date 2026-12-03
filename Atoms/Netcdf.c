/**********************************************************************/
/* NetCDF trajectories in the AMBER convention                         */
/*                                                                     */
/* The classic NetCDF file (CDF-1, CDF-2 with 64-bit offsets, CDF-5    */
/* with 64-bit sizes) is read here directly: a header that lists       */
/* dimensions and variables, the variables that are the same for all   */
/* frames, and then one record for each frame, all records of one      */
/* size. So frame k is at a place that follows from the header alone,  */
/* and can be read without any of the others: what makes this the      */
/* format for a long trajectory, here or on another computer. No       */
/* library is linked for it.                                           */
/*                                                                     */
/* A NetCDF-4 file is an HDF5 file, which only the HDF5 library reads  */
/* (it may be packed, chunk by chunk). Where the viewer is built with  */
/* that library (HAVE_HDF5) the variables of such a file are found and */
/* read through it by name; the NetCDF library itself is not needed.   */
/* HDF5 is given a driver of ours to read the file with (nc_h5_read),  */
/* so that of a file on another computer it too asks only for the      */
/* pieces it needs. Frame k of such a file is said to be "at" k.       */
/*                                                                     */
/* The convention (ambermd.org/netcdf/nctraj.xhtml, as extended by     */
/* ASE's NetCDFTrajectory, QUIP and LAMMPS "dump netcdf"):             */
/*   dimensions  frame (unlimited), atom, spatial = 3                  */
/*   coordinates (frame, atom, spatial)   in A                         */
/*   cell_lengths, cell_angles (frame, 3) in A and degrees             */
/*   cell_origin (frame, 3)               optional                     */
/*   atom_types, type or Z (atom) or (frame, atom): atomic numbers;    */
/*     or species (atom, label) or (frame, atom, label): symbols       */
/* Any other numeric variable over (frame, atom) or (atom), with or    */
/* without a third dimension, becomes an auxiliary property.           */
/*                                                                     */
/* James Kermode's fork of AtomEye, 2026.                              */
/**********************************************************************/

#include "Atoms.h"

#ifdef HAVE_EXTXYZ

#include <sys/stat.h>
#ifdef HAVE_HDF5
#include <pthread.h>
#include <hdf5.h>
#if H5_VERSION_GE(1,13,0)
#include <H5FDdevelop.h>
#endif
#endif

#ifdef _WIN32
#define NC_FSEEK(fp,at) _fseeki64 (fp, (__int64)(at), SEEK_SET)
#else
#define NC_FSEEK(fp,at) fseeko (fp, (off_t)(at), SEEK_SET)
#endif

#define NC_NAME      64
#define NC_MAX_DIMS  8
#define NC_STREAMING 0xFFFFFFFFLL
/* nc_type */
#define NC_BYTE 1
#define NC_CHAR 2
#define NC_SHORT 3
#define NC_INT 4
#define NC_FLOAT 5
#define NC_DOUBLE 6
#define NC_UBYTE 7
#define NC_USHORT 8
#define NC_UINT 9
#define NC_INT64 10
#define NC_UINT64 11

typedef struct
{
    char name[NC_NAME];
    long long len;  /* 0: the one that counts the records */
} NcDim;

typedef struct
{
    char name[NC_NAME];
    int ndims, dim[NC_MAX_DIMS], type;
    long long shape[NC_MAX_DIMS];  /* how long it is in each */
    bool record;      /* there is one of it for each frame */
    long long vsize;  /* bytes of it (in each record) */
    long long begin;  /* where it is, or its first record is */
} NcVar;

typedef struct
{
    char *fname;
    FILE *fp;
    bool partial;        /* not all of the file is in fname */
    long long size;      /* of the file */
    int version;         /* 1, 2 or 5 */
    long long numrecs;
    int ndims, nvars;
    NcDim *dim;
    NcVar *var;
    long long first;     /* where the first record is */
    long long each;      /* and how long each of them is */
    bool h5;             /* a NetCDF-4 file, read through HDF5 */
    long long h5_file;   /* as HDF5 knows it */
    long long frame;     /* the frame that is being read */
} Nc;

static const int nc_type_size[12] = {0, 1, 1, 2, 4, 4, 8, 1, 2, 4, 8, 8};

static unsigned long long nc_be (const unsigned char *p, int bytes)
{
    unsigned long long x = 0;
    int i;
    for (i=0; i<bytes; i++) x = (x << 8) | p[i];
    return (x);
} /* end nc_be() */

/* n bytes of the file from "at" on, into to[]: FALSE if they cannot be */
/* had. Of a file that is here in part they are asked for first.        */
static bool nc_bytes (Nc *nc, long long at, void *to, size_t n)
{
    if (n == 0) return (TRUE);
    if ( (at < 0) || (at + (long long) n > nc->size) ) return (FALSE);
    if ( nc->partial &&
         !Config_extxyz_partial_fetch (nc->fname, at, (long long) n, &at) )
        return (FALSE);
    return ( (NC_FSEEK (nc->fp, at) == 0) &&
             (fread (to, 1, n, nc->fp) == n) );
} /* end nc_bytes() */

/* The header, from h[0..n-1]: 0 if it is all there, 1 if it goes on */
/* beyond that, -1 if this is not a header.                          */
#define NC_NEED(bytes) { if (p + (bytes) > end) return (1); }
#define NC_SIZE(x) { NC_NEED(wide); x = (long long) nc_be (p, wide); p += wide; }
#define NC_INT4(x) { NC_NEED(4); x = (long long) nc_be (p, 4); p += 4; }
static int nc_header (Nc *nc, const unsigned char *h, size_t n)
{
    const unsigned char *p = h, *end = h + n;
    long long tag, count, len, type, natts, a, i, j, alone = 0;
    int wide, records = 0, bytes;
    NcVar *v;
    NC_NEED(4);
    if (memcmp (p, "CDF", 3)) return (-1);
    nc->version = p[3];
    if ( (nc->version != 1) && (nc->version != 2) && (nc->version != 5) )
        return (-1);
    wide = (nc->version == 5) ? 8 : 4;
    p += 4;
    NC_SIZE(nc->numrecs);
    if (nc->version == 5)
    { /* (all ones, in 64 bits: the records are still being written) */
        if (nc->numrecs < 0) nc->numrecs = NC_STREAMING;
    }
    /* the dimensions */
    NC_INT4(tag);
    NC_SIZE(count);
    if ( ((tag != 0x0A) && (tag != 0)) || (count < 0) || (count > 65536) )
        return (-1);
    free (nc->dim);
    nc->dim = (NcDim *) calloc ((size_t) count + 1, sizeof(NcDim));
    if (nc->dim == NULL) pe ("Config_load_netcdf: out of memory.\n");
    nc->ndims = (int) count;
    for (i=0; i<count; i++)
    {
        NC_SIZE(len);
        if (len < 0) return (-1);
        NC_NEED((len + 3) / 4 * 4);
        snprintf (nc->dim[i].name, NC_NAME, "%.*s", (int) MIN(len, NC_NAME-1),
                  (const char *) p);
        p += (len + 3) / 4 * 4;
        NC_SIZE(nc->dim[i].len);
    }
    /* what is said of the file as a whole, and of each variable, is */
    /* passed over: a name, a type and so many values                */
#define NC_ATTRIBUTES() \
    { NC_INT4(tag); NC_SIZE(natts); \
      if ( ((tag != 0x0C) && (tag != 0)) || (natts < 0) ) return (-1); \
      for (a=0; a<natts; a++) \
      { NC_SIZE(len); if (len < 0) return (-1); \
        NC_NEED((len + 3) / 4 * 4); p += (len + 3) / 4 * 4; \
        NC_INT4(type); NC_SIZE(len); \
        if ( (type < 1) || (type > 11) || (len < 0) ) return (-1); \
        len = (len * nc_type_size[type] + 3) / 4 * 4; \
        NC_NEED(len); p += len; } }
    NC_ATTRIBUTES();
    /* the variables */
    NC_INT4(tag);
    NC_SIZE(count);
    if ( ((tag != 0x0B) && (tag != 0)) || (count < 0) || (count > 65536) )
        return (-1);
    free (nc->var);
    nc->var = (NcVar *) calloc ((size_t) count + 1, sizeof(NcVar));
    if (nc->var == NULL) pe ("Config_load_netcdf: out of memory.\n");
    nc->nvars = (int) count;
    nc->first = -1;
    nc->each = 0;
    for (i=0; i<count; i++)
    {
        v = nc->var + i;
        NC_SIZE(len);
        if (len < 0) return (-1);
        NC_NEED((len + 3) / 4 * 4);
        snprintf (v->name, NC_NAME, "%.*s", (int) MIN(len, NC_NAME-1),
                  (const char *) p);
        p += (len + 3) / 4 * 4;
        NC_SIZE(len);
        if ( (len < 0) || (len > NC_MAX_DIMS) ) return (-1);
        v->ndims = (int) len;
        for (j=0; j<len; j++)
        {
            NC_SIZE(a);
            if ( (a < 0) || (a >= nc->ndims) ) return (-1);
            v->dim[j] = (int) a;
            v->shape[j] = nc->dim[a].len;
        }
        NC_ATTRIBUTES();
        NC_INT4(type);
        if ( (type < 1) || (type > 11) ) return (-1);
        v->type = (int) type;
        NC_SIZE(v->vsize);
        bytes = (nc->version == 1) ? 4 : 8;
        NC_NEED(bytes);
        v->begin = (long long) nc_be (p, bytes);
        p += bytes;
        v->record = (v->ndims > 0) && (nc->dim[v->dim[0]].len == 0);
        /* (the size in the header is all ones if it does not fit there) */
        for (len=nc_type_size[type],j=v->record?1:0; j<v->ndims; j++)
            len *= v->shape[j];
        v->vsize = (len + 3) / 4 * 4;
        if (v->record)
        {
            records++;
            nc->each += v->vsize;
            if ( (nc->first < 0) || (v->begin < nc->first) )
                nc->first = v->begin;
            /* (a record of one variable alone is not filled up to 4) */
            alone = len;
        }
    }
    if (records == 1) nc->each = alone;
    return (0);
} /* end nc_header() */


#ifdef HAVE_HDF5
/**********************************************************************/
/* NetCDF-4: through HDF5                                              */
/**********************************************************************/
/* (the library is not asked by two threads at once, as it may not be */
/* built for that: held from nc_h5_open() to nc_close())              */
static pthread_mutex_t nc_h5_lock = PTHREAD_MUTEX_INITIALIZER;
#define NC_H5_BLOCK 262144  /* little is asked for from afar in such pieces */

typedef struct
{
    H5FD_t pub;  /* what HDF5 keeps here */
    FILE *fp;
    char *fname;
    bool partial;
    long long size;
    haddr_t eoa;
} NcH5File;

static H5FD_t *nc_h5_file_open
(const char *name, unsigned flags, hid_t fapl, haddr_t maxaddr)
{
    NcH5File *f = (NcH5File *) calloc (1, sizeof(NcH5File));
    struct stat st;
    long long stamp;
    if (f == NULL) return (NULL);
    f->fname = strdup (name);
    f->partial = Config_extxyz_partial &&
        Config_extxyz_partial ((char *) name, &f->size, &stamp);
    if ( !f->partial && (stat (name, &st) == 0) )
        f->size = (long long) st.st_size;
    f->fp = fopen (name, "rb");
    if ( (f->fp == NULL) || (f->fname == NULL) )
    {
        if (f->fp) fclose (f->fp);
        free (f->fname);
        free (f);
        return (NULL);
    }
    return ((H5FD_t *) f);
} /* end nc_h5_file_open() */

static herr_t nc_h5_file_close (H5FD_t *file)
{
    NcH5File *f = (NcH5File *) file;
    fclose (f->fp);
    free (f->fname);
    free (f);
    return (0);
} /* end nc_h5_file_close() */

static haddr_t nc_h5_get_eoa (const H5FD_t *file, H5FD_mem_t type)
{
    return (((const NcH5File *) file)->eoa);
} /* end nc_h5_get_eoa() */

static herr_t nc_h5_set_eoa (H5FD_t *file, H5FD_mem_t type, haddr_t addr)
{
    ((NcH5File *) file)->eoa = addr;
    return (0);
} /* end nc_h5_set_eoa() */

static haddr_t nc_h5_get_eof (const H5FD_t *file, H5FD_mem_t type)
{
    return ((haddr_t) ((const NcH5File *) file)->size);
} /* end nc_h5_get_eof() */

/* n bytes from "at" on, which are in the file */
static bool nc_h5_bytes (NcH5File *f, long long at, char *to, long long n)
{
    long long block, here, some, length;
    if (!f->partial)
        return ( (NC_FSEEK (f->fp, at) == 0) &&
                 (fread (to, 1, (size_t) n, f->fp) == (size_t) n) );
    while (n > 0)
    { /* much at once is asked for as it is; of little, all around it */
      /* too, since HDF5 reads what it keeps of its own bit by bit    */
        block = (n >= NC_H5_BLOCK) ? at : at - at % NC_H5_BLOCK;
        length = (n >= NC_H5_BLOCK) ? n : MIN(NC_H5_BLOCK, f->size - block);
        some = MIN(n, block + length - at);
        if ( !Config_extxyz_partial_fetch (f->fname, block, length, &here) ||
             (NC_FSEEK (f->fp, here + (at - block)) != 0) ||
             (fread (to, 1, (size_t) some, f->fp) != (size_t) some) )
            return (FALSE);
        at += some;
        to += some;
        n -= some;
    }
    return (TRUE);
} /* end nc_h5_bytes() */

static herr_t nc_h5_read (H5FD_t *file, H5FD_mem_t type, hid_t dxpl,
                          haddr_t addr, size_t size, void *buf)
{
    NcH5File *f = (NcH5File *) file;
    long long at = (long long) addr, n = (long long) size;
    /* (beyond the end there is nothing) */
    if (at >= f->size) n = 0;
    else if (at + n > f->size) n = f->size - at;
    memset ((char *) buf + n, 0, size - (size_t) n);
    return (((n == 0) || nc_h5_bytes (f, at, (char *) buf, n)) ? 0 : -1);
} /* end nc_h5_read() */

/* (asked for of every driver; the file is only ever read) */
static herr_t nc_h5_write (H5FD_t *file, H5FD_mem_t type, hid_t dxpl,
                           haddr_t addr, size_t size, const void *buf)
{
    return (-1);
} /* end nc_h5_write() */

static const H5FD_class_t nc_h5_class =
{
#if H5_VERSION_GE(1,13,0)
    .version = H5FD_CLASS_VERSION,
    .value = (H5FD_class_value_t) 477,  /* (of those left for the like) */
#endif
    .name = "atomeye",
    .maxaddr = ((haddr_t) 1) << 62,
    .fc_degree = H5F_CLOSE_WEAK,
    .open = nc_h5_file_open,
    .close = nc_h5_file_close,
    .get_eoa = nc_h5_get_eoa,
    .set_eoa = nc_h5_set_eoa,
    .get_eof = nc_h5_get_eof,
    .read = nc_h5_read,
    .write = nc_h5_write,
    .fl_map = H5FD_FLMAP_DICHOTOMY,
};

/* Find the variables of the file: NULL, or what is wrong. The lock */
/* is held from here until nc_close().                              */
static const char *nc_h5_open (Nc *nc)
{
    static hid_t driver = -1;
    hid_t file, fapl, d, space, type, a;
    hsize_t dims[H5S_MAX_RANK], maxdims[H5S_MAX_RANK];
    H5G_info_t group;
    char name[NC_NAME], what[128];
    NcVar *v;
    hsize_t i;
    int j, rank;
    pthread_mutex_lock (&nc_h5_lock);
    /* (ATOMEYE_HDF5_ERRORS: let the library say what it finds wrong) */
    if (!getenv ("ATOMEYE_HDF5_ERRORS")) H5Eset_auto2 (H5E_DEFAULT, NULL, NULL);
    if (driver < 0) driver = H5FDregister (&nc_h5_class);
    fapl = H5Pcreate (H5P_FILE_ACCESS);
    file = ((driver >= 0) && (H5Pset_driver (fapl, driver, NULL) >= 0)) ?
        H5Fopen (nc->fname, H5F_ACC_RDONLY, fapl) : -1;
    H5Pclose (fapl);
    if ( (file < 0) || (H5Gget_info (file, &group) < 0) )
    {
        if (file >= 0) H5Fclose (file);
        pthread_mutex_unlock (&nc_h5_lock);
        return ("is a NetCDF-4 (HDF5) file that the HDF5 library could not "
                "open: is it\nstill being written, or cut short?");
    }
    nc->h5 = TRUE;
    nc->h5_file = (long long) file;
    nc->var = (NcVar *) calloc ((size_t) group.nlinks + 1, sizeof(NcVar));
    if (nc->var == NULL) pe ("Config_load_netcdf: out of memory.\n");
    nc->nvars = 0;
    nc->first = 0;
    nc->each = 1;
    nc->numrecs = 0;
    for (i=0; i<group.nlinks; i++)
    {
        if ( (H5Lget_name_by_idx (file, ".", H5_INDEX_NAME, H5_ITER_INC, i,
                                  name, sizeof(name), H5P_DEFAULT) < 0) ||
             ((d = H5Dopen2 (file, name, H5P_DEFAULT)) < 0) ) continue;
        v = nc->var + nc->nvars;
        memset (v, 0, sizeof(NcVar));
        snprintf (v->name, NC_NAME, "%s", name);
        space = H5Dget_space (d);
        type = H5Dget_type (d);
        rank = H5Sget_simple_extent_dims (space, dims, maxdims);
        /* (a dimension that is no variable is kept as one all the same) */
        what[0] = EOS;
        if ( (H5Aexists (d, "NAME") > 0) &&
             ((a = H5Aopen (d, "NAME", H5P_DEFAULT)) >= 0) )
        {
            hid_t at = H5Aget_type (a);
            if ( (H5Tget_class (at) == H5T_STRING) &&
                 !H5Tis_variable_str (at) &&
                 (H5Tget_size (at) < sizeof(what)) )
            {
                memset (what, 0, sizeof(what));
                H5Aread (a, at, what);
            }
            H5Tclose (at);
            H5Aclose (a);
        }
        switch (H5Tget_class (type))
        {
            case H5T_INTEGER: v->type = NC_INT; break;
            case H5T_FLOAT:   v->type = NC_DOUBLE; break;
            case H5T_STRING:
                if ( !H5Tis_variable_str (type) && (H5Tget_size (type) == 1) )
                    v->type = NC_CHAR;
                break;
            default: break;
        }
        if ( (v->type != 0) && (rank >= 1) && (rank <= NC_MAX_DIMS) &&
             strncmp (what, "This is a netCDF dimension but not", 34) )
        {
            v->ndims = rank;
            for (j=0; j<rank; j++) v->shape[j] = (long long) dims[j];
            v->record = (maxdims[0] == H5S_UNLIMITED);
            if (v->record && (v->shape[0] > nc->numrecs))
                nc->numrecs = v->shape[0];
            nc->nvars++;
        }
        H5Tclose (type);
        H5Sclose (space);
        H5Dclose (d);
    }
    return (NULL);
} /* end nc_h5_open() */

/* As nc_values(), of the frame nc->frame */
static void *nc_h5_values (Nc *nc, NcVar *v, long long count, bool whole)
{
    hid_t file = (hid_t) nc->h5_file, d, space, mem, type;
    hsize_t start[NC_MAX_DIMS], size[NC_MAX_DIMS], n = (hsize_t) count;
    void *out;
    int j;
    herr_t status = -1;
    if ( v->record && ((nc->frame < 0) || (nc->frame >= v->shape[0])) )
        return (NULL);
    out = malloc (((size_t) count + 1) *
                  ((v->type == NC_CHAR) ? 1 : whole ? sizeof(int) :
                   sizeof(double)));
    if (out == NULL) pe ("Config_load_netcdf: out of memory.\n");
    if ((d = H5Dopen2 (file, v->name, H5P_DEFAULT)) < 0)
    {
        free (out);
        return (NULL);
    }
    space = H5Dget_space (d);
    for (j=0; j<v->ndims; j++)
    {
        start[j] = 0;
        size[j] = (hsize_t) v->shape[j];
    }
    if (v->record)
    {
        start[0] = (hsize_t) nc->frame;
        size[0] = 1;
    }
    H5Sselect_hyperslab (space, H5S_SELECT_SET, start, NULL, size, NULL);
    mem = H5Screate_simple (1, &n, NULL);
    if (v->type == NC_CHAR)
    {
        type = H5Tcopy (H5T_C_S1);
        status = H5Dread (d, type, mem, space, H5P_DEFAULT, out);
        H5Tclose (type);
    }
    else
        status = H5Dread (d, whole ? H5T_NATIVE_INT : H5T_NATIVE_DOUBLE,
                          mem, space, H5P_DEFAULT, out);
    H5Sclose (mem);
    H5Sclose (space);
    H5Dclose (d);
    if (status < 0)
    {
        free (out);
        return (NULL);
    }
    return (out);
} /* end nc_h5_values() */
#endif /* HAVE_HDF5 */

static void nc_close (Nc *nc)
{
#ifdef HAVE_HDF5
    if (nc->h5)
    {
        H5Fclose ((hid_t) nc->h5_file);
        nc->h5 = FALSE;
        pthread_mutex_unlock (&nc_h5_lock);
    }
#endif
    if (nc->fp) fclose (nc->fp);
    nc->fp = NULL;
    free (nc->dim);
    free (nc->var);
    return;
} /* end nc_close() */

/* Open fname and read its header: NULL if all went well, or what is */
/* wrong with it (nothing is left open then).                        */
static const char *nc_open (Nc *nc, char *fname)
{
    unsigned char *h = NULL;
    struct stat st;
    long long stamp;
    size_t n;
    int status = 1;
    memset (nc, 0, sizeof(Nc));
    nc->fname = fname;
    nc->partial = Config_extxyz_partial &&
        Config_extxyz_partial (fname, &nc->size, &stamp);
    if (!nc->partial)
    {
        if (stat (fname, &st) != 0) return ("cannot be found");
        nc->size = (long long) st.st_size;
    }
    if ((nc->fp = fopen (fname, "rb")) == NULL) return ("cannot be opened");
    /* (the header is as long as it is: more of it until it is all there) */
    for (n=65536; status==1; n*=16)
    {
        if ((long long) n > nc->size) n = (size_t) nc->size;
        h = (unsigned char *) realloc (h, n + 1);
        if (h == NULL) pe ("Config_load_netcdf: out of memory.\n");
        if (!nc_bytes (nc, 0, h, n)) status = -2;
        else status = nc_header (nc, h, n);
        if ( (status == 1) &&
             (((long long) n == nc->size) || (n > (1 << 28))) ) status = -1;
    }
    free (h);
    if (status == 0) return (NULL);
    if ( (status == -1) && (nc->size >= 8) )
    { /* (\211HDF\r\n\032\n: the other kind of NetCDF file) */
        unsigned char magic[8];
        if ( nc_bytes (nc, 0, magic, 8) &&
             !memcmp (magic, "\211HDF\r\n\032\n", 8) )
        {
#ifdef HAVE_HDF5
            const char *wrong;
            free (nc->dim);
            free (nc->var);
            nc->dim = NULL;
            nc->var = NULL;
            nc->ndims = nc->nvars = 0;
            if ((wrong = nc_h5_open (nc)) == NULL) return (NULL);
            nc_close (nc);
            return (wrong);
#else
            nc_close (nc);
            return ("is a NetCDF-4 (HDF5) file, and this viewer was built "
                    "without the HDF5\nlibrary: \"nccopy -k cdf5 in.nc "
                    "out.nc\" makes of it a file that is read");
#endif
        }
    }
    nc_close (nc);
    return ((status == -2) ? "cannot be read" : "is not a NetCDF file");
} /* end nc_open() */

/* How many frames there are, as the header says or the size of the */
/* file does: a file that is being written says too few, or too     */
/* many, in its header.                                             */
static long long nc_frames (Nc *nc)
{
    long long fit;
    if (nc->h5) return (nc->numrecs);
    if ( (nc->first < 0) || (nc->each <= 0) ) return (0);
    fit = (nc->size - nc->first) / nc->each;
    /* (the last record of a record of one variable need not be filled) */
    if (fit < 0) fit = 0;
    if ( (nc->numrecs != NC_STREAMING) && (nc->numrecs > 0) &&
         (nc->numrecs < fit) ) return (nc->numrecs);
    return (fit);
} /* end nc_frames() */

static NcVar *nc_var (Nc *nc, const char *name)
{
    int i;
    for (i=0; i<nc->nvars; i++)
        if (!strcmp (nc->var[i].name, name)) return (nc->var + i);
    return (NULL);
} /* end nc_var() */

/* How many values variable v has for one frame, and in *per how many */
/* of them for each of n things if its dimensions are (frame,) n and  */
/* at most one more; *per is 0 if they are otherwise.                 */
static long long nc_count (Nc *nc, NcVar *v, long long n, int *per)
{
    int first = v->record ? 1 : 0, j;
    long long count = 1;
    for (j=first; j<v->ndims; j++) count *= v->shape[j];
    *per = 0;
    if ( (v->ndims - first >= 1) && (v->ndims - first <= 2) &&
         (v->shape[first] == n) && (n > 0) )
        *per = (int) (count / n);
    return (count);
} /* end nc_count() */

/* The values of variable v for the frame whose record is rec[], as    */
/* numbers of the computer: count doubles, or with "whole" count ints, */
/* or count bytes for text. NULL if they cannot be read.               */
static void *nc_values (Nc *nc, NcVar *v, const unsigned char *rec,
                        long long count, bool whole)
{
    int size = nc_type_size[v->type];
    unsigned char *raw = NULL;
    const unsigned char *p;
    double *real = NULL;
    int *integer = NULL;
    void *out = NULL;
    long long i;
    union { unsigned int u; float f; } u4;
    union { unsigned long long u; double f; } u8;
#ifdef HAVE_HDF5
    if (nc->h5) return (nc_h5_values (nc, v, count, whole));
#endif
    if (v->record) p = rec + (v->begin - nc->first);
    else
    {
        raw = (unsigned char *) malloc ((size_t) (count * size) + 1);
        if (raw == NULL) pe ("Config_load_netcdf: out of memory.\n");
        if (!nc_bytes (nc, v->begin, raw, (size_t) (count * size)))
        {
            free (raw);
            return (NULL);
        }
        p = raw;
    }
    if (v->type == NC_CHAR)
    {
        out = malloc ((size_t) count + 1);
        if (out == NULL) pe ("Config_load_netcdf: out of memory.\n");
        memcpy (out, p, (size_t) count);
    }
    else
    {
        if (whole) out = integer = (int *) malloc ((size_t)(count+1)*sizeof(int));
        else out = real = (double *) malloc ((size_t)(count+1)*sizeof(double));
        if (out == NULL) pe ("Config_load_netcdf: out of memory.\n");
        for (i=0; i<count; i++,p+=size)
        {
            double x;
            switch (v->type)
            {
                case NC_BYTE:   x = (signed char) p[0]; break;
                case NC_UBYTE:  x = p[0]; break;
                case NC_SHORT:  x = (short) nc_be (p, 2); break;
                case NC_USHORT: x = (double) nc_be (p, 2); break;
                case NC_INT:    x = (int) nc_be (p, 4); break;
                case NC_UINT:   x = (double) nc_be (p, 4); break;
                case NC_INT64:  x = (double) (long long) nc_be (p, 8); break;
                case NC_UINT64: x = (double) nc_be (p, 8); break;
                case NC_FLOAT:
                    u4.u = (unsigned int) nc_be (p, 4);
                    x = u4.f;
                    break;
                default:
                    u8.u = nc_be (p, 8);
                    x = u8.f;
            }
            if (whole) integer[i] = (int) x;
            else real[i] = x;
        }
    }
    free (raw);
    return (out);
} /* end nc_values() */


/* Whether fname is the name of a NetCDF trajectory: where its ".nc" */
/* ends, if the name ends there or a frame follows, or NULL.         */
char *Config_netcdf_name_end (char *fname)
{
    char *p, *end = NULL;
    for (p=fname; (p=strchr(p, '.')) != NULL; p++)
        if ( !strncasecmp (p, ".nc", 3) && ((p[3] == EOS) || (p[3] == ':')) )
            end = p + 3;
    return (end);
} /* end Config_netcdf_name_end() */


/* The frames of the NetCDF trajectory fname: how many, with where the */
/* first is in *first and how long each is in *each.                   */
long long Config_netcdf_frames (char *fname, long long *first, long long *each)
{
    Nc nc[1];
    const char *wrong = nc_open (nc, fname);
    long long frames;
    if (wrong) pe ("Config_load_netcdf: \"%s\" %s.\n", fname, wrong);
    frames = nc_frames (nc);
    *first = nc->first;
    *each = nc->each;
    nc_close (nc);
    return (frames);
} /* end Config_netcdf_frames() */


/* (what is wrong ends this load: the file, and the library, are let */
/* go first)                                                         */
#define NC_PE(...) { nc_close (nc); pe (__VA_ARGS__); }

/* Load the frame of fname whose record starts at offset. Any thread */
/* may: nothing is kept between calls.                               */
#define NC_NO_CELL_MARGIN 10.  /* as for Extended XYZ without a Lattice */
void Config_netcdf_load_at
(char *fname, long long offset, FILE *info, Alib_Declare_Config)
{
    static const char *numbers[] = {"atom_types", "type", "Z",
                                    "atomic_numbers", NULL};
    static const char *used[] = {"coordinates", "cell_lengths", "cell_angles",
                                 "cell_origin", "species", "time",
                                 "spatial", "cell_spatial", "cell_angular",
                                 NULL};
    Nc nc[1];
    const char *wrong = nc_open (nc, fname);
    NcVar *v, *types = NULL;
    Config_property *property;
    void **made;
    unsigned char *rec = NULL;
    char errmsg[CONFIG_PROPERTY_ERRMSG_SIZE];
    double lattice[3][3] = {{0,0,0},{0,0,0},{0,0,0}}, shift[3] = {0,0,0};
    double *x, *lengths = NULL, *angles = NULL, *origin = NULL, lo[3], hi[3];
    double ca, cb, cg, sg, D2R = acos(-1.) / 180;
    long long nat = 0, count;
    int i, j, k, per, n_property = 0, n_made = 0, width;
    bool have_cell = FALSE, taken;

    if (wrong) pe ("Config_load_netcdf: \"%s\" %s.\n", fname, wrong);
    for (i=0; i<nc->ndims; i++)
        if (!strcmp (nc->dim[i].name, "atom")) nat = nc->dim[i].len;
    v = nc_var (nc, "coordinates");
    if ( (v == NULL) || ((v->type != NC_FLOAT) && (v->type != NC_DOUBLE)) )
        NC_PE ("Config_load_netcdf: \"%s\" has no variable \"coordinates\": it "
            "is not a trajectory\nin the AMBER convention.\n", fname);
    if ( (nat == 0) && (v->ndims >= 2) )
        nat = v->shape[v->record ? 1 : 0];
    if ( (nat <= 0) || (nat > INT_MAX/4) || (nc_count (nc, v, nat, &per) < 0) ||
         (per != 3) )
        NC_PE ("Config_load_netcdf: the \"coordinates\" of \"%s\" are not 3 for "
            "each atom.\n", fname);
    /* the record of this frame: all that changes from frame to frame */
    nc->frame = offset;
    if (nc->h5)
    {
        if ( (offset < 0) || (offset >= nc->numrecs) )
            NC_PE ("Config_load_netcdf: \"%s\" has no frame %lld.\n",
                   fname, offset);
    }
    else if (nc->each > 0)
    {
        if ( (offset < nc->first) || ((offset - nc->first) % nc->each) )
            NC_PE ("Config_load_netcdf: no frame of \"%s\" starts at %lld.\n",
                fname, offset);
        rec = (unsigned char *) malloc ((size_t) nc->each + 1);
        if (rec == NULL) pe ("Config_load_netcdf: out of memory.\n");
        if (!nc_bytes (nc, offset, rec, (size_t) nc->each))
            NC_PE ("Config_load_netcdf: the frame of \"%s\" could not be "
                "read.\n", fname);
    }
    property = (Config_property *)
        calloc (nc->nvars + 2, sizeof(Config_property));
    made = (void **) calloc (nc->nvars + 8, sizeof(void *));
    if ( (property == NULL) || (made == NULL) )
        pe ("Config_load_netcdf: out of memory.\n");
#define NC_PROPERTY(as,v,cols,kind,values) \
    { snprintf (property[n_property].name, \
                sizeof(property[n_property].name), "%s", as); \
      property[n_property].type = kind; \
      property[n_property].ncols = cols; \
      property[n_property].data = made[n_made++] = values; \
      if (property[n_property].data == NULL) \
          NC_PE ("Config_load_netcdf: \"%s\" of \"%s\" could not be read.\n", \
              (v)->name, fname); \
      n_property++; }
    NC_PROPERTY("pos", v, 3, CONFIG_PROPERTY_REAL,
                nc_values (nc, v, rec, 3*nat, FALSE));
    x = (double *) property[0].data;

    /* what the atoms are: atomic numbers, or failing that symbols */
    for (i=0; numbers[i] && !types; i++)
        if ( (v = nc_var (nc, numbers[i])) && (v->type != NC_CHAR) &&
             (nc_count (nc, v, nat, &per) == nat) ) types = v;
    if (types)
        NC_PROPERTY("Z", types, 1, CONFIG_PROPERTY_INT,
                    nc_values (nc, types, rec, nat, TRUE))
    else if ( (v = nc_var (nc, "species")) && (v->type == NC_CHAR) &&
              (nc_count (nc, v, nat, &width) > 0) && (width > 0) )
    {
        types = v;
        NC_PROPERTY("species", v, 1, CONFIG_PROPERTY_STR,
                    nc_values (nc, v, rec, nat*width, FALSE));
        property[n_property-1].width = width;
        /* (filled up with blanks by some, with zeros by others) */
        for (i=0; i<nat*width; i++)
            if (((char *) property[n_property-1].data)[i] == ' ')
                ((char *) property[n_property-1].data)[i] = EOS;
    }
    else
        NC_PE ("Config_load_netcdf: \"%s\" does not say what its atoms are "
            "(atom_types, type, Z\nor species).\n", fname);

    /* everything else that there is for each atom */
    for (k=0; k<nc->nvars; k++)
    {
        v = nc->var + k;
        for (taken=(v==types),i=0; used[i] && !taken; i++)
            taken = !strcmp (v->name, used[i]);
        if ( taken || (v->type == NC_CHAR) ||
             (nc_count (nc, v, nat, &per) <= 0) || (per < 1) || (per > 9) )
            continue;
        if ( (v->type == NC_FLOAT) || (v->type == NC_DOUBLE) )
            NC_PROPERTY(v->name, v, per, CONFIG_PROPERTY_REAL,
                        nc_values (nc, v, rec, nat*per, FALSE))
        else
            NC_PROPERTY(v->name, v, per, CONFIG_PROPERTY_INT,
                        nc_values (nc, v, rec, nat*per, TRUE));
    }

    /* the cell: three lengths and the angles between its edges, the */
    /* first edge along x and the second in the xy plane             */
    if ( (v = nc_var (nc, "cell_lengths")) && (v->type != NC_CHAR) &&
         (nc_count (nc, v, 3, &per) == 3) )
        lengths = made[n_made++] = nc_values (nc, v, rec, 3, FALSE);
    if ( (v = nc_var (nc, "cell_angles")) && (v->type != NC_CHAR) &&
         (nc_count (nc, v, 3, &per) == 3) )
        angles = made[n_made++] = nc_values (nc, v, rec, 3, FALSE);
    if ( (v = nc_var (nc, "cell_origin")) && (v->type != NC_CHAR) &&
         (nc_count (nc, v, 3, &per) == 3) )
        origin = made[n_made++] = nc_values (nc, v, rec, 3, FALSE);
    if ( lengths && (lengths[0] > 0) && (lengths[1] > 0) && (lengths[2] > 0) )
    {
        ca = angles ? cos (angles[0]*D2R) : 0;
        cb = angles ? cos (angles[1]*D2R) : 0;
        cg = angles ? cos (angles[2]*D2R) : 0;
        /* (exactly so for a right angle, which most are) */
        if (angles && (angles[0] == 90)) ca = 0;
        if (angles && (angles[1] == 90)) cb = 0;
        if (angles && (angles[2] == 90)) cg = 0;
        sg = sqrt (1 - cg*cg);
        if ( (sg > 1e-8) &&
             (1 - cb*cb - SQUARE((ca - cb*cg) / sg) > 1e-12) )
        {
            lattice[0][0] = lengths[0];
            lattice[1][0] = lengths[1] * cg;
            lattice[1][1] = lengths[1] * sg;
            lattice[2][0] = lengths[2] * cb;
            lattice[2][1] = lengths[2] * (ca - cb*cg) / sg;
            lattice[2][2] = lengths[2] *
                sqrt (1 - cb*cb - SQUARE((ca - cb*cg) / sg));
            if (origin) for (j=0; j<3; j++) shift[j] = -origin[j];
            have_cell = TRUE;
        }
    }
    if (!have_cell)
    { /* no cell: the bounding box plus a margin */
        Fprintf(info, "Config_load_netcdf: no cell, using bounding box "
                "with %g A margin\n", NC_NO_CELL_MARGIN);
        for (j=0; j<3; j++) lo[j] = hi[j] = x[j];
        for (i=0; i<nat; i++)
            for (j=0; j<3; j++)
            {
                if (x[3*i+j] < lo[j]) lo[j] = x[3*i+j];
                if (x[3*i+j] > hi[j]) hi[j] = x[3*i+j];
            }
        for (j=0; j<3; j++)
        {
            lattice[j][j] = hi[j] - lo[j] + NC_NO_CELL_MARGIN;
            shift[j] = NC_NO_CELL_MARGIN/2 - lo[j];
        }
    }

    /* (all that is wanted of the file is here now) */
    nc_close (nc);
    if (Config_load_arrays ((int) nat, lattice, shift, n_property, property,
                            errmsg, info, Config_Alib_to_Alib) != 0)
        pe ("Config_load_netcdf: \"%s\" has %s.\n", fname, errmsg);

    for (i=0; i<n_made; i++) free (made[i]);
    free (made);
    free (property);
    free (rec);
    return;
} /* end Config_netcdf_load_at() */

#endif /* HAVE_EXTXYZ */
