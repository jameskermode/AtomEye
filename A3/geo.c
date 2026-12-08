/*******************************************/
/* Threaded Atomistic Configuration Viewer */
/*                                         */
/* Fri Mar 31 2000 Ju Li <liju99@mit.edu>  */
/*******************************************/

#include "A.h"
#ifdef USE_P3D
#   include "p3dp.h"
#endif

GeoList geolist[MAX_GEO_MEASURES] = {
    /* evaluated when first asked for (to colour by it, or to print */
    /* an atom), and at every load from then on                     */
    {"shear strain", &evaluate_shear_strain, 0},
    {"central symm", &evaluate_central_symm, 0},
};
int shear_strain_subtract_mean=0, central_symm_neighbormax=-1;
static int coordination_evaluated=0;

    
static void addsort_distance2
(int coordination_crystal, double *d2, int *p, double distance2)
{
    register int m,n;
    if ((*p) < coordination_crystal)
    {
        for (m=0; m<(*p); m++)
            if (distance2 < d2[m])
            {
                for (n=(*p)++; n>m; n--) d2[n] = d2[n-1];
                d2[m] = distance2;
                return;
            }
        d2[(*p)++] = distance2;
        return;
    }
    for (m=0; m<coordination_crystal; m++)
        if (distance2 < d2[m])
        {
            for (n=coordination_crystal-1; n>m; n--) d2[n] = d2[n-1];
            d2[m] = distance2;
            return;
        }
    return;
} /* end addsort_distance2() */


/* Coordination numbers and their statistics: cheap, and wanted at */
/* every load (they are printed, and atoms are coloured by them).  */
void evaluate_coordination (Frame *frame)
{
    register int i,j;
    REALLOC (evaluate_shear_strain, frame->coordination, frame->np, short);
    bzero ((void *)(frame->coordination), frame->np*sizeof(short));
    for (i=0; i<frame->np; i++)
        for (j=frame->N->idx[i]; j<frame->N->idx[i+1]; j++)
        {
            frame->coordination[i]++;
            frame->coordination[frame->N->list[j]]++;
        }
    for (i=0; i<=ATOM_COORDINATION_MAX; i++) frame->coordination_hist[i] = 0;
    for (i=0; i<frame->np; i++)
#ifdef USE_P3D
    {
        if (p3dp_enabled && i >= p3d_n_atoms(p3dp_cell)) continue;
#endif
        if (frame->coordination[i] > ATOM_COORDINATION_MAX)
            pe ("an atom has %d neighbours at bonding distance, more than "
                "the %d that can be\nshown. Is the cell of this configuration "
                "right for its atoms? (A cell that is\ntoo small puts them on "
                "top of each other.)\n",
                (int)frame->coordination[i], ATOM_COORDINATION_MAX);
        else frame->coordination_hist[frame->coordination[i]]++;
#ifdef USE_P3D
    }
    if (p3dp_enabled)
    {
        int buf[ATOM_COORDINATION_MAX+1];
        for (i=0; i<=ATOM_COORDINATION_MAX; i++) buf[i] = coordination_hist[i];
        p3d_reduce(p3dp_cell, buf, coordination_hist, ATOM_COORDINATION_MAX+1,
                        MPI_INT, MPI_SUM);
    }
#endif
    j = -1;
    for (i=0; i<=ATOM_COORDINATION_MAX; i++)
        if (frame->coordination_hist[i] > j)
        { /* the most populous coordination number */
            j = frame->coordination_hist[i];
            frame->coordination_crystal = i;
        }
#ifdef USE_P3D
    if (!p3dp_enabled)
#endif
    {
        for (frame->avg_coordination=i=0; i<frame->np; i++)
            frame->avg_coordination += frame->coordination[i];
        frame->avg_coordination /= frame->np;
    }
    return;
} /* end evaluate_coordination() */


/* (of the frame given, which need not be the one on show: these two */
/* use nothing but it and their arguments)                           */
static void frame_shear_strain
(Frame *frame, int shear_strain_subtract_mean, double **shear_strain)
{
    register int i,j;
    double tmp[DIMENSION],dx[DIMENSION+1],metric[6];
    int *participant;
    double *distance2;
    evaluate_coordination (frame);
    REALLOC (evaluate_shear_strain, *shear_strain, 6*frame->np, double);
    bzero ((void *)(*shear_strain), (6*frame->np)*sizeof(double));
    CALLOC (evaluate_shear_strain, participant, frame->np, int);
    MALLOC (evaluate_shear_strain, distance2, frame->coordination_crystal*frame->np,
            double);
    for (i=0; i<frame->np; i++)
        for (j=frame->N->idx[i]; j<frame->N->idx[i+1]; j++)
        {
            V3SUB (&frame->s[DIMENSION*frame->N->list[j]], &frame->s[DIMENSION*i], tmp);
            V3ImagE (tmp);
            V3M3LENGTH2 (tmp, frame->H, dx);
            addsort_distance2 (frame->coordination_crystal,
                               &distance2[frame->coordination_crystal*i],
                               &participant[i], dx[3]);
            addsort_distance2 (frame->coordination_crystal,
                               &distance2[frame->coordination_crystal*frame->N->list[j]],
                               &participant[frame->N->list[j]], dx[3]);
        }
    dx[0] = dx[1] = 0;
    for (i=0; i<frame->np; i++)
    {
#ifdef USE_P3D
        if (p3dp_enabled && i >= p3d_n_atoms(p3dp_cell)) continue;
#endif
        if (participant[i] == frame->coordination_crystal)
        {
            for (j=0; j<participant[i]; j++)
                dx[1] += distance2[frame->coordination_crystal*i+j];
            dx[0] += frame->coordination_crystal;
        }
        if (participant[i] > 0)
            distance2[frame->coordination_crystal*i] =
                distance2[frame->coordination_crystal*i+participant[i]-1] + SMALL;
        else distance2[frame->coordination_crystal*i] = SMALL;
        participant[i] = 0;
    }
#ifdef USE_P3D
    if (p3dp_enabled) {
        double buf[2];
        buf[0] = dx[0];
        buf[1] = dx[1];
        p3d_reduce(p3dp_cell, buf, dx, 2, MPI_DOUBLE, MPI_SUM);
    }
#endif
    dx[3] = dx[1] / dx[0] / DIMENSION;
    for (i=0; i<frame->np; i++)
        for (j=frame->N->idx[i]; j<frame->N->idx[i+1]; j++)
        {
            V3SUB (&frame->s[DIMENSION*frame->N->list[j]], &frame->s[DIMENSION*i], tmp);
            V3ImagE (tmp);
            V3mM3 (tmp, frame->H, dx);
            if ( (participant[i] < frame->coordination_crystal) &&
                 (V3LENGTH2(dx) < distance2[frame->coordination_crystal*i]) )
            {
                (*shear_strain)[6*i]   += dx[0]*dx[0] / dx[3];
                (*shear_strain)[6*i+1] += dx[0]*dx[1] / dx[3];
                (*shear_strain)[6*i+2] += dx[0]*dx[2] / dx[3];
                (*shear_strain)[6*i+3] += dx[1]*dx[1] / dx[3];
                (*shear_strain)[6*i+4] += dx[1]*dx[2] / dx[3];
                (*shear_strain)[6*i+5] += dx[2]*dx[2] / dx[3];
                participant[i]++;
            }
            if ( (participant[frame->N->list[j]] < frame->coordination_crystal) &&
                 (V3LENGTH2(dx) < distance2[frame->coordination_crystal*frame->N->list[j]]) )
            {
                (*shear_strain)[6*frame->N->list[j]]   += dx[0]*dx[0] / dx[3];
                (*shear_strain)[6*frame->N->list[j]+1] += dx[0]*dx[1] / dx[3];
                (*shear_strain)[6*frame->N->list[j]+2] += dx[0]*dx[2] / dx[3];
                (*shear_strain)[6*frame->N->list[j]+3] += dx[1]*dx[1] / dx[3];
                (*shear_strain)[6*frame->N->list[j]+4] += dx[1]*dx[2] / dx[3];
                (*shear_strain)[6*frame->N->list[j]+5] += dx[2]*dx[2] / dx[3];
                participant[frame->N->list[j]]++;
            }
        }
    free (distance2);
    for (j=0; j<6; j++) metric[j] = 0;
    for (frame->avg_coordination=i=0; i<frame->np; i++)
    {
#ifdef USE_P3D
        if (p3dp_enabled && i >= p3d_n_atoms(p3dp_cell)) continue;
#endif
        frame->avg_coordination += frame->coordination[i];
        for (j=0; j<6; j++)
        {
            if (participant[i] > 0) (*shear_strain)[6*i+j] /= participant[i];
            metric[j] += (*shear_strain)[6*i+j];
        }
    }
    free(participant);
#ifdef USE_P3D
  if (p3dp_enabled)
  {
    double sbuf[8], rbuf[8];
    for (j=0; j<6; j++) sbuf[j] = metric[j];
    sbuf[6] = avg_coordination;
    sbuf[7] = p3d_n_atoms(p3dp_cell);
    p3d_reduce(p3dp_cell, sbuf, rbuf, 8, MPI_DOUBLE, MPI_SUM);
    avg_coordination = rbuf[6] / rbuf[7];
    for (j=0; j<6; j++) metric[j] = rbuf[j] / rbuf[7];
  }
  else
  {
#endif
    frame->avg_coordination /= frame->np;
    for (j=0; j<6; j++) metric[j] /= frame->np;
#ifdef USE_P3D
  }
#endif
    for (i=0; i<frame->np; i++)
    {
#ifdef USE_P3D
        if (p3dp_enabled && i >= p3d_n_atoms(p3dp_cell)) continue;
#endif
        if (shear_strain_subtract_mean)
        {
            frame->avg_M[0][0]               = (*shear_strain)[6*i]   - metric[0];
            frame->avg_M[0][1] = frame->avg_M[1][0] = (*shear_strain)[6*i+1] - metric[1];
            frame->avg_M[0][2] = frame->avg_M[2][0] = (*shear_strain)[6*i+2] - metric[2];
            frame->avg_M[1][1]               = (*shear_strain)[6*i+3] - metric[3];
            frame->avg_M[1][2] = frame->avg_M[2][1] = (*shear_strain)[6*i+4] - metric[4];
            frame->avg_M[2][2]               = (*shear_strain)[6*i+5] - metric[5];
        }
        else
        {
            frame->avg_M[0][0]               = (*shear_strain)[6*i];
            frame->avg_M[0][1] = frame->avg_M[1][0] = (*shear_strain)[6*i+1];
            frame->avg_M[0][2] = frame->avg_M[2][0] = (*shear_strain)[6*i+2];
            frame->avg_M[1][1]               = (*shear_strain)[6*i+3];
            frame->avg_M[1][2] = frame->avg_M[2][1] = (*shear_strain)[6*i+4];
            frame->avg_M[2][2]               = (*shear_strain)[6*i+5];
        }
        (*shear_strain)[i] = SymmetricM3MisesInvariant(frame->avg_M) / 2;
    }
    REALLOC (main, *shear_strain, frame->np, double);
    frame->avg_M[0][0]               = metric[0];
    frame->avg_M[0][1] = frame->avg_M[1][0] = metric[1];
    frame->avg_M[0][2] = frame->avg_M[2][0] = metric[2];
    frame->avg_M[1][1]               = metric[3];
    frame->avg_M[1][2] = frame->avg_M[2][1] = metric[4];
    frame->avg_M[2][2]               = metric[5];
    frame->avg_shear_strain = SymmetricM3MisesInvariant(frame->avg_M) / 2;
    return;
} /* end frame_shear_strain() */

void evaluate_shear_strain (double **shear_strain)
{
    frame_shear_strain (frame, shear_strain_subtract_mean, shear_strain);
    return;
} /* end evaluate_shear_strain() */


bool change_shear_strain_subtract_mean (int iw)
{
    /* the thresholds are those of the strain as it was at load */
    geo_require (iw, GEO_SHEAR_STRAIN);
    shear_strain_subtract_mean =
        1 - shear_strain_subtract_mean;
    evaluate_shear_strain (frame->geo+GEO_SHEAR_STRAIN);
    n[iw].color_mode = COLOR_MODE_AUXILIARY;
    n[iw].auxiliary_idx = CONFIG_MAX_AUXILIARY + GEO_SHEAR_STRAIN;
    return (color_encode_auxiliary(iw));
} /* end change_shear_strain_subtract_mean() */


static double compute_central_symm
(int central_symm_neighbormax, int n, double *dxlist)
{
    register int i,j;
    int k=0,m,*idx;
    double c=0, *d2, *dx, d2sum=0, tmp[DIMENSION], d2min;
    if (n <= 0) return(0);
    if (n == 1) return(1);
    m = MIN( n, central_symm_neighbormax );
    m = m / 2 * 2;
    MALLOC(compute_central_symm, d2,  n, double);
    MALLOC(compute_central_symm, dx,  DIMENSION*n, double);
    MALLOC(compute_central_symm, idx, n, int);
    for (i=0; i<n; i++) d2[i] = dxlist[(DIMENSION+1)*i+DIMENSION];
    index_sort (n, d2, idx, USE_NEW_IDX);
    for (i=0; i<m; i++)
    {
        d2sum += dxlist[(DIMENSION+1)*idx[i]+DIMENSION];
        V3EQV( dxlist+(DIMENSION+1)*idx[i], dx+DIMENSION*i);
        idx[i] = 1;
    }
    for (i=0; i<m; i++)
        if (idx[i])
        {
            d2min = SINGLE_PRECISION_INFINITY;
            for (j=i+1; j<m; j++)
                if (idx[j])
                {
                    V3ADD( dx+DIMENSION*i, dx+DIMENSION*j, tmp );
                    d2[j] = V3LENGTH2( tmp );
                    if (d2[j] < d2min)
                    {
                        k = j;
                        d2min = d2[j];
                    }
                }                
            c += d2min;
            idx[k] = 0;
        }
    Free(idx);
    Free(dx);
    Free(d2);
    return(c / d2sum / 2);
} /* end compute_central_symm() */


/* (*neighbormax, if it has not been set, is set from the frame) */
static void frame_central_symm
(Frame *frame, int *neighbormax, double **central_symm)
{
    register int i,j;
    int n, central_symm_neighbormax = *neighbormax;
    double tmp[DIMENSION], *dx=NULL;
    Neighborlist M[1];
    if (central_symm_neighbormax <= 0)
        central_symm_neighbormax = frame->coordination_crystal;
    /* it must be an even number */
    central_symm_neighbormax = central_symm_neighbormax / 2 * 2;
    *neighbormax = central_symm_neighbormax;
    Neighborlist_create_nonpairwise_compressed_image
        (Config_Aapp_to_Alib, frame->ct, &frame->tp, frame->N, M);
    REALLOC_ZERO (evaluate_central_symm, *central_symm, frame->np, double);
    if (central_symm_neighbormax <= 0) return;
    n = Neighborlist_max_records(Config_Aapp_to_Alib, M);
    REALLOC (evaluate_central_symm, dx, (DIMENSION+1)*n, double);
    for (i=0; i<frame->np; i++)
    {
#ifdef USE_P3D
        if (p3dp_enabled && i >= p3d_n_atoms(p3dp_cell)) continue;
#endif
        n = 0;
        for (j=M->idx[i]; j<M->idx[i+1]; j++)
        {
            V3SUB (&frame->s[DIMENSION*M->list[j]], &frame->s[DIMENSION*i], tmp);
            V3ImagE (tmp);
            V3M3LENGTH2 (tmp, frame->H, dx + (DIMENSION+1)*n);
            n++;
        }
        if (n != frame->coordination[i])
            pe("evaluate_central_symm: checksum failed!\n");
        else (*central_symm)[i] =
                 compute_central_symm (central_symm_neighbormax, n, dx);
    }
    Free(dx);
    Neighborlist_free_nonpairwise_image (M);
    return;
} /* end frame_central_symm() */

void evaluate_central_symm (double **central_symm)
{
    frame_central_symm (frame, &central_symm_neighbormax, central_symm);
    return;
} /* end evaluate_central_symm() */


bool change_central_symm_neighbormax (int iw)
{
    char danswer[MAX_FILENAME_SIZE], *answer;
    int new_central_symm_neighbormax;
    xterm_get_focus(iw); clear_stdin_buffer();
    snprintf (danswer, sizeof(danswer), "%d", central_symm_neighbormax);
    answer = readline_gets("\ncentral_symm_neighbormax",danswer);
    xterm_release_focus(iw);
    sscanf(answer, "%d", &new_central_symm_neighbormax);
    if (new_central_symm_neighbormax <= 0)
        new_central_symm_neighbormax = frame->coordination_crystal;
    /* it must be an even number */
    new_central_symm_neighbormax = new_central_symm_neighbormax / 2 * 2;
    if ( new_central_symm_neighbormax == central_symm_neighbormax )
        return (FALSE);
    central_symm_neighbormax = new_central_symm_neighbormax;
    evaluate_central_symm (frame->geo+GEO_CENTRAL_SYMM);
    n[iw].color_mode = COLOR_MODE_AUXILIARY;
    n[iw].auxiliary_idx = CONFIG_MAX_AUXILIARY + GEO_CENTRAL_SYMM;
    return(color_encode_auxiliary(iw));
} /* end change_central_symm_neighbormax() */


void geo_clear_has_evaluated_flags()
{
    int i;
    for (i=0; i<MAX_GEO_MEASURES; i++)
        geolist[i].has_evaluated = 0;
    coordination_evaluated = 0;
    return;
} /* end geo_clear_has_evaluated_flags() */


void geo_set_should_evaluate_flag (int i)
{
    geolist[i].should_evaluate = 1;
    return;
} /* end geo_set_should_evaluate_flag() */


/* What a load works out of a frame that has its neighbour list, by   */
/* the settings given, which say what evaluate_geo_measures() would   */
/* do with nothing evaluated yet. The frame need not be the one on    */
/* show, and nothing else is touched: geo_measures_loaded() is for    */
/* when it is on show.                                                */
void frame_geo_measures (Frame *frame, GeoSettings *g)
{
    /* (the shear strain works the coordination out itself) */
    if (!g->should_evaluate[GEO_SHEAR_STRAIN]) evaluate_coordination (frame);
    else frame_shear_strain (frame, g->shear_strain_subtract_mean,
                             frame->geo + GEO_SHEAR_STRAIN);
    if (g->should_evaluate[GEO_CENTRAL_SYMM])
        frame_central_symm (frame, &g->central_symm_neighbormax,
                            frame->geo + GEO_CENTRAL_SYMM);
    return;
} /* end frame_geo_measures() */

/* The settings of the measures as they are now */
void geo_settings (GeoSettings *g)
{
    int i;
    for (i=0; i<MAX_GEO_MEASURES; i++)
        g->should_evaluate[i] = geolist[i].should_evaluate;
    g->shear_strain_subtract_mean = shear_strain_subtract_mean;
    g->central_symm_neighbormax = central_symm_neighbormax;
    return;
} /* end geo_settings() */

/* The frame on show has had frame_geo_measures() done to it with g */
void geo_measures_loaded (GeoSettings *g)
{
    int i;
    for (i=0; i<MAX_GEO_MEASURES; i++)
        geolist[i].has_evaluated = g->should_evaluate[i];
    coordination_evaluated = 1;
    central_symm_neighbormax = g->central_symm_neighbormax;
    return;
} /* end geo_measures_loaded() */


void evaluate_geo_measures()
{
    int i;
    /* (the shear strain works the coordination out itself) */
    if ( !coordination_evaluated &&
         !(geolist[GEO_SHEAR_STRAIN].should_evaluate &&
           !geolist[GEO_SHEAR_STRAIN].has_evaluated) )
        evaluate_coordination (frame);
    coordination_evaluated = 1;
    for (i=0; i<MAX_GEO_MEASURES; i++)
        if ( geolist[i].should_evaluate &&
             (!geolist[i].has_evaluated) )
        {
            geolist[i].fun(frame->geo + i);
            geolist[i].has_evaluated = 1;
        }
#ifdef USE_P3D
    if (p3dp_enabled) {
        int i;
        P3DAtom *p = p3d_atom_begin(p3dp_cell);

        /* (geo[j]) -> v[j] */
        if (geolist[0].has_evaluated) {
            for (i = 0; i < p3d_n_atoms(p3dp_cell); i++) {
                p[i].v[0] = geo[0][i];
                p[i].v[2] = coordination[i];
            }
        }
        if (geolist[1].has_evaluated) {
            for (i = 0; i < p3d_n_atoms(p3dp_cell); i++) {
                p[i].v[1] = geo[1][i];
            }
        }

        p3d_update_cell(p3dp_cell);

        /* v[j] -> (geo[j]) */
        if (geolist[0].has_evaluated) {
            i = p3d_n_atoms(p3dp_cell);
            for (p=p3d_image_begin(p3dp_cell);p<p3d_image_end(p3dp_cell);p++) {
                if (p->iw) continue;
                geo[0][i]       = p->v[0];
                coordination[i] = p->v[2] + 0.1;
                i++;
            }
        }
        if (geolist[1].has_evaluated) {
            i = p3d_n_atoms(p3dp_cell);
            for (p=p3d_image_begin(p3dp_cell);p<p3d_image_end(p3dp_cell);p++) {
                if (p->iw) continue;
                geo[1][i]       = p->v[1];
                i++;
            }
        }
    }
#endif
    return;
} /* end evaluate_geo_measures() */
