/*******************************************/
/* AtomEye: making a configuration that    */
/* has just been read ready to be shown.   */
/*******************************************/

#include "A.h"
#ifdef USE_CUI
#include "cui.h"
#endif

/* The atoms, cell and properties are in place (from a file by           */
/* CONFIG_LOAD(), or handed over by Config_load_arrays()): work out all  */
/* that follows from them and does not depend on a window. That is the   */
/* chemical species, the neighbour list with the cutoffs patched so far, */
/* the cell's inverse, volume and centre, and the coordination numbers   */
/* (with the other geometric measures, once they have been asked for).   */
/*                                                                       */
/* "format" is what CONFIG_LOAD() returned: atoms outside the cell are   */
/* folded back into it for Ju Li's CFG and get a bounding box otherwise. */
/* The species report goes to "species" and what the neighbour list says */
/* of itself to "nl_info", either of which may be NULL; "newline" ends   */
/* the species report with an empty line. The seconds the neighbour list */
/* took are left in *nl_seconds if that is not NULL.                     */
void config_build (int format, int small_cell_err_handler, FILE *species,
                   bool newline, FILE *nl_info, double *nl_seconds)
{
    int i, j, k;
    V3 tmp;
#ifdef USE_CUI
    double start;
#endif
    for (k=0; k<CONFIG_num_auxiliary; k++)
        if (*blank_advance(CONFIG_auxiliary_name[k])==EOS)
            sprintf(CONFIG_auxiliary_name[k], "auxiliary%d", k);
    rebind_ct (Config_Aapp_to_Alib, "", ct, &tp, species);
    if (newline) cr();
    Neighborlist_Recreate_Form (Config_Aapp_to_Alib, ct, N);
    /* Everything is assumed to be under PBC except overflow */
    /* error treatment is different for PDB and CFG.         */
    /* CFG would always fold; whereas if the PDB has no      */
    /* CRYST1 tag, a bounding box H[][] would be used that   */
    /* is so large that the PBC is in reality detached. If   */
    /* the PDB does have CRYST1 tag but still overflows, the */
    /* above still happens. Only when there is CRYST1 tag    */
    /* and all atoms are rigorously inside the orthogonal    */
    /* box can that really tight PBC be achieved. In effect  */
    /* the s-bounds check for PDB files is a test of whether */
    /* the author means seriously about his CRYST1 tags.     */
    if (format == CONFIG_CFG_LOADED)
        N->s_overflow_err_handler =
            NEIGHBORLIST_S_OVERFLOW_ERR_HANDLER_FOLD_INTO_PBC;
    else
        N->s_overflow_err_handler =
            NEIGHBORLIST_S_OVERFLOW_ERR_HANDLER_BOUNDING_BOX;
    N->small_cell_err_handler = small_cell_err_handler;
    for (i=0; i<ct->t; i++)
        for (j=i; j<ct->t; j++)
            for (k=0; k<rcut_patch_top; k++)
                if ( ( ( (rcut_patch[k].Zi == ct->Z[i]) &&
                         (rcut_patch[k].Zj == ct->Z[j]) ) ||
                       ( (rcut_patch[k].Zi == ct->Z[j]) &&
                         (rcut_patch[k].Zj == ct->Z[i]) ) ) )
                    NEIGHBOR_TABLE(N->rcut,ct,i,j) =
                        NEIGHBOR_TABLE(N->rcut,ct,j,i) = rcut_patch[k].rcut;
#ifdef USE_CUI
    start = cui_wtime();
#endif
    Neighborlist_Recreate (Config_Aapp_to_Alib, nl_info, ct, &tp, N);
#ifdef USE_CUI
    if (nl_seconds) *nl_seconds = cui_wtime() - start;
#else
    if (nl_seconds) *nl_seconds = 0;
#endif
    /* H[][] may have been modified in Neighborlist_Recreate() */
    M3InV (H, HI, volume);
    lengthscale = cbrt(volume);
    V3ASSIGN (0.5,0.5,0.5,tmp);
    V3mM3 (tmp, H, cm);
    geo_clear_has_evaluated_flags();
    evaluate_geo_measures(); Free(s1); Free(mass);
    return;
} /* end config_build() */
