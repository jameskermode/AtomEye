/*******************************************/
/* Threaded Atomistic Configuration Viewer */
/*                                         */
/* Fri Mar 31 2000 Ju Li <liju99@mit.edu>  */
/*******************************************/

#include "A.h"
#ifdef USE_P3D
#   include "p3dp.h"
#endif

int temporary_disable_bond = 0;


/* Allocate balls */
void Config_to_3D_Balls (double atom_r_ratio)
{
    register int i;
    AX_3D_Balls_Realloc (B, np);
    for (i=0; i<np; i++)
    {
        V3mM3 ( &(s[DIMENSION*i]), H, B->BALL[i].x );
        B->BALL[i].radius = ATOM_Radius(ct->Z[(int)tp[i]]) * atom_r_ratio;
        AX_3D_AssignRGB (B->BALL[i],
                         ATOM_Color_R(ct->Z[(int)tp[i]]),
                         ATOM_Color_G(ct->Z[(int)tp[i]]),
                         ATOM_Color_B(ct->Z[(int)tp[i]]) );
    }
    return;
} /* end Config_to_3D_Balls() */


/* Allocate bonds */
void Config_to_3D_Bonds (double bond_radius)
{
    register int i,j;
    AX_Float ds[3], DS[3];
    /* bonds from the neighbour list replace any the user defined */
    Free (CylinderAtoms);
    AX_3D_Cylinders_Realloc (C, N->idx[np]);
    for (i=0; i<np; i++)
        for (j=N->idx[i]; j<N->idx[i+1]; j++)
        {
            V3EQV ( B->BALL[i].x, C->CYLINDER[j].x0 );
            V3SUB ( &s[DIMENSION*N->list[j]], &s[DIMENSION*i], ds );
            V3IMAGE ( ds, DS );
            V3mM3 ( DS, H, C->CYLINDER[j].axis );
            AX_V3NORMALIZE ( C->CYLINDER[j].axis, C->CYLINDER[j].axis[3] );
            BONDCOLOR (i, N->list[j], j);
            if (V3NEED_IMAGE(ds))
            {
                C->CYLINDER[j].g = -1;
                C->CYLINDER[j].radius = -1;
            }
            else C->CYLINDER[j].radius = bond_radius;
        }
    return;
} /* end Config_to_3D_Bonds() */


/* Allocate arrows */
void Config_to_3D_Arrows(int arrow_idx, double scale_factor, double head_height, double head_width, double up[3], int overlay, double color[3])
{
  register int i, j, offset;
  double dx[3], head[3], head1[3], perp[3], perp2[3], sum;
  AX_3D_Lines tmp_arrows[1] = {{0}};
  tmp_arrows[0].LINE = NULL;

  if (overlay) {
    offset = arrows->n_lines;
    if (offset != 0) {
      AX_3D_Lines_Realloc(tmp_arrows, arrows->n_lines);
      for (i=0; i<arrows->n_lines; i++) {
	V3EQV(arrows->LINE[i].x0, tmp_arrows->LINE[i].x0);
	V3EQV(arrows->LINE[i].x1, tmp_arrows->LINE[i].x1);
	AX_3D_AssignRGB (tmp_arrows->LINE[i], arrows->LINE[i].r,  arrows->LINE[i].g,  arrows->LINE[i].b);
      }
    }
    AX_3D_Lines_Realloc(arrows, arrows->n_lines + 3*np);
    if (offset != 0) {
      for (i=0; i<tmp_arrows->n_lines; i++) {
	V3EQV(tmp_arrows->LINE[i].x0, arrows->LINE[i].x0);
	V3EQV(tmp_arrows->LINE[i].x1, arrows->LINE[i].x1);
	AX_3D_AssignRGB (arrows->LINE[i], tmp_arrows->LINE[i].r,  tmp_arrows->LINE[i].g,  tmp_arrows->LINE[i].b);
      }
      AX_3D_Lines_Free(tmp_arrows);
    }
  } else {
    AX_3D_Lines_Realloc(arrows, 3*np);
    offset = 0;
  }
  
  /* auto scale */
  if (scale_factor == 0.0) {
    sum = 0.0;
    for (i=0; i<np; i++) {
      dx[0] = *(CONFIG_auxiliary[arrow_idx+0]+i);
      dx[1] = *(CONFIG_auxiliary[arrow_idx+1]+i);
      dx[2] = *(CONFIG_auxiliary[arrow_idx+2]+i);

      sum += V3LENGTH(dx);
    }
    scale_factor = 1.0/(sum/np);
    printf("Config_to_3D_Arrows: average magnitude = %f, scale_factor set to %f\n", 1.0/scale_factor, scale_factor);
  }

  printf("Config_to_3D_Arrows: color = <%.3f,%.3f,%.3f>\n", color[0], color[1], color[2]);

  for (i=0; i<np; i++)
  {
    AX_3D_AssignRGB (arrows->LINE[offset+3*i],   color[0], color[1], color[2]);
    AX_3D_AssignRGB (arrows->LINE[offset+3*i+1], color[0], color[1], color[2]);
    AX_3D_AssignRGB (arrows->LINE[offset+3*i+2], color[0], color[1], color[2]);

    dx[0] = *(CONFIG_auxiliary[arrow_idx+0]+i)*scale_factor;
    dx[1] = *(CONFIG_auxiliary[arrow_idx+1]+i)*scale_factor;
    dx[2] = *(CONFIG_auxiliary[arrow_idx+2]+i)*scale_factor;

    if (V3EQZERO(dx)) {
      for (j=0; j<3; j++) {
	V3EQV(B->BALL[i].x, arrows->LINE[offset+3*i+j].x0);
	V3EQV(B->BALL[i].x, arrows->LINE[offset+3*i+j].x1);
      }
      
    } else {
      V3ADD(B->BALL[i].x, dx, head);
      V3EQV(B->BALL[i].x, arrows->LINE[offset+3*i+0].x0);
      V3EQV(head, arrows->LINE[offset+3*i+0].x1);
      V3EQV(head, arrows->LINE[offset+3*i+1].x0);
      V3EQV(head, arrows->LINE[offset+3*i+2].x0);

      V3CROSS(dx, up, perp2);

      if (V3EQZERO(perp2)) {
	V3ASSIGN(1.0, 0.0, 0.0,perp);
      } else {
	V3CROSS(dx, perp2, perp);
	V3normalize(perp);
      }
      V3mul(head_width*V3LENGTH(dx),perp,perp);
      
      V3EQV(dx, head1);
      V3mul(head_height,head1,head1);
      V3SUB(head,head1,head1);
    
      V3ADD(head1,perp,arrows->LINE[offset+3*i+1].x1);
      V3SUB(head1,perp,arrows->LINE[offset+3*i+2].x1);
    }
  }
}

/* Scale the radii that are there, so that radii set by a colour patch */
/* file (load_atom_color_from_file) keep their proportions.           */
bool change_atom_r_ratio (double atom_r_ratio_change)
{
    register int i;
    for (i=0; i<B->n_balls; i++)
        B->BALL[i].radius *= atom_r_ratio_change;
    return (TRUE);
} /* end change_atom_r_ratio() */


/* Invisibility flag of AX_3D_Cylinders is radius <= 0 */
bool change_bond_radius (double bond_radius_change)
{
    register int j;
    /* (hidden bonds have negative radii, and stay hidden) */
    for (j=0; j<C->n_cylinders; j++)
        C->CYLINDER[j].radius *= bond_radius_change;
    return (TRUE);
} /* end change_bond_radius() */


/* hook to the center of the appearing cylinder part */
void hook_to_cylinder (int k, double *hook)
{
    register int i;
    register double tmp;
    for (i=0; i<np; i++)
        if (k < N->idx[i+1]) break;
    tmp = (B->BALL[i].radius + C->CYLINDER[k].axis[3] -
           B->BALL[N->list[k]].radius) / 2.;
    V3ADDMUL (C->CYLINDER[k].x0, tmp, C->CYLINDER[k].axis, hook);
    return;
} /* end hook_to_cylinder() */


/* Reload the configuration but keeping the rendering state */
void reload_config (int iw, bool term_input_filename)
{
    register int i;
    int j, k, old_np;
    char fname[MAX_FILENAME_SIZE], oldfname[MAX_FILENAME_SIZE]; 
    V3 hook_s, tmp, dx;
    char *old_symbol=NULL;
    bool incompatible_config;
    
    strcpy(oldfname, config_fname);
    if (n[iw].anchor >= 0)
    { /* the new configuration may not even have the atom */
        V3EQV (B->BALL[n[iw].anchor].x, n[iw].hook);
        n[iw].anchor = -1;
    }
    /* hook_s[] is what is kept invariant */
    V3mM3 (n[iw].hook, HI, hook_s);
    if (term_input_filename)
    {
        xterm_get_focus(iw); clear_stdin_buffer();
        strcpy(fname,readline_gets("\nLoad configuration",config_fname));
        strcpy(config_fname,fname);
        xterm_release_focus(iw);
    }
    if (!Fexists(config_fname))
    {
        printf ("\n** %s: **\n", config_fname);
        printf ("** There is no such file! **\n");
        strcpy(config_fname, oldfname);
        return;
    }
    if (!Freadable(config_fname))
    {
        printf ("\n** %s: **\n", config_fname);
        printf ("** This file is unreadable! **\n");
        strcpy(config_fname, oldfname);
        return;
    }
    cr();

    old_np = np;
    CLONE(symbol, SYMBOL_SIZE*np, char, old_symbol);
    i = CONFIG_LOAD (config_fname, Config_Aapp_to_Alib);

    for (k=0; k<CONFIG_num_auxiliary; k++)
        if (*blank_advance(CONFIG_auxiliary_name[k])==EOS)
            sprintf(CONFIG_auxiliary_name[k], "auxiliary%d", k);
    rebind_CT (Config_Aapp_to_Alib, "", ct, &tp); cr();
    Neighborlist_Recreate_Form (Config_Aapp_to_Alib, ct, N);
    if (i == CONFIG_CFG_LOADED)
        N->s_overflow_err_handler =
            NEIGHBORLIST_S_OVERFLOW_ERR_HANDLER_FOLD_INTO_PBC;
    else
        N->s_overflow_err_handler =
            NEIGHBORLIST_S_OVERFLOW_ERR_HANDLER_BOUNDING_BOX;
    N->small_cell_err_handler = NEIGHBORLIST_SMALL_CELL_ERR_HANDLER_MULTIPLY;
    for (i=0; i<ct->t; i++)
        for (j=i; j<ct->t; j++)
            for (k=0; k<rcut_patch_top; k++)
                if ( ( ( (rcut_patch[k].Zi == ct->Z[i]) &&
                         (rcut_patch[k].Zj == ct->Z[j]) ) ||
                       ( (rcut_patch[k].Zi == ct->Z[j]) &&
                         (rcut_patch[k].Zj == ct->Z[i]) ) ) )
                    NEIGHBOR_TABLE(N->rcut,ct,i,j) =
                        NEIGHBOR_TABLE(N->rcut,ct,j,i) = rcut_patch[k].rcut;
    Neighborlist_Recreate (Config_Aapp_to_Alib, stdout, ct, &tp, N);
    V3mM3 (hook_s, H, tmp);
    V3SUB (tmp, n[iw].hook, dx);
    V3EQV (tmp, n[iw].hook);
    V3AdD (dx, AX_3D[iw].x);
    M3InV (H, HI, volume);
    lengthscale = cbrt(volume);
    V3ASSIGN (0.5,0.5,0.5,tmp);
    V3mM3 (tmp, H, cm);
    geo_clear_has_evaluated_flags();
    evaluate_geo_measures(); Free(s1); Free(mass);

    if  ( ComputeLeastSquareStrain )
    {
        if (ConfigChecksum(Config_Aapp_to_Alib) != ref->checksum)
            printf ("This configuration is not isoatomic with the imprinted "
                    "reference\n%s. Least-square strain NOT calculated.\n",
                    ref_fbasename);
        else LeastSquareStrain_Append();
    }

    incompatible_config = (np != old_np) ||
        memcmp(symbol, old_symbol, SYMBOL_SIZE*MIN(np,old_np));
    Free(old_symbol);
    
    if (incompatible_config)
        Config_to_3D_Balls (n[iw].atom_r_ratio);
    else for (i=0; i<np; i++) V3mM3 ( &(s[DIMENSION*i]), H, B->BALL[i].x );

    atom_xtal_origin (n[iw].xtal_origin);
    /* rigid thresholds stay, unless they were never set */
    for (i=0; i<CONFIG_num_auxiliary; i++)
        if ((!n[iw].auxiliary_thresholds_rigid) ||
            (n[iw].auxiliary_threshold[i][0]==n[iw].auxiliary_threshold[i][1]))
            reset_auxiliary_threshold(iw,i);
    for (i=0; i<MAX_GEO_MEASURES; i++)
        if (geolist[i].has_evaluated)
            if ((!n[iw].auxiliary_thresholds_rigid) ||
                (n[iw].auxiliary_threshold[CONFIG_MAX_AUXILIARY+i][0] ==
                 n[iw].auxiliary_threshold[CONFIG_MAX_AUXILIARY+i][1]))
                reset_auxiliary_threshold(iw,CONFIG_MAX_AUXILIARY+i);
    select_fbasename (config_fname);
    Config_to_3D_Bonds_after_load (iw);
    if ((n[iw].xtal_mode) && (n[iw].color_mode == COLOR_MODE_COORD))
        assign_coordination_color(iw);
    else if (n[iw].color_mode == COLOR_MODE_AUXILIARY)
        color_encode_auxiliary(iw);
    else if (n[iw].color_mode == COLOR_MODE_SCRATCH)
        scratch_color (iw);
    else
    {
        strcpy (AX_title[iw],fbasename);
        AXSetName (iw);
        XStoreName(AX_display[iw],xterm_win,AX_title[iw]);
        XSetIconName(AX_display[iw],xterm_win,AX_title[iw]);
        if (!temporary_disable_bond)
        {
            bond_xtal_origin_update (iw);
            bond_atom_color_update (iw);
        }
    }
    return;
} /* end reload_config() */


#define SCRIPT_LINE_SIZE  512
#define SCRIPT_LINE_CHAR (SCRIPT_LINE_SIZE-1)
/* Use script to produce jpeg frames */
void script_animate (int iw)
{
    char buf[SCRIPT_LINE_SIZE],output[SCRIPT_LINE_SIZE],*ptr;
    int i,hascontent,quality,frames;
    FILE *fp;
    glob_t globbuf;
    
    strcpy(buf, "scr_anim");
    if (!(fp=ropen(buf)))
    {
        printf ("\nAnimation script \"%s\" does not exist,\n", buf);
        xterm_get_focus(iw); clear_stdin_buffer();
        if (!strcasecmp("y", readline_gets
                        ("Do you want a default one created (y/n)?","y")))
        {
            numerically_sorted_glob (config_fname, &globbuf);
            fp=wopen(buf);
            fprintf (fp, "%d\n", AX_JPG_DEF_QUALITY);
            for (i=0; i<globbuf.gl_pathc; i++)
                fprintf (fp, "%s Jpg/%05d.jpg\n", globbuf.gl_pathv[i], i);
            globfree (&globbuf);
            fclose(fp);
            fp = ropen(buf);
        }
        else
        {
            xterm_release_focus(iw);
            return;
        }
    }
    if (!(ptr=fgets(buf,SCRIPT_LINE_SIZE,fp)))
    {
        printf ("\nThere is nothing in animation script \"%s\".\n", buf);
        fclose (fp);
        return;
    }
    for (hascontent=i=0; (buf[i]!=EOS) &&
             (ISDIGIT(buf[i]) || ISBLANK(buf[i]) || (buf[i]=='\n')); i++)
        if (ISALNUM(buf[i])) hascontent=1;
    if (!hascontent)
    {
        printf ("\nThere is no content in animation script \"%s\".\n", buf);
        fclose (fp);
        return;
    }
    if (buf[i] == EOS)
    {
        sscanf (buf, "%d", &quality);
        if ((quality<0) || (quality>100))
        {
            printf ("\nquality = %d is out of valid range ([0,100]).\n",
                    quality);
            return;
        }
        else printf ("\nquality = %d\n", quality);
        ptr = fgets(buf,SCRIPT_LINE_SIZE,fp);
    }
    else quality = AX_JPG_DEF_QUALITY;
    frames = 0;
    /* If bonds are not on now, there is no need to refresh */
    temporary_disable_bond = !n[iw].bond_mode;
    /* cylinder data structure during the rendering.        */
    while (ptr)
    {
        buf[SCRIPT_LINE_CHAR] = EOS;
        sscanf (buf, "%s %s", config_fname, output);
        reload_config (iw, FALSE);
        paint_scene(iw);
        AX_dump(iw); AX_show(iw);
        if (str_caseend_with(output,".png"))
            AX_save_pixmap_as_png
                (iw,AX_JPG_QUALITY_TO_PNG_LEVEL(quality),output);
        else if (str_caseend_with(output,".eps"))
            AX_save_pixmap_as_eps(iw,quality,output);
        else AX_save_pixmap_as_jpg(iw,quality,output);
        frames++;
        ptr = fgets(buf,SCRIPT_LINE_SIZE,fp);
    }
    fclose(fp);
    printf ("%d frames saved.\n\n", frames);
    if (temporary_disable_bond)
    {
        if (!USER_BONDS) Config_to_3D_Bonds (n[iw].bond_radius);
        if (n[iw].bond_mode)
        {
            bond_xtal_origin_update (iw);
            bond_atom_color_update(iw);
        }
        else
        {
            n[iw].bond_xtal_origin_need_update = TRUE;
            n[iw].bond_atom_color_need_update = TRUE;
        }
        temporary_disable_bond = 0;
    }
    return;
} /* end script_animate() */
#undef SCRIPT_LINE_CHAR
#undef SCRIPT_LINE_SIZE


bool set_glob_advance (int iw)
{
    char danswer[TERMSIZE];
    xterm_get_focus(iw); clear_stdin_buffer();
    sprintf (danswer, "%d", n[iw].glob_advance);
    sscanf(readline_gets("\nFilelist step advance",danswer),
           "%d", &(n[iw].glob_advance));
    xterm_release_focus(iw);
    n[iw].glob_advance = ABS(n[iw].glob_advance);
    return (FALSE);
} /* set_glob_advance() */


bool config_advance (int iw, int how_much)
{
    char oldfname[MAX_FILENAME_SIZE];
    strcpy (oldfname, config_fname);
    Numerically_sorted_glob_advance (config_fname, how_much);
    if (!Fexists(config_fname))
    {
        printf ("\n** %s: **\n", config_fname);
        printf ("** There is no such file! **\n");
        strcpy (config_fname, oldfname);
        return (FALSE);
    }
    if (!Freadable(config_fname))
    {
        printf ("\n** %s: **\n", config_fname);
        printf ("** This file is unreadable! **\n");
        strcpy (config_fname, oldfname);
        return (FALSE);
    }
    reload_config (iw, FALSE);
    return (TRUE);
} /* end config_advance() */


bool config_advance_first (int iw)
{
    char oldfname[MAX_FILENAME_SIZE];
    strcpy (oldfname, config_fname);
    Numerically_sorted_glob_first (config_fname);
    if (!Fexists(config_fname))
    {
        printf ("\n** %s: **\n", config_fname);
        printf ("** There is no such file! **\n");
        strcpy (config_fname, oldfname);
        return (FALSE);
    }
    if (!Freadable(config_fname))
    {
        printf ("\n** %s: **\n", config_fname);
        printf ("** This file is unreadable! **\n");
        strcpy (config_fname, oldfname);
        return (FALSE);
    }
    reload_config (iw, FALSE);
    return (TRUE);
} /* end config_advance_first() */


bool config_advance_last (int iw)
{
    char oldfname[MAX_FILENAME_SIZE];
    strcpy (oldfname, config_fname);
    Numerically_sorted_glob_last (config_fname);
    if (!Fexists(config_fname))
    {
        printf ("\n** %s: **\n", config_fname);
        printf ("** There is no such file! **\n");
        strcpy (config_fname, oldfname);
        return (FALSE);
    }
    if (!Freadable(config_fname))
    {
        printf ("\n** %s: **\n", config_fname);
        printf ("** This file is unreadable! **\n");
        strcpy (config_fname, oldfname);
        return (FALSE);
    }
    reload_config (iw, FALSE);
    return (TRUE);
} /* end config_advance_last() */


#define COLOR_LINESIZE 1024
/* Load color/radii file for atoms */
bool load_atom_color_from_file (int iw, char *fname)
{
    char buf[COLOR_LINESIZE];
    FILE *fp;
    int i, j, k, m, items, len=0, indexed=0;
    double c[4];
    AX_Float ds[3], DS[3];

    if (!Freadable(fname))
    {
        printf ("\n** %s: **\n", fname);
        printf ("** This file is unreadable! **\n");
        return (FALSE);
    }
    else printf ("\nReading user-defined color patch from \"%s\".\n\n", fname);
    
    fp = ROpen(fname);
    m = j = 0;
    while (fgets(buf,COLOR_LINESIZE,fp))
    {
        /* without the line ending, which is not a blank */
        buf[strcspn(buf, "\r\n")] = EOS;
        items = nonblankcount(buf);
        if (items == 0) continue;
        if ( (items == 1) || (items == 3) || (items == 4) || (items == 5) )
        {
            if (m >= np)
            {
                printf ("\n**atoms overflow: %s **\n", fname);
                continue;
            }
            if (items == 1)
            {
                if (sscanf (buf, "%lf", c+3) != 1) goto unreadable;
                c[0] = B->BALL[m].r;
                c[1] = B->BALL[m].g;
                c[2] = B->BALL[m].b;
            }
            else if (items == 3)
            {
                if (sscanf (buf, "%lf %lf %lf", c, c+1, c+2) != 3)
                    goto unreadable;
                c[3] = B->BALL[m].radius / n[iw].atom_r_ratio;
            }
            else if (items == 4)
            {
                if (sscanf (buf, "%lf %lf %lf %lf", c, c+1, c+2, c+3) != 4)
                    goto unreadable;
            }
            else if (items == 5)
            {
                if (sscanf (buf, "%d %lf %lf %lf %lf",
                            &k, c, c+1, c+2, c+3) != 5) goto unreadable;
                indexed = 1;
                if ( OUW(k,np) )
                {
                    printf ("The line %s\n"
                            "contains atom index out of range (0, %d)\n",
                            buf, np-1);
                    continue;
                }
                m = k;
            }
            if (c[0]>1) c[0]/=255;
            if (c[1]>1) c[1]/=255;
            if (c[2]>1) c[2]/=255;
            AX_3D_AssignRGB (B->BALL[m], c[0], c[1], c[2]);
            B->BALL[m].radius = c[3] * n[iw].atom_r_ratio;
            if ((items == 1) || (items == 3) || (items == 4)) m++;
        }
        else if (items == 6)
        {
            if (sscanf (buf, "%d %d %lf %lf %lf %lf",
                        &i, &k, c, c+1, c+2, c+3) != 6) goto unreadable;
            if ( OUW(i,np) || OUW(k,np) )
            {
                printf ("The line %s\n"
                        "contains atom index out of range (0, %d)\n",
                        buf, np-1);
                continue;
            }
            if (c[0]>1) c[0]/=255;
            if (c[1]>1) c[1]/=255;
            if (c[2]>1) c[2]/=255;
            if (j >= len)
            {
                if (len==0) len = 1024;
                else len *= 2;
                AX_3D_Cylinders_Realloc (C, len);
                REALLOC(load_atom_color_from_file, CylinderAtoms, 2*len, int);
            }
            V3EQV ( B->BALL[i].x, C->CYLINDER[j].x0 );
            V3SUB ( &s[DIMENSION*k], &s[DIMENSION*i], ds );
            V3IMAGE ( ds, DS );
            V3mM3 ( DS, H, C->CYLINDER[j].axis );
            AX_V3NORMALIZE ( C->CYLINDER[j].axis, C->CYLINDER[j].axis[3] );
            AX_3D_AssignRGB( C->CYLINDER[j], c[0], c[1], c[2] );
            if (V3NEED_IMAGE(ds))
            {
                C->CYLINDER[j].g = -c[1];
                C->CYLINDER[j].radius = -c[3];
            }
            else C->CYLINDER[j].radius = c[3];
            CylinderAtoms[2*j]   = i;
            CylinderAtoms[2*j+1] = k;
            j++;
        }
        else
        {
            printf ("\n**number of items (%d) must be 1,3,4,5 or 6 **\n",
                    items);
            continue;
        }
        continue;
      unreadable:
        printf ("The line %s\nis not numbers.\n", buf);
    }

    fclose (fp);

    if (j>0)
    {
        n[iw].bond_mode = BOND_MODE_USER;
        AX_3D_Cylinders_Realloc (C, j);
        REALLOC(load_atom_color_from_file, CylinderAtoms, 2*j, int);
        bzero ((void *)(coordination), np*sizeof(short));
        for (j=0; j<C->n_cylinders; j++)
        {
            coordination[CylinderAtoms[2*j]]++;
            coordination[CylinderAtoms[2*j+1]]++;
        }
        geo_clear_has_evaluated_flags();
    }
    else if (USER_BONDS)
    { /* a patch without bonds: back to those of the neighbour list */
        if (n[iw].bond_mode) n[iw].bond_mode = BOND_MODE_AUTO;
        Config_to_3D_Bonds (n[iw].bond_radius);
        bond_xtal_origin_update (iw);
    }

    /* Rows for the first m atoms only, with m a factor of the number */
    /* of atoms: repeat them (not if atoms were given by index).      */
    if ( (m > 0) && (np > m) && !indexed )
        if ( ISFACTOR (m, np) )
        { /* make a bold guess */
            for (j=m; j<np; j++)
            {
                k = j % m;
                AX_3D_AssignRGB (B->BALL[j], B->BALL[k].r,
                                 B->BALL[k].g, B->BALL[k].b);
                B->BALL[j].radius = B->BALL[k].radius;
            }
            if (n[iw].bond_mode == BOND_MODE_USER)
            {
                len = C->n_cylinders;
                for (j=0; j<len; j++)
                    if ( (CylinderAtoms[2*j]   >= m) ||
                         (CylinderAtoms[2*j+1] >= m) ) goto outofbounds;
                AX_3D_Cylinders_Realloc (C, len*(np/m));
                REALLOC(load_atom_color_from_file,
                        CylinderAtoms, 2*len*(np/m), int);
                for (j=len; j<C->n_cylinders; j++)
                {
                    i = CylinderAtoms[2*(j%len)]   + (j/len)*m;
                    k = CylinderAtoms[2*(j%len)+1] + (j/len)*m;
                    CylinderAtoms[2*j]   = i;
                    CylinderAtoms[2*j+1] = k;
                    coordination[i]++;
                    coordination[k]++;
                    V3EQV ( B->BALL[i].x, C->CYLINDER[j].x0 );
                    V3SUB ( &s[DIMENSION*k], &s[DIMENSION*i], ds );
                    V3IMAGE ( ds, DS );
                    V3mM3 ( DS, H, C->CYLINDER[j].axis );
                    AX_V3NORMALIZE ( C->CYLINDER[j].axis,
                                     C->CYLINDER[j].axis[3] );
                    c[0] = C->CYLINDER[j%len].r;
                    /* (negative when the original crosses the cell) */
                    c[1] = fabs(C->CYLINDER[j%len].g);
                    c[2] = C->CYLINDER[j%len].b;
                    c[3] = fabs(C->CYLINDER[j%len].radius);
                    AX_3D_AssignRGB( C->CYLINDER[j], c[0], c[1], c[2] );
                    if (V3NEED_IMAGE(ds))
                    {
                        C->CYLINDER[j].g = -c[1];
                        C->CYLINDER[j].radius = -c[3];
                    }
                    else C->CYLINDER[j].radius = c[3];
                }
            }
        }
  outofbounds: /* found bonds outside of small set */

    if (USER_BONDS) bond_xtal_origin_update (iw);
    else bond_atom_color_update (iw);
    return (TRUE);

} /* end load_atom_color_from_file() */


/* The atoms have moved: point the user's bonds at them again. Returns */
/* FALSE if the bonds no longer fit the configuration.                 */
static bool user_bonds_refresh (void)
{
    int i, j, k;
    AX_Float ds[3], DS[3];
    for (k=0; k<C->n_cylinders; k++)
        if ( OUW(CylinderAtoms[2*k],np) || OUW(CylinderAtoms[2*k+1],np) )
            return (FALSE);
    for (k=0; k<C->n_cylinders; k++)
    {
        i = CylinderAtoms[2*k];
        j = CylinderAtoms[2*k+1];
        V3EQV ( B->BALL[i].x, C->CYLINDER[k].x0 );
        V3SUB ( &s[DIMENSION*j], &s[DIMENSION*i], ds );
        V3IMAGE ( ds, DS );
        V3mM3 ( DS, H, C->CYLINDER[k].axis );
        AX_V3NORMALIZE ( C->CYLINDER[k].axis, C->CYLINDER[k].axis[3] );
    }
    return (TRUE);
} /* end user_bonds_refresh() */


void Config_to_3D_Bonds_after_load (int iw)
{
    char fname[MAX_FILENAME_SIZE], *p;
    if (USER_BONDS && !user_bonds_refresh())
    {
        Free (CylinderAtoms);
        if (n[iw].bond_mode) n[iw].bond_mode = BOND_MODE_AUTO;
    }
    if (!USER_BONDS && !temporary_disable_bond)
        Config_to_3D_Bonds (n[iw].bond_radius);
    /* a colour patch named after the configuration is applied to it */
    /* ("traj.xyz:3" and every other frame of it: "traj.usr") */
    snprintf (fname, sizeof(fname)-4, "%s", fbasename);
    if ((p = Config_extxyz_frame_separator(fname))) *p = EOS;
    if ((p = Config_extxyz_name_end(fname)) && (*p == EOS))
        *strrchr(fname, '.') = EOS;
    strcat (fname, ".usr");
    if (Fexists(fname) && !temporary_disable_bond)
        load_atom_color_from_file (iw, fname);
    else if (USER_BONDS) bond_xtal_origin_update (iw);
    return;
} /* end Config_to_3D_Bonds_after_load() */


/* Load color/radii for atoms */
bool load_atom_color (int iw)
{
    char fname[MAX_FILENAME_SIZE], buf[COLOR_LINESIZE];
    xterm_get_focus(iw); clear_stdin_buffer();
    sprintf (buf, "%s.usr", fbasename);
    strcpy(fname,readline_gets("\nLoad color properties from",buf));
    xterm_release_focus(iw);
    return( load_atom_color_from_file (iw, fname) );
} /* end load_atom_color() */
#undef COLOR_LINESIZE
