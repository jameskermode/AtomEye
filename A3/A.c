/*******************************************/
/* Threaded Atomistic Configuration Viewer */
/*                                         */
/* Fri Mar 31 2000 Ju Li <liju99@mit.edu>  */
/*******************************************/

#ifdef _OPENMP
#include <omp.h>
#endif
#include "A.h"
#include "Icon/icon.c"
#ifdef USE_CUI
#   include "cui.h"
#endif
#ifdef USE_P3D
#   include "p3dp.h"
#endif

#ifdef ATOMEYE_LIB
#include "atomeyelib.h"
#endif

/* the configuration on show: see Frame in A.h */
static Frame frame_shown = {0};
Frame *frame = &frame_shown;
bool guess_to_be_PBC;
/* from this application */
char fbasename[MAX_FILENAME_SIZE];
char config_fname[MAX_FILENAME_SIZE];
const double gearbox[10]={0.15,0.001,0.002,0.005,0.01,0.02,0.05,0.1,0.2,0.5};
Navigator n[AX_MAXWIN]={{{0}}};
char xterm_identifier[XTERM_IDENTIFIER_SIZE];
Window xterm_win;
Atom_coordination_color CoordColor[ATOM_COORDINATION_MAX+1];
struct Mendeleyev Dmitri[MENDELEYEV_MAX+1];

#ifdef ATOMEYE_LIB
pthread_mutex_t global_lock = PTHREAD_MUTEX_INITIALIZER;
#endif

/* The viewer's lock. Every window is a thread, and they all show the  */
/* one configuration and share the command interpreter, so a window's  */
/* thread holds this lock whenever it is doing anything: it gives the  */
/* lock up only to wait (for a window event, for a command, for a      */
/* timeout) and when it ends. Turns are taken in order of asking, so a */
/* window working through a script cannot keep the others out.         */
#ifdef AX_BACKEND_WASM
/* one thread, and the page calls in from outside the event loop */
void viewer_lock (void) {}
void viewer_unlock (void) {}
void viewer_window_starting (void) {}
void viewer_window_started (void) {}
void viewer_window_wait (void) {}
#else
static pthread_mutex_t viewer_mutex = PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t viewer_cond = PTHREAD_COND_INITIALIZER;
static unsigned long viewer_next = 0, viewer_serving = 0;
static int viewer_starting = 0;

static void viewer_take_turn (void)
{ /* viewer_mutex is held */
    unsigned long mine = viewer_next++;
    while (mine != viewer_serving)
        pthread_cond_wait (&viewer_cond, &viewer_mutex);
} /* end viewer_take_turn() */

void viewer_lock (void)
{
    pthread_mutex_lock (&viewer_mutex);
    viewer_take_turn();
    pthread_mutex_unlock (&viewer_mutex);
} /* end viewer_lock() */

void viewer_unlock (void)
{
    pthread_mutex_lock (&viewer_mutex);
    viewer_serving++;
    pthread_cond_broadcast (&viewer_cond);
    pthread_mutex_unlock (&viewer_mutex);
} /* end viewer_unlock() */

/* A window's thread, holding the lock, is about to start another */
void viewer_window_starting (void)
{
    pthread_mutex_lock (&viewer_mutex);
    viewer_starting++;
    pthread_mutex_unlock (&viewer_mutex);
} /* end viewer_window_starting() */

/* The new window's thread: its window is set up, or could not be */
void viewer_window_started (void)
{
    pthread_mutex_lock (&viewer_mutex);
    if (viewer_starting > 0) viewer_starting--;
    pthread_cond_broadcast (&viewer_cond);
    pthread_mutex_unlock (&viewer_mutex);
} /* end viewer_window_started() */

/* The thread that started a window gives the lock up until that  */
/* window is set up, so that the next command finds it there.     */
void viewer_window_wait (void)
{
    pthread_mutex_lock (&viewer_mutex);
    viewer_serving++;
    pthread_cond_broadcast (&viewer_cond);
    while (viewer_starting > 0)
        pthread_cond_wait (&viewer_cond, &viewer_mutex);
    viewer_take_turn();
    pthread_mutex_unlock (&viewer_mutex);
} /* end viewer_window_wait() */
#endif

/* The thread of a window that has just been closed ends */
void viewer_thread_exit (void)
{
    viewer_unlock();
    pthread_exit ((void *)NULL);
} /* end viewer_thread_exit() */

/* Render scene to shared memory pixmap */
/* A draft while the view is dragged: of a large configuration nearly */
/* all atoms are behind others, yet each takes its time in every      */
/* picture (of a million in a cube, a hundredth can be seen). So a    */
/* picture that follows a movement of the pointer is drawn from the   */
/* atoms known to be seen from somewhere only: those of the whole     */
/* pictures since the last change that was not such a movement, and   */
/* those seen from five other sides, looked at once when a drag       */
/* begins if they have not been by then (they are when there is       */
/* nothing else to do: draft_due()). The whole picture is drawn again */
/* when the button is let go (gui_treatevent() of cui.c), and when    */
/* the view has rested for a moment in the middle of a drag. The wheel and the commands that turn, shift and advance */
/* the view (the keys for them too) give drafts as well, and the      */
/* whole picture once the view has rested (draft_due()). "draft off"  */
/* has every picture whole.                                           */
#define DRAFT_MIN_BALLS 20000
#define DRAFT_SIDES 5
int draft_on[AX_MAXWIN] = {[0 ... AX_MAXWIN-1] = 1};
int draft_moving[AX_MAXWIN], draft_keep[AX_MAXWIN], draft_shown[AX_MAXWIN];
static struct
{
    AX_3D_Balls *B;
    int n_balls, count, seeded, *list;
    unsigned char *known;
    double drawn;   /* when a picture was last drawn, of either kind */
    int looked;     /* the z-buffer is of a look from another side */
} draft_seen[AX_MAXWIN];

/* nothing is known to be seen any more */
static void draft_forget (int iw, AX_3D_Balls *B)
{
    if (draft_seen[iw].n_balls != B->n_balls)
    {
        draft_seen[iw].list = (int *) realloc
            (draft_seen[iw].list, B->n_balls * sizeof(int));
        draft_seen[iw].known = (unsigned char *) realloc
            (draft_seen[iw].known, B->n_balls);
    }
    memset (draft_seen[iw].known, 0, B->n_balls);
    draft_seen[iw].B = B;
    draft_seen[iw].n_balls = B->n_balls;
    draft_seen[iw].count = draft_seen[iw].seeded = 0;
    return;
} /* end draft_forget() */

/* those of which something has just got into the z-buffer are */
static void draft_add (int iw, AX_3D_Balls *B)
{
    int k, i;
    for (k=0; k<B->n_shown; k++)
        if (!draft_seen[iw].known[i = B->idx[k]])
        {
            draft_seen[iw].known[i] = 1;
            draft_seen[iw].list[draft_seen[iw].count++] = i;
        }
    return;
} /* end draft_add() */

/* A draft has been on show for a while with nothing moving: time for */
/* the whole picture (the wheel and the keys have no button to let go) */
#define DRAFT_REST 0.3
static void draft_look_around (int iw, AX_3D_Balls *B);
int draft_due (int iw)
{
#ifdef USE_CUI
    if (draft_shown[iw])
    {
        if (cui_wtime() - draft_seen[iw].drawn > DRAFT_REST)
        {
            draft_keep[iw] = 1;
            return (1);
        }
    }
    /* Nothing to do, and a whole picture on show of a configuration  */
    /* that drafts are drawn of: the looks from the other sides, one  */
    /* at a time, so that they are done before a drag begins and need */
    /* not hold up its first pictures. (Not as a library: what is     */
    /* seen can be asked for there from another thread.)              */
#ifndef ATOMEYE_LIB
    else if (draft_on[iw] && draft_seen[iw].list && frame && frame->B &&
             (draft_seen[iw].B == frame->B) &&
             (draft_seen[iw].n_balls == frame->B->n_balls) &&
             (frame->B->n_balls >= DRAFT_MIN_BALLS) &&
             (draft_seen[iw].seeded < DRAFT_SIDES) &&
             (cui_wtime() - draft_seen[iw].drawn > DRAFT_REST))
    {
        draft_look_around (iw, frame->B);
        draft_seen[iw].looked = 1;
    }
#endif
#endif
    return (0);
} /* end draft_due() */


/* A look from another side has left the z-buffer, and where each atom */
/* is in the picture, as seen from there: before an atom or a bond is  */
/* picked by where it is on the screen, they are made those of the     */
/* picture on show again, by drawing it.                               */
void draft_restore (int iw)
{
    if (!draft_seen[iw].looked) return;
    draft_keep[iw] = 1;
    paint_scene (iw);
    return;
} /* end draft_restore() */

void paint_scene (int iw);
/* What is seen from another side, without drawing it: from the two */
/* sides, above, below and behind in turn, one with each picture of */
/* a drag until all five have been looked from, so that no picture  */
/* waits for more than one.                                         */
static void draft_look_around (int iw, AX_3D_Balls *B)
{
    static const struct { int axis; double angle; } side[DRAFT_SIDES] =
        { {1,PI/2}, {1,-PI/2}, {0,PI/2}, {0,-PI/2}, {1,PI} };
    double x[3], V[3][3];
    V3EQV (AX_3D[iw].x, x);
    M3EQV (AX_3D[iw].V, V);
    axis_rotate (iw, side[draft_seen[iw].seeded].axis,
                 side[draft_seen[iw].seeded].angle);
    AX_clearzmap (iw);
    AX_3D_Balls_Zdet (iw, B);
    AX_3D_Balls_Zpaper (iw, B);
    draft_add (iw, B);
    V3EQV (x, AX_3D[iw].x);
    M3EQV (V, AX_3D[iw].V);
    AX_clearzmap (iw);
    draft_seen[iw].seeded++;
    return;
} /* end draft_look_around() */

void paint_scene (int iw)
{
  int i,j;
    int rough = 0, drafting = 0;
    AX_Carrier bgcarrier;
    AX_Float HH[3][3],cr,cg,cb,ff,fr,fg,fb;
    AX_3D_Define_PW(L);  /* wireframe */
    AX_Float dx[3];
    double ddx[3];

    bgcarrier = AX_Colorcarrier
        ( n[iw].bgcolor[0], n[iw].bgcolor[1], n[iw].bgcolor[2] );
    AX_bg (iw, bgcarrier);
    AX_clearzmap (iw);
    if (n[iw].bond_mode) bonds_ensure (iw);
#ifdef USE_CUI
    if (draft_on[iw] && (frame->B->n_balls >= DRAFT_MIN_BALLS))
    {
        drafting = 1;
        if (!(draft_moving[iw] || draft_keep[iw]) ||
            (draft_seen[iw].B != frame->B) ||
            (draft_seen[iw].n_balls != frame->B->n_balls))
            draft_forget (iw, frame->B);
        if (draft_moving[iw] && (draft_seen[iw].seeded < DRAFT_SIDES))
            draft_look_around (iw, frame->B);
        rough = draft_moving[iw] && draft_seen[iw].count;
    }
#endif
    draft_moving[iw] = draft_keep[iw] = 0;
    draft_shown[iw] = rough;
    if (rough)
        AX_3D_Balls_Zdet_of (iw, frame->B, draft_seen[iw].list,
                             draft_seen[iw].count);
    else AX_3D_Balls_Zdet (iw, frame->B);
    /* the atoms go into the z-buffer first, so that the bonds behind */
    /* them can be told from it and left out early                    */
    AX_3D_Balls_Zpaper (iw, frame->B);
    if (drafting && !rough) draft_add (iw, frame->B);
    if (n[iw].bond_mode) AX_3D_Cylinders_Zdet (iw, frame->C);
    if (n[iw].bond_mode) AX_3D_Cylinders_Zpaper (iw, frame->C);
    AX_3D_Balls_ZBprint (iw, frame->B);
    if (n[iw].bond_mode) AX_3D_Cylinders_ZBprint (iw, frame->C);
    AX_3D_Balls_ZAprint (iw, frame->B);
    if (n[iw].bond_mode) AX_3D_Cylinders_ZAprint (iw, frame->C);
    if (n[iw].wireframe_mode != WIREFRAME_MODE_NONE)
    {
        M3EQV(frame->H,HH);
        cr = 1-n[iw].bgcolor[0];
        cg = 1-n[iw].bgcolor[1];
        cb = 1-n[iw].bgcolor[2];
        for (j=0; j<AX_3D_MAX_FILTER_PLANE; j++)
            if (V3NEZERO(AX_3D[iw].fp[j].dx) &&
                (n[iw].fp[j].wireframe_mode < FILTER_PLANE_WIREFRAME_GRADES))
            {
                ff = ((AX_Float)n[iw].fp[j].wireframe_mode) /
                    FILTER_PLANE_WIREFRAME_GRADES;
                fr = ff * n[iw].bgcolor[0] + (1-ff) * cr;
                fg = ff * n[iw].bgcolor[1] + (1-ff) * cg;
                fb = ff * n[iw].bgcolor[2] + (1-ff) * cb;
                AX_3D_Lines_Zprint
                    (iw, plane_wireframe
                     (AX_3D[iw].fp[j].dx, AX_3D[iw].fp[j].d0, fr,fg,fb));
            }
        AX_3D_PW_Assign (0,0,0, HH, cr, cg, cb, L);
        if (n[iw].wireframe_mode == WIREFRAME_MODE_RGB)
        {
            AX_3D_AssignRGB (L->LINE[0],  1,.35,.35);
            AX_3D_AssignRGB (L->LINE[3],  .35,1,.35);
            AX_3D_AssignRGB (L->LINE[8],  .45,.45,1);
            AX_3D_AssignRGB (L->LINE[1],  .35,1,.35);
            AX_3D_AssignRGB (L->LINE[2],  1,.35,.35);
            AX_3D_AssignRGB (L->LINE[4],  1,.35,.35);
            AX_3D_AssignRGB (L->LINE[5],  .35,1,.35);
            AX_3D_AssignRGB (L->LINE[6],  1,.35,.35);
            AX_3D_AssignRGB (L->LINE[7],  .35,1,.35);
            AX_3D_AssignRGB (L->LINE[9],  .45,.45,1);
            AX_3D_AssignRGB (L->LINE[10], .45,.45,1);
            AX_3D_AssignRGB (L->LINE[11], .45,.45,1);
        }
        else if (n[iw].wireframe_mode == WIREFRAME_MODE_RGBO)
        {
            AX_3D_AssignRGB (L->LINE[0],  1,.35,.35);
            AX_3D_AssignRGB (L->LINE[3],  .35,1,.35);
            AX_3D_AssignRGB (L->LINE[8],  .45,.45,1);
            AX_3D_AssignRGB (L->LINE[1],  -1,1,1);
            AX_3D_AssignRGB (L->LINE[2],  -1,1,1);
            AX_3D_AssignRGB (L->LINE[4],  -1,1,1);
            AX_3D_AssignRGB (L->LINE[5],  -1,1,1);
            AX_3D_AssignRGB (L->LINE[6],  -1,1,1);
            AX_3D_AssignRGB (L->LINE[7],  -1,1,1);
            AX_3D_AssignRGB (L->LINE[9],  -1,1,1);
            AX_3D_AssignRGB (L->LINE[10], -1,1,1);
            AX_3D_AssignRGB (L->LINE[11], -1,1,1);
        }
        else if (n[iw].wireframe_mode == WIREFRAME_MODE_RGBK)
        {
            AX_3D_AssignRGB (L->LINE[0],  1,.35,.35);
            AX_3D_AssignRGB (L->LINE[3],  .35,1,.35);
            AX_3D_AssignRGB (L->LINE[8],  .45,.45,1);
        }
        AX_3D_Lines_Zprint(iw, L);
    }
    if (n[iw].arrow_mode && frame->arrows->n_lines != 0) {
      AX_3D_Lines_Zprint(iw, frame->arrows);
    }
#ifdef USE_P3D
    p3dp_zmap_reduce(iw);
#endif
#ifdef USE_CUI
    if (drafting) draft_seen[iw].drawn = cui_wtime();
#endif
    draft_seen[iw].looked = 0;
    return;
} /* end paint_scene() */


/* Manager of key/mouse events */
bool treatevent (int iw)
{
    int i=0;
    double thickness[DIMENSION];
    bool pointer_in_window;
    AXSize newsize;
    pthread_t tid;
    static int WindowUnMapped[AX_MAXWIN] = {0};
    KeySym keysym;
    pointer_in_window = AXQueryPointer(iw);
    switch (AX_event[iw].type)
    {
        case UnmapNotify:
            for (i=0; i<AX_MAXWIN; i++)
                if ((AX_cid[i]!=0) && (i!=iw) && (!WindowUnMapped[i])) break;
            if (i == AX_MAXWIN)
                XIconifyWindow(AX_display[iw], xterm_win, AX_screen[iw]);
            WindowUnMapped[iw] = 1;
            return (FALSE);
        case MapNotify:
            XMapWindow(AX_display[iw], xterm_win);
            AXRaiseWindow(iw);
            WindowUnMapped[iw] = 0;
            return (FALSE);
        case KeyPress:
            if (!pointer_in_window) return (FALSE);
            switch ( (keysym=AXKeysym0(iw)) )
            {
                case XK_F1:
                case XK_h:
                    if ( AXLOCK(iw) || AXMETA(iw) )
                    { /* central symmetry parameter */
                        treat_numeral_event(iw,10+keysym-XK_a);
                        n[iw].auxiliary_threshold
                            [n[iw].auxiliary_idx][0] = 0.00376;
                        n[iw].auxiliary_thresholds_rigid = 1;
                        color_encode_auxiliary(iw);
                        return(TRUE);
                    }
                    else if ( AXSHFT(iw) )
                        return(change_central_symm_neighbormax(iw));
                    return(print_help(iw));
                case XK_F2:
                    if (AXLOCK(iw) || AXMETA(iw) || AXCTRL(iw))
                    {
                        scratch_free (iw);
                        return (FALSE);
                    }
                    else return(rescratch(iw));
                case XK_F3:
                    n[iw].color_mode = COLOR_MODE_SCRATCH;
                    return(scratch_color(iw));
                case XK_F4:
                case XK_n:
                    n[iw].mitosis = -1;
                    viewer_window_starting();
                    pthread_create (&tid, NULL, (void *(*)(void *))
                                    thread_start, (void *)(&(n[iw].mitosis)));
                    /* nobody waits for a window's thread to end */
                    pthread_detach (tid);
                    viewer_window_wait();
                    return (FALSE);
                case XK_F5:
                case XK_p:
                    if ( AXSHFT(iw) )
                    {
                        i = n[iw].just_activated_fp;
                        if (V3NEZERO(AX_3D[iw].fp[i].dx))
                        {
                            AX_3D[iw].fp[i].d0 = -AX_3D[iw].fp[i].d0;
                            V3NeG ( AX_3D[iw].fp[i].dx );
                            return (TRUE);
                        }
                        return (FALSE);
                    }
                    else return(capture_png(iw));
                case XK_F6:
                case XK_j:
                    return(capture_jpg(iw));
                case XK_F7:
                    return(capture_eps(iw));
                case XK_F8:
                    return(find_atom(iw));
                case XK_minus:
                    if ( ( AXLOCK(iw) || AXMETA(iw) ) &&
                         ( n[iw].color_mode == COLOR_MODE_AUXILIARY ) )
                    {
                        n[iw].auxiliary_cmap =
                            (n[iw].auxiliary_cmap + AX_MAX_CMAP - 1) %
                            AX_MAX_CMAP;
                        return(color_encode_auxiliary(iw));
                    }
                    else return(treat_numeral_event(iw,6));
                    /* French keyboard: see Notes/0001.txt */
                    break;
                case XK_equal:
                    if ( ( AXLOCK(iw) || AXMETA(iw) ) &&
                         ( n[iw].color_mode == COLOR_MODE_AUXILIARY ) )
                    {
                        n[iw].auxiliary_cmap = (n[iw].auxiliary_cmap + 1) %
                            AX_MAX_CMAP;
                        return(color_encode_auxiliary(iw));
                    }
                    break;
                case XK_F9:
                    reload_config(iw,TRUE);
                    return(TRUE);
                case XK_F10:
                    reload_config(iw,FALSE);
                    return(TRUE);
                case XK_F11:
                    return (load_auxiliary_from_file(iw));
                case XK_F12:
                    if (AXCTRL(iw)) return (set_glob_advance(iw));
                    else return (load_atom_color(iw));
                case XK_Tab:
                    if (n[iw].parallel_projection)
                        return(parallel_to_perspective(iw));
                    else return(perspective_to_parallel(iw));
                case XK_g:
                    if ( AXLOCK(iw) || AXMETA(iw) )
                        return(treat_numeral_event(iw,10+keysym-XK_a));
                    else if ( AXSHFT(iw) )
                        return(change_shear_strain_subtract_mean(iw));
                    return(observer_goto(iw));
                case XK_w:
                    n[iw].anchor = -1;
                    V3EQV(frame->cm, n[iw].hook);
                    return(look_at_the_anchor(iw));
                case XK_Escape:
                    if  ( (!ComputeLeastSquareStrain) ||
                          (strcmp(ref_fbasename, fbasename)!=0) )
                    {
                        ComputeLeastSquareStrain = 1;
                        strcpy (ref_fbasename, fbasename);
                        IsoAtomicReferenceReImprint (Config_Aapp_to_Alib, ref);
                        printf("\n\"%s\" is now reference for least-square "
                               "strain calculation.\n", ref_fbasename);
                    }
                    else
                    {
                        ComputeLeastSquareStrain = 0;
                        IsoAtomicReferenceFree (ref);
                        LeastSquareStrain_Free();
                        printf("\nLeast-square strain calculation "
                               "turned OFF.\n");
                    }
                    return (FALSE);
                case XK_q:
                    AX_closewindow(iw);
                    viewer_thread_exit();
                case XK_v:
                    n[iw].shell_viewer_mode = !n[iw].shell_viewer_mode;
                    if (n[iw].shell_viewer_mode)
                        printf("\nShell viewer auto-invoke is turned ON.\n");
                    else printf("\nShell viewer auto-invoke is turned OFF.\n");
                    return (FALSE);
                case XK_x:
                    n[iw].xtal_mode = !n[iw].xtal_mode;
                    return (TRUE);
                case XK_i:
                    if ( AXSHFT(iw) )
                    {
                        i = n[iw].just_activated_fp;
                        if (V3NEZERO(AX_3D[iw].fp[i].dx))
                        {
                            n[iw].fp[i].wireframe_mode
                                = ( n[iw].fp[i].wireframe_mode + 1 ) %
                                (FILTER_PLANE_WIREFRAME_GRADES + 1 );
                            return (TRUE);
                        }
                        return (FALSE);
                    }
                    else
                    {
                        n[iw].wireframe_mode = (n[iw].wireframe_mode+1) % 5;
                        return (TRUE);
                    }
                case XK_m:
                    if ( ( AXLOCK(iw) || AXMETA(iw) ) &&
                         ( n[iw].color_mode == COLOR_MODE_AUXILIARY ) )
                        return (change_auxiliary_colormap(iw));
                    return(FALSE);
                case XK_s:
                    if (AXCTRL(iw)) return(resize_window(iw));
                    return(print_status(iw));
                case XK_u:
                    M3IDENTITY(AX_3D[iw].V);
                    return(look_at_the_anchor(iw));
                case XK_y:
                    script_animate(iw);
                    return(FALSE);
                case XK_0:
                case XK_1:
                case XK_2:
                case XK_3:
                case XK_4:
                case XK_5:
                case XK_6:
                case XK_7:
                case XK_8:
                case XK_9:
                    return(treat_numeral_event(iw,keysym-XK_0));

                case XK_agrave:     return(treat_numeral_event(iw,0));
                case XK_ampersand:  return(treat_numeral_event(iw,1));
                case XK_eacute:     return(treat_numeral_event(iw,2));
                case XK_quotedbl:   return(treat_numeral_event(iw,3));
                case XK_apostrophe: return(treat_numeral_event(iw,4));
                case XK_parenleft:  return(treat_numeral_event(iw,5));
                    /* case XK_minus: return(treat_numeral_event(iw,6)); */
                case XK_egrave:     return(treat_numeral_event(iw,7));
                case XK_underscore: return(treat_numeral_event(iw,8));
                case XK_ccedilla:   return(treat_numeral_event(iw,9));
                    /* French keyboard: see Notes/0001.txt */

                case XK_a:
                    if ( AXLOCK(iw) || AXMETA(iw) || AXSHFT(iw) )
                        return(treat_numeral_event(iw,10+keysym-XK_a));
                    else if ( AXCTRL(iw) &&
                              (n[iw].color_mode == COLOR_MODE_AUXILIARY) )
                    {
                        n[iw].auxiliary_thresholds_saturation =
                            !n[iw].auxiliary_thresholds_saturation;
                        return (color_encode_auxiliary(iw));
                    }
                    else return(look_at_the_anchor(iw));
                case XK_b:
                    if ( AXLOCK(iw) || AXMETA(iw) || AXSHFT(iw) )
                        return(treat_numeral_event(iw,10+keysym-XK_a));
                    else
                    {
                        n[iw].bond_mode = !n[iw].bond_mode;
                        if (n[iw].bond_mode)
                        {
                            if (n[iw].bond_xtal_origin_need_update)
                                bond_xtal_origin_update (iw);
                            if (n[iw].bond_atom_color_need_update)
                                bond_atom_color_update (iw);
                        }
                        return (TRUE);
                    }
                case XK_c:
                    if ( AXLOCK(iw) || AXMETA(iw) || AXSHFT(iw) )
                        return(treat_numeral_event(iw,10+keysym-XK_a));
                    else
                    {
                        if (AXCTRL(iw))
                        {
                            AX_closewindow(iw);
                            viewer_thread_exit();
                        }
                        n[iw].mitosis = iw;
                        viewer_window_starting();
                        pthread_create (&tid, NULL, (void *(*)(void *))
                                        thread_start,
                                        (void *)(&(n[iw].mitosis)));
                        /* nobody waits for a window's thread to end */
                        pthread_detach (tid);
                        viewer_window_wait();
                        return (FALSE);
                    }
                case XK_d:
                    if ( AXLOCK(iw) || AXMETA(iw) || AXSHFT(iw) )
                        return(treat_numeral_event(iw,10+keysym-XK_a));
                    else return (bgcolor_change(iw));
                case XK_e:
                    if ( AXLOCK(iw) || AXMETA(iw) || AXSHFT(iw) )
                        return(treat_numeral_event(iw,10+keysym-XK_a));
                    else return(capture_eps(iw));
                case XK_f:
                    if ( AXLOCK(iw) || AXMETA(iw) || AXSHFT(iw) )
                        return(treat_numeral_event(iw,10+keysym-XK_a));
                    else return(find_atom(iw));
                case XK_Page_Up:
                    if ( (n[iw].color_mode == COLOR_MODE_AUXILIARY) &&
                         (AXSHFT(iw) || AXCTRL(iw)) )
                    {
                        n[iw].auxiliary_threshold[n[iw].auxiliary_idx]
                            [AXShft(iw)]
                            += ( n[iw].auxiliary_threshold
                                 [n[iw].auxiliary_idx][1] -
                                 n[iw].auxiliary_threshold
                                 [n[iw].auxiliary_idx][0] ) * n[iw].delta;
                        if (n[iw].auxiliary_idx < CONFIG_num_auxiliary)
                            printf("Thresholds of %s = [%g, %g]%s%s.\n",
                                   CONFIG_auxiliary_name[n[iw].auxiliary_idx],
                                   n[iw].auxiliary_threshold
                                   [n[iw].auxiliary_idx][0],
                                   n[iw].auxiliary_threshold
                                   [n[iw].auxiliary_idx][1],
                                   (*CONFIG_auxiliary_unit
                                    [n[iw].auxiliary_idx]==EOS)?"":" ",
                                   CONFIG_auxiliary_unit[n[iw].auxiliary_idx]);
                        else
                            printf("Thresholds of %s = [%g, %g].\n",
                                   geolist
                                   [n[iw].auxiliary_idx-
                                   CONFIG_MAX_AUXILIARY].token,
                                   n[iw].auxiliary_threshold
                                   [n[iw].auxiliary_idx][0],
                                   n[iw].auxiliary_threshold
                                   [n[iw].auxiliary_idx][1]);
                        n[iw].auxiliary_thresholds_rigid = 1;
                        return(color_encode_auxiliary(iw));
                    }
                    n[iw].atom_r_ratio *= (1+n[iw].delta);
                    change_atom_r_ratio(1+n[iw].delta);
                    return(TRUE);
                case XK_Page_Down:
                    if ( (n[iw].color_mode == COLOR_MODE_AUXILIARY) &&
                         (AXSHFT(iw) || AXCTRL(iw)) )
                    {
                        n[iw].auxiliary_threshold[n[iw].auxiliary_idx]
                            [AXShft(iw)]
                            -= ( n[iw].auxiliary_threshold
                                 [n[iw].auxiliary_idx][1] -
                                 n[iw].auxiliary_threshold
                                 [n[iw].auxiliary_idx][0] ) * n[iw].delta;
                        if (n[iw].auxiliary_idx < CONFIG_num_auxiliary)
                            printf("Thresholds of %s = [%g, %g]%s%s.\n",
                                   CONFIG_auxiliary_name[n[iw].auxiliary_idx],
                                   n[iw].auxiliary_threshold
                                   [n[iw].auxiliary_idx][0],
                                   n[iw].auxiliary_threshold
                                   [n[iw].auxiliary_idx][1],
                                   (*CONFIG_auxiliary_unit
                                    [n[iw].auxiliary_idx]==EOS)?"":" ",
                                   CONFIG_auxiliary_unit[n[iw].auxiliary_idx]);
                        else
                            printf("Thresholds of %s = [%g, %g].\n",
                                   geolist
                                   [n[iw].auxiliary_idx-
                                   CONFIG_MAX_AUXILIARY].token,
                                   n[iw].auxiliary_threshold
                                   [n[iw].auxiliary_idx][0],
                                   n[iw].auxiliary_threshold
                                   [n[iw].auxiliary_idx][1]);
                        n[iw].auxiliary_thresholds_rigid = 1;
                        return (color_encode_auxiliary(iw));
                    }
                    n[iw].atom_r_ratio /= (1+n[iw].delta);
                    change_atom_r_ratio(1./(1+n[iw].delta));
                    return (TRUE);
                case XK_k:
                    if (n[iw].color_mode != COLOR_MODE_COORD)
                    {
                        if (n[iw].xtal_mode)
                        {
                            n[iw].last_color_mode = n[iw].color_mode;
                            return(assign_coordination_color(iw));
                        }
                        else return (FALSE);
                    }
                    else if (n[iw].last_color_mode == COLOR_MODE_NORMAL)
                        return(assign_normal_color(iw));
                    else if (n[iw].last_color_mode == COLOR_MODE_AUXILIARY)
                        return(color_encode_auxiliary(iw));
                    else if (n[iw].color_mode == COLOR_MODE_SCRATCH)
                        return(scratch_color(iw));
                    else return (FALSE);
                case XK_l:
                    return(assign_normal_color(iw));
                case XK_o:
                    return(assign_original_normal_color(iw));
                case XK_t:
                    if ( AXCTRL(iw) &&
                         (n[iw].color_mode == COLOR_MODE_AUXILIARY) )
                    {
                        n[iw].auxiliary_thresholds_rigid =
                            !n[iw].auxiliary_thresholds_rigid;
                        printf("floating auxiliary thresholds flag = %s.\n",
                               n[iw].auxiliary_thresholds_rigid?"OFF":"ON");
                        return (FALSE);
                    }
                    else if ( (n[iw].color_mode == COLOR_MODE_AUXILIARY) &&
                              (AXSHFT(iw)) )
                    {
                        return (typein_auxiliary_threshold(iw));
                    }
                    else return(xtal_origin_goto(iw));
                case XK_z:
                    return(xtal_origin_zero(iw));
                case XK_Home:
                    if (AXSHFT(iw))
                    {
                        AX_3D[iw].k *= (1+n[iw].delta);
                        return (TRUE);
                    }
                    else if (AXCTRL(iw) && rcut_patching)
                    {
                        M3rowthicknesses (frame->H, thickness);
                        for (i=0; i<DIMENSION; i++)
                            if (thickness[i] < 2 *
                                (rcut_patch[rcut_patch_item].rcut +
                                 n[iw].delta))
                            {
                                printf ("losing r<rcut images may happen "
                                        "in direction %d, request ignored.\n",
                                        i);
                                return (FALSE);
                            }
                        rcut_patch[rcut_patch_item].rcut += n[iw].delta;
                        printf ("rcut(%s) = %g.\n",
                                rcut_patch_pairname,
                                rcut_patch[rcut_patch_item].rcut);
                        return (apply_rcut_patch(iw));
                    }
                    n[iw].bond_radius *= (1+n[iw].delta);
                    change_bond_radius(1+n[iw].delta);
                    return (TRUE);
                case XK_End:
                    if (AXSHFT(iw))
                    {
                        AX_3D[iw].k /= (1+n[iw].delta);
                        return (TRUE);
                    }
                    else if (AXCTRL(iw) && rcut_patching)
                    {
                        if ( (rcut_patch[rcut_patch_item].rcut
                              -= n[iw].delta) < 0 )
                            rcut_patch[rcut_patch_item].rcut = 0;
                        printf ("rcut(%s) = %g.\n",
                                rcut_patch_pairname,
                                rcut_patch[rcut_patch_item].rcut);
                        return (apply_rcut_patch(iw));
                    }
                    n[iw].bond_radius /= (1+n[iw].delta);
                    change_bond_radius(1./(1+n[iw].delta));
                    return (TRUE);
                case XK_r:
                    if ( AXCTRL(iw) &&
                         (n[iw].color_mode == COLOR_MODE_AUXILIARY) )
                    {
                        i = n[iw].auxiliary_idx;
                        reset_auxiliary_threshold(iw,i);
                        n[iw].auxiliary_thresholds_rigid = 0;
                        printf("\nAuxiliary[%d] = %s [%s]'s thresholds have "
                               "been reset:\nThresholds now = [%g, %g].\n\n",
                               i, CONFIG_auxiliary_name[i],
                               CONFIG_auxiliary_unit[i],
                               n[iw].auxiliary_threshold[i][0],
                               n[iw].auxiliary_threshold[i][1]);
                        return (color_encode_auxiliary(iw));
                    }
                    else if (AXSHFT(iw))
                    {
                        n[iw].suppress_printout = !n[iw].suppress_printout;
                        return (FALSE);
                    }
                    else
                    {
                        if (!rcut_patching) start_rcut_patch(iw);
                        else finish_rcut_patch(iw);
                        return (FALSE);
                    };
                case XK_comma:
                    if ( (n[iw].atom_stack[0] >= 0) &&
                         (n[iw].atom_stack[1] >= 0) )
                    {
                        printf ("\n");
                        print_atom_pair_info
                            (iw, n[iw].atom_stack[0], n[iw].atom_stack[1]);
                    }
                    return (FALSE);
                case XK_period:
                    if ( (n[iw].atom_stack[0] >= 0) &&
                         (n[iw].atom_stack[1] >= 0) &&
                         (n[iw].atom_stack[2] >= 0) )
                    {
                        printf ("\n");
                        print_atom_triplet_info
                            (iw, n[iw].atom_stack[0], n[iw].atom_stack[1],
                             n[iw].atom_stack[2]);
                    }
                    return (FALSE);
                case XK_colon:
                case XK_semicolon:
                    if ( (n[iw].atom_stack[0] >= 0) &&
                         (n[iw].atom_stack[1] >= 0) &&
                         (n[iw].atom_stack[2] >= 0) )
                    {
                        printf ("\n");
                        save_atoms_in_monoclinic_filter (iw);
                    }
                    return (FALSE);
                case XK_slash:
                    if ( (n[iw].atom_stack[0] >= 0) &&
                         (n[iw].atom_stack[1] >= 0) &&
                         (n[iw].atom_stack[2] >= 0) &&
                         (n[iw].atom_stack[3] >= 0) )
                    {
                        printf ("\n");
                        print_atom_quartet_info
                            (iw, n[iw].atom_stack[0], n[iw].atom_stack[1],
                             n[iw].atom_stack[2], n[iw].atom_stack[3]);
                    }
                    return (FALSE);
                case XK_Return:
                    if (rcut_patching) finish_rcut_patch(iw);
                    return (FALSE);
                case XK_Insert:
                    if (AXCTRL(iw)) return(config_advance_first(iw));
                    return(config_advance(iw,-n[iw].glob_advance));
                case XK_Delete:
                    if (AXCTRL(iw)) return(config_advance_last(iw));
                    return(config_advance(iw,n[iw].glob_advance));
                case XK_Right:
                    if (AXCTRL(iw)) return(translate(iw, 0, n[iw].delta));
                    else if (AXLOCK(iw) && n[iw].xtal_mode)
                        return(xtal_shift(iw, 0, -n[iw].delta));
                    else if (AXSHFT(iw))
                        return(shift_filter_plane(iw,n[iw].delta/3));
                    else return(axis_rotate(iw, 1, -n[iw].delta*PI));
                case XK_Left:
                    if (AXCTRL(iw)) return(translate(iw, 0, -n[iw].delta));
                    else if (AXLOCK(iw) && n[iw].xtal_mode)
                        return(xtal_shift(iw, 0, n[iw].delta));
                    else if (AXSHFT(iw))
                        return(shift_filter_plane(iw,-n[iw].delta/3));
                    else return(axis_rotate(iw, 1, n[iw].delta*PI));
                case XK_Up:
                    if (AXCTRL(iw))
                        if (AXSHFT(iw)) return(translate(iw, 2, n[iw].delta));
                        else return(translate(iw, 1, -n[iw].delta));
                    else if (AXLOCK(iw) && n[iw].xtal_mode)
                        if (AXSHFT(iw))
                            return(xtal_shift (iw, 2, -n[iw].delta));
                        else return(xtal_shift (iw, 1, n[iw].delta));
                    else
                        if (AXSHFT(iw))
                            return(axis_rotate(iw, 2, n[iw].delta*PI));
                        else return(axis_rotate (iw, 0, -n[iw].delta*PI));
                case XK_Down:
                    if (AXCTRL(iw))
                        if (AXSHFT(iw)) return(translate(iw, 2, -n[iw].delta));
                        else return(translate(iw, 1, n[iw].delta));
                    else if (AXLOCK(iw) && n[iw].xtal_mode)
                        if (AXSHFT(iw)) return(xtal_shift(iw, 2, n[iw].delta));
                        else return(xtal_shift(iw, 1, -n[iw].delta));
                    else
                        if (AXSHFT(iw))
                            return(axis_rotate(iw, 2, -n[iw].delta*PI));
                        else return(axis_rotate (iw, 0, n[iw].delta*PI));
                default: return (FALSE);
            }
        case ButtonPress:
            if (AXPRESSBTN(iw) == 4)
            {
                if (AXSHFT(iw) && n[iw].xtal_mode)
                    if (AXCTRL(iw)) return(xtal_shift(iw, 2, -3*n[iw].delta));
                    else return(xtal_shift(iw, 2, -n[iw].delta));
                else
                    if (AXCTRL(iw)) return(foo_advance(iw, 5*n[iw].delta));
                    else return(foo_advance(iw, n[iw].delta));
            }
            else if (AXPRESSBTN(iw) == 5)
            {
                if (AXSHFT(iw) && n[iw].xtal_mode)
                    if (AXCTRL(iw)) return(xtal_shift(iw, 2, 3*n[iw].delta));
                    else return(xtal_shift(iw, 2, n[iw].delta));
                else
                    if (AXCTRL(iw)) return(foo_advance(iw, -5*n[iw].delta));
                    else return(foo_advance(iw, -n[iw].delta));
            }
            else if ( (AXPRESSBTN(iw) == 2) || (AXPRESSBTN(iw) == 3) ||
                      (AXBTNTIME(iw) - n[iw].last_button_press_time <
                       DEFAULT_DBLECLICK_IN_MS) || AXCTRL(iw) ||
                      AXLOCK(iw) || AXMETA(iw) )
            {
                draft_restore (iw);
                i = AX_3D_Balls_Zgrab (iw, frame->B, AX_win_x[iw], AX_win_y[iw]);
                if (i >= 0)
                {
                    atom_stack_insert (iw, i);
                    /* BwriteLong(((XKeyEvent *)&AX_event[iw])->state);cr(); */
                    if (AXCTRL(iw) && AXSHFT(iw))
                    {
                        if (n[iw].color_mode == COLOR_MODE_NORMAL)
                            return (normal_color_change(iw,frame->tp[i],
                                                        AXPRESSBTN(iw)!=1));
                        else if (n[iw].color_mode == COLOR_MODE_COORD)
                            return(change_coordination_color
                                   (iw,frame->coordination[i],AXPRESSBTN(iw)!=1));
                    }
                    else if ( AXLOCK(iw) || AXMETA(iw) )
                        return(atom_color_change(iw,i,AXPRESSBTN(iw)!=1));
                    else if ( (AXPRESSBTN(iw) != 1) || AXCTRL(iw) )
                    {
                        n[iw].anchor = i;
                        /* atom_stack_insert (iw, i); */
                    }
                    print_atom (iw,i);
                }
                else if (n[iw].bond_mode)
                {
                    i = AX_3D_Cylinders_Zgrab
                        (iw, frame->C, AX_win_x[iw], AX_win_y[iw]);
                    if (i >= 0)
                    {
                        if ( AXLOCK(iw) || AXMETA(iw) )
                            return(bond_color_change(iw,i,AXPRESSBTN(iw)!=1));
                        print_bond(iw,i);
                        if ( (AXPRESSBTN(iw) != 1) || AXCTRL(iw) )
                        {
                            n[iw].anchor = -1;
                            hook_to_cylinder(i, n[iw].hook);
                        }
                    }
                }
                n[iw].lx = AX_win_x[iw];
                n[iw].ly = AX_win_y[iw];
                return (FALSE);
            }
            else
            {
                n[iw].lx = AX_win_x[iw];
                n[iw].ly = AX_win_y[iw];
                n[iw].last_button_press_time = AXBTNTIME(iw);
                return (FALSE);
            }
        case MotionNotify:
            if (AXMOTIONBTN2(iw) || AXMOTIONBTN3(iw))
                return( pointer_advance(iw, AX_win_x[iw], AX_win_y[iw]) );
            else if (AXMOTIONBTN1(iw))
            {
                if (AXSHFT(iw) && n[iw].xtal_mode)
                    return( pointer_xtal_shift
                            (iw, AX_win_x[iw], AX_win_y[iw]) );
                else if (AXCTRL(iw) || AXSHFT(iw))
                    return( pointer_translate
                            (iw, AX_win_x[iw], AX_win_y[iw]) );
                else return( pointer_rotate(iw, AX_win_x[iw], AX_win_y[iw]) );
            }
        case Expose:
            AXGetGeometry (iw, newsize);
            if ( (newsize.width  != AX_size[iw].width) ||
                 (newsize.height != AX_size[iw].height) )
            {
                /* there is a 4-byte alignment requirement for shm pixmap */
                /* in 16-bit graphics, therefore width must be even. */
                AX_size[iw] = newsize;
                if (AX_size[iw].width & 1) AX_size[iw].width++;
                AX_resizewindow(iw,False);
                n[iw].mgs_radius = DEFAULT_MGS_RATIO *
                    sqrt((double)AX_size[iw].width*AX_size[iw].height/PI);
                return (TRUE);
            }
            return (TRUE);
//         case ClientMessage:
//            if(e.xclient.data.l[0] == wmDeleteMessage)
        default: return (FALSE);
    }
} /* end treatevent() */
#ifdef USE_CUI
#   define treatevent(iw) ((cui_enabled) ? gui_treatevent(iw) : treatevent(iw))
#endif


/* Where a new window looks from: the whole cell seen along z, in */
/* parallel projection if there are few atoms.                     */
void first_viewpoint (int iw)
{
    double tmp[3];
    tmp[0] = 0.5 * (MAX(fabs(frame->H[0][0]), fabs(frame->H[1][0])) + fabs(frame->H[2][0]));
    tmp[1] = 0.5 * (MAX(fabs(frame->H[0][1]), fabs(frame->H[1][1])) + fabs(frame->H[2][1]));
    /* (the angle of view is that of the width: in a window wider than */
    /* it is high the cell has to be that much further off to fit      */
    /* from top to bottom, or its top and bottom were cut off)         */
    if (AX_size[iw].width > AX_size[iw].height)
        tmp[1] *= (double) AX_size[iw].width / AX_size[iw].height;
    tmp[2] = MAX(tmp[0], tmp[1]) /
        TAN(AX_3D_DEF_VIEW_ANGLE_IN_DEGREE*INITIAL_VIEW_RATIO/2.);
    V3EQV(frame->cm, AX_3D[iw].x);
    AX_3D[iw].x[2] = -tmp[2] +
        ((frame->H[0][2] < 0)?1:0) * frame->H[0][2] +
        ((frame->H[1][2] < 0)?1:0) * frame->H[1][2] +
        ((frame->H[2][2] < 0)?1:0) * frame->H[2][2];
    look_at_the_anchor(iw);
    if (frame->np < 256) perspective_to_parallel(iw);
    return;
} /* end first_viewpoint() */


/* The first configuration after the placeholder that is shown when */
/* the viewer is started without one: seen as if started with it.   */
void first_view_again (int iw)
{
    n[iw].anchor = -1;
    V3EQV (frame->cm, n[iw].hook);
    n[iw].xtal_mode = guess_to_be_PBC;
    V3ZERO (n[iw].xtal_origin);
    if (n[iw].parallel_projection)
    {
        AX_3D[iw].k /= PARALLEL_AMP;
        n[iw].parallel_projection = 0;
    }
    first_viewpoint (iw);
    return;
} /* end first_view_again() */


void thread_start (void *icopy)
{
    int iw,i,j;
    bool nontrivial_event;
    double tmp[3];

    /* held from here on, except while waiting: see viewer_lock() */
    viewer_lock();
    if (*((int *)icopy) >= 0)
    {
        if ((iw=AX_openwindow(getpid(), fbasename,
                              AX_size[*((int *)icopy)].width,
                              AX_size[*((int *)icopy)].height)) < 0)
        {
            viewer_window_started();
            viewer_thread_exit();
        }
    }
    else
    {
        if ((iw=AX_openwindow(getpid(), fbasename,
                              DEFAULT_WIDTH, DEFAULT_HEIGHT)) < 0) {
            viewer_window_started();
            viewer_thread_exit();
	}
        /* n[iw].bgcolor[0] = n[iw].bgcolor[1] = n[iw].bgcolor[2] = 0; */
        n[iw].bgcolor[0] = n[iw].bgcolor[1] = n[iw].bgcolor[2] = 1;
        n[iw].lx = AX_win_x[iw] / 2;
        n[iw].ly = AX_win_y[iw] / 2;
        n[iw].last_button_press_time = -HUGE_INT;
        n[iw].anchor = -1;
        for (i=0; i<ATOM_STACK_SIZE; i++) n[iw].atom_stack[i] = -1;
        V3EQV (frame->cm, n[iw].hook);
        n[iw].suppress_printout = FALSE;
        n[iw].delta = gearbox[0];
        n[iw].mgs_radius = DEFAULT_MGS_RATIO *
            sqrt((double)AX_size[iw].width*AX_size[iw].height/PI);
        n[iw].atom_r_ratio = DEFAULT_ATOM_R_RATIO;
        n[iw].color_mode = COLOR_MODE_NORMAL;
        n[iw].wireframe_mode = WIREFRAME_MODE_CONTRAST;
        n[iw].bond_mode = FALSE;
        n[iw].bond_radius = DEFAULT_BOND_RADIUS;
        n[iw].bond_atom_color_need_update = FALSE;
        /* n[iw].shell_viewer_mode = */
        /* commands_exists(NUMBER_RASTER_VIEWERS, raster_viewers) && */
        /* commands_exists(NUMBER_POSTSCRIPT_VIEWERS, postscript_viewers); */
        n[iw].shell_viewer_mode = FALSE;
        n[iw].xtal_mode = guess_to_be_PBC;
        V3ZERO (n[iw].xtal_origin);
        n[iw].bond_xtal_origin_need_update = FALSE;
        n[iw].last_surface_id = 4; /* looking at the z-bottom */
        n[iw].auxiliary_idx = 0;
        n[iw].auxiliary_cmap = AX_CMAP_JET;
        for (i=0; i<CONFIG_num_auxiliary; i++)
            reset_auxiliary_threshold(iw,i);
        for (i=0; i<MAX_GEO_MEASURES; i++)
            if (geolist[i].has_evaluated)
                reset_auxiliary_threshold(iw,CONFIG_MAX_AUXILIARY+i);
        n[iw].parallel_projection = 0;
        n[iw].glob_advance = 1;
	n[iw].arrow_mode = FALSE;
	n[iw].arrow_xtal_origin_need_update = FALSE;
	n[iw].arrow_idx = 0;
	n[iw].arrow_scale_factor = 0.0;
	n[iw].arrow_head_height = 0.1;
	n[iw].arrow_head_width = 0.05;
	n[iw].arrow_overlay = 0;
	V3ASSIGN(0.0,0.0,0.0, n[iw].arrow_color);
	V3ASSIGN(0.0,1.0,0.0, n[iw].arrow_up);
	n[iw].small_cell_err_handler = cui_small_cell_err_handler;
    }
    AXSETICON(iw);
    AX_plugin_3D_module(iw);
    AX_plugin_BC_module(iw);
    if (*((int *)icopy) >= 0)
    {
        AX_3D[iw] = AX_3D[*((int *)icopy)];
        n[iw] = n[*((int *)icopy)];
    }
    else
    {
        first_viewpoint (iw);
        /* apply the colour patch file named after the configuration */
        Config_to_3D_Bonds_after_load (iw);
#ifndef ATOMEYE_LIB
#ifdef USE_CUI
        /* -1: there is deliberately no terminal window to manage */
        if (cui_xterm_win == (Window)-1) xterm_win = 0;
        else if (cui_xterm_win) xterm_win = cui_xterm_win;
        else
#endif
        xterm_win = AXIdentifyWIN(iw,xterm_identifier);
        /* fprintf (stderr, "xterm_win = 0x%lx\n", (long)xterm_win); */
        XStoreName(AX_display[iw],xterm_win,AX_title[iw]);
        XSetIconName(AX_display[iw],xterm_win,AX_title[iw]);
        /* XReparentWindow(AX_display[iw],xterm_win,AX_win[iw],100,100); */
        /* XMapWindow(AX_display[iw], xterm_win); */
#endif
    }
    /* whoever asked for this window can go on */
    viewer_window_started();
#ifdef ATOMEYE_LIB
    /* Initialisation complete */
    (*atomeyelib_on_new)(atomeyelib_mod_id, iw);
#endif
#ifdef AX_BACKEND_WASM
    /* The browser owns the event loop: see atomeye_wasm_step() in cui.c */
    cui_wasm_started(iw);
    return;
#endif
    for (nontrivial_event = TRUE;;)
    { /* blocking is more CPU efficient */
        while (!nontrivial_event)
        {
#ifdef USE_CUI
          if (cui_enabled >= 0 && (!cui_enabled || AXPending(iw)))
          {
#endif
	    /* this is where a window without commands waits */
	    viewer_unlock();
	    AXNextEvent(iw);
	    viewer_lock();
	    nontrivial_event = treatevent (iw) ;
            for (j=3; ;j*=2)
            { /* preventing long queue to freeze the control */
                i = AXQLength(iw);
                if (i > 64)
                {
                    for (;i--;) AXNextEvent(iw);
                    break;
                }
                else if (i > j)
                    for (;i--;)
                    {
                        AXNextEvent(iw);
			nontrivial_event = nontrivial_event || treatevent (iw);
                    }
                else break;
            }
#ifdef USE_CUI
          }
	  if (cui_enabled && !nontrivial_event)
#ifdef ATOMEYE_LIB
          {
	    /* let the other windows have a turn */
	    viewer_unlock();
	    viewer_lock();
	    nontrivial_event = atomeyelib_treatevent(iw) && cui_diligence;
          }
#else
  	    nontrivial_event = cui_treatevent(iw) && cui_diligence;
#endif
#endif
          if (!nontrivial_event && draft_due(iw)) nontrivial_event = TRUE;
        }
        paint_scene(iw);
        help_paint(iw);  /* the keyboard shortcuts, if asked for */
        AX_dump(iw); AX_show(iw);
        stream_frame(iw);  /* to whoever shows it elsewhere, if asked for */
        nontrivial_event = FALSE;
    }
    return;
} /* end thread_start() */


void select_fbasename (char *raw)
{
    char *p;
    if ((p=strrchr(raw,'/'))==NULL) p = raw;
    else p++;
    strcpy (fbasename,p);
    /* started without a file, on the built-in example */
    if (!strcmp(raw,"/dev/null")) strcpy (fbasename,"AtomEye");
    if ((p=strstr(fbasename,".gz")))  *p = EOS;
    if ((p=strstr(fbasename,".bz2"))) *p = EOS;
    if ((p=strstr(fbasename,".z")))   *p = EOS;
    if ((p=strstr(fbasename,".pdb"))) *p = EOS;
    if ((p=strstr(fbasename,".PDB"))) *p = EOS;
    if ((p=strstr(fbasename,".cfg"))) *p = EOS;
    if ((p=strstr(fbasename,".CFG"))) *p = EOS;
    return;
} /* end select_fbasename() */

#ifndef ATOMEYE_LIB
int main (int argc, char *argv[])
{
    register int i;
    int k, god;
    double tmp[3];
#ifdef USE_CUI
    double timing[4];
#else
    char command[512], *TTYname;
#endif

#ifdef _OPENMP
    /* How many threads the viewer may use, where that should not be */
    /* what OMP_NUM_THREADS says: many set that to 1 for the programs */
    /* they run many of at once, and the viewer, of which there is    */
    /* one, then draws and builds its lists on one core.              */
    if (getenv("ATOMEYE_THREADS") && (atoi(getenv("ATOMEYE_THREADS")) > 0))
        omp_set_num_threads (atoi(getenv("ATOMEYE_THREADS")));
#endif
    frame_show (frame);
    putenv("XLIB_SKIP_ARGB_VISUALS=1");

    memcpy(CoordColor, ATOM_COORDINATION_COLOR,
           (ATOM_COORDINATION_MAX+1)*sizeof(Atom_coordination_color));
    memcpy(Dmitri, MENDELEYEV, (MENDELEYEV_MAX+1)*sizeof(struct Mendeleyev));
#ifdef USE_CUI
    if (cui_init(&argc, &argv))
    {
        fprintf(stderr, "Threaded atomistic configuration viewer V%s "
                "(C) Ju Li %s\nUsage: %s <PDB or CFG file>\n",
                AX_VERSION, JLCPL_YRS, argv[0]);
        return (1);
    }
#else
    if (argc == 2)
    {
        if (!command_exists("xterm"))
        {
            fprintf(stderr,
                    "\nAtomEye needs X terminal for some input / output,\n"
                    "please make sure \"xterm\" command can be found in\n"
                    "your PATH environment.\n\n");
            return (1);
        }
        TTYname = ttyname(fileno(stderr));
        TimeRandomize();
        RandomBase64String(XTERM_IDENTIFIER_SIZE, xterm_identifier);
        sprintf(command,"xterm -xrm %s -e %s %s %s &",
                xterm_identifier, argv[0], argv[1], xterm_identifier);
        execlp("xterm", "xterm", "-bg", "gray40", "-fg", "white",
               "-sb", "-sl", "3000", "-cr", "yellow", "-fn", "7x13",
               "-xrm", xterm_identifier,
               "-e", argv[0], argv[1], xterm_identifier, TTYname, NULL);
        return (0);
    }
    else if ((argc != 4) || (strlen(argv[2]) != XTERM_IDENTIFIER_SIZE-1))
    {
        fprintf(stderr, "Threaded atomistic configuration viewer V%s "
                "(C) Ju Li %s\nUsage: %s <PDB or CFG file>\n",
                AX_VERSION, JLCPL_YRS, argv[0]);
        return (1);
    }
    strcpy (config_fname, argv[1]);
    strcpy (xterm_identifier, argv[2]);
    redirect_stderr_to (wOpen(argv[3]));
#endif
#ifdef AX_BACKEND_SDL3
    /* Started as an application with a document (macOS: from the      */
    /* Finder) and not from a terminal: the document comes as an event. */
    /* The launcher of the application bundle asks for this, saying how */
    /* long to wait for it, in milliseconds.                            */
    if (getenv("ATOMEYE_WAIT_FOR_FILE"))
    {
        /* what is printed goes to a log: line by line, to be read live */
        setvbuf (stdout, NULL, _IOLBF, 0);
        if ( !strcmp(config_fname, "/dev/null") &&
             AXB_initial_file (config_fname, sizeof(config_fname),
                               atoi(getenv("ATOMEYE_WAIT_FOR_FILE"))) )
            printf ("Opening \"%s\"\n", config_fname);
    }
#endif
    /* host:path or a URL: a copy is fetched and shown (remote.c) */
    if (Remote_localize(config_fname, sizeof(config_fname)) < 0)
        return (1);
#ifdef USE_P3D
    if (!p3dp_enabled) {
#endif
#ifdef HAVE_EXTXYZ
      /* Extended XYZ names may carry a ":frame" suffix; Extxyz.c checks */
      if (!Config_extxyz_name_end(config_fname)) {
#endif
    /* started without a file, the name stands for the built-in example */
    /* (CONFIG_LOAD in cui.h): no such file is opened, and on Windows   */
    /* there is none                                                    */
    if (strcmp(config_fname, "/dev/null") &&
        !Config_shared_name(config_fname)) {
    if (!Fexists(config_fname))
    {
        pr ("\n** %s: **\n", config_fname);
        pr ("** There is no such file! **\n");
        return(1);
    }
    if (!Freadable(config_fname))
    {
        pr ("\n** %s: **\n", config_fname);
        pr ("** This file is unreadable! **\n");
        return(1);
    }
    }
#ifdef HAVE_EXTXYZ
      }
#endif
#ifdef USE_P3D
    }
#endif
#ifdef USE_CUI
    if (cui_enabled && IS_MANAGER) timing[0] = cui_wtime();
#endif
#ifdef USE_CUI
    i = frame_read (config_fname, cui_small_cell_err_handler);
#else
    i = frame_read (config_fname, NEIGHBORLIST_DEF_SMALL_CELL_ERR_HANDLER);
#endif
#ifdef USE_CUI
    if (cui_enabled && IS_MANAGER) timing[1] = cui_wtime() - timing[0];
#endif
    /* more functionalities than you may need */
    guess_to_be_PBC = TRUE;
    M3InV (frame->H, frame->HI, frame->volume);
    frame->lengthscale = cbrt(frame->volume);
#ifdef USE_CUI
    config_build (i, cui_small_cell_err_handler, stdout, TRUE,
                  (cui_enabled && !IS_MANAGER) ? NULL : stdout, &timing[2]);
#else
    config_build (i, NEIGHBORLIST_DEF_SMALL_CELL_ERR_HANDLER, stdout, TRUE,
                  stdout, NULL);
#endif
#ifdef USE_CUI
    if (!cui_enabled || IS_MANAGER) {
#endif
    print_coordination_histogram(); cr();
    print_shear_strain_summary();
#ifdef USE_CUI
    }
#endif
    rcut_patching = rcut_patch_top = 0;
    select_fbasename (config_fname);
#ifdef USE_CUI
    if (cui_enabled && IS_MANAGER) timing[0] = cui_wtime();
#endif
    /* pmemusage(); */
    Config_to_3D_Balls (DEFAULT_ATOM_R_RATIO);
    /* (the bonds are made by Config_to_3D_Bonds_after_load(), when the */
    /* first window starts)                                             */
#ifdef USE_CUI
    if (cui_enabled && IS_MANAGER) {
        timing[3] = cui_wtime() - timing[0];
        fprintf(stderr, "config_load:  %.3f\n"
                        "neighborlist: %.3f\n"
                        "config_to_3D: %.3f\n", timing[1],timing[2],timing[3]);
    }
#endif
    pmemusage();
    god = -1;
#ifdef USE_P3D
    if (p3dp_enabled && setjmp(quit_env)) p3dp_finalize();
    else {
#endif
      thread_start(&god);
#ifdef USE_P3D
    }
#endif
    return(0);
} /* end main() */

#endif
