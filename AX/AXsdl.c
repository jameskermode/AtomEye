/***********************************************************************/
/* The SDL3 backend: native windows on macOS, Wayland/X11 and Windows. */
/*                                                                     */
/* Implements the backend interface of AXcompat.h. SDL events are      */
/* translated into the X-style events the viewer's event loop reads;   */
/* the framebuffer is shown by uploading it to a streaming texture.    */
/*                                                                     */
/* SDL's video and event calls must stay on the thread that started    */
/* SDL (the main thread on macOS), so there is one window, served by   */
/* the thread that opened it. Only AXB_wake() may be called from       */
/* other threads.                                                      */
/***********************************************************************/

#include "AX.h"

#ifdef AX_BACKEND_SDL3

/* individual headers: SDL_system.h declares Xlib names of its own */
#include <SDL3/SDL_init.h>
#include <SDL3/SDL_error.h>
#include <SDL3/SDL_video.h>
#include <SDL3/SDL_render.h>
#include <SDL3/SDL_events.h>
#include <SDL3/SDL_keyboard.h>
#include <SDL3/SDL_mouse.h>
#include <SDL3/SDL_timer.h>

#define AXB_QUEUE_SIZE 256

struct AXB_Window
{
    SDL_Window *window;
    SDL_Renderer *renderer;
    SDL_Texture *texture;
    int texture_width, texture_height;
    /* translated events waiting to be read: a ring buffer */
    XEvent queue[AXB_QUEUE_SIZE];
    int head, count;
};

static bool AXB_started = FALSE;
static Uint32 AXB_wake_event = 0;
/* the one window; AXB_wake() needs it from other threads */
static struct AXB_Window *AXB_the_window = NULL;


int AXB_init (void)
{
    if (AXB_started) return (1);
    if (!SDL_Init(SDL_INIT_VIDEO))
    {
        fprintf (stderr, "AXB_init: cannot start SDL video: %s\n",
                 SDL_GetError());
        return (0);
    }
    AXB_wake_event = SDL_RegisterEvents(1);
    AXB_started = TRUE;
    return (1);
} /* end AXB_init() */


void AXB_quit (void)
{
    if (!AXB_started) return;
    SDL_Quit ();
    AXB_started = FALSE;
    return;
} /* end AXB_quit() */


struct AXB_Window *AXB_open (const char *title, int width, int height)
{
    struct AXB_Window *w;
#ifdef __APPLE__
    /* Cocoa only allows windows and events on the main thread */
    if (!SDL_IsMainThread())
    {
        fprintf (stderr, "AXB_open: on macOS a window can only be opened "
                 "from the main thread.\n");
        return (NULL);
    }
#endif
    if (!AXB_init()) return (NULL);
    if (AXB_the_window)
    {
        fprintf (stderr, "AXB_open: the SDL backend has a single window.\n");
        return (NULL);
    }
    w = (struct AXB_Window *) calloc(1, sizeof(struct AXB_Window));
    if (w == NULL) return (NULL);
    w->window = SDL_CreateWindow(title, width, height, SDL_WINDOW_RESIZABLE);
    if (w->window == NULL)
    {
        fprintf (stderr, "AXB_open: cannot create window: %s\n",
                 SDL_GetError());
        free (w);
        return (NULL);
    }
    w->renderer = SDL_CreateRenderer(w->window, NULL);
    if (w->renderer == NULL)
    {
        fprintf (stderr, "AXB_open: cannot create renderer: %s\n",
                 SDL_GetError());
        SDL_DestroyWindow (w->window);
        free (w);
        return (NULL);
    }
    AXB_the_window = w;
    return (w);
} /* end AXB_open() */


void AXB_close (struct AXB_Window *w)
{
    if (w->texture) SDL_DestroyTexture (w->texture);
    SDL_DestroyRenderer (w->renderer);
    SDL_DestroyWindow (w->window);
    if (AXB_the_window == w) AXB_the_window = NULL;
    free (w);
    return;
} /* end AXB_close() */


void AXB_present (struct AXB_Window *w, const void *pixels,
                  int width, int height)
{
    if ( (w->texture == NULL) || (w->texture_width != width) ||
         (w->texture_height != height) )
    {
        if (w->texture) SDL_DestroyTexture (w->texture);
        w->texture = SDL_CreateTexture
            (w->renderer, SDL_PIXELFORMAT_XRGB8888,
             SDL_TEXTUREACCESS_STREAMING, width, height);
        if (w->texture == NULL) return;
        /* show pixels as they are rather than smoothing them */
        SDL_SetTextureScaleMode (w->texture, SDL_SCALEMODE_NEAREST);
        w->texture_width = width;
        w->texture_height = height;
    }
    SDL_UpdateTexture (w->texture, NULL, pixels, width * 4);
    SDL_RenderClear (w->renderer);
    SDL_RenderTexture (w->renderer, w->texture, NULL, NULL);
    SDL_RenderPresent (w->renderer);
    return;
} /* end AXB_present() */


static unsigned int AXB_modifier_state (SDL_Keymod mod)
{
    unsigned int state = 0;
    if (mod & SDL_KMOD_SHIFT) state |= ShiftMask;
    if (mod & SDL_KMOD_CTRL)  state |= ControlMask;
    if (mod & SDL_KMOD_CAPS)  state |= LockMask;
    if (mod & SDL_KMOD_ALT)   state |= Mod1Mask;
#ifdef __APPLE__
    /* Option types special characters on a Mac, so Command is Meta too */
    if (mod & SDL_KMOD_GUI)   state |= Mod1Mask;
#endif
    return (state);
} /* end AXB_modifier_state() */


static unsigned int AXB_button_state (SDL_MouseButtonFlags buttons)
{
    unsigned int state = 0;
    if (buttons & SDL_BUTTON_LMASK) state |= Button1Mask;
    if (buttons & SDL_BUTTON_MMASK) state |= Button2Mask;
    if (buttons & SDL_BUTTON_RMASK) state |= Button3Mask;
    return (state);
} /* end AXB_button_state() */


/* The X key symbol for an SDL key code, or NoSymbol */
static KeySym AXB_keysym (SDL_Keycode key)
{
    /* printable Latin-1 keys have the same value in both worlds */
    if ((key >= 0x20) && (key <= 0xff) && (key != SDLK_DELETE))
        return ((KeySym) key);
    if ((key >= SDLK_F1) && (key <= SDLK_F12))
        return (XK_F1 + (key - SDLK_F1));
    switch (key)
    {
        case SDLK_RETURN:      return (XK_Return);
        case SDLK_ESCAPE:      return (XK_Escape);
        case SDLK_BACKSPACE:   return (XK_BackSpace);
        case SDLK_TAB:         return (XK_Tab);
        case SDLK_DELETE:      return (XK_Delete);
        case SDLK_INSERT:      return (XK_Insert);
        case SDLK_HOME:        return (XK_Home);
        case SDLK_END:         return (XK_End);
        case SDLK_PAGEUP:      return (XK_Page_Up);
        case SDLK_PAGEDOWN:    return (XK_Page_Down);
        case SDLK_LEFT:        return (XK_Left);
        case SDLK_RIGHT:       return (XK_Right);
        case SDLK_UP:          return (XK_Up);
        case SDLK_DOWN:        return (XK_Down);
        case SDLK_PAUSE:       return (XK_Pause);
        case SDLK_PRINTSCREEN: return (XK_Print);
        case SDLK_KP_0:        return (XK_KP_0);
        case SDLK_KP_1:        return (XK_KP_1);
        case SDLK_KP_2:        return (XK_KP_2);
        case SDLK_KP_3:        return (XK_KP_3);
        case SDLK_KP_4:        return (XK_KP_4);
        case SDLK_KP_5:        return (XK_KP_5);
        case SDLK_KP_6:        return (XK_KP_6);
        case SDLK_KP_7:        return (XK_KP_7);
        case SDLK_KP_8:        return (XK_KP_8);
        case SDLK_KP_9:        return (XK_KP_9);
        case SDLK_KP_PLUS:     return (XK_KP_Add);
        case SDLK_KP_MINUS:    return (XK_KP_Subtract);
        case SDLK_KP_MULTIPLY: return (XK_KP_Multiply);
        case SDLK_KP_DIVIDE:   return (XK_KP_Divide);
        case SDLK_KP_PERIOD:   return (XK_KP_Decimal);
        case SDLK_KP_ENTER:    return (XK_KP_Enter);
        default:               return (NoSymbol);
    }
} /* end AXB_keysym() */


static XEvent *AXB_enqueue (struct AXB_Window *w, int type)
{
    XEvent *event;
    if (w->count == AXB_QUEUE_SIZE) return (NULL);
    event = w->queue + (w->head + w->count) % AXB_QUEUE_SIZE;
    w->count++;
    memset (event, 0, sizeof(XEvent));
    event->type = type;
    event->xkey.display = w;
    event->xkey.window = AXB_WINDOW_ID;
    return (event);
} /* end AXB_enqueue() */


/* Translate one SDL event into zero or more queued X-style events */
static void AXB_translate (struct AXB_Window *w, SDL_Event *e)
{
    XEvent *event;
    KeySym keysym;
    unsigned int state = AXB_modifier_state(SDL_GetModState());
    Time ms = (Time)(e->common.timestamp / 1000000);
    int i;

    if (e->type == AXB_wake_event)
    {
        AXB_enqueue (w, Expose);
        return;
    }
    switch (e->type)
    {
        case SDL_EVENT_KEY_DOWN:
            if ((keysym = AXB_keysym(e->key.key)) == NoSymbol) break;
            if ((event = AXB_enqueue(w, KeyPress)) == NULL) break;
            event->xkey.keycode = (unsigned int) keysym;
            event->xkey.state = AXB_modifier_state(e->key.mod);
            event->xkey.time = ms;
            break;
        case SDL_EVENT_MOUSE_BUTTON_DOWN:
        case SDL_EVENT_MOUSE_BUTTON_UP:
            if ( (e->button.button != SDL_BUTTON_LEFT) &&
                 (e->button.button != SDL_BUTTON_MIDDLE) &&
                 (e->button.button != SDL_BUTTON_RIGHT) ) break;
            event = AXB_enqueue
                (w, (e->type == SDL_EVENT_MOUSE_BUTTON_DOWN) ?
                 ButtonPress : ButtonRelease);
            if (event == NULL) break;
            event->xbutton.button =
                (e->button.button == SDL_BUTTON_LEFT) ? Button1 :
                (e->button.button == SDL_BUTTON_MIDDLE) ? Button2 : Button3;
            event->xbutton.x = (int) e->button.x;
            event->xbutton.y = (int) e->button.y;
            event->xbutton.state = state |
                AXB_button_state(SDL_GetMouseState(NULL, NULL));
            event->xbutton.time = ms;
            break;
        case SDL_EVENT_MOUSE_MOTION:
            /* as with X's ButtonMotionMask, only drags are of interest; */
            /* when the queue is nearly full, drop them first            */
            if (!e->motion.state) break;
            if (w->count > AXB_QUEUE_SIZE/2) break;
            if ((event = AXB_enqueue(w, MotionNotify)) == NULL) break;
            event->xmotion.x = (int) e->motion.x;
            event->xmotion.y = (int) e->motion.y;
            event->xmotion.state = state | AXB_button_state(e->motion.state);
            event->xmotion.time = ms;
            break;
        case SDL_EVENT_MOUSE_WHEEL:
            /* X reports the wheel as presses of buttons 4 (up) and 5 */
            if (e->wheel.y == 0) break;
            for (i=0; i<2; i++)
            {
                event = AXB_enqueue (w, (i == 0) ? ButtonPress : ButtonRelease);
                if (event == NULL) break;
                event->xbutton.button = (e->wheel.y > 0) ? Button4 : Button5;
                event->xbutton.x = (int) e->wheel.mouse_x;
                event->xbutton.y = (int) e->wheel.mouse_y;
                event->xbutton.state = state;
                event->xbutton.time = ms;
            }
            break;
        case SDL_EVENT_WINDOW_EXPOSED:
        case SDL_EVENT_WINDOW_RESIZED:
        case SDL_EVENT_WINDOW_PIXEL_SIZE_CHANGED:
        case SDL_EVENT_WINDOW_RESTORED:
            /* the viewer checks the window size on every Expose */
            AXB_enqueue (w, Expose);
            break;
        case SDL_EVENT_DROP_FILE:
            /* a file dragged onto the window: the viewer opens it */
            AX_set_dropped_file (e->drop.data);
            AXB_enqueue (w, Expose);
            break;
        case SDL_EVENT_WINDOW_CLOSE_REQUESTED:
        case SDL_EVENT_QUIT:
            if ((event = AXB_enqueue(w, ClientMessage)) == NULL) break;
            event->xclient.message_type = AXB_WM_DELETE_WINDOW;
            event->xclient.format = 32;
            event->xclient.data.l[0] = (long) AXB_WM_DELETE_WINDOW;
            break;
        default:
            break;
    }
    return;
} /* end AXB_translate() */


int AXB_pending (struct AXB_Window *w)
{
    SDL_Event e;
    /* translate now, so that events the viewer ignores are not counted */
    while ((w->count < AXB_QUEUE_SIZE) && SDL_PollEvent(&e))
        AXB_translate (w, &e);
    return (w->count);
} /* end AXB_pending() */


void AXB_next_event (struct AXB_Window *w, XEvent *event)
{
    SDL_Event e;
    while (AXB_pending(w) == 0)
        if (SDL_WaitEvent(&e)) AXB_translate (w, &e);
    *event = w->queue[w->head];
    w->head = (w->head + 1) % AXB_QUEUE_SIZE;
    w->count--;
    return;
} /* end AXB_next_event() */


/* A document the program was started with that comes as an event     */
/* and not as an argument: on macOS, what was double-clicked in the     */
/* Finder or dropped on the application's icon. Waits up to so many     */
/* milliseconds for one; TRUE if there was. Call it from the thread     */
/* that will open the window, before that.                              */
int AXB_initial_file (char *name, int size, int milliseconds)
{
    SDL_Event e;
    Uint64 until;
    if (!AXB_init()) return (0);
    until = SDL_GetTicks() + (Uint64) ((milliseconds > 0) ? milliseconds : 0);
    do
    {
        SDL_PumpEvents();
        while (SDL_PeepEvents(&e, 1, SDL_GETEVENT, SDL_EVENT_DROP_FILE,
                              SDL_EVENT_DROP_FILE) > 0)
            if (e.drop.data && *e.drop.data)
            {
                strncpy (name, e.drop.data, size-1);
                name[size-1] = '\0';
                return (1);
            }
        SDL_Delay (10);
    } while (SDL_GetTicks() < until);
    return (0);
} /* end AXB_initial_file() */


void AXB_wake (struct AXB_Window *w)
{
    SDL_Event e;
    if (!AXB_started) return;
    SDL_zero (e);
    e.type = AXB_wake_event;
    SDL_PushEvent (&e);
    return;
} /* end AXB_wake() */


void AXB_set_title (struct AXB_Window *w, const char *title)
{
    SDL_SetWindowTitle (w->window, title);
    return;
} /* end AXB_set_title() */


void AXB_get_size (struct AXB_Window *w, int *width, int *height)
{
    SDL_GetWindowSize (w->window, width, height);
    return;
} /* end AXB_get_size() */


void AXB_resize (struct AXB_Window *w, int width, int height)
{
    SDL_SetWindowSize (w->window, width, height);
    SDL_SyncWindow (w->window);
    return;
} /* end AXB_resize() */


void AXB_raise (struct AXB_Window *w)
{
    SDL_RaiseWindow (w->window);
    return;
} /* end AXB_raise() */


void AXB_iconify (struct AXB_Window *w)
{
    SDL_MinimizeWindow (w->window);
    return;
} /* end AXB_iconify() */


void AXB_query_pointer (struct AXB_Window *w, int *x, int *y,
                        unsigned int *state)
{
    float fx = 0, fy = 0;
    SDL_MouseButtonFlags buttons = SDL_GetMouseState(&fx, &fy);
    *x = (int) fx;
    *y = (int) fy;
    *state = AXB_modifier_state(SDL_GetModState()) | AXB_button_state(buttons);
    return;
} /* end AXB_query_pointer() */

#endif /* AX_BACKEND_SDL3 */
