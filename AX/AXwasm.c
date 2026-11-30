/***********************************************************************/
/* The WebAssembly backend. There is no window system and no blocking  */
/* event loop: the embedding page owns the canvas and the browser's    */
/* event loop. It                                                      */
/*   - feeds mouse, wheel and key events in with atomeye_wasm_*(),     */
/*   - calls atomeye_wasm_step() (A3/cui.c) once per animation frame,  */
/*   - and copies the RGBA frame at atomeye_wasm_pixels() to a canvas  */
/*     whenever atomeye_wasm_frame() has changed.                      */
/* See wasm/ for the JavaScript side.                                  */
/***********************************************************************/

#include "AX.h"

#ifdef AX_BACKEND_WASM

#ifdef __EMSCRIPTEN__
#include <emscripten.h>
#else
#define EMSCRIPTEN_KEEPALIVE
#endif

#define AXB_QUEUE_SIZE 256

struct AXB_Window
{
    int width, height;
    XEvent queue[AXB_QUEUE_SIZE];
    int head, count;
    /* where the pointer was last seen, and with which buttons and keys */
    int x, y;
    unsigned int state;
    /* the same as of the event being handled: the viewer asks where    */
    /* the pointer is while handling events that arrived a moment ago   */
    int event_x, event_y;
    unsigned int event_state;
    /* the last frame shown, as the R,G,B,A bytes a canvas wants */
    unsigned char *rgba;
    int rgba_width, rgba_height;
    int frame;
    char title[AX_MAXSTRSIZE];
};

static struct AXB_Window AXB_window = {AX_DEFWIDTH, AX_DEFHEIGHT};
static int AXB_is_open = 0;


int AXB_init (void) { return (0); }
void AXB_quit (void) {}

struct AXB_Window *AXB_open (const char *title, int width, int height)
{
    struct AXB_Window *w = &AXB_window;
    if (AXB_is_open) return (NULL);  /* one canvas, one window */
    AXB_is_open = 1;
    w->head = w->count = 0;
    strncpy (w->title, title ? title : "", AX_MAXSTRSIZE-1);
    return (w);
} /* end AXB_open() */


void AXB_close (struct AXB_Window *w)
{
    AXB_is_open = 0;
    return;
} /* end AXB_close() */


/* 0x00RRGGBB pixels to R,G,B,A bytes */
void AXB_present (struct AXB_Window *w, const void *pixels,
                  int width, int height)
{
    int i, npixel = width * height;
    const unsigned int *src = (const unsigned int *) pixels;
    unsigned char *dst;
    if ( (w->rgba == NULL) || (w->rgba_width != width) ||
         (w->rgba_height != height) )
    {
        dst = (unsigned char *) realloc (w->rgba, npixel > 0 ? 4*npixel : 4);
        if (dst == NULL) return;
        w->rgba = dst;
        w->rgba_width = width;
        w->rgba_height = height;
    }
    for (dst=w->rgba,i=0; i<npixel; i++,dst+=4)
    {
        dst[0] = (unsigned char) (src[i] >> 16);
        dst[1] = (unsigned char) (src[i] >> 8);
        dst[2] = (unsigned char)  src[i];
        dst[3] = 0xff;
    }
    w->frame++;
    return;
} /* end AXB_present() */


int AXB_pending (struct AXB_Window *w) { return (w->count); }

void AXB_next_event (struct AXB_Window *w, XEvent *event)
{
    if (w->count == 0)
    { /* nothing can arrive while we wait: never block */
        memset (event, 0, sizeof(XEvent));
        event->type = Expose;
        event->xexpose.display = w;
        event->xexpose.window = AXB_WINDOW_ID;
        return;
    }
    *event = w->queue[w->head];
    w->head = (w->head + 1) % AXB_QUEUE_SIZE;
    w->count--;
    if (event->type != Expose)
    {
        w->event_x = event->xkey.x;
        w->event_y = event->xkey.y;
        w->event_state = event->xkey.state;
    }
    return;
} /* end AXB_next_event() */


static XEvent *AXB_enqueue (struct AXB_Window *w, int type, double ms)
{
    XEvent *event;
    if (!AXB_is_open || (w->count == AXB_QUEUE_SIZE)) return (NULL);
    event = w->queue + (w->head + w->count) % AXB_QUEUE_SIZE;
    w->count++;
    memset (event, 0, sizeof(XEvent));
    event->type = type;
    event->xkey.display = w;
    event->xkey.window = AXB_WINDOW_ID;
    event->xkey.time = (Time) ms;
    event->xkey.x = w->x;
    event->xkey.y = w->y;
    event->xkey.state = w->state;
    return (event);
} /* end AXB_enqueue() */


void AXB_wake (struct AXB_Window *w)
{
    AXB_enqueue (w, Expose, 0);
    return;
} /* end AXB_wake() */


void AXB_set_title (struct AXB_Window *w, const char *title)
{
    strncpy (w->title, title ? title : "", AX_MAXSTRSIZE-1);
    return;
} /* end AXB_set_title() */


void AXB_get_size (struct AXB_Window *w, int *width, int *height)
{
    *width = w->width;
    *height = w->height;
    return;
} /* end AXB_get_size() */


void AXB_resize (struct AXB_Window *w, int width, int height)
{
    w->width = width;
    w->height = height;
    return;
} /* end AXB_resize() */


void AXB_raise (struct AXB_Window *w) {}
void AXB_iconify (struct AXB_Window *w) {}

void AXB_query_pointer (struct AXB_Window *w, int *x, int *y,
                        unsigned int *state)
{
    *x = w->event_x;
    *y = w->event_y;
    *state = w->event_state;
    return;
} /* end AXB_query_pointer() */


/** What the embedding page calls **/

/* "buttons" and "modifiers" as in a DOM MouseEvent: buttons has bit 0 */
/* for the left, 1 for the right and 2 for the middle button;          */
/* modifiers has bit 0 for Shift, 1 for Control, 2 for Alt, 3 for Meta */
/* and 4 for Caps Lock.                                                */
static unsigned int AXB_state (int buttons, int modifiers)
{
    unsigned int state = 0;
    if (buttons & 1) state |= Button1Mask;
    if (buttons & 4) state |= Button2Mask;
    if (buttons & 2) state |= Button3Mask;
    if (modifiers & 1)  state |= ShiftMask;
    if (modifiers & 2)  state |= ControlMask;
    if (modifiers & 12) state |= Mod1Mask;
    if (modifiers & 16) state |= LockMask;
    return (state);
} /* end AXB_state() */


/* The canvas is, or should be, this size. May be called before the */
/* viewer starts, to choose the size it starts with.                */
EMSCRIPTEN_KEEPALIVE void atomeye_wasm_resize (int width, int height)
{
    struct AXB_Window *w = &AXB_window;
    if ((width < 16) || (height < 16)) return;
    w->width = width;
    w->height = height;
    /* the viewer checks the window size on every Expose */
    AXB_enqueue (w, Expose, 0);
    return;
} /* end atomeye_wasm_resize() */


/* kind: 0 = moved, 1 = button pressed, 2 = button released;          */
/* button: 1 left, 2 middle, 3 right; buttons: those down afterwards. */
EMSCRIPTEN_KEEPALIVE void atomeye_wasm_mouse
(int kind, int x, int y, int button, int buttons, int modifiers, double ms)
{
    struct AXB_Window *w = &AXB_window;
    XEvent *event;
    w->x = x;
    w->y = y;
    w->state = AXB_state (buttons, modifiers);
    if (kind == 0)
    {
        if (!buttons) return;
        /* only the latest position matters while dragging */
        if (w->count > 0)
        {
            event = w->queue + (w->head + w->count - 1) % AXB_QUEUE_SIZE;
            if (event->type == MotionNotify) w->count--;
        }
        AXB_enqueue (w, MotionNotify, ms);
    }
    else if ((event = AXB_enqueue(w, (kind==1) ? ButtonPress : ButtonRelease,
                                  ms)) != NULL)
        event->xbutton.button = (unsigned int) button;
    return;
} /* end atomeye_wasm_mouse() */


/* direction > 0: wheel turned away from the user */
EMSCRIPTEN_KEEPALIVE void atomeye_wasm_wheel
(int x, int y, int direction, int modifiers, double ms)
{
    struct AXB_Window *w = &AXB_window;
    XEvent *event;
    w->x = x;
    w->y = y;
    w->state = (w->state & (Button1Mask|Button2Mask|Button3Mask)) |
        AXB_state (0, modifiers);
    if ((event = AXB_enqueue(w, ButtonPress, ms)) != NULL)
        event->xbutton.button = (direction > 0) ? Button4 : Button5;
    return;
} /* end atomeye_wasm_wheel() */


/* keysym: the X key symbol of the key without modifiers (AXkeysym.h) */
EMSCRIPTEN_KEEPALIVE void atomeye_wasm_key
(int keysym, int modifiers, double ms)
{
    struct AXB_Window *w = &AXB_window;
    XEvent *event;
    w->state = (w->state & (Button1Mask|Button2Mask|Button3Mask)) |
        AXB_state (0, modifiers);
    if ((event = AXB_enqueue(w, KeyPress, ms)) != NULL)
        event->xkey.keycode = (unsigned int) keysym;
    return;
} /* end atomeye_wasm_key() */


/* Ask the user for the argument of a command started from the keyboard. */
/* The page supplies Module.atomeyePrompt(prompt, default), returning a   */
/* string, or null for the default. The caller frees the answer.          */
#ifdef __EMSCRIPTEN__
EM_JS_DEPS(atomeye_wasm_prompt_deps, "$stringToNewUTF8,$UTF8ToString");
EM_JS(char *, atomeye_wasm_prompt, (const char *prompt, const char *danswer), {
    var d = UTF8ToString(danswer), a = null;
    if (Module["atomeyePrompt"])
        a = Module["atomeyePrompt"](UTF8ToString(prompt).trim(), d);
    if (a === null || a === undefined || a === "") a = d;
    return stringToNewUTF8(String(a));
});
#else
char *atomeye_wasm_prompt (const char *prompt, const char *danswer)
{ return (strdup(danswer)); }
#endif


EMSCRIPTEN_KEEPALIVE unsigned char *atomeye_wasm_pixels (void)
{ return (AXB_window.rgba); }
EMSCRIPTEN_KEEPALIVE int atomeye_wasm_width (void)
{ return (AXB_window.rgba_width); }
EMSCRIPTEN_KEEPALIVE int atomeye_wasm_height (void)
{ return (AXB_window.rgba_height); }
/* incremented every time a new frame is shown */
EMSCRIPTEN_KEEPALIVE int atomeye_wasm_frame (void)
{ return (AXB_window.frame); }
EMSCRIPTEN_KEEPALIVE const char *atomeye_wasm_title (void)
{ return (AXB_window.title); }

#endif /* AX_BACKEND_WASM */
