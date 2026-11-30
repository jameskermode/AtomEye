/***********************************************************************/
/* AXcompat: the part of the Xlib vocabulary that AtomEye is written   */
/* in, for builds without Xlib (AX_BACKEND_SDL3 and AX_BACKEND_NONE).  */
/*                                                                     */
/* The viewer was written directly against Xlib: its event loop reads  */
/* XEvents, its key bindings are X key symbols and it makes a handful  */
/* of Xlib calls. Rather than rewrite all of that, this header keeps   */
/* the same names with the same meaning and AXcompat.c implements them */
/* on top of a small backend interface (AXB_*, below). Only what the   */
/* code actually uses is provided.                                     */
/***********************************************************************/

#ifndef _AXcompat_h
#define _AXcompat_h

#include "AXkeysym.h"

typedef unsigned long XID;
typedef XID Window;
typedef XID Pixmap;
typedef XID Drawable;
typedef XID Colormap;
typedef XID KeySym;
typedef XID Atom;
typedef unsigned long Time;
typedef int Bool;
typedef int Status;
typedef void *GC;
typedef void *XPointer;

#ifndef True
#define True  1
#endif
#ifndef False
#define False 0
#endif
#define None        0L
#define NoSymbol    0L
#define CurrentTime 0L
#define Success     0

/* A "display" is one backend window; NULL means offscreen rendering */
typedef struct AXB_Window Display;

typedef struct { int class; } Visual;
#define TrueColor   4
#define DirectColor 5

typedef struct
{
    int width, height;
    char *data;
    int bytes_per_line;
    int bits_per_pixel;
    int byte_order;
    int bitmap_bit_order;
} XImage;
#define LSBFirst 0
#define MSBFirst 1

typedef struct
{
    long flags;
    int x, y;
    int width, height;
    int min_width, min_height;
    int max_width, max_height;
} XSizeHints;
#define PSize    (1L << 3)
#define PMinSize (1L << 4)
#define PMaxSize (1L << 5)

typedef struct
{
    long flags;
    Pixmap icon_pixmap;
} XWMHints;

typedef struct
{
    int x, y;
    int width, height;
    int depth;
    Visual *visual;
    int map_state;
} XWindowAttributes;
#define IsViewable 2

typedef struct { short x, y; } XPoint;
typedef struct { short x, y; unsigned short width, height; short angle1, angle2; } XArc;
typedef struct
{
    unsigned long pixel;
    unsigned short red, green, blue;
    char flags, pad;
} XColor;

/* Event types (X11 protocol numbers) */
#define KeyPress         2
#define KeyRelease       3
#define ButtonPress      4
#define ButtonRelease    5
#define MotionNotify     6
#define Expose           12
#define UnmapNotify      18
#define MapNotify        19
#define ConfigureNotify  22
#define ClientMessage    33

/* Event masks; accepted and ignored, every backend delivers all events */
#define KeyPressMask        (1L << 0)
#define KeyReleaseMask      (1L << 1)
#define ButtonPressMask     (1L << 2)
#define ButtonReleaseMask   (1L << 3)
#define PointerMotionMask   (1L << 6)
#define ButtonMotionMask    (1L << 13)
#define ExposureMask        (1L << 15)
#define StructureNotifyMask (1L << 17)

/* Modifier and button state bits */
#define ShiftMask   (1 << 0)
#define LockMask    (1 << 1)
#define ControlMask (1 << 2)
#define Mod1Mask    (1 << 3)
#define Mod2Mask    (1 << 4)
#define Mod3Mask    (1 << 5)
#define Mod4Mask    (1 << 6)
#define Mod5Mask    (1 << 7)
#define Button1Mask (1 << 8)
#define Button2Mask (1 << 9)
#define Button3Mask (1 << 10)
#define Button4Mask (1 << 11)
#define Button5Mask (1 << 12)

#define Button1 1
#define Button2 2
#define Button3 3
#define Button4 4   /* wheel up */
#define Button5 5   /* wheel down */

/* Every event starts with these members, as in Xlib. For key events, */
/* "keycode" holds the key symbol of the unmodified key directly.     */
#define AXB_EVENT_HEAD \
    int type; Display *display; Window window; Time time; \
    int x, y; unsigned int state

typedef struct { AXB_EVENT_HEAD; unsigned int keycode; } XKeyEvent;
typedef struct { AXB_EVENT_HEAD; unsigned int button; } XButtonEvent;
typedef struct { AXB_EVENT_HEAD; } XMotionEvent;
typedef struct { AXB_EVENT_HEAD; int width, height, count; } XExposeEvent;
typedef struct { AXB_EVENT_HEAD; int width, height; } XConfigureEvent;
typedef struct
{
    AXB_EVENT_HEAD;
    Atom message_type;
    int format;
    union { char b[20]; short s[10]; long l[5]; } data;
} XClientMessageEvent;

/* (the tag matches Xlib's, which SDL's headers forward-declare) */
typedef union _XEvent
{
    int type;
    XKeyEvent xkey;
    XButtonEvent xbutton;
    XMotionEvent xmotion;
    XExposeEvent xexpose;
    XConfigureEvent xconfigure;
    XClientMessageEvent xclient;
} XEvent;

/* The backend window is the only window there is; any other Drawable */
/* (see XCreatePixmap) is never shown.                                */
#define AXB_WINDOW_ID ((Window)1)

/* The one "atom" there is: sent as a ClientMessage when the user */
/* asks the window system to close the window.                    */
#define AXB_WM_DELETE_WINDOW ((Atom)1)

/** Xlib calls used by AtomEye **/

/* These are implemented in AXcompat.c under AXC_ names, with static    */
/* inline wrappers carrying the Xlib names. They must not be external   */
/* symbols called XNextEvent and so on: SDL itself may be linked to the */
/* real libX11, and would then end up calling ours instead.             */

#define RevertToNone        0
#define RevertToPointerRoot 1
#define RevertToParent      2

int AXC_XPending (Display *display);
static inline int XPending (Display *display)
{ return AXC_XPending (display); }

int AXC_XQLength (Display *display);
static inline int XQLength (Display *display)
{ return AXC_XQLength (display); }

int AXC_XNextEvent (Display *display, XEvent *event);
static inline int XNextEvent (Display *display, XEvent *event)
{ return AXC_XNextEvent (display, event); }

Status AXC_XSendEvent (Display *display, Window w, Bool propagate,
    long event_mask, XEvent *event);
static inline Status XSendEvent (Display *display, Window w,
    Bool propagate, long event_mask, XEvent *event)
{ return AXC_XSendEvent (display, w, propagate, event_mask, event); }

KeySym AXC_XKeycodeToKeysym (Display *display, unsigned int keycode,
    int index);
static inline KeySym XKeycodeToKeysym (Display *display,
    unsigned int keycode, int index)
{ return AXC_XKeycodeToKeysym (display, keycode, index); }

KeySym AXC_XStringToKeysym (const char *string);
static inline KeySym XStringToKeysym (const char *string)
{ return AXC_XStringToKeysym (string); }

char * AXC_XKeysymToString (KeySym keysym);
static inline char * XKeysymToString (KeySym keysym)
{ return AXC_XKeysymToString (keysym); }

Bool AXC_XQueryPointer (Display *display, Window w, Window *root,
    Window *child, int *root_x, int *root_y, int *win_x, int *win_y,
    unsigned int *mask);
static inline Bool XQueryPointer (Display *display, Window w,
    Window *root, Window *child, int *root_x, int *root_y, int *win_x,
    int *win_y, unsigned int *mask)
{
    return AXC_XQueryPointer (display, w, root, child, root_x, root_y, win_x,
    win_y, mask);
}

Status AXC_XGetGeometry (Display *display, Drawable d, Window *root,
    int *x, int *y, unsigned int *width, unsigned int *height,
    unsigned int *border_width, unsigned int *depth);
static inline Status XGetGeometry (Display *display, Drawable d,
    Window *root, int *x, int *y, unsigned int *width,
    unsigned int *height, unsigned int *border_width, unsigned int *depth)
{
    return AXC_XGetGeometry (display, d, root, x, y, width, height,
    border_width, depth);
}

Status AXC_XGetWindowAttributes (Display *display, Window w,
    XWindowAttributes *attributes);
static inline Status XGetWindowAttributes (Display *display, Window w,
    XWindowAttributes *attributes)
{ return AXC_XGetWindowAttributes (display, w, attributes); }

int AXC_XResizeWindow (Display *display, Window w, unsigned int width,
    unsigned int height);
static inline int XResizeWindow (Display *display, Window w,
    unsigned int width, unsigned int height)
{ return AXC_XResizeWindow (display, w, width, height); }

int AXC_XStoreName (Display *display, Window w, const char *name);
static inline int XStoreName (Display *display, Window w,
    const char *name)
{ return AXC_XStoreName (display, w, name); }

int AXC_XSetIconName (Display *display, Window w, const char *name);
static inline int XSetIconName (Display *display, Window w,
    const char *name)
{ return AXC_XSetIconName (display, w, name); }

int AXC_XRaiseWindow (Display *display, Window w);
static inline int XRaiseWindow (Display *display, Window w)
{ return AXC_XRaiseWindow (display, w); }

int AXC_XLowerWindow (Display *display, Window w);
static inline int XLowerWindow (Display *display, Window w)
{ return AXC_XLowerWindow (display, w); }

int AXC_XMapWindow (Display *display, Window w);
static inline int XMapWindow (Display *display, Window w)
{ return AXC_XMapWindow (display, w); }

int AXC_XMapRaised (Display *display, Window w);
static inline int XMapRaised (Display *display, Window w)
{ return AXC_XMapRaised (display, w); }

Status AXC_XIconifyWindow (Display *display, Window w, int screen);
static inline Status XIconifyWindow (Display *display, Window w,
    int screen)
{ return AXC_XIconifyWindow (display, w, screen); }

int AXC_XDestroyWindow (Display *display, Window w);
static inline int XDestroyWindow (Display *display, Window w)
{ return AXC_XDestroyWindow (display, w); }

int AXC_XCloseDisplay (Display *display);
static inline int XCloseDisplay (Display *display)
{ return AXC_XCloseDisplay (display); }

int AXC_XSync (Display *display, Bool discard);
static inline int XSync (Display *display, Bool discard)
{ return AXC_XSync (display, discard); }

int AXC_XFlush (Display *display);
static inline int XFlush (Display *display)
{ return AXC_XFlush (display); }

int AXC_XPutImage (Display *display, Drawable d, GC gc, XImage *image,
    int src_x, int src_y, int dest_x, int dest_y, unsigned int width,
    unsigned int height);
static inline int XPutImage (Display *display, Drawable d, GC gc,
    XImage *image, int src_x, int src_y, int dest_x, int dest_y,
    unsigned int width, unsigned int height)
{
    return AXC_XPutImage (display, d, gc, image, src_x, src_y, dest_x, dest_y,
    width, height);
}

int AXC_XShmPutImage (Display *display, Drawable d, GC gc, XImage *image,
    int src_x, int src_y, int dest_x, int dest_y, unsigned int width,
    unsigned int height, Bool send_event);
static inline int XShmPutImage (Display *display, Drawable d, GC gc,
    XImage *image, int src_x, int src_y, int dest_x, int dest_y,
    unsigned int width, unsigned int height, Bool send_event)
{
    return AXC_XShmPutImage (display, d, gc, image, src_x, src_y, dest_x,
    dest_y, width, height, send_event);
}

Pixmap AXC_XCreatePixmap (Display *display, Drawable d,
    unsigned int width, unsigned int height, unsigned int depth);
static inline Pixmap XCreatePixmap (Display *display, Drawable d,
    unsigned int width, unsigned int height, unsigned int depth)
{ return AXC_XCreatePixmap (display, d, width, height, depth); }

int AXC_XFreePixmap (Display *display, Pixmap pixmap);
static inline int XFreePixmap (Display *display, Pixmap pixmap)
{ return AXC_XFreePixmap (display, pixmap); }

GC AXC_XCreateGC (Display *display, Drawable d, unsigned long valuemask,
    void *values);
static inline GC XCreateGC (Display *display, Drawable d,
    unsigned long valuemask, void *values)
{ return AXC_XCreateGC (display, d, valuemask, values); }

int AXC_XFreeGC (Display *display, GC gc);
static inline int XFreeGC (Display *display, GC gc)
{ return AXC_XFreeGC (display, gc); }

int AXC_XFreeColormap (Display *display, Colormap colormap);
static inline int XFreeColormap (Display *display, Colormap colormap)
{ return AXC_XFreeColormap (display, colormap); }

int AXC_XCopyArea (Display *display, Drawable src, Drawable dest, GC gc,
    int src_x, int src_y, unsigned int width, unsigned int height,
    int dest_x, int dest_y);
static inline int XCopyArea (Display *display, Drawable src,
    Drawable dest, GC gc, int src_x, int src_y, unsigned int width,
    unsigned int height, int dest_x, int dest_y)
{
    return AXC_XCopyArea (display, src, dest, gc, src_x, src_y, width, height,
    dest_x, dest_y);
}

int AXC_XSetInputFocus (Display *display, Window focus, int revert_to,
    Time time);
static inline int XSetInputFocus (Display *display, Window focus,
    int revert_to, Time time)
{ return AXC_XSetInputFocus (display, focus, revert_to, time); }

Atom AXC_XInternAtom (Display *display, const char *name,
    Bool only_if_exists);
static inline Atom XInternAtom (Display *display, const char *name,
    Bool only_if_exists)
{ return AXC_XInternAtom (display, name, only_if_exists); }

Status AXC_XSetWMProtocols (Display *display, Window w, Atom *protocols,
    int count);
static inline Status XSetWMProtocols (Display *display, Window w,
    Atom *protocols, int count)
{ return AXC_XSetWMProtocols (display, w, protocols, count); }

int AXC_XFree (void *data);
static inline int XFree (void *data)
{ return AXC_XFree (data); }

int AXC_XQueryColor (Display *display, Colormap colormap, XColor *color);
static inline int XQueryColor (Display *display, Colormap colormap,
    XColor *color)
{ return AXC_XQueryColor (display, colormap, color); }

/** Backend interface: one implementation is linked in **/

/* Start the window system; returns 0 if windows cannot be opened */
int AXB_init (void);
/* Shut the window system down before the program exits */
void AXB_quit (void);
/* Open a window showing a width x height framebuffer; NULL on failure */
struct AXB_Window *AXB_open (const char *title, int width, int height);
void AXB_close (struct AXB_Window *w);
/* Show the framebuffer: rows of 32-bit 0x00RRGGBB pixels */
void AXB_present (struct AXB_Window *w, const void *pixels,
                  int width, int height);
/* Number of events waiting, without blocking */
int AXB_pending (struct AXB_Window *w);
/* Wait for the next event */
void AXB_next_event (struct AXB_Window *w, XEvent *event);
/* Make AXB_next_event() return an Expose event; callable from any thread */
void AXB_wake (struct AXB_Window *w);
void AXB_set_title (struct AXB_Window *w, const char *title);
#ifdef AX_BACKEND_SDL3
/* a document that started the program and comes as an event (macOS) */
int AXB_initial_file (char *name, int size, int milliseconds);
#endif
void AXB_get_size (struct AXB_Window *w, int *width, int *height);
void AXB_resize (struct AXB_Window *w, int width, int height);
void AXB_raise (struct AXB_Window *w);
void AXB_iconify (struct AXB_Window *w);
/* Pointer position in framebuffer pixels and modifier/button state bits */
void AXB_query_pointer (struct AXB_Window *w, int *x, int *y,
                        unsigned int *state);

#endif /* _AXcompat_h */
