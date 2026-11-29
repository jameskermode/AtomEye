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

/** Xlib calls used by AtomEye; see AXcompat.c **/

int XPending (Display *display);
int XQLength (Display *display);
int XNextEvent (Display *display, XEvent *event);
Status XSendEvent (Display *display, Window w, Bool propagate,
                   long event_mask, XEvent *event);
KeySym XKeycodeToKeysym (Display *display, unsigned int keycode, int index);
KeySym XStringToKeysym (const char *string);
char *XKeysymToString (KeySym keysym);
Bool XQueryPointer (Display *display, Window w, Window *root, Window *child,
                    int *root_x, int *root_y, int *win_x, int *win_y,
                    unsigned int *mask);
Status XGetGeometry (Display *display, Drawable d, Window *root, int *x,
                     int *y, unsigned int *width, unsigned int *height,
                     unsigned int *border_width, unsigned int *depth);
Status XGetWindowAttributes (Display *display, Window w,
                             XWindowAttributes *attributes);
int XResizeWindow (Display *display, Window w, unsigned int width,
                   unsigned int height);
int XStoreName (Display *display, Window w, const char *name);
int XSetIconName (Display *display, Window w, const char *name);
int XRaiseWindow (Display *display, Window w);
int XLowerWindow (Display *display, Window w);
int XMapWindow (Display *display, Window w);
int XMapRaised (Display *display, Window w);
Status XIconifyWindow (Display *display, Window w, int screen);
int XDestroyWindow (Display *display, Window w);
int XCloseDisplay (Display *display);
int XSync (Display *display, Bool discard);
int XFlush (Display *display);
int XPutImage (Display *display, Drawable d, GC gc, XImage *image,
               int src_x, int src_y, int dest_x, int dest_y,
               unsigned int width, unsigned int height);
int XShmPutImage (Display *display, Drawable d, GC gc, XImage *image,
                  int src_x, int src_y, int dest_x, int dest_y,
                  unsigned int width, unsigned int height, Bool send_event);
Pixmap XCreatePixmap (Display *display, Drawable d, unsigned int width,
                      unsigned int height, unsigned int depth);
int XFreePixmap (Display *display, Pixmap pixmap);
GC XCreateGC (Display *display, Drawable d, unsigned long valuemask,
              void *values);
int XFreeGC (Display *display, GC gc);
int XFreeColormap (Display *display, Colormap colormap);
int XCopyArea (Display *display, Drawable src, Drawable dest, GC gc,
               int src_x, int src_y, unsigned int width,
               unsigned int height, int dest_x, int dest_y);
int XSetInputFocus (Display *display, Window focus, int revert_to,
                    Time time);
#define RevertToNone        0
#define RevertToPointerRoot 1
#define RevertToParent      2
Atom XInternAtom (Display *display, const char *name, Bool only_if_exists);
Status XSetWMProtocols (Display *display, Window w, Atom *protocols,
                        int count);
int XFree (void *data);
/* only reached for 8-bit visuals, which do not exist without Xlib */
int XQueryColor (Display *display, Colormap colormap, XColor *color);

/** Backend interface: one implementation is linked in **/

/* Start the window system; returns 0 if windows cannot be opened */
int AXB_init (void);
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
void AXB_get_size (struct AXB_Window *w, int *width, int *height);
void AXB_resize (struct AXB_Window *w, int width, int height);
void AXB_raise (struct AXB_Window *w);
void AXB_iconify (struct AXB_Window *w);
/* Pointer position in framebuffer pixels and modifier/button state bits */
void AXB_query_pointer (struct AXB_Window *w, int *x, int *y,
                        unsigned int *state);

#endif /* _AXcompat_h */
