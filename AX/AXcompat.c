/***********************************************************************/
/* AXcompat: the Xlib calls AtomEye makes, implemented on the backend  */
/* interface declared in AXcompat.h, for builds without Xlib.          */
/*                                                                     */
/* A NULL Display means offscreen rendering: every call is then a      */
/* harmless no-op, as the scripting interface already expects.         */
/***********************************************************************/

#include "AX.h"

#ifndef AX_BACKEND_X11

static struct { char *name; KeySym keysym; } AX_keysym_table[] = {
    AX_KEYSYM_TABLE
};

KeySym XStringToKeysym (const char *string)
{
    int i;
    if (string == NULL) return (NoSymbol);
    for (i=0; AX_keysym_table[i].name; i++)
        if (!strcmp(string, AX_keysym_table[i].name))
            return (AX_keysym_table[i].keysym);
    return (NoSymbol);
} /* end XStringToKeysym() */


char *XKeysymToString (KeySym keysym)
{
    int i;
    for (i=0; AX_keysym_table[i].name; i++)
        if (AX_keysym_table[i].keysym == keysym)
            return (AX_keysym_table[i].name);
    return (NULL);
} /* end XKeysymToString() */


/* Key events carry the key symbol of the unmodified key as their */
/* "keycode"; a nonzero index asks for the shifted symbol.        */
KeySym XKeycodeToKeysym (Display *display, unsigned int keycode, int index)
{
    if (index && (keycode >= XK_a) && (keycode <= XK_z))
        return ((KeySym)(keycode - XK_a + XK_A));
    return ((KeySym) keycode);
} /* end XKeycodeToKeysym() */


int XPending (Display *display)
{
    return (display ? AXB_pending(display) : 0);
} /* end XPending() */


int XQLength (Display *display)
{
    return (display ? AXB_pending(display) : 0);
} /* end XQLength() */


int XNextEvent (Display *display, XEvent *event)
{
    memset (event, 0, sizeof(XEvent));
    if (display) AXB_next_event (display, event);
    return (0);
} /* end XNextEvent() */


/* Only used to wake up the event loop of a window from another thread */
Status XSendEvent (Display *display, Window w, Bool propagate,
                   long event_mask, XEvent *event)
{
    if (display) AXB_wake (display);
    return (1);
} /* end XSendEvent() */


Bool XQueryPointer (Display *display, Window w, Window *root, Window *child,
                    int *root_x, int *root_y, int *win_x, int *win_y,
                    unsigned int *mask)
{
    if (display == NULL) return (False);
    AXB_query_pointer (display, win_x, win_y, mask);
    *root = None;
    *child = None;
    *root_x = *win_x;
    *root_y = *win_y;
    return (True);
} /* end XQueryPointer() */


Status XGetGeometry (Display *display, Drawable d, Window *root, int *x,
                     int *y, unsigned int *width, unsigned int *height,
                     unsigned int *border_width, unsigned int *depth)
{
    int w = 0, h = 0;
    if (display == NULL) return (0);
    AXB_get_size (display, &w, &h);
    *root = None;
    *x = 0;
    *y = 0;
    *width = w;
    *height = h;
    *border_width = 0;
    *depth = 32;
    return (1);
} /* end XGetGeometry() */


Status XGetWindowAttributes (Display *display, Window w,
                             XWindowAttributes *attributes)
{
    int width = 0, height = 0;
    memset (attributes, 0, sizeof(XWindowAttributes));
    if (display) AXB_get_size (display, &width, &height);
    attributes->width = width;
    attributes->height = height;
    attributes->depth = 32;
    attributes->map_state = IsViewable;
    return (1);
} /* end XGetWindowAttributes() */


int XResizeWindow (Display *display, Window w, unsigned int width,
                   unsigned int height)
{
    if (display && (w == AXB_WINDOW_ID))
        AXB_resize (display, (int)width, (int)height);
    return (0);
} /* end XResizeWindow() */


int XStoreName (Display *display, Window w, const char *name)
{
    if (display && (w == AXB_WINDOW_ID)) AXB_set_title (display, name);
    return (0);
} /* end XStoreName() */


int XSetIconName (Display *display, Window w, const char *name)
{
    return (0);
} /* end XSetIconName() */


int XRaiseWindow (Display *display, Window w)
{
    if (display && (w == AXB_WINDOW_ID)) AXB_raise (display);
    return (0);
} /* end XRaiseWindow() */


int XLowerWindow (Display *display, Window w)
{
    return (0);
} /* end XLowerWindow() */


int XMapWindow (Display *display, Window w)
{
    return (0);
} /* end XMapWindow() */


int XMapRaised (Display *display, Window w)
{
    return (XRaiseWindow(display, w));
} /* end XMapRaised() */


Status XIconifyWindow (Display *display, Window w, int screen)
{
    if (display && (w == AXB_WINDOW_ID)) AXB_iconify (display);
    return (1);
} /* end XIconifyWindow() */


int XDestroyWindow (Display *display, Window w)
{
    return (0);   /* the window goes away in XCloseDisplay() */
} /* end XDestroyWindow() */


int XCloseDisplay (Display *display)
{
    if (display) AXB_close (display);
    return (0);
} /* end XCloseDisplay() */


int XSync (Display *display, Bool discard)
{
    return (0);
} /* end XSync() */


int XFlush (Display *display)
{
    return (0);
} /* end XFlush() */


/* Show the framebuffer, but only when it is aimed at the window: */
/* high-resolution captures render into a "pixmap" instead.       */
int XPutImage (Display *display, Drawable d, GC gc, XImage *image,
               int src_x, int src_y, int dest_x, int dest_y,
               unsigned int width, unsigned int height)
{
    if (display && image && (d == AXB_WINDOW_ID))
        AXB_present (display, image->data, image->width, image->height);
    return (0);
} /* end XPutImage() */


int XShmPutImage (Display *display, Drawable d, GC gc, XImage *image,
                  int src_x, int src_y, int dest_x, int dest_y,
                  unsigned int width, unsigned int height, Bool send_event)
{
    return (XPutImage(display, d, gc, image, src_x, src_y, dest_x, dest_y,
                      width, height));
} /* end XShmPutImage() */


int XCopyArea (Display *display, Drawable src, Drawable dest, GC gc,
               int src_x, int src_y, unsigned int width,
               unsigned int height, int dest_x, int dest_y)
{
    return (0);
} /* end XCopyArea() */


/* Any Drawable other than the window is a place to render to */
/* without showing it; nothing needs to be allocated for it.  */
Pixmap XCreatePixmap (Display *display, Drawable d, unsigned int width,
                      unsigned int height, unsigned int depth)
{
    return ((Pixmap)(AXB_WINDOW_ID + 1));
} /* end XCreatePixmap() */


int XFreePixmap (Display *display, Pixmap pixmap)
{
    return (0);
} /* end XFreePixmap() */


GC XCreateGC (Display *display, Drawable d, unsigned long valuemask,
              void *values)
{
    return (NULL);
} /* end XCreateGC() */


int XFreeGC (Display *display, GC gc)
{
    return (0);
} /* end XFreeGC() */


int XFreeColormap (Display *display, Colormap colormap)
{
    return (0);
} /* end XFreeColormap() */


int XSetInputFocus (Display *display, Window focus, int revert_to,
                    Time time)
{
    return (0);
} /* end XSetInputFocus() */


Atom XInternAtom (Display *display, const char *name, Bool only_if_exists)
{
    if (name && !strcmp(name, "WM_DELETE_WINDOW"))
        return (AXB_WM_DELETE_WINDOW);
    return (None);
} /* end XInternAtom() */


Status XSetWMProtocols (Display *display, Window w, Atom *protocols,
                        int count)
{
    return (1);
} /* end XSetWMProtocols() */


int XFree (void *data)
{
    free (data);
    return (1);
} /* end XFree() */


int XQueryColor (Display *display, Colormap colormap, XColor *color)
{
    color->red = color->green = color->blue =
        (unsigned short)((color->pixel & 0xff) * 257);
    return (1);
} /* end XQueryColor() */

#endif /* !AX_BACKEND_X11 */
