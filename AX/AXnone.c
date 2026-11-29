/***********************************************************************/
/* The "none" backend: no window system at all. Windows cannot be      */
/* opened, so the viewer always renders offscreen, driven by scripts,  */
/* commands on standard input or the library interface.                */
/***********************************************************************/

#include "AX.h"

#ifdef AX_BACKEND_NONE

int AXB_init (void) { return (0); }
void AXB_quit (void) {}

struct AXB_Window *AXB_open (const char *title, int width, int height)
{
    return (NULL);
}

void AXB_close (struct AXB_Window *w) {}
void AXB_present (struct AXB_Window *w, const void *pixels,
                  int width, int height) {}
int AXB_pending (struct AXB_Window *w) { return (0); }
void AXB_next_event (struct AXB_Window *w, XEvent *event) {}
void AXB_wake (struct AXB_Window *w) {}
void AXB_set_title (struct AXB_Window *w, const char *title) {}
void AXB_get_size (struct AXB_Window *w, int *width, int *height) {}
void AXB_resize (struct AXB_Window *w, int width, int height) {}
void AXB_raise (struct AXB_Window *w) {}
void AXB_iconify (struct AXB_Window *w) {}
void AXB_query_pointer (struct AXB_Window *w, int *x, int *y,
                        unsigned int *state) {}

#endif /* AX_BACKEND_NONE */
