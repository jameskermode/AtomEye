/***********************************************************************/
/* Native Windows: select() for C file descriptors. Include this after */
/* every other header in a source file that calls select(): the names  */
/* are also Winsock's, which other headers may bring in.               */
/***********************************************************************/
#ifndef _win32select_h
#define _win32select_h
#ifdef _WIN32
#include <sys/time.h>

/** select() on C file descriptors rather than Winsock's sockets: a     */
/** disk file is always ready, a pipe when it has data (or has closed), */
/** the console when a key has been pressed.                            */
typedef struct { unsigned long long bits; } win32compat_fd_set;
#undef fd_set
#undef select
#undef FD_ZERO
#undef FD_SET
#undef FD_CLR
#undef FD_ISSET
#define fd_set win32compat_fd_set
#define FD_ZERO(set)     ((set)->bits = 0)
#define FD_SET(fd,set)   ((set)->bits |=  (1ULL << (fd)))
#define FD_CLR(fd,set)   ((set)->bits &= ~(1ULL << (fd)))
#define FD_ISSET(fd,set) (((set)->bits >> (fd)) & 1)
int win32compat_select (int nfds, win32compat_fd_set *readfds,
                        win32compat_fd_set *writefds,
                        win32compat_fd_set *exceptfds,
                        struct timeval *timeout);
#define select win32compat_select

#endif /* _WIN32 */
#endif
