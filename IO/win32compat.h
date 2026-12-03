/***********************************************************************/
/* Native Windows (MinGW-w64): the few POSIX things the code uses that */
/* Windows lacks. Implemented in win32compat.c. <windows.h> is kept    */
/* out of this header, as its many names clash with the code's own.    */
/***********************************************************************/
#ifndef _win32compat_h
#define _win32compat_h
#ifdef _WIN32

#include <io.h>
#include <direct.h>
#include <process.h>
#include <stddef.h>
#include <sys/time.h>

/* mkdir() takes no permissions */
#define mkdir(path,mode) _mkdir(path)

/* most open files at once (<sys/param.h>) */
#ifndef NOFILE
#define NOFILE 64
#endif

#include <string.h>
#include <stdlib.h>
#define bzero(p,n) memset((p),0,(n))
/* 31 random bits, like random(); rand() gives only 15 at a time */
#define random() \
  ((long)((((unsigned long)rand() & 0x7fff) << 16) ^ \
          (((unsigned long)rand() & 0x7fff) << 8) ^ \
           ((unsigned long)rand() & 0x7fff)) & 0x7fffffffL)
#define srandom(seed) srand(seed)
char *strsep (char **stringp, const char *delim);

/* no symbolic links or sockets among the files we look at */
#define lstat(path,buf) stat(path,buf)
#ifndef S_ISLNK
#define S_ISLNK(mode) 0
#endif
#ifndef S_ISSOCK
#define S_ISSOCK(mode) 0
#endif
#ifndef SIGPIPE
#define SIGPIPE (-1)   /* signal() just fails */
#endif
char *ttyname (int fd);

/** getrusage(): processor time and peak memory of this process **/
#define RUSAGE_SELF 0
struct rusage
{
    struct timeval ru_utime, ru_stime;
    long ru_maxrss;  /* in kilobytes, as on Linux */
};
int getrusage (int who, struct rusage *usage);

/** glob(): wildcards in the last component of a path only **/
typedef struct
{
    size_t gl_pathc;
    char **gl_pathv;
    size_t gl_offs;
} glob_t;
#define GLOB_ERR     1
#define GLOB_APPEND  2
#define GLOB_TILDE   4
#define GLOB_NOMATCH 3
int glob (const char *pattern, int flags,
          int (*errfunc)(const char *path, int err), glob_t *pglob);
void globfree (glob_t *pglob);

/** A program started with what it writes coming to us, and with    **/
/** "input" what we write going to it (if not, it has nothing to   **/
/** read): 1 if it was started, with file descriptors to read from **/
/** and (or -1) to write to, binary both.                          **/
int win32compat_spawn (char *const argv[], int input, void **process,
                       int *from, int *to);
/* How many bytes can be read from it now, or will be within so many */
/* ms: -1 when it has gone                                           */
int win32compat_waiting (int from, int ms);
/* Wait for it to end, after stopping it with "stop": its exit status */
int win32compat_ended (void *process, int stop);

#endif /* _WIN32 */
#endif
