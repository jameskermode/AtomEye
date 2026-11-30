/***********************************************************************/
/* Native Windows (MinGW-w64): see win32compat.h                       */
/***********************************************************************/
#ifdef _WIN32

#define WIN32_LEAN_AND_MEAN
#include <ctype.h>
#include <windows.h>
#include <psapi.h>
#include <io.h>
#include <stdio.h>
#include <stdarg.h>
#include <stdlib.h>
#include <string.h>
#include "win32compat.h"
#include "win32select.h"

static void filetime_to_timeval (const FILETIME *ft, struct timeval *tv)
{
    ULARGE_INTEGER t;  /* in units of 100 ns */
    t.LowPart = ft->dwLowDateTime;
    t.HighPart = ft->dwHighDateTime;
    tv->tv_sec = (long) (t.QuadPart / 10000000);
    tv->tv_usec = (long) ((t.QuadPart % 10000000) / 10);
}

int getrusage (int who, struct rusage *usage)
{
    FILETIME creation, exit, kernel, user;
    PROCESS_MEMORY_COUNTERS memory;
    memset (usage, 0, sizeof(*usage));
    if (GetProcessTimes(GetCurrentProcess(), &creation, &exit, &kernel, &user))
    {
        filetime_to_timeval (&user, &usage->ru_utime);
        filetime_to_timeval (&kernel, &usage->ru_stime);
    }
    if (GetProcessMemoryInfo(GetCurrentProcess(), &memory, sizeof(memory)))
        usage->ru_maxrss = (long) (memory.PeakWorkingSetSize / 1024);
    return (0);
}


static int compare_names (const void *a, const void *b)
{
    return (strcmp(*(char * const *)a, *(char * const *)b));
}

/* Whether a name matches a pattern of ordinary characters, "?", "*" */
/* and "[0-9]" (which is what numbered sequences of files are looked  */
/* for with, and which the wildcards of Windows do not have).         */
static int glob_match (const char *pattern, const char *name)
{
    for (; *pattern; pattern++, name++)
    {
        if (*pattern == '*')
        {
            for (; ; name++)
            {
                if (glob_match(pattern+1, name)) return (1);
                if (*name == 0) return (0);
            }
        }
        if (*name == 0) return (0);
        if (!strncmp(pattern, "[0-9]", 5))
        {
            if ((*name < '0') || (*name > '9')) return (0);
            pattern += 4;
        }
        else if ( (*pattern != '?') &&
                  (tolower((unsigned char)*pattern) !=
                   tolower((unsigned char)*name)) )
            return (0);
    }
    return (*name == 0);
}

int glob (const char *pattern, int flags,
          int (*errfunc)(const char *path, int err), glob_t *pglob)
{
    struct _finddata_t entry;
    intptr_t handle;
    const char *p, *base = pattern;
    char **names, *name, *wild, *w;
    size_t dirlen, first;

    if (!(flags & GLOB_APPEND))
    {
        pglob->gl_pathc = 0;
        pglob->gl_pathv = NULL;
    }
    first = pglob->gl_pathc;
    for (p=pattern; *p; p++)
        if ((*p == '/') || (*p == '\\') || (*p == ':')) base = p + 1;
    dirlen = (size_t) (base - pattern);

    /* ask Windows with "?" for each "[0-9]", and check its answers */
    wild = (char *) malloc (strlen(pattern) + 1);
    if (wild == NULL) return (GLOB_NOMATCH);
    for (p=pattern, w=wild; *p; )
        if (!strncmp(p, "[0-9]", 5)) { *w++ = '?'; p += 5; }
        else *w++ = *p++;
    *w = 0;
    handle = _findfirst (wild, &entry);
    free (wild);
    if (handle == -1) return (GLOB_NOMATCH);
    do
    {
        if (!strcmp(entry.name, ".") || !strcmp(entry.name, "..")) continue;
        if (!glob_match(base, entry.name)) continue;
        names = (char **) realloc (pglob->gl_pathv,
                                   (pglob->gl_pathc + 2) * sizeof(char *));
        name = (char *) malloc (dirlen + strlen(entry.name) + 1);
        if ((names == NULL) || (name == NULL))
        {
            if (names) pglob->gl_pathv = names;
            free (name);
            break;
        }
        memcpy (name, pattern, dirlen);
        strcpy (name + dirlen, entry.name);
        pglob->gl_pathv = names;
        names[pglob->gl_pathc++] = name;
        names[pglob->gl_pathc] = NULL;
    } while (_findnext(handle, &entry) == 0);
    _findclose (handle);
    if (pglob->gl_pathc == first) return (GLOB_NOMATCH);
    /* POSIX glob() returns the names of each call sorted */
    qsort (pglob->gl_pathv + first, pglob->gl_pathc - first,
           sizeof(char *), compare_names);
    return (0);
}

void globfree (glob_t *pglob)
{
    size_t i;
    for (i=0; i<pglob->gl_pathc; i++) free (pglob->gl_pathv[i]);
    free (pglob->gl_pathv);
    pglob->gl_pathc = 0;
    pglob->gl_pathv = NULL;
}

/* Stand-ins for fjoin.c and jterm.c, which fork() helper processes to */
/* copy one stream to several or to a new terminal window. The viewer  */
/* does not use them. A "joined" stream is just the first of them.     */
FILE *fjoin (int number_of_streams, ...)
{
    va_list ap;
    FILE *first;
    va_start (ap, number_of_streams);
    first = va_arg (ap, FILE *);
    va_end (ap);
    return (first);
}
void fbreakup (FILE *fp) {}
int jopen (FILE *in, FILE *out, char *display) { return (-1); }
void jclose (int pid) {}


char *strsep (char **stringp, const char *delim)
{
    char *start = *stringp, *end;
    if (start == NULL) return (NULL);
    end = start + strcspn (start, delim);
    if (*end)
    {
        *end = 0;
        *stringp = end + 1;
    }
    else *stringp = NULL;
    return (start);
}


char *ttyname (int fd)
{
    return (_isatty(fd) ? "CON" : NULL);
}


/* has a key been pressed in the console? (other console events, such */
/* as mouse movement, would make a read block)                        */
static int console_has_key (HANDLE h)
{
    INPUT_RECORD records[64];
    DWORD i, n = 0;
    for (;;)
    {
        if (!PeekConsoleInputA(h, records, 64, &n) || (n == 0)) return (0);
        for (i=0; i<n; i++)
            if ( (records[i].EventType == KEY_EVENT) &&
                 records[i].Event.KeyEvent.bKeyDown ) return (1);
        /* nothing but noise: discard it and look again */
        ReadConsoleInputA (h, records, n, &n);
    }
}

static int fd_is_ready (int fd)
{
    HANDLE h = (HANDLE) _get_osfhandle (fd);
    DWORD available = 0;
    if (h == INVALID_HANDLE_VALUE) return (1);  /* let the read fail */
    switch (GetFileType(h))
    {
        case FILE_TYPE_PIPE:
            /* failure means the other end has gone: the read sees EOF */
            if (!PeekNamedPipe(h, NULL, 0, NULL, &available, NULL)) return (1);
            return (available > 0);
        case FILE_TYPE_CHAR:
            /* the console, or something like NUL that reads as EOF */
            return (GetConsoleMode(h, &available) ? console_has_key(h) : 1);
        default:
            return (1);
    }
}

int win32compat_select (int nfds, win32compat_fd_set *readfds,
                        win32compat_fd_set *writefds,
                        win32compat_fd_set *exceptfds,
                        struct timeval *timeout)
{
    win32compat_fd_set ready;
    int fd, count = 0;
    double wait_ms = timeout ?
        timeout->tv_sec * 1000. + timeout->tv_usec / 1000. : -1.;
    ULONGLONG start = GetTickCount64();
    if (exceptfds) exceptfds->bits = 0;
    for (;;)
    {
        ready.bits = 0;
        if (readfds)
            for (fd=0; (fd<nfds) && (fd<64); fd++)
                if (FD_ISSET(fd, readfds) && fd_is_ready(fd))
                {
                    FD_SET(fd, &ready);
                    count++;
                }
        /* files can always be written to */
        if (writefds)
            for (fd=0; (fd<nfds) && (fd<64); fd++)
                if (FD_ISSET(fd, writefds)) count++;
        if (count || ((wait_ms >= 0) &&
                      ((double)(GetTickCount64() - start) >= wait_ms))) break;
        Sleep (1);
    }
    if (readfds) *readfds = ready;
    return (count);
}

#endif /* _WIN32 */
