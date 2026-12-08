/**********************************************************************/
/* Configurations that are somewhere else                             */
/*                                                                    */
/*   A host:path/to/file.xyz           through ssh                    */
/*   A user@host:run/00100.cfg                                        */
/*   A https://example.org/file.xyz    through curl                   */
/*                                                                    */
/* The file is copied to a temporary directory by the ssh or curl     */
/* program of this computer and the copy is shown (of a large         */
/* Extended XYZ file through ssh only the frames that are asked for   */
/* are copied: see REMOTE_PARTIAL below). Nothing is linked            */
/* in for this: ssh is the user's own, with their ~/.ssh/config,      */
/* keys, agent and jump hosts.                                        */
/*                                                                    */
/* James Kermode's fork of AtomEye, 2026.                             */
/**********************************************************************/

#include "A.h"
#include <sys/stat.h>

#if defined(AX_BACKEND_WASM)

/* nothing to run programs with in a browser; the page fetches */
int Remote_localize (char *name, int size) { return (0); }
int Remote_refresh (const char *name) { return (0); }
const char *Remote_origin (const char *name) { return (NULL); }

#else

#include <fcntl.h>
#include <errno.h>
/* a copy of which only what is asked for is here: see below */
#ifdef HAVE_EXTXYZ
#define REMOTE_PARTIAL
#include <pthread.h>
#include <zlib.h>
#endif
#ifdef _WIN32
#include <process.h>
#include <io.h>
#include <direct.h>
#include <win32compat.h>
#else
#include <unistd.h>
#include <spawn.h>
#include <sys/wait.h>
#include <sys/socket.h>
#include <signal.h>
#include <poll.h>
extern char **environ;
#endif
/* a large trajectory is fetched frame by frame through ssh: see below */
#ifdef REMOTE_PARTIAL
#define REMOTE_SSH_FRAMES
#endif

#define REMOTE_NONE 0
#define REMOTE_URL  1
#define REMOTE_SSH  2
#define REMOTE_ZIP  3  /* a .zip here with a file for each frame */
#define REMOTE_ASE  4  /* a file here that ASE reads and writes out again */
#define REMOTE_MAX  256
#define REMOTE_PATH (MAX_FILENAME_SIZE + 64)

#ifdef REMOTE_PARTIAL
/* A file of which the frames are fetched as they are asked for */
typedef struct
{
    int pid;             /* the ssh that is asked, or 0 */
    int fd;              /* from it, */
    int to;              /* and to it (on most systems the same) */
    void *process;       /* what Windows knows it as */
    char buf[65536];     /* read from it and not yet used */
    int buf_n, buf_i;
    long long size;      /* of the file there */
    long long mtime;     /* its time there, as it says */
    long long stamp;     /* goes up when the file there has changed */
    long long *start;    /* where the frames known of start */
    int n, n_alloc;
    /* what of it is here: the copy is those pieces one after another */
    /* as they came, so that it takes the room of what was looked at  */
    struct RemoteGot { long long from, len, at; } *got;
    int n_got, n_got_alloc;
    long long end;       /* how long the copy is */
    long long next;      /* where the search for more goes on */
    int complete;        /* the file there has been read to its end */
    /* a .zip here, each frame a file in it: where that file's entry */
    /* is, its size there and unpacked, how it is packed, its sum    */
    int zip;
    /* a file that ASE converts: the copy is what it has written so  */
    /* far, pid is the Python that does it and fd what it says       */
    int ase;
    /* a file at a URL whose server gives the parts of it asked for: */
    /* the URL, and a file here that curl puts each part in          */
    char *url, *part;
    long long block;     /* how much is asked for to look for frames */
    /* what has been fetched after the last whole frame known of */
    unsigned char *pending;
    long long pending_n;
    long long archive;   /* its size */
    long long *z_at, *z_packed, *z_size;
    int *z_method, *z_head;
    unsigned long *z_crc;
} RemoteFrames;
#endif

static struct
{
    char *spec;   /* as given, without a frame */
    char *local;  /* the copy */
    int kind;
#ifdef REMOTE_PARTIAL
    RemoteFrames *frames;  /* NULL: the copy is the whole file */
#endif
} remote_table[REMOTE_MAX];
static int remote_count = 0;
static char remote_dir[REMOTE_PATH] = "";


/* What a name without frame suffix is: a file here, a URL, or host:path */
static int remote_kind (const char *name)
{
    const char *colon, *p;
    struct stat st;
    if ( !strncmp(name, "http://", 7) || !strncmp(name, "https://", 8) ||
         !strncmp(name, "ftp://", 6) )
        return (REMOTE_URL);
    colon = strchr(name, ':');
    /* (one letter before the colon is a Windows drive) */
    if ( (colon == NULL) || (colon - name < 2) || (colon[1] == EOS) )
        return (REMOTE_NONE);
    for (p=name; p<colon; p++)
        if ( !isalnum((unsigned char)*p) && (strchr("._-@", *p) == NULL) )
            return (REMOTE_NONE);
    if ( (name[0] == '-') || (name[0] == '.') ) return (REMOTE_NONE);
    /* a file of that name here comes first */
    if (stat(name, &st) == 0) return (REMOTE_NONE);
    return (REMOTE_SSH);
} /* end remote_kind() */


/* Run a program and wait for it, with its output in a file if one is */
/* named. Returns its exit status, or -1 if it could not be started.  */
static int remote_run (char *argv[], const char *output)
{
#ifdef _WIN32
    int saved = -1, fd, status;
    fflush (stdout);
    if (output != NULL)
    {
        fd = _open (output, _O_WRONLY|_O_CREAT|_O_TRUNC|_O_BINARY, 0600);
        if (fd < 0) return (-1);
        saved = _dup(1);
        _dup2 (fd, 1);
        _close (fd);
    }
    status = (int) _spawnvp (_P_WAIT, argv[0], (const char * const *) argv);
    if (saved >= 0)
    {
        _dup2 (saved, 1);
        _close (saved);
    }
    return (status);
#else
    posix_spawn_file_actions_t actions;
    pid_t pid;
    int status, error;
    fflush (stdout);
    posix_spawn_file_actions_init (&actions);
    /* (not the terminal the viewer reads its commands from) */
    posix_spawn_file_actions_addopen (&actions, 0, "/dev/null", O_RDONLY, 0);
    if (output != NULL)
        posix_spawn_file_actions_addopen
            (&actions, 1, output, O_WRONLY|O_CREAT|O_TRUNC, 0600);
    error = posix_spawnp (&pid, argv[0], &actions, NULL, argv, environ);
    posix_spawn_file_actions_destroy (&actions);
    if (error != 0) return (-1);
    while (waitpid(pid, &status, 0) < 0)
        if (errno != EINTR) return (-1);
    if (!WIFEXITED(status)) return (-1);
    /* (what the shell would have said for a program that is not there) */
    return ((WEXITSTATUS(status) == 127) ? -1 : WEXITSTATUS(status));
#endif
} /* end remote_run() */


/* Copy what spec names to the file local; TRUE if that worked */
static int remote_fetch (const char *spec, int kind, const char *local)
{
    char *argv[12], host[REMOTE_PATH], command[2*REMOTE_PATH+64], *q;
    const char *path, *p, *program;
    int status, i = 0;

    for (p=spec; *p; p++)
        if ((unsigned char)*p < 32)
        {
            printf ("\n** %s: **\n** not a name that can be asked for. **\n",
                    spec);
            return (FALSE);
        }
    if (kind == REMOTE_URL)
    {
        program = "curl";
        argv[i++] = "curl";
        argv[i++] = "--fail";
        argv[i++] = "--silent";
        argv[i++] = "--show-error";
        argv[i++] = "--location";
        argv[i++] = "--output";
        argv[i++] = (char *) local;
        argv[i++] = (char *) spec;
        argv[i] = NULL;
        status = remote_run (argv, NULL);
    }
    else
    {
        program = "ssh";
        path = strchr(spec, ':') + 1;
        snprintf (host, sizeof(host), "%.*s", (int)(path-1-spec), spec);
        /* for the shell at the other end: 'path', and ' as '\''; a */
        /* leading ~/ is left for it to expand                       */
        q = command;
        q += sprintf (q, "cat ");
        if ( (path[0] == '~') && (path[1] == '/') )
        {
            q += sprintf (q, "~/");
            path += 2;
        }
        *q++ = '\'';
        for (p=path; *p && (q < command+sizeof(command)-8); p++)
            if (*p == '\'') q += sprintf (q, "'\\''");
            else *q++ = *p;
        *q++ = '\'';
        *q = EOS;
#ifdef _WIN32
        /* the arguments are joined into one line again there */
        if (strchr(command, '"') != NULL)
        {
            printf ("\n** %s: **\n** a name with \" in it cannot be asked "
                    "for here. **\n", spec);
            return (FALSE);
        }
        memmove (command+1, command, strlen(command)+1);
        command[0] = '"';
        strcat (command, "\"");
#endif
        argv[i++] = "ssh";
        argv[i++] = "-T";
        argv[i++] = "-C";  /* (text, of which half and more goes) */
#ifdef _WIN32
        argv[i++] = "-n";
#endif
        argv[i++] = host;
        argv[i++] = command;
        argv[i] = NULL;
        status = remote_run (argv, local);
    }
    if (status == 0) return (TRUE);
    remove (local);
    if (status < 0)
        printf ("\n** %s: **\n** this needs the program \"%s\", which could "
                "not be run. **\n", spec, program);
    else
        printf ("\n** %s: **\n** %s could not get it (status %d). **\n",
                spec, program, status);
    return (FALSE);
} /* end remote_fetch() */


#ifdef REMOTE_PARTIAL
/**********************************************************************/
/* Copies of which only what is asked for is here                      */
/*                                                                     */
/* Two kinds of trajectory are shown from a copy that holds only the   */
/* frames that were looked at: a large file on another computer, whose */
/* frames are fetched one by one through ssh, and a .zip archive of    */
/* files of a frame each, which are unpacked one by one. The reader    */
/* asks here, through the hooks Config_extxyz_partial*, where the      */
/* frames of such a file are and for each before it reads it, and is   */
/* told where in the copy that frame has been put: the pieces are      */
/* there one after another in the order they came.                     */
/**********************************************************************/

/* one thread at a time asks, and changes what is known of the frames */
static pthread_mutex_t remote_frames_lock = PTHREAD_MUTEX_INITIALIZER;

#ifdef _WIN32
#define REMOTE_FSEEK(fp,at) _fseeki64 (fp, (__int64)(at), SEEK_SET)
#define REMOTE_FTELL(fp)    ((long long) _ftelli64 (fp))
#define REMOTE_MKDIR(dir)   _mkdir (dir)
#else
#define REMOTE_FSEEK(fp,at) fseeko (fp, (off_t)(at), SEEK_SET)
#define REMOTE_FTELL(fp)    ((long long) ftello (fp))
#define REMOTE_MKDIR(dir)   mkdir (dir, 0700)
#endif

/* The copy, empty: nothing of the file is here (any more) */
static int remote_copy_empty (RemoteFrames *r, const char *local)
{
    FILE *fp = fopen (local, "wb");
    r->n_got = 0;
    r->end = 0;
    if (fp == NULL) return (FALSE);
    fclose (fp);
    return (TRUE);
} /* end remote_copy_empty() */

/* Where in the copy the len bytes of the file from "from" on are, */
/* or -1 if they are not all here in one piece                     */
static long long remote_copy_find (RemoteFrames *r, long long from,
                                   long long len)
{
    int i;
    for (i=0; i<r->n_got; i++)
        if ( (r->got[i].from <= from) &&
             (from + len <= r->got[i].from + r->got[i].len) )
            return (r->got[i].at + (from - r->got[i].from));
    return (-1);
} /* end remote_copy_find() */

/* len bytes of the file from "from" on have been put at the end of */
/* the copy                                                         */
static void remote_copy_grew (RemoteFrames *r, long long from, long long len)
{
    if (r->n_got == r->n_got_alloc)
    {
        r->n_got_alloc = 2*r->n_got_alloc + 64;
        r->got = (struct RemoteGot *) realloc
            (r->got, r->n_got_alloc*sizeof(struct RemoteGot));
        if (r->got == NULL) pe ("remote_copy_grew: out of memory.\n");
    }
    r->got[r->n_got].from = from;
    r->got[r->n_got].len = len;
    r->got[r->n_got++].at = r->end;
    r->end += len;
    return;
} /* end remote_copy_grew() */

/* One more frame is known of */
static void remote_frames_add (RemoteFrames *r, long long start)
{
    if (r->n == r->n_alloc)
    {
        r->n_alloc = 2*r->n_alloc + 64;
        r->start = (long long *) realloc
            (r->start, r->n_alloc*sizeof(long long));
        if (r->start == NULL) pe ("remote_frames_add: out of memory.\n");
    }
    r->start[r->n++] = start;
    return;
} /* end remote_frames_add() */

#ifdef REMOTE_SSH_FRAMES
/**********************************************************************/
/* A large trajectory on another computer, frame by frame              */
/*                                                                     */
/* To copy all of an Extended XYZ file of many frames in order to look */
/* at a few of them is a long wait on a slow connection. Instead one   */
/* ssh is kept running for the file, with a loop of the shell at the   */
/* other end that answers three questions: how large the file is and   */
/* when it was written, where its frames start (awk counts the lines,  */
/* there, and sends only the numbers), and what the bytes of one frame */
/* are. ssh compresses what it carries.                                 */
/*                                                                     */
/* The loop needs sh, wc, tail, head and awk at the other end. If the  */
/* first question gets no proper answer, or the file is small, the     */
/* whole file is copied as before.                                     */
/**********************************************************************/

/* what the shell there runs: $f is the file; a position is counted */
/* from 1, as tail does                                              */
static const char remote_frames_loop[] =
    "while read c a b d; do case \"$c\" in "
    "s) if [ -f \"$f\" ] && [ -r \"$f\" ]; then "
    "echo S $(wc -c < \"$f\") "
    "$(stat -c %Y \"$f\" 2>/dev/null || stat -f %m \"$f\" 2>/dev/null "
    "|| echo 0); else echo S -1 0; fi;; "
    /* a frame is a line with the number of atoms, a line of comment */
    /* and a line for each atom; only whole frames are told of, then */
    /* N and where to go on, or E at the end of the file: which is   */
    /* after d bytes, the file being no larger for us than it was    */
    /* when its size was asked for, though it may have grown         */
    "x) tail -c +\"$a\" \"$f\" | head -c \"$d\" | awk -v o=$((a-1)) -v m=\"$b\" '"
    "{ if (n == 0) { if ($0 ~ /^[ \\t\\r]*$/) { o += length($0) + 1; next } "
    "if (k == m) { full = 1; exit } s = o; n = $1 + 2 } "
    "n--; o += length($0) + 1; "
    "if (n == 0) { printf \"%.0f\\n\", s; k++ } } "
    "END { if (full) printf \"N %.0f\\n\", o; else print \"E\" }' "
    "|| echo F;; "
    /* b bytes whatever has become of the file meanwhile */
    "g) { tail -c +\"$a\" \"$f\"; head -c \"$b\" /dev/zero; } "
    "| head -c \"$b\";; "
    "esac; done";

/* 'text' for a shell, added at q: ' in it becomes '\'' */
static char *remote_quote (char *q, char *end, const char *text)
{
    const char *p;
    if (q < end-1) *q++ = '\'';
    for (p=text; *p && (q < end-8); p++)
        if (*p == '\'') q += sprintf (q, "'\\''");
        else *q++ = *p;
    if (q < end-1) *q++ = '\'';
    *q = EOS;
    return (q);
} /* end remote_quote() */

/* A program is started with what it writes coming to us through   */
/* r->fd, and with "input" what we write to r->to going to it (if  */
/* not, it has nothing to read): TRUE if it could be started       */
static int remote_program_start (RemoteFrames *r, char *argv[], int input)
{
#ifdef _WIN32
    fflush (stdout);
    if (!win32compat_spawn (argv, input, &r->process, &r->fd, &r->to))
    {
        r->pid = 0;
        return (FALSE);
    }
    r->pid = 1;
#else
    posix_spawn_file_actions_t actions;
    pid_t pid;
    int pair[2], error;
#ifdef SO_NOSIGPIPE
    int on = 1;
#endif
    /* a socket and not two pipes: writing to one whose program has */
    /* gone can then be made an error (and not the end of the       */
    /* viewer)                                                      */
    if (socketpair (AF_UNIX, SOCK_STREAM, 0, pair) != 0) return (FALSE);
    fcntl (pair[0], F_SETFD, FD_CLOEXEC);
#ifdef SO_NOSIGPIPE
    setsockopt (pair[0], SOL_SOCKET, SO_NOSIGPIPE, &on, sizeof(on));
#endif
    fflush (stdout);
    posix_spawn_file_actions_init (&actions);
    if (input) posix_spawn_file_actions_adddup2 (&actions, pair[1], 0);
    else posix_spawn_file_actions_addopen (&actions, 0, "/dev/null",
                                           O_RDONLY, 0);
    posix_spawn_file_actions_adddup2 (&actions, pair[1], 1);
    posix_spawn_file_actions_addclose (&actions, pair[1]);
    error = posix_spawnp (&pid, argv[0], &actions, NULL, argv, environ);
    posix_spawn_file_actions_destroy (&actions);
    close (pair[1]);
    if (error != 0)
    {
        close (pair[0]);
        r->pid = 0;
        return (FALSE);
    }
    r->pid = (int) pid;
    r->fd = r->to = pair[0];
#endif
    r->buf_n = r->buf_i = 0;
    return (TRUE);
} /* end remote_program_start() */

/* It is let go, stopped first with "stop": its exit status, or -1 */
static int remote_program_end (RemoteFrames *r, int stop)
{
    int status = -1;
    if (r->pid == 0) return (-1);
#ifdef _WIN32
    if (r->to >= 0) _close (r->to);
    if (!stop) status = win32compat_ended (r->process, FALSE);
    _close (r->fd);
    if (stop) status = win32compat_ended (r->process, TRUE);
#else
    close (r->fd);
    if (stop) kill (r->pid, SIGTERM);
    while ((waitpid(r->pid, &status, 0) < 0) && (errno == EINTR));
    status = WIFEXITED(status) ? WEXITSTATUS(status) : -1;
#endif
    r->pid = 0;
    return (status);
} /* end remote_program_end() */

/* Is there something to read from it (or has it gone), at once or */
/* within so many ms?                                              */
static int remote_program_said (int fd, int ms)
{
#ifdef _WIN32
    return (win32compat_waiting (fd, ms) != 0);
#else
    struct pollfd waiting;
    waiting.fd = fd;
    waiting.events = POLLIN;
    return (poll (&waiting, 1, ms) > 0);
#endif
} /* end remote_program_said() */

static void remote_frames_hang_up (RemoteFrames *r)
{
    if (r->pid == 0) return;
    if (r->ase) r->complete = 1;
    remote_program_end (r, TRUE);
    return;
} /* end remote_frames_hang_up() */

/* Start the ssh that is asked about spec: TRUE if it could be */
static int remote_frames_call (RemoteFrames *r, const char *spec)
{
    char host[REMOTE_PATH], script[2*REMOTE_PATH+1024];
    char command[4*REMOTE_PATH+2048], *q, *argv[8];
    const char *path = strchr(spec, ':') + 1;
    int i = 0;
    snprintf (host, sizeof(host), "%.*s", (int)(path-1-spec), spec);
    /* (a leading ~/ is left for the shell there to expand) */
    q = script + sprintf (script, "LC_ALL=C; export LC_ALL; f=");
    if ( (path[0] == '~') && (path[1] == '/') )
    {
        q += sprintf (q, "~/");
        path += 2;
    }
    q = remote_quote (q, script + 2*REMOTE_PATH, path);
    snprintf (q, script + sizeof(script) - q, "; %s", remote_frames_loop);
    /* whatever shell is the user's there is asked for sh */
    q = command + sprintf (command, "exec sh -c ");
    remote_quote (q, command + sizeof(command), script);
    argv[i++] = "ssh";
    argv[i++] = "-T";
    argv[i++] = "-C";
    argv[i++] = host;
    argv[i++] = command;
    argv[i] = NULL;
    return (remote_program_start (r, argv, TRUE));
} /* end remote_frames_call() */

static int remote_frames_say (RemoteFrames *r, const char *text)
{
    size_t left = strlen(text);
    ssize_t n;
    if (r->pid == 0) return (FALSE);
    while (left > 0)
    {
#ifdef _WIN32
        n = _write (r->to, text, (unsigned) left);
#elif defined(MSG_NOSIGNAL)
        n = send (r->to, text, left, MSG_NOSIGNAL);
#else
        n = send (r->to, text, left, 0);
#endif
        if (n <= 0)
        {
            if ((n < 0) && (errno == EINTR)) continue;
            return (FALSE);
        }
        text += n;
        left -= n;
    }
    return (TRUE);
} /* end remote_frames_say() */

/* More of what it says: FALSE when there is no more */
static int remote_frames_hear (RemoteFrames *r)
{
    ssize_t n;
    do n = read (r->fd, r->buf, sizeof(r->buf));
    while ((n < 0) && (errno == EINTR));
    r->buf_i = 0;
    r->buf_n = (n > 0) ? (int) n : 0;
    return (n > 0);
} /* end remote_frames_hear() */

/* A line of what it says, without its end: FALSE if none came */
static int remote_frames_line (RemoteFrames *r, char *line, int size)
{
    int i = 0, c;
    while (1)
    {
        if ((r->buf_i == r->buf_n) && !remote_frames_hear(r)) return (FALSE);
        c = r->buf[r->buf_i++];
        if (c == '\n') break;
        if (i < size-1) line[i++] = c;
    }
    line[i] = EOS;
    return (TRUE);
} /* end remote_frames_line() */

/* The size and time of the file there: FALSE if it did not say */
static int remote_frames_stat (RemoteFrames *r, long long *size,
                               long long *mtime)
{
    char line[256];
    return ( remote_frames_say (r, "s\n") &&
             remote_frames_line (r, line, sizeof(line)) &&
             (sscanf (line, "S %lld %lld", size, mtime) == 2) );
} /* end remote_frames_stat() */

/* Up to max more frames from where the search stopped: FALSE if they */
/* could not be asked for                                             */
static int remote_frames_more (RemoteFrames *r, int max)
{
    char line[256];
    long long start;
    snprintf (line, sizeof(line), "x %lld %d %lld\n", r->next + 1, max,
              MAX(r->size - r->next, 0LL));
    if (!remote_frames_say (r, line)) return (FALSE);
    while (remote_frames_line (r, line, sizeof(line)))
    {
        if (line[0] == 'E')
        {
            r->complete = 1;
            return (TRUE);
        }
        if (sscanf (line, "N %lld", &start) == 1)
        {
            r->next = start;
            return (TRUE);
        }
        if ( (line[0] == 'F') || (sscanf (line, "%lld", &start) != 1) )
            break;
        remote_frames_add (r, start);
    }
    return (FALSE);
} /* end remote_frames_more() */

/* The bytes of the file there from "from" up to "to", added to the */
/* copy, or put in mem[] if that is given: FALSE if they did not    */
/* all come                                                         */
static int remote_frames_get (RemoteFrames *r, const char *local,
                              long long from, long long to,
                              unsigned char *mem)
{
    char line[64];
    long long left = to - from;
    FILE *fp = NULL;
    int n, ok = TRUE;
    snprintf (line, sizeof(line), "g %lld %lld\n", from + 1, left);
    if (!remote_frames_say (r, line)) return (FALSE);
    if (!mem)
    {
        fp = fopen (local, "r+b");
        if ( (fp == NULL) || (REMOTE_FSEEK (fp, r->end) != 0) ) ok = FALSE;
    }
    /* (all of it is taken even if it cannot be kept, so that the */
    /* next answer starts where an answer should)                 */
    while (left > 0)
    {
        if ((r->buf_i == r->buf_n) && !remote_frames_hear(r)) break;
        n = (int) MIN((long long)(r->buf_n - r->buf_i), left);
        if (mem) memcpy (mem + (to - from - left), r->buf + r->buf_i, n);
        else if ( (fp == NULL) ||
                  (fwrite (r->buf + r->buf_i, 1, n, fp) != (size_t) n) )
            ok = FALSE;
        r->buf_i += n;
        left -= n;
    }
    if (fp && (fclose (fp) != 0)) ok = FALSE;
    if (!ok || (left > 0)) return (FALSE);
    if (!mem) remote_copy_grew (r, from, to - from);
    return (TRUE);
} /* end remote_frames_get() */
#endif /* REMOTE_SSH_FRAMES */

/**********************************************************************/
/* A large trajectory at a URL, a part at a time                       */
/*                                                                     */
/* A web server that gives the part of a file that is asked for (most  */
/* do: "Range") serves as the ssh above does, with one curl for each   */
/* part. It runs nothing for us, though, so where the frames of an     */
/* Extended XYZ file start is found here: the file is fetched a few MB */
/* at a time from its beginning, as far as the frame that is wanted,   */
/* and the frames in each piece are then in the copy. An archive and a */
/* NetCDF file say themselves where their frames are, so of those only */
/* what is looked at is fetched. This needs nothing that Windows does  */
/* not have.                                                           */
/**********************************************************************/

/* The bytes of the file at url from "from" up to "to" into the file  */
/* out, with what the server said first in the file said if one is    */
/* named: TRUE if curl was content                                    */
static int remote_url_range (const char *url, long long from, long long to,
                             const char *out, const char *said)
{
    char range[64], most[32], *argv[16];
    int i = 0;
    snprintf (range, sizeof(range), "%lld-%lld", from, to - 1);
    /* (a server that sends all of the file whatever is asked for is */
    /* not to be waited for, where it says how much it will send)    */
    snprintf (most, sizeof(most), "%lld", to - from);
    argv[i++] = "curl";
    argv[i++] = "--fail";
    argv[i++] = "--silent";
    argv[i++] = "--location";
    argv[i++] = "--range";
    argv[i++] = range;
    argv[i++] = "--max-filesize";
    argv[i++] = most;
    if (said)
    {
        argv[i++] = "--dump-header";
        argv[i++] = (char *) said;
    }
    argv[i++] = "--output";
    argv[i++] = (char *) out;
    argv[i++] = (char *) url;
    argv[i] = NULL;
    return (remote_run (argv, NULL) == 0);
} /* end remote_url_range() */

/* The size of the file at r->url, and a number that is another when  */
/* the file is ("Last-Modified", "ETag"): TRUE if the server said so  */
/* in answer to a question for the first byte, and sent just that     */
static int remote_url_stat (RemoteFrames *r, long long *size,
                            long long *mtime)
{
    char said[REMOTE_PATH+8], line[1024], *p;
    unsigned long long sum = 1469598103934665603ULL;
    long long first, last, total;
    int status = 0, found = FALSE;
    FILE *fp;
    snprintf (said, sizeof(said), "%s.said", r->part);
    if ( remote_url_range (r->url, 0, 1, r->part, said) &&
         ((fp = fopen (said, "r")) != NULL) )
    {
        while (fgets (line, sizeof(line), fp))
        { /* (of each server on the way there; the last is the one) */
            for (p=line; *p && (*p != ':'); p++)
                *p = tolower((unsigned char)*p);
            if (!strncmp (line, "http/", 5))
            {
                status = 0;
                found = FALSE;
                sum = 1469598103934665603ULL;
                if ((p = strchr (line, ' ')) != NULL) status = atoi (p);
            }
            else if (!strncmp (line, "content-range:", 14))
            {
                for (p=line+14; *p; p++) *p = tolower((unsigned char)*p);
                found = (sscanf (line+14, " bytes %lld-%lld/%lld",
                                 &first, &last, &total) == 3) &&
                    (first == 0) && (last == 0);
            }
            else if ( !strncmp (line, "last-modified:", 14) ||
                      !strncmp (line, "etag:", 5) )
                for (p=line; *p; p++)
                    sum = (sum ^ (unsigned char)*p) * 1099511628211ULL;
        }
        fclose (fp);
    }
    remove (said);
    remove (r->part);
    if ( (status != 206) || !found ) return (FALSE);
    *size = total;
    *mtime = (long long) (sum >> 1);
    return (TRUE);
} /* end remote_url_stat() */

/* As remote_frames_get() does of a file through ssh */
static int remote_url_get (RemoteFrames *r, const char *local,
                           long long from, long long to, unsigned char *mem)
{
    unsigned char buf[16384];
    long long left = to - from;
    FILE *in, *out = NULL;
    size_t n;
    int ok;
    if ( (left <= 0) || !remote_url_range (r->url, from, to, r->part, NULL) )
    {
        remove (r->part);
        return (FALSE);
    }
    in = fopen (r->part, "rb");
    ok = (in != NULL);
    if (ok && !mem)
    {
        out = fopen (local, "r+b");
        if ( (out == NULL) || (REMOTE_FSEEK (out, r->end) != 0) ) ok = FALSE;
    }
    while (ok && (left > 0))
    {
        n = fread (mem ? mem + (to - from - left) : buf, 1,
                   (size_t) MIN(left, (long long) sizeof(buf)), in);
        if (n == 0) break;
        if (!mem && (fwrite (buf, 1, n, out) != n)) ok = FALSE;
        left -= (long long) n;
    }
    /* (and no more than was asked for) */
    if (ok && (fgetc (in) != EOF)) ok = FALSE;
    if (in) fclose (in);
    if (out && (fclose (out) != 0)) ok = FALSE;
    remove (r->part);
    if (!ok || (left > 0)) return (FALSE);
    if (!mem) remote_copy_grew (r, from, to - from);
    return (TRUE);
} /* end remote_url_get() */

/* The whole frames of an Extended XYZ file in the n bytes at text,   */
/* which are those of the file from "from" on (and with "last" up to  */
/* its end), are added to r: how many bytes they take, with what      */
/* comes between them. A frame is a line with the number of atoms, a  */
/* line of comment and a line for each atom, as for the awk above.    */
static long long remote_url_scan (RemoteFrames *r, const unsigned char *text,
                                  long long n, long long from, int last)
{
    long long at = 0, start = 0, whole = 0, lines = 0, k;
    const unsigned char *nl;
    while (at < n)
    {
        nl = (const unsigned char *) memchr (text + at, '\n', (size_t)(n - at));
        if ( (nl == NULL) && !last ) break;
        k = nl ? (nl - (text + at)) + 1 : n - at;
        if (lines == 0)
        {
            long long i;
            for (i=0; (i<k) && strchr(" \t\r\n", text[at+i]); i++);
            if (i < k)
            {
                char number[32];
                snprintf (number, sizeof(number), "%.*s",
                          (int) MIN(k, 31LL), (const char *) text + at);
                start = at;
                lines = MAX(atoll (number), 0LL) + 2;
            }
        }
        if (lines > 0)
        {
            lines--;
            if (lines == 0)
            {
                remote_frames_add (r, from + start);
                whole = at + k;
            }
        }
        else if (whole == at) whole = at + k;  /* (an empty line between) */
        at += k;
    }
    return (whole);
} /* end remote_url_scan() */

/* As remote_frames_more() does: more of the file is fetched, from   */
/* where the last frame known of ends, until there is a whole frame  */
/* more. The whole frames are put in the copy and what comes after   */
/* them is kept for the next time, so that nothing is fetched twice. */
/* FALSE if it could not be fetched.                                 */
static int remote_url_more (RemoteFrames *r, const char *local)
{
    long long from = r->next, to, whole;
    unsigned char *more;
    FILE *fp;
    int had = r->n, ok;
    while (r->n == had)
    {
        to = MIN(from + r->pending_n + r->block, r->size);
        if (to > from + r->pending_n)
        {
            more = (unsigned char *) realloc (r->pending, (size_t)(to - from));
            if (more == NULL) return (FALSE);
            r->pending = more;
            if (!remote_url_get (r, NULL, from + r->pending_n, to,
                                 r->pending + r->pending_n))
                return (FALSE);
            r->pending_n = to - from;
        }
        whole = remote_url_scan (r, r->pending, r->pending_n, from,
                                 to == r->size);
        if (to == r->size) break;
        /* (a frame larger than this: more at a time, then) */
        if (r->n == had) r->block = MIN(2*r->block, 64LL*1024*1024);
    }
    fp = fopen (local, "r+b");
    ok = (fp != NULL) && (REMOTE_FSEEK (fp, r->end) == 0) &&
        (fwrite (r->pending, 1, (size_t) whole, fp) == (size_t) whole);
    if (fp && (fclose (fp) != 0)) ok = FALSE;
    if (!ok)
    {
        r->n = had;
        return (FALSE);
    }
    if (whole > 0) remote_copy_grew (r, from, whole);
    memmove (r->pending, r->pending + whole, (size_t)(r->pending_n - whole));
    r->pending_n -= whole;
    r->next = from + whole;
    /* (what is left at the end of the file is no frame) */
    if (to == r->size)
    {
        r->complete = 1;
        r->pending_n = 0;
    }
    return (TRUE);
} /* end remote_url_more() */


/* What is asked of a file elsewhere, by whichever of the two ways it */
/* is reached                                                         */
#define REMOTE_FAR(r) (((r)->pid != 0) || ((r)->url != NULL))

static int remote_far_stat (RemoteFrames *r, long long *size,
                            long long *mtime)
{
    if (r->url) return (remote_url_stat (r, size, mtime));
#ifdef REMOTE_SSH_FRAMES
    return (remote_frames_stat (r, size, mtime));
#else
    return (FALSE);
#endif
} /* end remote_far_stat() */

static int remote_far_more (RemoteFrames *r, const char *local, int max)
{
    if (r->url) return (remote_url_more (r, local));
#ifdef REMOTE_SSH_FRAMES
    return (remote_frames_more (r, max));
#else
    return (FALSE);
#endif
} /* end remote_far_more() */

static int remote_far_get (RemoteFrames *r, const char *local,
                           long long from, long long to, unsigned char *mem)
{
    if (r->url) return (remote_url_get (r, local, from, to, mem));
#ifdef REMOTE_SSH_FRAMES
    return (remote_frames_get (r, local, from, to, mem));
#else
    return (FALSE);
#endif
} /* end remote_far_get() */

static void remote_frames_close (RemoteFrames *r)
{
#ifdef REMOTE_SSH_FRAMES
    remote_frames_hang_up (r);
#endif
    free (r->start);
    free (r->got);
    free (r->z_at);
    free (r->z_packed);
    free (r->z_size);
    free (r->z_method);
    free (r->z_head);
    free (r->z_crc);
    if (r->part) remove (r->part);
    free (r->url);
    free (r->part);
    free (r->pending);
    free (r);
    return;
} /* end remote_frames_close() */

/* The file from which frames are fetched whose copy is fname, or NULL */
static RemoteFrames *remote_frames_of (const char *fname, int *which)
{
    int i;
    for (i=0; i<remote_count; i++)
        if (remote_table[i].frames && !strcmp(remote_table[i].local, fname))
        {
            if (which) *which = i;
            return (remote_table[i].frames);
        }
    return (NULL);
} /* end remote_frames_of() */

/**********************************************************************/
/* A trajectory as a .zip of files of a frame each                     */
/*                                                                     */
/*   A run.zip          A run.zip:45          load_config run.zip:last */
/*                                                                     */
/* An archive says at its end where each of its files is, so any frame */
/* can be had without reading the others, and each is compressed by    */
/* itself: what a long Extended XYZ file cannot offer. The frames are  */
/* the .xyz and .extxyz files in it, in the order of their names with  */
/* numbers in them taken as numbers (md_9.xyz before md_10.xyz), and   */
/* one frame is read of each. They are shown as the frames of a file   */
/* fetched frame by frame are, above, each unpacked when it is asked   */
/* for, through the same hooks. An archive on another computer is read */
/* through the ssh that stays, a piece at a time: the end of it, where */
/* its files are listed, and then each file as it is packed, which is  */
/* unpacked here. Nothing is needed there that knows about archives.   */
/**********************************************************************/

#define ZIP_U16(p) ((unsigned)(p)[0] | ((unsigned)(p)[1] << 8))
#define ZIP_U32(p) ((unsigned long)ZIP_U16(p) | ((unsigned long)ZIP_U16((p)+2) << 16))
#define ZIP_U64(p) ((long long)ZIP_U32(p) | ((long long)ZIP_U32((p)+4) << 32))

typedef struct
{
    char *name;
    long long at, packed, size;
    int head;  /* how long its own header may be */
    int method;
    unsigned long crc;
} ZipEntry;

/* by name, a run of digits counting as the number it is */
static int remote_zip_order (const void *va, const void *vb)
{
    const unsigned char *a = (const unsigned char *) ((const ZipEntry *) va)->name;
    const unsigned char *b = (const unsigned char *) ((const ZipEntry *) vb)->name;
    const unsigned char *ea, *eb;
    while (*a && *b)
        if (isdigit(*a) && isdigit(*b))
        {
            while (*a == '0') a++;
            while (*b == '0') b++;
            for (ea=a; isdigit(*ea); ea++);
            for (eb=b; isdigit(*eb); eb++);
            if (ea-a != eb-b) return ((ea-a < eb-b) ? -1 : 1);
            for (; a<ea; a++,b++) if (*a != *b) return ((*a < *b) ? -1 : 1);
        }
        else if (*a != *b) return ((*a < *b) ? -1 : 1);
        else { a++; b++; }
    if (*a || *b) return (*a ? 1 : -1);
    return (strcmp (((const ZipEntry *) va)->name,
                    ((const ZipEntry *) vb)->name));
} /* end remote_zip_order() */

/* n bytes of the archive from "at" on: of the file fp, or with fp */
/* NULL of the file elsewhere that r is of                        */
static int remote_zip_read (FILE *fp, RemoteFrames *r, long long at,
                            unsigned char *to, size_t n)
{
    if (fp)
        return ( (REMOTE_FSEEK (fp, at) == 0) && (fread (to, 1, n, fp) == n) );
    return (remote_far_get (r, NULL, at, at + (long long) n, to));
} /* end remote_zip_read() */

/* The frames of the archive zip, into r: how many, 0 if there are   */
/* none, -1 if it cannot be read as an archive. With zip NULL it is  */
/* the file that r's ssh is connected to, of r->archive bytes.       */
static int remote_zip_list (RemoteFrames *r, const char *zip)
{
    FILE *fp = zip ? fopen (zip, "rb") : NULL;
    unsigned char tail[65536+22], h[64], *x, *dir = NULL, *d, *e;
    long long size, at, entries, dir_size, dir_at, total = 0;
    ZipEntry *entry = NULL;
    size_t got, len;
    int i, n = 0, name_len, extra_len, note_len, result = -1;
    const char *base;
    if (zip && (fp == NULL)) return (-1);
    if (!zip) size = r->archive;
    else if (fseek (fp, 0, SEEK_END) != 0) goto done;
    else size = REMOTE_FTELL (fp);
    if (size < 22) goto done;
    /* the record at the end, before which there may be a comment */
    got = (size_t) MIN((long long) sizeof(tail), size);
    if (!remote_zip_read (fp, r, size - got, tail, got)) goto done;
    for (x=tail+got-22; x>=tail; x--)
        if (ZIP_U32(x) == 0x06054b50UL) break;
    if (x < tail) goto done;
    entries = ZIP_U16(x+10);
    dir_size = ZIP_U32(x+12);
    dir_at = ZIP_U32(x+16);
    if ( (entries == 0xFFFF) || (dir_size == 0xFFFFFFFFUL) ||
         (dir_at == 0xFFFFFFFFUL) )
    { /* a large archive: the numbers are in another record, 64 bits each */
        at = size - got + (x - tail) - 20;
        if ( (at < 0) || !remote_zip_read (fp, r, at, h, 20) ||
             (ZIP_U32(h) != 0x07064b50UL) ) goto done;
        at = ZIP_U64(h+8);
        if ( !remote_zip_read (fp, r, at, h, 56) ||
             (ZIP_U32(h) != 0x06064b50UL) ) goto done;
        entries = ZIP_U64(h+32);
        dir_size = ZIP_U64(h+40);
        dir_at = ZIP_U64(h+48);
    }
    if ( (entries < 0) || (dir_size < 0) || (dir_at < 0) ||
         (dir_at + dir_size > size) || (entries > dir_size/46) ) goto done;
    dir = (unsigned char *) malloc ((size_t) dir_size + 1);
    entry = (ZipEntry *) calloc ((size_t) entries + 1, sizeof(ZipEntry));
    if ( (dir == NULL) || (entry == NULL) ||
         !remote_zip_read (fp, r, dir_at, dir, (size_t) dir_size) ) goto done;
    for (d=dir,i=0; i<entries; i++)
    {
        if ( (d + 46 > dir + dir_size) || (ZIP_U32(d) != 0x02014b50UL) )
            goto done;
        name_len = ZIP_U16(d+28);
        extra_len = ZIP_U16(d+30);
        note_len = ZIP_U16(d+32);
        if (d + 46 + name_len + extra_len + note_len > dir + dir_size)
            goto done;
        entry[n].method = ZIP_U16(d+10);
        entry[n].crc = ZIP_U32(d+16);
        entry[n].packed = ZIP_U32(d+20);
        entry[n].size = ZIP_U32(d+24);
        entry[n].at = ZIP_U32(d+42);
        /* (its own header has the name again, and may have other */
        /* extras than are here)                                  */
        entry[n].head = 30 + name_len + 1024;
        /* (64 bits each for those that did not fit, in this order) */
        for (e=d+46+name_len; e+4<=d+46+name_len+extra_len; e+=4+ZIP_U16(e+2))
            if (ZIP_U16(e) == 0x0001)
            {
                unsigned char *v = e + 4, *end = e + 4 + ZIP_U16(e+2);
                if (end > d+46+name_len+extra_len) break;
                if ((entry[n].size == 0xFFFFFFFFL) && (v+8 <= end))
                { entry[n].size = ZIP_U64(v); v += 8; }
                if ((entry[n].packed == 0xFFFFFFFFL) && (v+8 <= end))
                { entry[n].packed = ZIP_U64(v); v += 8; }
                if ((entry[n].at == 0xFFFFFFFFL) && (v+8 <= end))
                    entry[n].at = ZIP_U64(v);
                break;
            }
        /* an Extended XYZ file, by its name; not what a Mac adds to */
        /* an archive, nor an encrypted one                          */
        len = (size_t) name_len;
        base = (const char *) d + 46 + len;
        while ( (base > (const char *) d + 46) && (base[-1] != '/') ) base--;
        if ( ( ((len > 4) && !memcmp (d+46+len-4, ".xyz", 4)) ||
               ((len > 7) && !memcmp (d+46+len-7, ".extxyz", 7)) ) &&
             !(ZIP_U16(d+8) & 1) && (base[0] != '.') &&
             ((len < 9) || memcmp (d+46, "__MACOSX/", 9)) &&
             ((entry[n].method == 0) || (entry[n].method == 8)) &&
             (entry[n].size > 0) )
        {
            entry[n].name = (char *) malloc (len + 1);
            if (entry[n].name == NULL) goto done;
            memcpy (entry[n].name, d+46, len);
            entry[n].name[len] = EOS;
            n++;
        }
        d += 46 + name_len + extra_len + note_len;
    }
    qsort (entry, n, sizeof(ZipEntry), remote_zip_order);
    free (r->start);    free (r->z_at);    free (r->z_packed);
    free (r->z_size);   free (r->z_method); free (r->z_crc);
    free (r->z_head);
    r->z_head = (int *) malloc ((n+1)*sizeof(int));
    r->start = (long long *) malloc ((n+1)*sizeof(long long));
    r->z_at = (long long *) malloc ((n+1)*sizeof(long long));
    r->z_packed = (long long *) malloc ((n+1)*sizeof(long long));
    r->z_size = (long long *) malloc ((n+1)*sizeof(long long));
    r->z_method = (int *) malloc ((n+1)*sizeof(int));
    r->z_crc = (unsigned long *) malloc ((n+1)*sizeof(unsigned long));
    if ( !r->start || !r->z_at || !r->z_packed || !r->z_size || !r->z_head ||
         !r->z_method || !r->z_crc )
        pe ("remote_zip_list: out of memory.\n");
    for (i=0; i<n; i++)
    { /* (and a line's end after each, should its last line have none) */
        r->start[i] = total;
        total += entry[i].size + 1;
        r->z_at[i] = entry[i].at;
        r->z_packed[i] = entry[i].packed;
        r->z_head[i] = entry[i].head;
        r->z_size[i] = entry[i].size;
        r->z_method[i] = entry[i].method;
        r->z_crc[i] = entry[i].crc;
    }
    r->n = r->n_alloc = n;
    r->size = r->next = total;
    r->complete = 1;
    r->zip = 1;
    r->archive = size;
    result = n;
done:
    if (entry) for (i=0; i<n; i++) free (entry[i].name);
    free (entry);
    free (dir);
    if (fp) fclose (fp);
    return (result);
} /* end remote_zip_list() */

/* Unpack frame i of the archive zip (NULL: the file that r's ssh is */
/* connected to) onto the end of the copy: TRUE if it came out whole */
static int remote_zip_unpack (RemoteFrames *r, int i, const char *zip,
                              const char *local)
{
    FILE *fp = zip ? fopen (zip, "rb") : NULL, *copy = NULL;
    unsigned char *in = NULL, *data, out[65536];
    long long packed = r->z_packed[i], put = 0, take, skip;
    unsigned long crc = crc32 (0L, Z_NULL, 0);
    int method = r->z_method[i];
    z_stream z;
    size_t n;
    int status = Z_OK, ok = FALSE, inflating = FALSE;
    if (zip && (fp == NULL)) return (FALSE);
    /* its header and what is packed, in one piece if the header is */
    /* no longer than was thought: the archive is far away, perhaps */
    take = MIN((long long) r->z_head[i] + packed,
               r->archive - r->z_at[i]);
    if ( (take < 30) ||
         ((in = (unsigned char *) malloc ((size_t)(take + packed) + 1))
          == NULL) ||
         !remote_zip_read (fp, r, r->z_at[i], in, (size_t) take) ||
         (ZIP_U32(in) != 0x04034b50UL) ) goto done;
    skip = 30 + ZIP_U16(in+26) + ZIP_U16(in+28);
    data = in + skip;
    if (skip + packed > take)
    { /* (a long header: the packed bytes by themselves) */
        data = in + take;
        if ( (r->z_at[i] + skip + packed > r->archive) ||
             !remote_zip_read (fp, r, r->z_at[i] + skip, data,
                               (size_t) packed) ) goto done;
    }
    if ( ((copy = fopen (local, "r+b")) == NULL) ||
         (REMOTE_FSEEK (copy, r->end) != 0) ) goto done;
    memset (&z, 0, sizeof(z));
    if (method == 8)
    { /* (the bare stream, with no header of zlib's) */
        if (inflateInit2 (&z, -MAX_WBITS) != Z_OK) goto done;
        inflating = TRUE;
        z.next_in = data;
        while (status == Z_OK)
        {
            z.avail_in = (uInt) MIN(packed - (z.next_in - data),
                                    (long long) (1 << 30));
            z.next_out = out;
            z.avail_out = sizeof(out);
            status = inflate (&z, Z_NO_FLUSH);
            if ( (status != Z_OK) && (status != Z_STREAM_END) ) goto done;
            n = sizeof(out) - z.avail_out;
            if ( (n == 0) && (status == Z_OK) &&
                 (z.next_in - data >= packed) ) goto done;
            if ( (put + (long long) n > r->z_size[i]) ||
                 (fwrite (out, 1, n, copy) != n) ) goto done;
            crc = crc32 (crc, out, (uInt) n);
            put += n;
        }
    }
    else
    { /* stored as it is */
        if ( (packed != r->z_size[i]) ||
             (fwrite (data, 1, (size_t) packed, copy) != (size_t) packed) )
            goto done;
        for (put=0; put<packed; put+=n)
        {
            n = (size_t) MIN(packed - put, (long long) (1 << 30));
            crc = crc32 (crc, data + put, (uInt) n);
        }
    }
    /* (and a line's end, should its last line have none) */
    ok = (put == r->z_size[i]) && (crc == r->z_crc[i]) &&
        (fputc ('\n', copy) != EOF);
done:
    if (inflating) inflateEnd (&z);
    if (copy && (fclose (copy) != 0)) ok = FALSE;
    if (fp) fclose (fp);
    free (in);
    if (ok) remote_copy_grew (r, r->start[i], r->z_size[i] + 1);
    return (ok);
} /* end remote_zip_unpack() */

/* The size and time of the archive, as one number each */
static int remote_zip_stat (const char *zip, long long *size, long long *mtime)
{
    struct stat st;
    if (stat (zip, &st) != 0) return (FALSE);
    *size = (long long) st.st_size;
#if defined(__APPLE__)
    *mtime = (long long) st.st_mtime * 1000000000LL + st.st_mtimespec.tv_nsec;
#elif defined(_WIN32)
    *mtime = (long long) st.st_mtime;
#else
    *mtime = (long long) st.st_mtime * 1000000000LL + st.st_mtim.tv_nsec;
#endif
    return (TRUE);
} /* end remote_zip_stat() */



/**********************************************************************/
/* A file that ASE (the Atomic Simulation Environment, in Python) can  */
/* read is shown by having it written out again as Extended XYZ:       */
/* "ase:file", "ase+format:file" for a format ASE cannot tell by       */
/* itself, or a name ending ".traj". A Python is run that reads the    */
/* file frame by frame and adds each to the copy, saying so on its     */
/* output: so the first frame is shown as soon as it has been written, */
/* and the rest are there when they are come to. The frames are        */
/* written with the ase-extxyz plugin (format "cextxyz": the same      */
/* library that reads them here) if that Python has it, and with       */
/* ASE's own writer if not.                                            */
/**********************************************************************/
static const char remote_ase_script[] =
"import os, sys\n"
"src, dst = sys.argv[1], sys.argv[2]\n"
"fmt = sys.argv[3] if len(sys.argv) > 3 and sys.argv[3] else None\n"
"def say(text):\n"
"    sys.stdout.write(text + '\\n')\n"
"    sys.stdout.flush()\n"
"try:\n"
"    from ase.io import iread, write\n"
"except Exception:\n"
"    say('X this needs ASE in the Python that was run (' + sys.executable +\n"
"        '): pip install ase ase-extxyz, or for the atomeye command of '\n"
"        'uv tool or pipx, uv tool install --force \"atomeye[ase]\"')\n"
"    sys.exit(3)\n"
"out = 'cextxyz'\n"
"try:\n"
"    import ase_extxyz\n"
"except Exception:\n"
"    out = 'extxyz'\n"
"say('W ' + out)\n"
"n = 0\n"
"try:\n"
"    for atoms in iread(src, index=':', format=fmt):\n"
"        write(dst, atoms, format=out, append=True)\n"
"        n += 1\n"
"        say('F %d' % os.path.getsize(dst))\n"
"except Exception as e:\n"
"    say('X ASE could not read it (%s: %s)'\n"
"        % (type(e).__name__, ' '.join(str(e).split())[:300]))\n"
"    sys.exit(4)\n"
"say('E %d' % n)\n";
static char remote_ase_path[REMOTE_PATH] = "";
static int remote_directory (void);

/* The program above as a file: its name, or NULL */
static const char *remote_ase_program (void)
{
    FILE *fp;
    if (remote_ase_path[0]) return (remote_ase_path);
    if (!remote_directory()) return (NULL);
    snprintf (remote_ase_path, sizeof(remote_ase_path), "%s/ase_convert.py",
              remote_dir);
    if ((fp = fopen (remote_ase_path, "w")) == NULL)
    {
        remote_ase_path[0] = EOS;
        return (NULL);
    }
    fputs (remote_ase_script, fp);
    fclose (fp);
    return (remote_ase_path);
} /* end remote_ase_program() */

/* The Pythons to try, in order: the one named by ATOMEYE_PYTHON */
/* alone if there is one                                         */
static const char *remote_ase_python (int which)
{
    const char *named = getenv ("ATOMEYE_PYTHON");
    if (named && named[0]) return ((which == 0) ? named : NULL);
    return ((which == 0) ? "python3" : (which == 1) ? "python" : NULL);
} /* end remote_ase_python() */

/* Whether name asks for ASE: 0 if not, else 1 with the file in src[], */
/* the format (or "") in fmt[64] and the frame asked for (or "") in    */
/* frame[64]. -1: it does, but there is no such file.                  */
static int remote_ase_name
(const char *name, char *src, char *fmt, char *frame)
{
    const char *p = name, *c, *t, *last = NULL;
    struct stat st;
    char *q;
    int peel, asked = TRUE;
    fmt[0] = frame[0] = EOS;
    if (!strncmp (name, "ase:", 4)) p = name + 4;
    else if ( !strncmp (name, "ase+", 4) && ((c = strchr (name+4, ':'))) &&
              (c > name+4) && (c - (name+4) < 64) )
    {
        snprintf (fmt, 64, "%.*s", (int)(c - (name+4)), name+4);
        p = c + 1;
    }
    else
    { /* ASE's own trajectories, which nothing else here reads */
        for (t=name; (t = strstr (t, ".traj")) != NULL; t += 5)
            if ( (t[5] == EOS) || (t[5] == ':') ) last = t + 5;
        if (last == NULL) return (0);
        asked = FALSE;
    }
    if ( (p[0] == EOS) || (strlen(p) >= REMOTE_PATH) ) return (0);
    /* the frame is what has to be taken off the end for there to be */
    /* such a file ("file:5", "file:forward:10")                     */
    strcpy (src, p);
    for (peel=0; (peel<2) && (stat (src, &st) != 0); peel++)
    {
        if ( ((q = strrchr (src, ':')) == NULL) || (q - src < 2) ) break;
        *q = EOS;
    }
    if ( (stat (src, &st) != 0) || !(st.st_mode & S_IFREG) )
    {
        strcpy (src, p);
        return (asked ? -1 : 0);
    }
    snprintf (frame, 64, "%s", p + strlen(src));
    return (1);
} /* end remote_ase_name() */

/* What the Python has said: a frame more ("F" and how long the copy */
/* now is), that it has come to the end ("E"), why it gave up ("X")  */
static void remote_ase_line (RemoteFrames *r, const char *line)
{
    if (line[0] == 'F')
    {
        if (r->n == r->n_alloc)
        {
            r->n_alloc = 2*r->n_alloc + 64;
            r->start = (long long *) realloc
                (r->start, r->n_alloc*sizeof(long long));
            if (r->start == NULL) pe ("remote_ase_line: out of memory.\n");
        }
        r->start[r->n++] = r->next;
        r->next = r->end = atoll (line + 1);
    }
    else if (line[0] == 'E') r->complete = 1;
    else if (line[0] == 'X')
    {
        printf ("\n** %s. **\n", line + 2);
        r->complete = 2;
    }
    else if ( (line[0] == 'W') && strcmp (line + 2, "cextxyz") )
        printf ("(written with ASE's own Extended XYZ writer: \"pip install "
                "ase-extxyz\"\n gives that Python the one that follows the "
                "specification)\n");
    return;
} /* end remote_ase_line() */

#ifdef REMOTE_SSH_FRAMES
/* Start the Python that converts src to the copy: TRUE if it could be */
static int remote_ase_call
(RemoteFrames *r, const char *src, const char *local, const char *fmt)
{
    const char *program = remote_ase_program(), *python;
    char *argv[8];
    int started = FALSE, which, i;
    if (program == NULL) return (FALSE);
    for (which=0; !started && ((python = remote_ase_python (which))); which++)
    {
        i = 0;
        argv[i++] = (char *) python;
        argv[i++] = (char *) program;
        argv[i++] = (char *) src;
        argv[i++] = (char *) local;
        argv[i++] = (char *) fmt;
        argv[i] = NULL;
        started = remote_program_start (r, argv, FALSE);
    }
    return (started);
} /* end remote_ase_call() */

/* Take in what the Python has said since: all that is there now, or */
/* with "wait" not before there is something                         */
static void remote_ase_take (RemoteFrames *r, int wait)
{
    char *line, *nl;
    ssize_t n;
    if ( (r->pid == 0) || r->complete )
    {
        if (!r->complete) r->complete = 1;
        return;
    }
    if (!wait && !remote_program_said (r->fd, 0)) return;
    do n = read (r->fd, r->buf + r->buf_n, sizeof(r->buf) - 1 - r->buf_n);
    while ((n < 0) && (errno == EINTR));
    if (n <= 0)
    { /* gone without a word: Python says why itself */
        printf ("\n** the conversion by ASE stopped after %d frames. **\n",
                r->n);
        r->complete = 2;
        return;
    }
    r->buf_n += (int) n;
    for (line=r->buf;
         (nl = (char *) memchr (line, '\n', r->buf + r->buf_n - line)) != NULL;
         line=nl+1)
    {
        *nl = EOS;
        if ( (nl > line) && (nl[-1] == '\r') ) nl[-1] = EOS;
        remote_ase_line (r, line);
    }
    r->buf_n = (int) (r->buf + r->buf_n - line);
    memmove (r->buf, line, r->buf_n);
    if (r->buf_n == (int) sizeof(r->buf) - 1) r->buf_n = 0;
    return;
} /* end remote_ase_take() */
#endif /* REMOTE_SSH_FRAMES */

/* Convert all of src to dst and wait for it (where the frames cannot */
/* be taken as they come, and to see whether a file has changed):     */
/* TRUE if there is at least a frame                                  */
static int remote_ase_whole (const char *src, const char *fmt, const char *dst)
{
    const char *program = remote_ase_program(), *python;
    char said[REMOTE_PATH+8], line[1024], *argv[8], *nl;
    RemoteFrames count[1];
    FILE *fp;
    int status = -1, which, i;
#ifdef _WIN32
    char q[3][REMOTE_PATH+4];
#endif
    if (program == NULL) return (FALSE);
    snprintf (said, sizeof(said), "%s.said", dst);
    remove (dst);
    for (which=0; (status < 0) && ((python = remote_ase_python (which)));
         which++)
    {
        i = 0;
        argv[i++] = (char *) python;
#ifdef _WIN32
        /* (the arguments are joined into one line again there) */
        snprintf (q[0], sizeof(q[0]), "\"%s\"", program);
        snprintf (q[1], sizeof(q[1]), "\"%s\"", src);
        snprintf (q[2], sizeof(q[2]), "\"%s\"", dst);
        argv[i++] = q[0];
        argv[i++] = q[1];
        argv[i++] = q[2];
        if (fmt[0]) argv[i++] = (char *) fmt;
#else
        argv[i++] = (char *) program;
        argv[i++] = (char *) src;
        argv[i++] = (char *) dst;
        argv[i++] = (char *) fmt;
#endif
        argv[i] = NULL;
        status = remote_run (argv, said);
    }
    memset (count, 0, sizeof(count));
    if ((fp = fopen (said, "r")) != NULL)
    {
        while (fgets (line, sizeof(line), fp))
        {
            if ((nl = strpbrk (line, "\r\n")) != NULL) *nl = EOS;
            remote_ase_line (count, line);
        }
        fclose (fp);
    }
    remove (said);
    free (count->start);
    if (status < 0)
        printf ("\n** this needs Python (\"python3\", or the one named by "
                "ATOMEYE_PYTHON),\n** which could not be run. **\n");
    else if ( (count->n == 0) && (count->complete != 2) )
        printf ("\n** ASE found no configurations in it. **\n");
    if (count->n > 0) return (TRUE);
    remove (dst);
    return (FALSE);
} /* end remote_ase_whole() */

/* Config_extxyz_partial */
static int remote_frames_partial
(const char *fname, long long *size, long long *stamp)
{
    RemoteFrames *r;
    pthread_mutex_lock (&remote_frames_lock);
    if ((r = remote_frames_of (fname, NULL)))
    {
        if (size) *size = r->size;
        if (stamp) *stamp = r->stamp;
    }
    pthread_mutex_unlock (&remote_frames_lock);
    return (r != NULL);
} /* end remote_frames_partial() */

/* Config_extxyz_partial_index */
static int remote_frames_index
(const char *fname, long long from, int max, long long *offset,
 long long *next, int *complete)
{
    RemoteFrames *r;
    int i, n = -1, which;
    pthread_mutex_lock (&remote_frames_lock);
    while ((r = remote_frames_of (fname, &which)))
    {
        for (i=0; (i<r->n) && (r->start[i] < from); i++);
#ifdef REMOTE_SSH_FRAMES
        if ( (r->n - i < max) && !r->complete )
        {
            if (r->ase)
            { /* until ASE has written them: others may ask meanwhile, */
              /* and the file may be begun again, so look it up anew   */
                int fd = r->fd, pid = r->pid;
                pthread_mutex_unlock (&remote_frames_lock);
                remote_program_said (fd, 250);
                pthread_mutex_lock (&remote_frames_lock);
                if ( ((r = remote_frames_of (fname, NULL))) && r->ase &&
                     (r->fd == fd) && (r->pid == pid) )
                    remote_ase_take (r, FALSE);
                continue;
            }
        }
#endif
        /* (a few more than are asked for: the next steps need them) */
        if ( (r->n - i < max) && !r->complete && !r->ase && !r->zip &&
             REMOTE_FAR(r) &&
             remote_far_more (r, remote_table[which].local,
                              MAX(max - (r->n - i), 8)) )
            continue;
        if ( (r->n - i >= max) || r->complete )
        {
            for (n=0; (n<max) && (i+n<r->n); n++) offset[n] = r->start[i+n];
            *next = (i+n < r->n) ? r->start[i+n] : r->next;
            *complete = r->complete && (i+n == r->n);
        }
        break;
    }
    pthread_mutex_unlock (&remote_frames_lock);
    return (n);
} /* end remote_frames_index() */

/* Config_extxyz_partial_fetch: length 0 is for the frame that starts */
/* at offset, as far as it goes                                       */
static int remote_frames_fetch
(const char *fname, long long offset, long long length, long long *at)
{
    RemoteFrames *r;
    long long end = -1;
    int i, which, ok = FALSE;
    pthread_mutex_lock (&remote_frames_lock);
    if ((r = remote_frames_of (fname, &which)))
    {
        *at = r->ase ? offset : remote_copy_find (r, offset, MAX(length, 1LL));
        /* (what ASE has written is the copy as it is) */
        if (r->ase) ok = (offset >= 0) && (offset < r->next);
        else if (*at >= 0) ok = TRUE;
        else if (r->zip)
        {
            for (i=0; (i<r->n) && (r->start[i] != offset); i++);
            ok = (i < r->n) &&
                remote_zip_unpack (r, i, REMOTE_FAR(r) ? NULL :
                                   remote_table[which].spec,
                                   remote_table[which].local);
        }
        else if (REMOTE_FAR(r))
        {
            if (length > 0) end = MIN(offset + length, r->size);
            else
            { /* it ends where the next one starts, or the file ends */
                for (i=0; (i<r->n) && (r->start[i] != offset); i++);
                if ( (i == r->n-1) && !r->complete )
                    remote_far_more (r, remote_table[which].local, 8);
                if (i < r->n)
                    end = (i+1 < r->n) ? r->start[i+1] :
                        (r->complete ? r->size : -1);
            }
            /* (looking for where it ends may have brought it here) */
            if ( (length <= 0) &&
                 (remote_copy_find (r, offset, 1LL) >= 0) ) ok = TRUE;
            else
                ok = (end > offset) &&
                    remote_far_get (r, remote_table[which].local, offset, end,
                                    NULL);
        }
        if (ok && (*at < 0) && !r->ase)
            *at = remote_copy_find (r, offset, MAX(length, 1LL));
        if (*at < 0) ok = FALSE;
    }
    pthread_mutex_unlock (&remote_frames_lock);
    return (ok);
} /* end remote_frames_fetch() */

/* Is a file of this name one that can be shown without all of it */
/* being here? An Extended XYZ file, a NetCDF trajectory (its     */
/* header says where the frames are, and the reader asks for that */
/* and for each frame's record) or an archive of frames.          */
static int remote_frames_name (const char *name, int *archive)
{
    size_t len = strlen(name);
    *archive = (len > 4) && !strcmp(name+len-4, ".zip");
    return ( ((len > 4) && !strcmp(name+len-4, ".xyz")) ||
             ((len > 7) && !strcmp(name+len-7, ".extxyz")) ||
             ((len > 3) && !strcmp(name+len-3, ".nc")) || *archive );
} /* end remote_frames_name() */

/* r is how the file of entry i, of this size and time, is asked for */
/* from now on: 1, or -1 if it is an archive that cannot be listed,  */
/* which has been said.                                              */
static int remote_frames_adopt (int i, RemoteFrames *r, long long size,
                                long long mtime, int archive)
{
    const char *spec = remote_table[i].spec, *local = remote_table[i].local;
    char *renamed;
    int frames;
    r->mtime = mtime;
    if (archive)
    { /* its list is fetched, and the copy is of what is unpacked: */
      /* an Extended XYZ file, which it is to be named as          */
        r->archive = size;
        frames = remote_zip_list (r, NULL);
        renamed = (char *) malloc (strlen(local) + 5);
        if ( (frames <= 0) || (renamed == NULL) )
        {
            remote_frames_close (r);
            free (renamed);
            remove (local);
            printf ("\n** %s: **\n** %s **\n", spec,
                    (frames < 0) ? "this cannot be read as a .zip archive." :
                    "there are no .xyz or .extxyz files in it.");
            return (-1);
        }
        sprintf (renamed, "%s.xyz", local);
        rename (local, renamed);
        free (remote_table[i].local);
        remote_table[i].local = renamed;
    }
    else r->size = size;
    Config_extxyz_partial = &remote_frames_partial;
    Config_extxyz_partial_index = &remote_frames_index;
    Config_extxyz_partial_fetch = &remote_frames_fetch;
    pthread_mutex_lock (&remote_frames_lock);
    remote_table[i].frames = r;
    pthread_mutex_unlock (&remote_frames_lock);
    return (1);
} /* end remote_frames_adopt() */

#ifdef REMOTE_SSH_FRAMES
/* Fetch the Extended XYZ file of entry i through an ssh that stays to */
/* be asked for more. Returns 1 if its frames will be fetched as they  */
/* are asked for, which is when it is of some size (4 MB, or           */
/* ATOMEYE_REMOTE_FRAMES_MB in the environment; negative for never):   */
/* then the copy is empty so far. 2 if all of it was fetched, being    */
/* small; -1 if it could not be fetched, which has been said; 0 if     */
/* this is not the way to fetch it (not such a file, or the other end  */
/* gave no answer that makes sense, as one without sh would).          */
static int remote_frames_begin (int i)
{
    const char *spec = remote_table[i].spec, *local = remote_table[i].local;
    const char *p;
    char *said = getenv("ATOMEYE_REMOTE_FRAMES_MB"), line[256];
    double megabytes = 4;
    long long size = 0, mtime = 0;
    RemoteFrames *r;
    int status = 0, answered, whole, archive;
    if (remote_table[i].kind != REMOTE_SSH) return (0);
    if (!remote_frames_name (spec, &archive)) return (0);
    for (p=spec; *p; p++) if ((unsigned char)*p < 32) return (0);
    if (said && (sscanf(said, "%lf", &megabytes) != 1)) megabytes = 4;
    r = (RemoteFrames *) calloc (1, sizeof(RemoteFrames));
    if (r == NULL) return (0);
    if (!remote_frames_call (r, spec))
    {
        free (r);
        printf ("\n** %s: **\n** this needs the program \"ssh\", which "
                "could not be run. **\n", spec);
        return (-1);
    }
    answered = remote_frames_say (r, "s\n") &&
        remote_frames_line (r, line, sizeof(line));
    if (!answered)
    { /* no connection (and no second try: it may count against us) */
        status = remote_program_end (r, FALSE);
        free (r);
        if (status == 127)
            printf ("\n** %s: **\n** this needs the program \"ssh\", which "
                    "could not be run. **\n", spec);
        else
            printf ("\n** %s: **\n** ssh could not get it (status %d). **\n",
                    spec, status);
        return (-1);
    }
    if (sscanf (line, "S %lld %lld", &size, &mtime) != 2)
    {
        remote_frames_close (r);
        return (0);
    }
    if (size < 0)
    {
        remote_frames_close (r);
        printf ("\n** %s: **\n** there is no such file there, or it cannot "
                "be read. **\n", spec);
        return (-1);
    }
    whole = (megabytes < 0) || (size < megabytes * 1024 * 1024);
    if ( !remote_copy_empty (r, local) ||
         (whole && !remote_frames_get (r, local, 0, size, NULL)) )
    {
        remote_frames_close (r);
        remove (local);
        printf ("\n** %s: **\n** the copy could not be made. **\n", spec);
        return (-1);
    }
    if (whole)
    {
        remote_frames_close (r);
        return (2);
    }
    return (remote_frames_adopt (i, r, size, mtime, archive));
} /* end remote_frames_begin() */
#endif /* REMOTE_SSH_FRAMES */

/* The file of entry i is at a URL: as remote_frames_begin() for one */
/* whose server gives the parts of it that are asked for; 0 if it    */
/* does not, or the file is small, and all of it is to be fetched.   */
static int remote_url_begin (int i)
{
    const char *spec = remote_table[i].spec, *local = remote_table[i].local;
    char *said = getenv("ATOMEYE_REMOTE_FRAMES_MB");
    double megabytes = 4;
    long long size = 0, mtime = 0;
    RemoteFrames *r;
    int archive;
    if ( (remote_table[i].kind != REMOTE_URL) ||
         (strncmp (spec, "http", 4) != 0) ) return (0);
    /* (the copy is named as the file is, without what follows a ?) */
    if (!remote_frames_name (local, &archive)) return (0);
    if (said && (sscanf(said, "%lf", &megabytes) != 1)) megabytes = 4;
    if (megabytes < 0) return (0);
    r = (RemoteFrames *) calloc (1, sizeof(RemoteFrames));
    if (r == NULL) return (0);
    r->url = strdup (spec);
    r->part = (char *) malloc (strlen(local) + 8);
    if ( (r->url == NULL) || (r->part == NULL) )
    {
        remote_frames_close (r);
        return (0);
    }
    sprintf (r->part, "%s.part", local);
    /* (an Extended XYZ file is fetched so much at a time) */
    r->block = MAX((long long)(megabytes * 1024 * 1024), 65536LL);
    if ( !remote_url_stat (r, &size, &mtime) ||
         (size < megabytes * 1024 * 1024) )
    {
        remote_frames_close (r);
        return (0);
    }
    if (!remote_copy_empty (r, local))
    {
        remote_frames_close (r);
        remove (local);
        printf ("\n** %s: **\n** the copy could not be made. **\n", spec);
        return (-1);
    }
    return (remote_frames_adopt (i, r, size, mtime, archive));
} /* end remote_url_begin() */

/* Entry i is an archive here: list its frames and make the empty copy. */
/* TRUE if it has frames; if not, that has been said.                   */
static int remote_zip_begin (int i)
{
    RemoteFrames *r = (RemoteFrames *) calloc (1, sizeof(RemoteFrames));
    const char *zip = remote_table[i].spec;
    long long size, mtime;
    int n;
    if (r == NULL) return (FALSE);
    n = remote_zip_stat (zip, &size, &mtime) ? remote_zip_list (r, zip) : -1;
    if ( (n <= 0) || !remote_copy_empty (r, remote_table[i].local) )
    {
        remote_frames_close (r);
        printf ("\n** %s: **\n** %s **\n", zip,
                (n < 0) ? "this cannot be read as a .zip archive." :
                (n == 0) ? "there are no .xyz or .extxyz files in it." :
                "the copy could not be made.");
        return (FALSE);
    }
    /* (of the archive, by which a change to it is seen) */
    r->mtime = mtime;
    r->archive = size;
    Config_extxyz_partial = &remote_frames_partial;
    Config_extxyz_partial_index = &remote_frames_index;
    Config_extxyz_partial_fetch = &remote_frames_fetch;
    pthread_mutex_lock (&remote_frames_lock);
    remote_table[i].frames = r;
    pthread_mutex_unlock (&remote_frames_lock);
    return (TRUE);
} /* end remote_zip_begin() */

/* Has the archive of entry i changed? 1 and it is listed again, 0 if */
/* not, -1 if it is no longer an archive with frames in it.           */
static int remote_zip_refresh (int i)
{
    RemoteFrames *r = remote_table[i].frames;
    long long size, mtime;
    int changed = -1;
    int there = REMOTE_FAR(r), known;
    pthread_mutex_lock (&remote_frames_lock);
    known = there ? (remote_far_stat (r, &size, &mtime) && (size >= 0)) :
        remote_zip_stat (remote_table[i].spec, &size, &mtime);
    if (known)
    {
        changed = (size != r->archive) || (mtime != r->mtime);
        if (changed) r->archive = size;
        if ( changed &&
             (remote_zip_list (r, there ? NULL :
                               remote_table[i].spec) > 0) &&
             remote_copy_empty (r, remote_table[i].local) )
        {
            r->archive = size;
            r->mtime = mtime;
            r->stamp++;
        }
        else if (changed) changed = -1;
    }
    pthread_mutex_unlock (&remote_frames_lock);
    return (changed);
} /* end remote_zip_refresh() */

/* Has the file there of entry i changed? 1 and all that was known of */
/* it is forgotten, 0 if not, -1 if it could not be asked (once more  */
/* with a new ssh, should the old one have gone).                     */
static int remote_frames_refresh (int i)
{
    RemoteFrames *r = remote_table[i].frames;
    long long size, mtime;
    int changed = -1, known;
    pthread_mutex_lock (&remote_frames_lock);
    known = remote_far_stat (r, &size, &mtime);
#ifdef REMOTE_SSH_FRAMES
    if (!known && !r->url)
    {
        remote_frames_hang_up (r);
        known = remote_frames_call (r, remote_table[i].spec) &&
            remote_frames_stat (r, &size, &mtime);
    }
#endif
    if (known)
    {
        changed = (size != r->size) || (mtime != r->mtime) || (size < 0);
        if (changed && (size >= 0) &&
            remote_copy_empty (r, remote_table[i].local))
        {
            r->size = size;
            r->mtime = mtime;
            r->stamp++;
            r->n = 0;
            r->next = 0;
            r->complete = 0;
            r->pending_n = 0;
        }
        else if (changed) changed = -1;
    }
    pthread_mutex_unlock (&remote_frames_lock);
    return (changed);
} /* end remote_frames_refresh() */
#endif /* REMOTE_PARTIAL */


static void remote_cleanup (void)
{
    char dir[REMOTE_PATH];
    int i;
    for (i=0; i<remote_count; i++)
    {
        char *slash;
#ifdef REMOTE_PARTIAL
        if (remote_table[i].frames) remote_frames_close (remote_table[i].frames);
#endif
        remove (remote_table[i].local);
        snprintf (dir, sizeof(dir), "%s", remote_table[i].local);
        if ((slash = strrchr(dir, '/')) != NULL)
        {
            *slash = EOS;
            rmdir (dir);
        }
    }
#ifdef REMOTE_PARTIAL
    if (remote_ase_path[0]) remove (remote_ase_path);
#endif
    if (remote_dir[0]) rmdir (remote_dir);
    return;
} /* end remote_cleanup() */


/* The directory the copies are kept in, made on first use */
static int remote_directory (void)
{
    if (remote_dir[0]) return (TRUE);
#ifdef _WIN32
    {
        const char *tmp = getenv("TEMP");
        if (tmp == NULL) tmp = getenv("TMP");
        if (tmp == NULL) tmp = ".";
        snprintf (remote_dir, sizeof(remote_dir), "%s/atomeye-%d", tmp,
                  (int) _getpid());
        for (char *p=remote_dir; *p; p++) if (*p == '\\') *p = '/';
        if ( (_mkdir(remote_dir) != 0) && (errno != EEXIST) )
            remote_dir[0] = EOS;
    }
#else
    {
        const char *tmp = getenv("TMPDIR");
        if ( (tmp == NULL) || (*tmp == EOS) ) tmp = "/tmp";
        snprintf (remote_dir, sizeof(remote_dir), "%s/atomeye-XXXXXX", tmp);
        if (mkdtemp(remote_dir) == NULL) remote_dir[0] = EOS;
    }
#endif
    if (!remote_dir[0])
    {
        printf ("\n** cannot make a temporary directory for the copy. **\n");
        return (FALSE);
    }
    atexit (remote_cleanup);
    return (TRUE);
} /* end remote_directory() */


/* Where the frame suffix of an Extended XYZ name starts, or its end */
static char *remote_frame (char *name)
{
    char *p = Config_extxyz_name_end(name) ? Config_extxyz_frame_separator(name) : NULL;
    char *z, *last = NULL;
    /* (traj.zip:5: the frames of an archive are asked for the same way) */
    for (z=name; (z = strstr(z, ".zip")) != NULL; z += 4)
        if ( (z[4] == EOS) || (z[4] == ':') ) last = z + 4;
    if (last && (p == NULL)) return (last);
    return (p ? p : name + strlen(name));
} /* end remote_frame() */


static int remote_find (const char *spec_or_local)
{
    int i;
    for (i=0; i<remote_count; i++)
        if ( !strcmp(remote_table[i].spec, spec_or_local) ||
             !strcmp(remote_table[i].local, spec_or_local) ) return (i);
    return (-1);
} /* end remote_find() */


/* If name is "host:path" or a URL (with or without a frame after     */
/* it), fetch a copy and put the name of the copy, with the frame, in */
/* its place. Returns 0 if the name is of a file here, 1 if a copy    */
/* was made or there was one already, -1 if it could not be fetched   */
/* (which has been said).                                             */
static int remote_localize_fetch (char *name, int size)
{
    char spec[REMOTE_PATH], frame[64], local[REMOTE_PATH], base[256];
    char *f, *b, *q;
    int kind, i, how = 0;

    if (strlen(name) >= sizeof(spec)) return (0);
    strcpy (spec, name);
    f = remote_frame(spec);
    snprintf (frame, sizeof(frame), "%s", f);
    *f = EOS;
    if ((i = remote_find(spec)) >= 0)
    { /* the copy we have: "reload_config" fetches it again */
        if (strcmp(remote_table[i].local, spec) != 0)
            snprintf (name, size, "%s%s", remote_table[i].local, frame);
        return (1);
    }
    if ((kind = remote_kind(spec)) == REMOTE_NONE) return (0);
    if (remote_count == REMOTE_MAX)
    {
        printf ("\n** too many files from elsewhere in one session. **\n");
        return (-1);
    }
    if (!remote_directory()) return (-1);

    /* the copy keeps the name, by which the format is told */
    snprintf (local, sizeof(local), "%s", spec);
    if ( (kind == REMOTE_URL) && ((q = strpbrk(local, "?#")) != NULL) )
        *q = EOS;
    while ( ((q = strrchr(local, '/')) != NULL) && (q[1] == EOS) ) *q = EOS;
    b = strrchr(local, '/');
    if (b == NULL) b = strrchr(local, ':');
    snprintf (base, sizeof(base), "%s", b ? b+1 : local);
    for (q=base; *q; q++)
        if ( !isalnum((unsigned char)*q) && (strchr("._-+=,", *q) == NULL) )
            *q = '_';
    if (base[0] == EOS) strcpy (base, "configuration");
    snprintf (local, sizeof(local), "%s/%d", remote_dir, remote_count);
#ifdef _WIN32
    _mkdir (local);
#else
    mkdir (local, 0700);
#endif
    snprintf (local, sizeof(local), "%s/%d/%s", remote_dir, remote_count,
              base);
    if ((int)(strlen(local) + strlen(frame)) >= size)
    {
        printf ("\n** %s: **\n** the name is too long. **\n", spec);
        return (-1);
    }
    /* (in the table first, so that what is left is cleaned up) */
    remote_table[remote_count].spec = strdup(spec);
    remote_table[remote_count].local = strdup(local);
    remote_table[remote_count].kind = kind;
    printf ("Fetching %s ...\n", spec);
    remote_count++;
#ifdef REMOTE_PARTIAL
    remote_table[remote_count-1].frames = NULL;
#endif
#ifdef REMOTE_SSH_FRAMES
    how = remote_frames_begin (remote_count-1);
#endif
#ifdef REMOTE_PARTIAL
    if (how == 0) how = remote_url_begin (remote_count-1);
    if (how == 1)
    {
        RemoteFrames *r = remote_table[remote_count-1].frames;
        if (r->zip)
            printf ("(an archive of %d frames, %.1f MB there: each is "
                    "fetched when it is asked for)\n", r->n,
                    r->archive / 1048576.);
        else
            printf ("(%.1f MB there: its frames are fetched as they are "
                    "asked for)\n", r->size / 1048576.);
        snprintf (name, size, "%s%s", remote_table[remote_count-1].local,
                  frame);
        return (1);
    }
#endif
    if ( (how < 0) || ((how == 0) && !remote_fetch(spec, kind, local)) )
    {
        remote_count--;
        free (remote_table[remote_count].spec);
        free (remote_table[remote_count].local);
        snprintf (local, sizeof(local), "%s/%d", remote_dir, remote_count);
        rmdir (local);
        return (-1);
    }
    snprintf (name, size, "%s%s", local, frame);
    return (1);
} /* end remote_localize_fetch() */

#ifdef REMOTE_PARTIAL
/* If name is a .zip archive here (with or without a frame after it), */
/* put in its place the name of the copy its frames are unpacked      */
/* into, with the frame: 1, 0 if it is no such name, -1 if it has no  */
/* frames (which has been said).                                      */
static int remote_localize_zip (char *name, int size)
{
    char spec[REMOTE_PATH], frame[64], local[REMOTE_PATH], base[256];
    const char *b;
    char *f, *q;
    struct stat st;
    size_t len;
    int i;
    if (strlen(name) >= sizeof(spec)) return (0);
    strcpy (spec, name);
    f = remote_frame(spec);
    snprintf (frame, sizeof(frame), "%s", f);
    *f = EOS;
    len = strlen(spec);
    if ( (len < 5) || strcmp (spec+len-4, ".zip") ) return (0);
    for (i=0; i<remote_count; i++)
        if ( (remote_table[i].kind == REMOTE_ZIP) &&
             !strcmp (remote_table[i].spec, spec) )
        {
            snprintf (name, size, "%s%s", remote_table[i].local, frame);
            return (1);
        }
    if ( (stat (spec, &st) != 0) || !(st.st_mode & S_IFREG) ) return (0);
    if (remote_count == REMOTE_MAX)
    {
        printf ("\n** too many files from elsewhere in one session. **\n");
        return (-1);
    }
    if (!remote_directory()) return (-1);
    for (b=spec+strlen(spec); (b > spec) && !strchr("/\\", b[-1]); b--);
    snprintf (base, sizeof(base), "%s", b);
    for (q=base; *q; q++)
        if ( !isalnum((unsigned char)*q) && (strchr("._-+=,", *q) == NULL) )
            *q = '_';
    snprintf (local, sizeof(local), "%s/%d", remote_dir, remote_count);
    REMOTE_MKDIR (local);
    /* (the name of an Extended XYZ file, which the copy is) */
    snprintf (local, sizeof(local), "%s/%d/%s.xyz", remote_dir, remote_count,
              base);
    if ((int)(strlen(local) + strlen(frame)) >= size)
    {
        printf ("\n** %s: **\n** the name is too long. **\n", spec);
        return (-1);
    }
    remote_table[remote_count].spec = strdup(spec);
    remote_table[remote_count].local = strdup(local);
    remote_table[remote_count].kind = REMOTE_ZIP;
    remote_table[remote_count].frames = NULL;
    remote_count++;
    if (!remote_zip_begin (remote_count-1))
    {
        remote_count--;
        free (remote_table[remote_count].spec);
        free (remote_table[remote_count].local);
        snprintf (local, sizeof(local), "%s/%d", remote_dir, remote_count);
        rmdir (local);
        return (-1);
    }
    printf ("%s: %d frames\n", spec, remote_table[remote_count-1].frames->n);
    snprintf (name, size, "%s%s", local, frame);
    return (1);
} /* end remote_localize_zip() */
static int remote_same (const char *a, const char *b);

/* Have ASE convert the file of entry i: TRUE when there is a first */
/* frame to show. Where the frames can be taken as they come the    */
/* rest follow while that one is looked at.                         */
static int remote_ase_begin (int i, const char *src, const char *fmt,
                             long long stamp)
{
    const char *local = remote_table[i].local;
#ifdef REMOTE_SSH_FRAMES
    RemoteFrames *r = (RemoteFrames *) calloc (1, sizeof(RemoteFrames));
    RemoteFrames *old;
    if (r == NULL) return (FALSE);
    r->ase = 1;
    r->stamp = stamp;
    remove (local);
    if (!remote_ase_call (r, src, local, fmt))
    {
        remote_frames_close (r);
        printf ("\n** this needs Python (\"python3\", or the one named by "
                "ATOMEYE_PYTHON),\n** which could not be run. **\n");
        return (FALSE);
    }
    while ( (r->n == 0) && !r->complete ) remote_ase_take (r, TRUE);
    if (r->n == 0)
    {
        if (r->complete != 2)
            printf ("\n** ASE found no configurations in it. **\n");
        remote_frames_close (r);
        remove (local);
        return (FALSE);
    }
    remote_zip_stat (src, &r->archive, &r->mtime);
    Config_extxyz_partial = &remote_frames_partial;
    Config_extxyz_partial_index = &remote_frames_index;
    Config_extxyz_partial_fetch = &remote_frames_fetch;
    pthread_mutex_lock (&remote_frames_lock);
    old = remote_table[i].frames;
    remote_table[i].frames = r;
    pthread_mutex_unlock (&remote_frames_lock);
    if (old) remote_frames_close (old);
    return (TRUE);
#else
    return (remote_ase_whole (src, fmt, local));
#endif
} /* end remote_ase_begin() */

/* Whether the file ASE converted has changed, and if so begin again: */
/* 1, 0 if it is as it was, -1 if it can no longer be converted       */
static int remote_ase_refresh (int i)
{
    char src[REMOTE_PATH], fmt[64], frame[64];
    RemoteFrames *r = remote_table[i].frames;
    long long size, mtime, stamp = 0;
    if (remote_ase_name (remote_table[i].spec, src, fmt, frame) <= 0)
        return (-1);
    if (r != NULL)
    {
        if ( remote_zip_stat (src, &size, &mtime) && (size == r->archive) &&
             (mtime == r->mtime) ) return (0);
#ifdef REMOTE_SSH_FRAMES
        /* (the Python that is still at it writes to the same copy) */
        pthread_mutex_lock (&remote_frames_lock);
        remote_frames_hang_up (r);
        stamp = r->stamp + 1;
        pthread_mutex_unlock (&remote_frames_lock);
#endif
        return (remote_ase_begin (i, src, fmt, stamp) ? 1 : -1);
    }
    else
    { /* converted whole: again, to see */
        char fresh[REMOTE_PATH+8];
        snprintf (fresh, sizeof(fresh), "%s.new", remote_table[i].local);
        if (!remote_ase_whole (src, fmt, fresh)) return (-1);
        if (remote_same (fresh, remote_table[i].local))
        {
            remove (fresh);
            return (0);
        }
        remove (remote_table[i].local);
        return ((rename (fresh, remote_table[i].local) == 0) ? 1 : -1);
    }
} /* end remote_ase_refresh() */

/* If name asks for a file to be converted by ASE (see above), put in */
/* its place the name of the copy, with the frame: 1, 0 if it does    */
/* not, -1 if it could not be done (which has been said).             */
static int remote_localize_ase (char *name, int size)
{
    char spec[REMOTE_PATH], src[REMOTE_PATH], local[REMOTE_PATH];
    char fmt[64], frame[64], base[256], *q;
    const char *b;
    int i, asked;
    if (strlen(name) >= sizeof(spec)) return (0);
    if ((asked = remote_ase_name (name, src, fmt, frame)) == 0) return (0);
    snprintf (spec, sizeof(spec), "%.*s",
              (int)(strlen(name) - strlen(frame)), name);
    for (i=0; i<remote_count; i++)
        if ( (remote_table[i].kind == REMOTE_ASE) &&
             !strcmp (remote_table[i].spec, spec) )
        {
            snprintf (name, size, "%s%s", remote_table[i].local, frame);
            return (1);
        }
    if (asked < 0)
    {
        printf ("\n** %s: **\n** there is no such file here for ASE to "
                "read. **\n", src);
        return (-1);
    }
    if (remote_count == REMOTE_MAX)
    {
        printf ("\n** too many files from elsewhere in one session. **\n");
        return (-1);
    }
    if (!remote_directory()) return (-1);
    for (b=src+strlen(src); (b > src) && !strchr("/\\", b[-1]); b--);
    snprintf (base, sizeof(base), "%s", b);
    for (q=base; *q; q++)
        if ( !isalnum((unsigned char)*q) && (strchr("._-+=,", *q) == NULL) )
            *q = '_';
    snprintf (local, sizeof(local), "%s/%d", remote_dir, remote_count);
    REMOTE_MKDIR (local);
    /* (the name of an Extended XYZ file, which the copy is) */
    snprintf (local, sizeof(local), "%s/%d/%s.xyz", remote_dir, remote_count,
              base);
    if ((int)(strlen(local) + strlen(frame)) >= size)
    {
        printf ("\n** %s: **\n** the name is too long. **\n", spec);
        return (-1);
    }
    remote_table[remote_count].spec = strdup(spec);
    remote_table[remote_count].local = strdup(local);
    remote_table[remote_count].kind = REMOTE_ASE;
    remote_table[remote_count].frames = NULL;
    remote_count++;
    printf ("Reading %s with ASE ...\n", src);
    if (!remote_ase_begin (remote_count-1, src, fmt, 0))
    {
        remote_count--;
        free (remote_table[remote_count].spec);
        free (remote_table[remote_count].local);
        snprintf (local, sizeof(local), "%s/%d", remote_dir, remote_count);
        rmdir (local);
        return (-1);
    }
    snprintf (name, size, "%s%s", local, frame);
    return (1);
} /* end remote_localize_ase() */
#endif

int Remote_localize (char *name, int size)
{
    int fetched;
    /* shared memory, not a computer called "shm" (Atoms/Shared.c) */
    if (Config_shared_name (name)) return (0);
#ifdef REMOTE_PARTIAL
    int unpacked;
    /* ("ase:file" would be a file on the computer "ase" otherwise) */
    if ((unpacked = remote_localize_ase (name, size)) != 0)
        return (unpacked);
#endif
    fetched = remote_localize_fetch (name, size);
#ifdef REMOTE_PARTIAL
    unpacked = (fetched < 0) ? 0 : remote_localize_zip (name, size);
    if (unpacked != 0) return (unpacked);
#endif
    return (fetched);
} /* end Remote_localize() */


/* TRUE if two files have the same bytes */
static int remote_same (const char *a, const char *b)
{
    FILE *fa = fopen(a, "rb"), *fb = fopen(b, "rb");
    char ba[8192], bb[8192];
    size_t na, nb;
    int same = (fa != NULL) && (fb != NULL);
    while (same)
    {
        na = fread (ba, 1, sizeof(ba), fa);
        nb = fread (bb, 1, sizeof(bb), fb);
        if ( (na != nb) || memcmp(ba, bb, na) ) same = FALSE;
        if (na == 0) break;
    }
    if (fa) fclose (fa);
    if (fb) fclose (fb);
    return (same);
} /* end remote_same() */


/* If name (with or without a frame) is a copy made here, fetch it    */
/* again. Returns 1 if it has changed, 0 if not or if it is no such   */
/* copy, -1 if it could not be fetched; then the old copy stays.      */
int Remote_refresh (const char *name)
{
    char local[REMOTE_PATH], fresh[REMOTE_PATH+8];
    int i;
    if (strlen(name) >= sizeof(local)) return (0);
    strcpy (local, name);
    *remote_frame(local) = EOS;
    if ((i = remote_find(local)) < 0) return (0);
#ifdef REMOTE_PARTIAL
    if (remote_table[i].kind == REMOTE_ASE) return (remote_ase_refresh (i));
    if (remote_table[i].frames && remote_table[i].frames->zip)
        return (remote_zip_refresh (i));
    if (remote_table[i].frames) return (remote_frames_refresh (i));
#endif
    snprintf (fresh, sizeof(fresh), "%s.new", remote_table[i].local);
    if (!remote_fetch(remote_table[i].spec, remote_table[i].kind, fresh))
        return (-1);
    if (remote_same(fresh, remote_table[i].local))
    {
        remove (fresh);
        return (0);
    }
    remove (remote_table[i].local);
    if (rename(fresh, remote_table[i].local) != 0) return (-1);
    return (1);
} /* end Remote_refresh() */


/* What a copy made here is a copy of, or NULL */
const char *Remote_origin (const char *name)
{
    char local[REMOTE_PATH];
    int i;
    if (strlen(name) >= sizeof(local)) return (NULL);
    strcpy (local, name);
    *remote_frame(local) = EOS;
    i = remote_find(local);
    return ((i >= 0) ? remote_table[i].spec : NULL);
} /* end Remote_origin() */

#endif /* AX_BACKEND_WASM */
