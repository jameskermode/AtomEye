/**********************************************************************/
/* Configurations that are somewhere else                             */
/*                                                                    */
/*   A host:path/to/file.xyz           through ssh                    */
/*   A user@host:run/00100.cfg                                        */
/*   A https://example.org/file.xyz    through curl                   */
/*                                                                    */
/* The file is copied to a temporary directory by the ssh or curl     */
/* program of this computer and the copy is shown. Nothing is linked  */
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
#ifdef _WIN32
#include <process.h>
#include <io.h>
#include <direct.h>
#else
#include <unistd.h>
#include <spawn.h>
#include <sys/wait.h>
extern char **environ;
#endif

#define REMOTE_NONE 0
#define REMOTE_URL  1
#define REMOTE_SSH  2
#define REMOTE_MAX  256
#define REMOTE_PATH (MAX_FILENAME_SIZE + 64)

static struct
{
    char *spec;   /* as given, without a frame */
    char *local;  /* the copy */
    int kind;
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


static void remote_cleanup (void)
{
    char dir[REMOTE_PATH];
    int i;
    for (i=0; i<remote_count; i++)
    {
        char *slash;
        remove (remote_table[i].local);
        snprintf (dir, sizeof(dir), "%s", remote_table[i].local);
        if ((slash = strrchr(dir, '/')) != NULL)
        {
            *slash = EOS;
            rmdir (dir);
        }
    }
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
int Remote_localize (char *name, int size)
{
    char spec[REMOTE_PATH], frame[64], local[REMOTE_PATH], base[256];
    char *f, *b, *q;
    int kind, i;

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
    printf ("Fetching %s ...\n", spec);
    /* (in the table first, so that what is left is cleaned up) */
    remote_table[remote_count].spec = strdup(spec);
    remote_table[remote_count].local = strdup(local);
    remote_table[remote_count].kind = kind;
    remote_count++;
    if (!remote_fetch(spec, kind, local))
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
