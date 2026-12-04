/* A stand-in for ssh.exe in the tests on Windows, where the viewer   */
/* starts "ssh" as a program and a shell script cannot stand in:      */
/*     ssh [-T] [-C] [-n] host command                                */
/* runs the command with sh in the directory FAKE_REMOTE_HOME, and    */
/* writes a line for each run to the file FAKE_SSH_LOG.               */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <process.h>
#include <direct.h>

/* as the C runtime of the program started takes it apart again */
static char *quote (char *q, const char *arg)
{
    const char *p;
    int slashes = 0, i;
    *q++ = '"';
    for (p=arg; *p; p++)
    {
        if (*p == '\\') slashes++;
        else
        {
            if (*p == '"')
            {
                for (i=0; i<slashes; i++) *q++ = '\\';
                *q++ = '\\';
            }
            slashes = 0;
        }
        *q++ = *p;
    }
    for (i=0; i<slashes; i++) *q++ = '\\';
    *q++ = '"';
    *q = 0;
    return (q);
}

int main (int argc, char *argv[])
{
    const char *home = getenv ("FAKE_REMOTE_HOME"), *log = getenv ("FAKE_SSH_LOG");
    const char *host, *args[4];
    char *command, *quoted;
    size_t length = 1;
    FILE *fp;
    int i = 1, k;
    while ( (i < argc) && (!strcmp (argv[i], "-T") || !strcmp (argv[i], "-C") ||
                           !strcmp (argv[i], "-n")) ) i++;
    if (i >= argc) return (255);
    host = argv[i++];
    for (k=i; k<argc; k++) length += strlen (argv[k]) + 1;
    command = (char *) malloc (length);
    quoted = (char *) malloc (2*length + 3);
    if (!command || !quoted) return (255);
    command[0] = 0;
    for (k=i; k<argc; k++)
    {
        if (k > i) strcat (command, " ");
        strcat (command, argv[k]);
    }
    if (log && ((fp = fopen (log, "a")) != NULL))
    {
        fprintf (fp, "%s: %s\n", host, command);
        fclose (fp);
    }
    if (!strcmp (host, "nowhere"))
    {
        fprintf (stderr, "ssh: Could not resolve hostname nowhere\n");
        return (255);
    }
    if (home && (_chdir (home) != 0)) return (255);
    quote (quoted, command);
    args[0] = "sh";
    args[1] = "-c";
    args[2] = quoted;
    args[3] = NULL;
    return ((int) _spawnvp (_P_WAIT, "sh", args));
}
