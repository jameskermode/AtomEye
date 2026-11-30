/***********************************************************************/
/* Plain replacements for the readline calls the viewer makes, for     */
/* builds without a line-editing library (AX_NO_LINE_EDITOR): lines    */
/* are read whole from standard input, with no editing, completion or  */
/* history.                                                            */
/***********************************************************************/

#include "IOlib.h"

#ifdef AX_NO_LINE_EDITOR

char *rl_readline_name = "";
rl_completion_func_t *rl_attempted_completion_function = NULL;

static rl_vcpfunc_t *lineedit_handler = NULL;
static const char *lineedit_prompt = "";

/* Read one line of any length; NULL at end of input. Caller frees. */
static char *lineedit_getline (void)
{
    size_t size = 256, len = 0;
    char *line = (char *) malloc(size), *bigger;
    int c;
    if (line == NULL) return (NULL);
    while ((c = getchar()) != EOF)
    {
        if (c == '\n') break;
        if (len + 2 > size)
        {
            if ((bigger = (char *) realloc(line, size *= 2)) == NULL)
            {
                free (line);
                return (NULL);
            }
            line = bigger;
        }
        line[len++] = (char) c;
    }
    if ((c == EOF) && (len == 0))
    {
        free (line);
        return (NULL);
    }
    line[len] = 0;
    return (line);
} /* end lineedit_getline() */


char *readline (const char *prompt)
{
    if (prompt) fputs (prompt, stdout);
    fflush (stdout);
    return (lineedit_getline());
} /* end readline() */


void add_history (const char *line)
{
    return;
} /* end add_history() */


int rl_initialize (void)
{
    return (0);
} /* end rl_initialize() */


/* show the prompt of the installed line handler */
void rl_redisplay (void)
{
    if (lineedit_handler)
    {
        fputs (lineedit_prompt, stdout);
        fflush (stdout);
    }
    return;
} /* end rl_redisplay() */


void rl_callback_handler_install (const char *prompt, rl_vcpfunc_t *handler)
{
    lineedit_prompt = prompt ? prompt : "";
    lineedit_handler = handler;
    return;
} /* end rl_callback_handler_install() */


void rl_callback_handler_remove (void)
{
    lineedit_handler = NULL;
    return;
} /* end rl_callback_handler_remove() */


/* Called when input is waiting: read the whole line and hand it over */
void rl_callback_read_char (void)
{
    rl_vcpfunc_t *handler = lineedit_handler;
    if (handler) (*handler) (lineedit_getline());
    return;
} /* end rl_callback_read_char() */


char **rl_completion_matches (const char *text, rl_compentry_func_t *entry)
{
    return (NULL);
} /* end rl_completion_matches() */

#endif /* AX_NO_LINE_EDITOR */
