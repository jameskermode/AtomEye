/***********************************************************************/
/* The keyboard shortcuts list: "?" or F1 draws it over the scene, in  */
/* white on black, and any key or mouse button takes it away again.    */
/*                                                                     */
/* It is drawn straight into the framebuffer with a small bitmap font  */
/* of its own (help_font.h), so it looks the same with every window    */
/* system. The window is enlarged while the list does not fit in it.   */
/*                                                                     */
/* The entries follow the default key table in cui.c; the browser      */
/* viewer has its own copy in wasm/atomeye.js.                         */
/***********************************************************************/

#include "A.h"
#ifdef USE_CUI
#include "cui.h"
#endif
#include "help_font.h"

typedef struct
{
    const char *keys;  /* alternatives separated by "|", keys by "+" */
    const char *text;  /* NULL: keys is the title of a section */
} HelpLine;

/* the arrow keys, in the font's numbering */
#define L_ "\x7f"
#define R_ "\x80"
#define U_ "\x81"
#define D_ "\x82"

#define HELP_COLUMNS 3
static const HelpLine help_column_0[] = {
    {"MOUSE", NULL},
    {"Drag", "rotate"},
    {"Shift+Drag", "translate, or shift the crystal"},
    {"Ctrl+Drag", "translate"},
    {"Right-drag|Wheel", "move towards or away"},
    {"Right-click", "information on an atom or bond"},
    {"VIEW", NULL},
    {L_"|"R_"|"U_"|"D_, "rotate"},
    {"Shift+"U_"|"D_, "rotate in the screen plane"},
    {"Ctrl+"L_"|"R_"|"U_"|"D_, "translate"},
    {"Ctrl+Shift+"U_"|"D_, "move towards or away"},
    {"Alt+PgUp|PgDn", "advance the viewpoint"},
    {"Shift+Home|End", "widen or narrow the view angle"},
    {"Tab", "parallel or perspective"},
    {"U", "make the view upright again"},
    {"A", "look at the anchor"},
    {"W", "anchor back at the cell centre"},
    {"G", "move the observer to a position"},
    {"F|F8", "find an atom by its index"},
    {"0|...|9", "gear: the size of each change"},
    {"Ctrl+S", "resize the window"},
    {"WINDOWS", NULL},
    {"C|N", "clone the window, or a new one"},
    {"Q", "close the window"},
    {"?|F1", "this list"},
    {NULL, NULL}
};
static const HelpLine help_column_1[] = {
    {"ATOMS, BONDS AND CELL", NULL},
    {"PgUp|PgDn", "larger or smaller atoms"},
    {"B", "show or hide bonds"},
    {"Home|End", "thicker or thinner bonds"},
    {"R", "choose a pair for its bond cutoff"},
    {"Ctrl+Home|End", "change that cutoff (Enter ends)"},
    {"I", "how the cell is drawn"},
    {"X", "crystal mode (periodic) on or off"},
    {"Alt+"L_"|"R_"|"U_"|"D_, "shift the crystal periodically"},
    {"Alt+Shift+"U_"|"D_, "the same along the third vector"},
    {"T", "crystal origin at a position"},
    {"Z|Shift+Z", "crystal origin at zero, or half"},
    {"D", "background colour"},
    {"CUTTING PLANES", NULL},
    {"Shift+0|...|F", "define cutting plane 0 to f"},
    {"Shift+"L_"|"R_, "move the last plane"},
    {"Shift+P", "flip it"},
    {"Shift+I", "how its edge is drawn"},
    {"Ctrl+Shift+0|...|F", "move that plane to the anchor"},
    {"Alt+Shift+0|...|F", "delete that plane"},
    {"FRAMES AND FILES", NULL},
    {"Delete|Insert", "next or previous frame"},
    {"Ctrl+Delete|Insert", "last or first frame"},
    {"F9|F10", "load a configuration, or reload"},
    {"P|J|E", "save a PNG, JPEG or EPS picture"},
    {"Y", "animate from a list of files"},
    {"Alt+L", "run a script of commands"},
    {NULL, NULL}
};
static const HelpLine help_column_2[] = {
    {"COLOURING", NULL},
    {"L", "by element"},
    {"O", "by element, undoing changes"},
    {"K", "by coordination number"},
    {"Alt+0|...|9", "by per-atom property 0 to 9"},
    {"Alt+A|...|F", "by property 10 to 15"},
    {"Ctrl+G|...|J", "by property 16 to 19"},
    {"Ctrl+0|...|9", "by property 20 to 29"},
    {"Ctrl+K|L", "by property 30 or 31"},
    {"Alt+G", "by local shear strain"},
    {"Alt+H", "by central symmetry"},
    {"Alt+-|=", "previous or next colour map"},
    {"Shift+PgUp|PgDn", "raise or lower the upper threshold"},
    {"Ctrl+PgUp|PgDn", "raise or lower the lower threshold"},
    {"Shift+T", "type in both thresholds"},
    {"Ctrl+R", "reset the thresholds"},
    {"Ctrl+T", "keep thresholds between frames"},
    {"Ctrl+A", "hide atoms outside the thresholds"},
    {"F3|F2", "scratch colouring, or redo it"},
    {"Esc", "this frame as strain reference"},
    {"F11|F12", "load properties, or a colour patch"},
    {"MEASURING", NULL},
    {",", "distance, last two atoms clicked"},
    {".", "angle, last three atoms clicked"},
    {"/", "dihedral, last four atoms clicked"},
    {NULL, NULL}
};
static const HelpLine *help_columns[HELP_COLUMNS] =
{help_column_0, help_column_1, help_column_2};

static const char help_title[] = "AtomEye keyboard shortcuts";
static const char help_footer[] =
    "Alt can also be Caps Lock.  Any key or click closes this list.";

/* sizes, in pixels */
#define HELP_LINE     18   /* from one line to the next */
#define HELP_CAP_PAD  4    /* either side of the name of a key */
#define HELP_CAP_GAP  3    /* between alternative keys */
#define HELP_KEY_GAP  12   /* between the keys and what they do */
#define HELP_COL_GAP  28
#define HELP_MARGIN   20   /* inside the panel */
#define HELP_OUTSIDE  10   /* around the panel, when the window is enlarged */
#define HELP_TITLE    30

static int help_shown[AX_MAXWIN];
/* the size of the window before it was enlarged for the list, and the */
/* size it was enlarged to; 0 if it was not                            */
static AXSize help_old_size[AX_MAXWIN], help_new_size[AX_MAXWIN];


/* Words that are not the names of keys are not drawn as keys */
static int help_is_key (const char *token, int length)
{
    static const char *words[] =
        {"Drag", "Right-drag", "Right-click", "Wheel", "...", NULL};
    int i;
    for (i=0; words[i]; i++)
        if ( ((int) strlen(words[i]) == length) &&
             !strncmp(token, words[i], length) ) return (0);
    return (1);
} /* end help_is_key() */


static void help_pixel (int iw, int x, int y, AX_Carrier carrier)
{
    if ( (x < 0) || (y < 0) || (x >= AX_size[iw].width) ||
         (y >= AX_size[iw].height) ) return;
    AX_set (iw, AX_size[iw].width * y + x, carrier);
    return;
} /* end help_pixel() */


static void help_fill
(int iw, int x, int y, int width, int height, AX_Carrier carrier)
{
    int i, j;
    for (j=y; j<y+height; j++)
        for (i=x; i<x+width; i++)
            help_pixel (iw, i, j, carrier);
    return;
} /* end help_fill() */


/* Draw (unless iw < 0) a string; returns its width */
static int help_text
(int iw, int x, int y, const char *s, int length, AX_Carrier carrier)
{
    int k, i, j, c;
    for (k=0; k<length; k++)
    {
        c = (unsigned char) s[k] - HELP_FONT_FIRST;
        if ( (iw < 0) ||
             (c < 0) || (c >= (int)(sizeof(help_font)/sizeof(help_font[0]))) )
            continue;
        for (j=0; j<HELP_FONT_HEIGHT; j++)
            for (i=0; i<HELP_FONT_WIDTH; i++)
                if (help_font[c][j] & (0x80 >> i))
                    help_pixel (iw, x + k*HELP_FONT_WIDTH + i, y + j, carrier);
    }
    return (length * HELP_FONT_WIDTH);
} /* end help_text() */


/* Draw (unless iw < 0) the keys of a line, each in a box like the top */
/* of a key, starting at x; returns their width.                       */
static int help_keys (int iw, int x, int y, const char *keys,
                      AX_Carrier text, AX_Carrier edge, AX_Carrier face,
                      AX_Carrier plain)
{
    const char *p = keys;
    int x0 = x, length, w, i;
    while (*p)
    {
        length = (int) strcspn (p, "+|");
        if (help_is_key(p, length))
        {
            w = length * HELP_FONT_WIDTH + 2 * HELP_CAP_PAD;
            if (iw >= 0)
            {
                help_fill (iw, x+1, y-2, w-2, HELP_FONT_HEIGHT+3, face);
                for (i=1; i<w-1; i++)
                {
                    help_pixel (iw, x+i, y-3, edge);
                    help_pixel (iw, x+i, y+HELP_FONT_HEIGHT+1, edge);
                    help_pixel (iw, x+i, y+HELP_FONT_HEIGHT+2, edge);
                }
                for (i=-2; i<HELP_FONT_HEIGHT+2; i++)
                {
                    help_pixel (iw, x, y+i, edge);
                    help_pixel (iw, x+w-1, y+i, edge);
                }
            }
            help_text (iw, x + HELP_CAP_PAD, y, p, length, text);
            x += w;
        }
        else x += help_text (iw, x, y, p, length, plain);
        p += length;
        if (*p == '+')
        {
            x += help_text (iw, x, y, "+", 1, plain);
            p++;
        }
        else if (*p == '|')
        {
            x += HELP_CAP_GAP;
            p++;
        }
    }
    return (x - x0);
} /* end help_keys() */


/* The size of a column: of its keys, of its text and its height */
static void help_measure
(const HelpLine *line, int *key_width, int *text_width, int *height)
{
    int w;
    *key_width = *text_width = *height = 0;
    for (; line->keys; line++)
    {
        if (line->text)
        {
            w = help_keys (-1, 0, 0, line->keys, 0, 0, 0, 0);
            if (w > *key_width) *key_width = w;
            w = (int) strlen(line->text) * HELP_FONT_WIDTH;
            if (w > *text_width) *text_width = w;
        }
        else if (*height) *height += HELP_LINE / 2;  /* above a title */
        *height += HELP_LINE;
    }
    return;
} /* end help_measure() */


/* The size of the whole panel */
static void help_panel_size (int *width, int *height)
{
    int c, kw, tw, h, tallest = 0;
    *width = 2 * HELP_MARGIN + (HELP_COLUMNS - 1) * HELP_COL_GAP;
    for (c=0; c<HELP_COLUMNS; c++)
    {
        help_measure (help_columns[c], &kw, &tw, &h);
        *width += kw + HELP_KEY_GAP + tw;
        if (h > tallest) tallest = h;
    }
    *height = 2 * HELP_MARGIN + HELP_TITLE + tallest + HELP_LINE;
    return;
} /* end help_panel_size() */


int help_is_shown (int iw)
{
    return (help_shown[iw]);
} /* end help_is_shown() */


/* Draw the list over what is in the framebuffer of window iw */
void help_paint (int iw)
{
    AX_Carrier black, white, grey, dim, blue, face, edge;
    const HelpLine *line;
    int width, height, x0, y0, x, y, c, kw, tw, h, w;

    if (!help_shown[iw]) return;
    black = AX_Colorcarrier (0.067, 0.067, 0.067);
    white = AX_Colorcarrier (1., 1., 1.);
    grey  = AX_Colorcarrier (0.88, 0.88, 0.88);
    dim   = AX_Colorcarrier (0.55, 0.55, 0.55);
    blue  = AX_Colorcarrier (0.62, 0.80, 1.);
    face  = AX_Colorcarrier (0.16, 0.16, 0.16);
    edge  = AX_Colorcarrier (0.42, 0.42, 0.42);

    help_panel_size (&width, &height);
    x0 = (AX_size[iw].width  - width)  / 2;
    y0 = (AX_size[iw].height - height) / 2;
    /* in a window that is too small, show the beginning */
    if (x0 < 0) x0 = 0;
    if (y0 < 0) y0 = 0;
    help_fill (iw, x0, y0, width, height, black);

    help_text (iw, x0 + HELP_MARGIN, y0 + HELP_MARGIN, help_title,
               (int) strlen(help_title), white);
    /* (bold: once more, a pixel to the right) */
    help_text (iw, x0 + HELP_MARGIN + 1, y0 + HELP_MARGIN, help_title,
               (int) strlen(help_title), white);
    x = x0 + HELP_MARGIN;
    for (c=0; c<HELP_COLUMNS; c++)
    {
        help_measure (help_columns[c], &kw, &tw, &h);
        y = y0 + HELP_MARGIN + HELP_TITLE;
        for (line=help_columns[c]; line->keys; line++)
        {
            if (line->text)
            { /* the keys end, and the text starts, at the same place */
                w = help_keys (-1, 0, 0, line->keys, 0, 0, 0, 0);
                help_keys (iw, x + kw - w, y, line->keys,
                           white, edge, face, dim);
                help_text (iw, x + kw + HELP_KEY_GAP, y, line->text,
                           (int) strlen(line->text), grey);
            }
            else
            {
                if (line != help_columns[c]) y += HELP_LINE / 2;
                help_text (iw, x, y, line->keys, (int) strlen(line->keys),
                           blue);
            }
            y += HELP_LINE;
        }
        x += kw + HELP_KEY_GAP + tw + HELP_COL_GAP;
    }
    help_text (iw, x0 + HELP_MARGIN, y0 + height - HELP_MARGIN - HELP_FONT_HEIGHT,
               help_footer, (int) strlen(help_footer), dim);
    return;
} /* end help_paint() */


static void help_resize_window (int iw, int width, int height)
{
#ifdef USE_CUI
    char command[64], *outstr = NULL;
    snprintf (command, sizeof(command), "resize %d %d", width, height);
    cui_run_command (iw, command, &outstr);
#endif
    return;
} /* end help_resize_window() */


/* Show the list, in a window made large enough for it */
void help_show (int iw)
{
    int width, height;
    if (help_shown[iw]) return;
    help_shown[iw] = 1;
    help_old_size[iw].width = 0;
    help_panel_size (&width, &height);
    width  += 2 * HELP_OUTSIDE;
    height += 2 * HELP_OUTSIDE;
    if ( (AX_size[iw].width < width) || (AX_size[iw].height < height) )
    {
        help_old_size[iw] = AX_size[iw];
        if (width  < AX_size[iw].width)  width  = AX_size[iw].width;
        if (height < AX_size[iw].height) height = AX_size[iw].height;
        if (width  > AX_MAXWIDTH)  width  = AX_MAXWIDTH;
        if (height > AX_MAXHEIGHT) height = AX_MAXHEIGHT;
        help_resize_window (iw, width, height);
        help_new_size[iw] = AX_size[iw];
    }
    return;
} /* end help_show() */


/* Take the list away, and give the window its old size back unless */
/* it has been resized by hand in the meantime.                     */
void help_hide (int iw)
{
    if (!help_shown[iw]) return;
    help_shown[iw] = 0;
    if ( (help_old_size[iw].width > 0) &&
         (AX_size[iw].width  == help_new_size[iw].width) &&
         (AX_size[iw].height == help_new_size[iw].height) )
        help_resize_window (iw, help_old_size[iw].width,
                            help_old_size[iw].height);
    help_old_size[iw].width = 0;
    return;
} /* end help_hide() */
