/*******************************************/
/* Streaming the picture: each redraw of a */
/* window written to a file or a pipe      */
/*******************************************/

/* What "stream" of cui.c sets going. A program that shows the picture  */
/* somewhere else (tools/atomeye-serve for a browser, a terminal) reads */
/* records from the file, each a line of text and then, for a picture,  */
/* its bytes:                                                           */
/*                                                                      */
/*   F <format> <width> <height> <bytes>   a picture: raw (R, G, B of   */
/*                                         each pixel, rows from the    */
/*                                         top), jpg or png             */
/*   N                                     an "event" changed nothing   */
/*   P <question>\t<the answer offered>    a key needs an argument:     */
/*                                         "answer ..." is waited for   */
/*                                                                      */
/* The pictures are of what was drawn, so they cost the same whatever   */
/* the number of atoms.                                                 */

#include "A.h"
#include <signal.h>

enum { STREAM_RAW, STREAM_JPG, STREAM_PNG };

static struct
{
    FILE *fp;       /* NULL: not streaming */
    FILE *scratch;  /* a jpg or png is written here first, for its size */
    int format, quality;
} stream[AX_MAXWIN];


/* "raw", "jpg", "jpg=80" or "png"; FALSE if it is none of these */
static int stream_format (const char *text, int *format, int *quality)
{
    if (strcmp (text, "raw") == 0) *format = STREAM_RAW;
    else if (strcmp (text, "png") == 0) *format = STREAM_PNG;
    else if (strncmp (text, "jpg", 3) == 0)
    {
        *format = STREAM_JPG;
        *quality = 80;
        if ((text[3] == '=') && (sscanf (text+4, "%d", quality) == 1) &&
            (*quality >= 1) && (*quality <= 100)) return (TRUE);
        return (text[3] == 0);
    }
    else return (FALSE);
    return (TRUE);
} /* end stream_format() */


int stream_is_on (int iw)
{
    return (stream[iw].fp != NULL);
} /* end stream_is_on() */


void stream_close (int iw)
{
    if (stream[iw].fp) fclose (stream[iw].fp);
    if (stream[iw].scratch) fclose (stream[iw].scratch);
    stream[iw].fp = stream[iw].scratch = NULL;
    return;
} /* end stream_close() */


/* Whoever was reading has gone: stop, quietly */
static void stream_check (int iw)
{
    if (stream[iw].fp && (ferror (stream[iw].fp) ||
                          (fflush (stream[iw].fp) != 0)))
        stream_close (iw);
    return;
} /* end stream_check() */


/* Start writing the pictures of window iw to "name" in "format"; */
/* returns NULL, or what is wrong                                 */
const char *stream_open (int iw, const char *name, const char *format)
{
    int kind, quality = 0;
    FILE *fp;
    if (!stream_format (format, &kind, &quality))
        return ("the format is raw, jpg, jpg=<quality 1-100> or png");
#ifdef SIGPIPE
    /* a reader that goes away must not end the viewer */
    signal (SIGPIPE, SIG_IGN);
#endif
    if ((fp = fopen (name, "wb")) == NULL) return ("cannot write there");
    stream_close (iw);
    stream[iw].fp = fp;
    stream[iw].format = kind;
    stream[iw].quality = quality;
    return (NULL);
} /* end stream_open() */


static void stream_picture (int iw, int format, int quality)
{
    FILE *fp = stream[iw].fp;
    int width = AX_size[iw].width, height = AX_size[iw].height;
    if (!fp) return;
    if ((format == STREAM_RAW) && !AX_32b) format = STREAM_PNG;
    if (format == STREAM_RAW)
    {
        int i, j, rshift, gshift, bshift;
        unsigned char *row = (unsigned char *) malloc (3 * (size_t) width);
        for (rshift=0; !((AX_rmask>>rshift)&1); rshift++);
        for (gshift=0; !((AX_gmask>>gshift)&1); gshift++);
        for (bshift=0; !((AX_bmask>>bshift)&1); bshift++);
        fprintf (fp, "F raw %d %d %ld\n", width, height,
                 3L * width * height);
        for (j=0; j<height; j++)
        {
            for (i=0; i<width; i++)
            {
                AX_Carrier c = AX_mem[iw].i4[j*width+i];
                row[3*i]   = (c & AX_rmask) >> rshift;
                row[3*i+1] = (c & AX_gmask) >> gshift;
                row[3*i+2] = (c & AX_bmask) >> bshift;
            }
            fwrite (row, 3, width, fp);
        }
        free (row);
    }
    else
    {
        char block[65536];
        long size, done;
        size_t got;
        FILE *scratch = stream[iw].scratch;
        if (!scratch) scratch = stream[iw].scratch = tmpfile();
        if (!scratch) { stream_close (iw); return; }
        rewind (scratch);
        size = (format == STREAM_JPG) ?
            AX_write_pixmap_as_jpg (iw, quality, FALSE, scratch) :
            /* (3: a third of the time of a picture file, a sixth larger) */
            AX_write_pixmap_as_png (iw, 3, scratch);
        rewind (scratch);
        fprintf (fp, "F %s %d %d %ld\n",
                 (format == STREAM_JPG) ? "jpg" : "png", width, height, size);
        for (done=0; done<size; done+=got)
        {
            got = sizeof(block);
            if ((long) got > size - done) got = size - done;
            if ((got = fread (block, 1, got, scratch)) == 0) break;
            fwrite (block, 1, got, fp);
        }
    }
    stream_check (iw);
    return;
} /* end stream_picture() */


/* What has just been drawn in window iw, if it is streaming */
void stream_frame (int iw)
{
    stream_picture (iw, stream[iw].format, stream[iw].quality);
    return;
} /* end stream_frame() */


/* The picture as it is, once, in another format (a png that loses */
/* nothing, when the view has come to rest); what is wrong, or NULL */
const char *stream_still (int iw, const char *format)
{
    int kind, quality = 0;
    if (!stream[iw].fp) return ("not streaming");
    if (!stream_format (format, &kind, &quality))
        return ("the format is raw, jpg, jpg=<quality 1-100> or png");
    stream_picture (iw, kind, quality);
    return (NULL);
} /* end stream_still() */


/* A record of one line: its letter and, if there is any, its text */
void stream_note (int iw, char letter, const char *text)
{
    if (!stream[iw].fp) return;
    if (text && text[0]) fprintf (stream[iw].fp, "%c %s\n", letter, text);
    else fprintf (stream[iw].fp, "%c\n", letter);
    stream_check (iw);
    return;
} /* end stream_note() */
