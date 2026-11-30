/***********************************************************************/
/* Wrap a JPEG file in Encapsulated PostScript.                        */
/*                                                                     */
/* PostScript Level 2 can decode JPEG data itself (the DCTDecode       */
/* filter), so the EPS file is a short program followed by the JPEG    */
/* file as it is, in ASCII85 so that the result is plain text.         */
/*                                                                     */
/* Written for this fork in 2026, replacing the copy of Thomas Merz's  */
/* jpeg2ps that AtomEye used to bundle here.                           */
/***********************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int jpg2eps (char *filename_jpg, char *filename_eps, char *options);

/* where the picture sits on the page, in points */
#define JPG2EPS_MARGIN 20
#define JPG2EPS_DEFAULT_DPI 300.
#define JPG2EPS_LINE_WIDTH 64

/* Find the size of the picture in a JPEG file read into data[]: the   */
/* frame header (a "start of frame" marker segment) has the bits per   */
/* sample, the height, the width and the number of colour components.  */
static int jpg_frame_header (const unsigned char *data, long size, int *bits,
                             int *width, int *height, int *components)
{
    long i = 2, length;
    int marker;
    if ( (size < 4) || (data[0] != 0xFF) || (data[1] != 0xD8) ) return (0);
    while (i + 4 <= size)
    {
        if (data[i] != 0xFF) return (0);
        /* a marker may be preceded by any number of fill bytes */
        while ( (i < size) && (data[i] == 0xFF) ) i++;
        if (i + 2 >= size) return (0);
        marker = data[i++];
        /* markers without a segment */
        if ( (marker == 0x01) || ((marker >= 0xD0) && (marker <= 0xD8)) )
            continue;
        /* the picture data follows; there was no frame header */
        if ( (marker == 0xD9) || (marker == 0xDA) ) return (0);
        length = ((long) data[i] << 8) | data[i+1];
        if ( (length < 2) || (i + length > size) ) return (0);
        /* start of frame: C0-CF, but for C4, C8 and CC */
        if ( (marker >= 0xC0) && (marker <= 0xCF) && (marker != 0xC4) &&
             (marker != 0xC8) && (marker != 0xCC) )
        {
            if (length < 8) return (0);
            *bits       = data[i+2];
            *height     = (data[i+3] << 8) | data[i+4];
            *width      = (data[i+5] << 8) | data[i+6];
            *components = data[i+7];
            return (1);
        }
        i += length;
    }
    return (0);
} /* end jpg_frame_header() */


/* Write data[] in ASCII85: four bytes become five characters from '!' */
/* to 'u' (base 85 digits), four zero bytes the single character 'z',  */
/* and the end is marked by "~>".                                      */
static void write_ascii85 (FILE *out, const unsigned char *data, long size)
{
    long i;
    int j, n, column = 0;
    unsigned long word;
    char digit[5];
    for (i=0; i<size; i+=4)
    {
        n = (size - i < 4) ? (int)(size - i) : 4;
        for (word=0,j=0; j<4; j++)
            word = (word << 8) | ((j < n) ? data[i+j] : 0);
        if ( (word == 0) && (n == 4) )
        {
            fputc ('z', out);
            column++;
        }
        else
        {
            for (j=4; j>=0; j--)
            {
                digit[j] = (char) ('!' + word % 85);
                word /= 85;
            }
            /* a last group of n bytes is written as n+1 characters */
            fwrite (digit, 1, n+1, out);
            column += n+1;
        }
        if (column >= JPG2EPS_LINE_WIDTH)
        {
            fputc ('\n', out);
            column = 0;
        }
    }
    fputs ("~>\n", out);
    return;
} /* end write_ascii85() */


/* Convert filename_jpg to filename_eps. options may contain "-r dpi", */
/* the resolution the picture is to be printed at (default 300).       */
/* Returns the size of the EPS file in bytes, or 0 on failure.         */
int jpg2eps (char *filename_jpg, char *filename_eps, char *options)
{
    FILE *in, *out;
    unsigned char *data;
    long size, written;
    int bits, width, height, components;
    double dpi = JPG2EPS_DEFAULT_DPI, w, h;
    const char *colorspace, *decode, *p;

    if ( options && (p = strstr(options, "-r")) )
        if ( (sscanf(p+2, "%lf", &dpi) != 1) || (dpi <= 0) )
            dpi = JPG2EPS_DEFAULT_DPI;

    if ((in = fopen(filename_jpg, "rb")) == NULL)
    {
        fprintf (stderr, "jpg2eps: cannot read \"%s\".\n", filename_jpg);
        return (0);
    }
    fseek (in, 0, SEEK_END);
    size = ftell (in);
    rewind (in);
    data = (size > 0) ? (unsigned char *) malloc (size) : NULL;
    if ( (data == NULL) || (fread(data, 1, size, in) != (size_t) size) )
    {
        fprintf (stderr, "jpg2eps: cannot read \"%s\".\n", filename_jpg);
        fclose (in);
        free (data);
        return (0);
    }
    fclose (in);

    if ( !jpg_frame_header(data, size, &bits, &width, &height, &components)
         || (width <= 0) || (height <= 0) )
    {
        fprintf (stderr, "jpg2eps: \"%s\" is not a JPEG file.\n",
                 filename_jpg);
        free (data);
        return (0);
    }
    switch (components)
    {
        case 1: colorspace = "/DeviceGray"; decode = "0 1"; break;
        case 3: colorspace = "/DeviceRGB";  decode = "0 1 0 1 0 1"; break;
        case 4: colorspace = "/DeviceCMYK"; decode = "0 1 0 1 0 1 0 1"; break;
        default:
            fprintf (stderr, "jpg2eps: \"%s\" has %d colour components.\n",
                     filename_jpg, components);
            free (data);
            return (0);
    }

    if ((out = fopen(filename_eps, "w")) == NULL)
    {
        fprintf (stderr, "jpg2eps: cannot write \"%s\".\n", filename_eps);
        free (data);
        return (0);
    }
    /* the size on paper, in points (1/72 inch) */
    w = width  * 72. / dpi;
    h = height * 72. / dpi;
    fprintf (out, "%%!PS-Adobe-3.0 EPSF-3.0\n");
    fprintf (out, "%%%%Creator: AtomEye\n");
    fprintf (out, "%%%%BoundingBox: %d %d %d %d\n", JPG2EPS_MARGIN,
             JPG2EPS_MARGIN, (int)(JPG2EPS_MARGIN + w + 0.999),
             (int)(JPG2EPS_MARGIN + h + 0.999));
    fprintf (out, "%%%%HiResBoundingBox: %d %d %.3f %.3f\n", JPG2EPS_MARGIN,
             JPG2EPS_MARGIN, JPG2EPS_MARGIN + w, JPG2EPS_MARGIN + h);
    fprintf (out, "%%%%LanguageLevel: 2\n");
    fprintf (out, "%%%%DocumentData: Clean7Bit\n");
    fprintf (out, "%%%%EndComments\n");
    fprintf (out, "gsave\n");
    fprintf (out, "%d %d translate\n", JPG2EPS_MARGIN, JPG2EPS_MARGIN);
    fprintf (out, "%.3f %.3f scale\n", w, h);
    fprintf (out, "%s setcolorspace\n", colorspace);
    /* the image fills the unit square; its first row is the top one */
    fprintf (out, "/atomeye_data currentfile /ASCII85Decode filter def\n");
    fprintf (out, "<< /ImageType 1 /Width %d /Height %d\n", width, height);
    fprintf (out, "   /BitsPerComponent %d /Decode [%s]\n", bits, decode);
    fprintf (out, "   /ImageMatrix [%d 0 0 %d 0 %d]\n", width, -height, height);
    fprintf (out, "   /DataSource atomeye_data /DCTDecode filter\n");
    fprintf (out, ">> image\n");
    write_ascii85 (out, data, size);
    fprintf (out, "grestore\n");
    fprintf (out, "showpage\n");
    fprintf (out, "%%%%EOF\n");
    written = ftell (out);
    free (data);
    if (fclose(out) != 0) return (0);
    return ((int) written);
} /* end jpg2eps() */
