/********************************************/
/* libAX: -lX11 -lXext -lpng -lz -ljpeg -lm */
/*        -lScalar -lIO -lTimer             */
/*                                          */
/* Accelerated low-level graphics library   */
/* with X Window Shared Memory Extension.   */
/*                                          */
/* Jan.13, 2000 Ju Li <liju99@mit.edu>      */
/********************************************/

#include "AX.h"

/********************************************/
/* Fast sorting routines for AX_Float array */
/********************************************/

/* Assign index array idx[] := a..b (1..10, 10..1); return idx[] */
int *AX_sequentially_index (int idx[], int a, int b)
{
    register int i=0, c;
    if (a <= b)
    {
        c = a;
      loop1:
        REPEAT64( idx[i++]=(c++); if (c>b) goto exit; );
        goto loop1;
    }
    else
    {
        c = a;
      loop2:
        REPEAT64( idx[i++]=(c--); if (c<b) goto exit; );
        goto loop2;
    }
  exit:
    return (idx);
} /* end AX_sequentially_index() */


/* assign index array idx[] := 0..N-1 */
void AX_Sequentially_index (int N, int idx[])
{
    register int i=0;
  loop:
    REPEAT128(if (i==N) goto exit; idx[i] = i; i++;);
    goto loop;
  exit:
    return;
} /* end AX_Sequentially_index() */


/* randomly permute index array a[min..max] (e.g. a[0..n-1]) */
int *AX_r_permute (int *a, int min, int max)
{
    int i, j, tmp;
    ENSURE(min,max,j);
    for (i=min; i<max; i++)
    { /* randomly select a member in i..max */
	j = Fran(i, max);
	SWAP(a[i], a[j], tmp);
    }
    return (a);
} /* end AX_r_permute() */


/* determine if values in idx[] is a permutation of min..max */
int AX_is_permutation (int idx[], int min, int max)
{
    register int i, n;
    Bmap *b;
    ENSURE(min,max,i);
    n = max-min+1;
    b = AXBmem(n);
    BZERO(b,n);
    for (i=0; i<n; i++)
	if ((idx[i]>=min)&&(idx[i]<=max)) BSET(b,idx[i]-min);
	else
	{
	    AXFREE(b);
	    return (FALSE);
	}
    for (i=0; i<n; i++)
	if (!BVAL(b,i))
	{
	    AXFREE(b);
	    return (FALSE);
	}
    AXFREE(b);
    return(TRUE);
} /* end AX_is_permutation() */

#ifdef _AX_is_permutation_TEST
#define min  15
#define max  370
int main (int argc, char *argv[])
{
    int idx [max-min+1];
    AX_sequentially_index (idx, min, max);
    AX_r_permute(idx,0,max-min);
    if (! AX_is_permutation(idx,min,max))
	printf ("one of your subroutines is wrong.\n");
    return(0);
}
#endif  /* _AX_is_permutation_TEST */


/* determine whether x[idx[i]], i=0..N-1, is non-decreasing */
int AX_is_nondecreasing (int N, AX_Float x[], int idx[])
{
    register int i;
    for (i=0; i<N-1; i++)
	if ( x[idx[i]] > x[idx[i+1]] )
	    return (FALSE);
    return (TRUE);
} /* end AX_is_nondecreasing() */


/* rearrange array of AX_Floats: y[i] := x[idx[i]], i=0..N-1 */
void AX_Vrearrange (int N, AX_Float x[], int idx[], AX_Float y[])
{
    register int i;
    for (i=0; i<N; i++)  y[i] = x[idx[i]];
    return;
} /* end AX_Vrearrange() */


/* rearrange array of AX_Floats: x[] := x[idx[]] */
void AX_VRearrange (int N, AX_Float x[], int idx[])
{
    register int i;
    AX_Float *y = AXFmem(N);
    for (i=0; i<N; i++) y[i] = x[idx[i]];
    memcpy ((void *)x, (void *)y, (size_t)N*sizeof(AX_Float));
    AXFREE (y);
    return;
} /* end AX_VRearrange() */


/* index sort: see Scalar/IndexSort.h */
#define AX_INDEX_SORT_KEY(x,i) ((x)[i])
INDEXSORT_DEFINE (AX_index_sort_range, AX_Float, AX_Float, AX_INDEX_SORT_KEY)
#undef AX_INDEX_SORT_KEY

/* arrange idx[0..N-1] so that x[idx[i]] does not decrease */
void AX_index_sort (int N, AX_Float x[], int idx[], int option)
{
    if (option==AX_USE_NEW_IDX) AX_Sequentially_index (N, idx);
    AX_index_sort_range (x, idx, 0, N-1);
    return;
} /* end AX_index_sort() */


/* very fast index sort of four numbers in fastsort_x */
static void fastsort4 (AX_Float *fastsort_x, int idx[])
{
    register int itmp;
    register AX_Float x0, x1, x2, x3, xtmp;
    x0 = fastsort_x[idx[0]];
    x1 = fastsort_x[idx[1]];
    x2 = fastsort_x[idx[2]];
    x3 = fastsort_x[idx[3]];
    if (x0 > x1) { SWAP(x1,x0,xtmp); SWAP(idx[1],idx[0],itmp); }
    if (x2 > x3) { SWAP(x2,x3,xtmp); SWAP(idx[2],idx[3],itmp); }
    if (x1 > x2) { SWAP(x1,x2,xtmp); SWAP(idx[1],idx[2],itmp); }
    else goto exit;
    if (x0 > x1) { x1 = x0; SWAP(idx[0],idx[1],itmp); }
    if (x2 > x3) { x2 = x3; SWAP(idx[2],idx[3],itmp); }
    if (x1 > x2) SWAP(idx[1],idx[2],itmp);
  exit:
    return;
}  /* end fastsort4() */


/* very fast index sort of eight numbers in fastsort_x */
static void fastsort8 (AX_Float *fastsort_x, int idx[])
{
    register int *a, *b;
    int itmp, swap[7];
    register AX_Float x0, x1, x2, x3, x4, x5, xtmp;
    x0 = fastsort_x[idx[0]];
    x1 = fastsort_x[idx[1]];
    x2 = fastsort_x[idx[2]];
    x3 = fastsort_x[idx[3]];
    /* #define SWAP(x,y,tmp) ((tmp)=(x),(x)=(y),(y)=(tmp)) */
    if (x0 > x1) { SWAP(x1,x0,xtmp); SWAP(idx[1],idx[0],itmp); }
    if (x2 > x3) { SWAP(x2,x3,xtmp); SWAP(idx[2],idx[3],swap[0]); }
    if (x1 > x2) { SWAP(x1,x2,xtmp); SWAP(idx[1],idx[2],swap[1]); }
    else goto exit1;
    /* keep the bottom of this stack in x0 */
    if (x0 > x1) { SWAP(x0,x1,xtmp); SWAP(idx[0],idx[1],swap[2]); }
    /* keep the top of this stack in x3 */
    if (x2 > x3) { SWAP(x2,x3,xtmp); SWAP(idx[2],idx[3],swap[3]); }
    if (x1 > x2)  SWAP(idx[1],idx[2],swap[4]);
  exit1:
    x1 = fastsort_x[idx[4]];
    x2 = fastsort_x[idx[5]];
    x4 = fastsort_x[idx[6]];
    x5 = fastsort_x[idx[7]];
    if (x1 > x2) { SWAP(x2,x1,xtmp); SWAP(idx[5],idx[4],swap[5]); }
    if (x4 > x5) { SWAP(x4,x5,xtmp); SWAP(idx[6],idx[7],swap[0]); }
    if (x2 > x4) { SWAP(x2,x4,xtmp); SWAP(idx[5],idx[6],swap[1]); }
    else goto exit2;
    /* keep the bottom of this stack in x1 */
    if (x1 > x2) { SWAP(x1,x2,xtmp); SWAP(idx[4],idx[5],swap[5]); }
    /* keep the top of this stack in x5 */
    if (x4 > x5) { SWAP(x4,x5,xtmp); SWAP(idx[6],idx[7],itmp); }
    if (x2 > x4)  SWAP(idx[5],idx[6],swap[6]);
  exit2:
    /* stack-stack boundary test */
    if (x1 >= x3) goto exit;
    if (x0 >= x5)
    {
        SWAP(idx[0],idx[4],itmp);
        SWAP(idx[1],idx[5],swap[0]);
        SWAP(idx[2],idx[6],swap[1]);
        SWAP(idx[3],idx[7],swap[2]);
        goto exit;
    }
    /* assert there is going to be mixing */
    a = idx;    /* A stack pointer */
    b = idx+4;  /* B stack pointer */
    if (x0 <= x1) swap[0] = *(a++);  else swap[0] = *(b++);
    /* Because mixing must happen, there cannot be spent */
    /* A or B stack until the fifth in the swap space    */
    if (fastsort_x[*a] <= fastsort_x[*b]) swap[1] = *(a++);
    else swap[1] = *(b++);
    if (fastsort_x[*a] <= fastsort_x[*b]) swap[2] = *(a++);
    else swap[2] = *(b++);
    if (fastsort_x[*a] <= fastsort_x[*b]) swap[3] = *(a++);
    else swap[3] = *(b++);
    if (fastsort_x[*a] <= fastsort_x[*b]) swap[4] = *(a++);
    else swap[4] = *(b++);
    /* now one of A or B stack could be spent */
    if (a == idx+4)
    {
        idx[0] = swap[0];
        idx[1] = swap[1];
        idx[2] = swap[2];
        idx[3] = swap[3];
        idx[4] = swap[4];
        goto exit;
    }
    else if (b == idx+8)
    {
        idx[0] = swap[0];
        idx[5] = idx[1];
        idx[6] = idx[2];
        idx[7] = idx[3];
        idx[1] = swap[1];
        idx[2] = swap[2];
        idx[3] = swap[3];
        idx[4] = swap[4];
        goto exit;
    }
    if (fastsort_x[*a] <= fastsort_x[*b]) swap[5] = *(a++);
    else swap[5] = *(b++);
    if (a == idx+4)
    {
        idx[0] = swap[0];
        idx[1] = swap[1];
        idx[2] = swap[2];
        idx[3] = swap[3];
        idx[4] = swap[4];
        idx[5] = swap[5];
        goto exit;
    }
    else if (b == idx+8)
    {
        idx[0] = swap[0];
        idx[1] = swap[1];
        idx[6] = idx[2];
        idx[7] = idx[3];
        idx[2] = swap[2];
        idx[3] = swap[3];
        idx[4] = swap[4];
        idx[5] = swap[5];
        goto exit;
    }
    if (fastsort_x[*a] <= fastsort_x[*b]) swap[6] = *(a++);
    else swap[6] = *(b++);
    if (a == idx+4)
    {
        idx[0] = swap[0];
        idx[1] = swap[1];
        idx[2] = swap[2];
        idx[3] = swap[3];
        idx[4] = swap[4];
        idx[5] = swap[5];
        idx[6] = swap[6];
        goto exit;
    }
    else if (b == idx+8)
    {
        idx[0] = swap[0];
        idx[1] = swap[1];
        idx[2] = swap[2];
        idx[7] = idx[3];
        idx[3] = swap[3];
        idx[4] = swap[4];
        idx[5] = swap[5];
        idx[6] = swap[6];
    }
  exit:
    return;
} /* end fastsort8() */


static void fastsort16 (AX_Float *fastsort_x, int idx[])
{
    register int *a, *b, *c;
    int swap[16];
    fastsort8 (fastsort_x, idx);
    fastsort8 (fastsort_x, idx+8);
    if (fastsort_x[*(idx+8)] >= fastsort_x[*(idx+7)])
        goto exit;
    c = swap;
    a = idx;
    b = idx+8;
    REPEAT8( if (fastsort_x[*a] <= fastsort_x[*b]) *(c++) = *(a++); \
             else *(c++) = *(b++); );
    while (a < idx+8)
        if ( (b == idx+16) || (fastsort_x[*a] <= fastsort_x[*b]) )
            *(c++) = *(a++);
        else *(c++) = *(b++);
    a = idx;
    b = swap;
    REPEAT16 ( if (b==c) goto exit; *(a++) = *(b++); );
  exit:
    return;
}  /* end fastsort16() */


static void fastsort32 (AX_Float *fastsort_x, int idx[])
{
    register int *a, *b, *c;
    int swap[32];
    fastsort16 (fastsort_x, idx);
    fastsort16 (fastsort_x, idx+16);
    if (fastsort_x[*(idx+16)] >= fastsort_x[*(idx+15)])
        goto exit;
    c = swap;
    a = idx;
    b = idx+16;
    REPEAT16( if (fastsort_x[*a] <= fastsort_x[*b]) *(c++) = *(a++); \
             else *(c++) = *(b++); );
    while (a < idx+16)
        if ( (b == idx+32) || (fastsort_x[*a] <= fastsort_x[*b]) )
            *(c++) = *(a++);
        else *(c++) = *(b++);
    a = idx;
    b = swap;
    REPEAT32 ( if (b==c) goto exit; *(a++) = *(b++); );
  exit:
    return;
}  /* end fastsort32() */


static void fastsort64 (AX_Float *fastsort_x, int idx[])
{
    register int *a, *b, *c;
    int swap[64];
    fastsort32 (fastsort_x, idx);
    fastsort32 (fastsort_x, idx+32);
    if (fastsort_x[*(idx+32)] >= fastsort_x[*(idx+31)])
        goto exit;
    c = swap;
    a = idx;
    b = idx+32;
    REPEAT32( if (fastsort_x[*a] <= fastsort_x[*b]) *(c++) = *(a++); \
             else *(c++) = *(b++); );
    while (a < idx+32)
        if ( (b == idx+64) || (fastsort_x[*a] <= fastsort_x[*b]) )
            *(c++) = *(a++);
        else *(c++) = *(b++);
    a = idx;
    b = swap;
    REPEAT64 ( if (b==c) goto exit; *(a++) = *(b++); );
  exit:
    return;
}  /* end fastsort64() */


static void fastsort128 (AX_Float *fastsort_x, int idx[])
{
    register int *a, *b, *c;
    int swap[128];
    fastsort64 (fastsort_x, idx);
    fastsort64 (fastsort_x, idx+64);
    if (fastsort_x[*(idx+64)] >= fastsort_x[*(idx+63)])
        goto exit;
    c = swap;
    a = idx;
    b = idx+64;
    REPEAT64( if (fastsort_x[*a] <= fastsort_x[*b]) *(c++) = *(a++); \
              else *(c++) = *(b++); );
    while (a < idx+64)
        if ( (b == idx+128) || (fastsort_x[*a] <= fastsort_x[*b]) )
            *(c++) = *(a++);
        else *(c++) = *(b++);
    a = idx;
    b = swap;
    REPEAT128 ( if (b==c) goto exit; *(a++) = *(b++); );
  exit:
    return;
}  /* end fastsort128() */


static void fastsort256 (AX_Float *fastsort_x, int idx[])
{
    register int *a, *b, *c;
    int swap[256];
    fastsort128 (fastsort_x, idx);
    fastsort128 (fastsort_x, idx+128);
    if (fastsort_x[*(idx+128)] >= fastsort_x[*(idx+127)])
        goto exit;
    c = swap;
    a = idx;
    b = idx+128;
    while (a < idx+128)
        if ( (b == idx+256) || (fastsort_x[*a] <= fastsort_x[*b]) )
            *(c++) = *(a++);
        else *(c++) = *(b++);
    a = idx;
    b = swap;
    REPEAT256 ( if (b==c) goto exit; *(a++) = *(b++); );
  exit:
    return;
}  /* end fastsort256() */


#define BASIC 256
/* non-recursive merge-sort by Ju Li */
void AX_msort_Ju (int N, AX_Float x[], int idx[], int option)
{
    register int i, cell;
    int *swap;
    register int *a, *b, *C, *c;
    swap = AXImem(N); /* buffer space for merge sort */
    if (option==AX_USE_NEW_IDX) AX_Sequentially_index (N, idx);
    for ( a = idx; a < idx+N/BASIC*BASIC; a+=BASIC ) fastsort256 (x, a);
    /* mop up the rest with a reasonable sorter */
    if (a != idx+N) AX_index_sort (idx+N-a, x, a, AX_USE_OLD_IDX);
    cell = BASIC;
    while ( cell < N )
    {
        a = idx;         /* A stack pointer */
        b = idx + cell;  /* B stack pointer */
        C = idx + MIN((cell << 1), N);  /* B stack end */
        for (i=0; i < (((N-1)/cell+1)>>1); i++)
        { /* there is still competition */
            if ( x[idx[i*(cell<<1)+cell]] >= x[idx[i*(cell<<1)+cell-1]] )
                goto exit;
            c = swap;      /* storage stack pointer */
            while (a < idx+i*(cell<<1)+cell)
                if ( (b == C) || (x[*a] <= x[*b]) ) *(c++) = *(a++);
                else *(c++) = *(b++);
            memcpy (idx+i*(cell<<1), swap, (c-swap)*sizeof(int));
          exit:
            a = C;
            b = a + cell;
            C = MIN( C+(cell<<1), idx+N);
        }
        cell <<= 1;
    }
    AXFREE (swap);
    return;
} /* end AX_msort_Ju() */
#undef BASIC


/********************************************************/
/* Fastest AX_Float array index sort subroutine contest */
/********************************************************/
#ifdef _sortersContest_TEST
#include <Timer.h>
#define N 2000001
int main(int argc, char *argv[])
{
    struct List
    {
	char *name;
	void (*fun) (int M, AX_Float x[], int idx[], int option);
    } funs[] = {
        {"quicksort", &AX_index_sort},
        {"non-recursive mergesort by Ju Li", &AX_msort_Ju},
    };
    static AX_Float x[N];
    static int idx[N];
    int i, j;
    printf ("%ld random numbers are generated...\n", (long)N);
    /* for (i=0; i<N; i++) x[i] = (AX_Float)FRANDOM()*10000.; */
    /* for (i=0; i<N; i++) x[i] = (AX_Float) i + 2 * FRANDOM(); */
    /* for (i=0; i<N; i++) x[i] = (AX_Float) i; */
    for (i=0; i<N; i++) x[i] = -i;
    for (i=0; i<sizeof(funs)/sizeof(struct List); i++)
    {
        printf ("Testing %s..", funs[i].name);
	start_chronometer();
	funs[i].fun (N, x, idx, AX_USE_NEW_IDX);
	stop_chronometer();
	if ( (!AX_is_permutation(idx,0,N-1)) ||
             (!AX_is_nondecreasing(N,x,idx)) )
	    printf (" it gave wrong order\n");
	else printf (" %lf seconds\n", stopped_usertime());
    }
    start_chronometer();
    AX_is_permutation(idx,0,N-1);
    AX_is_nondecreasing(N,x,idx);
    stop_chronometer();
    printf ("correctness check.. %lf seconds\n", stopped_usertime());
    return(0);
}
#endif  /* _sortersContest_TEST */
