/***********************************************************************/
/* Index sort: put idx[lo..hi] in the order in which the keys of the   */
/* entries it points to do not decrease. The entries themselves stay   */
/* where they are.                                                     */
/*                                                                     */
/* INDEXSORT_DEFINE (name, base type, key type, KEY) defines           */
/*                                                                     */
/*     static void name (base type *base, int *idx, int lo, int hi)    */
/*                                                                     */
/* where KEY(base,i) is a macro giving the key of entry i. It is a     */
/* quicksort around the median of the first, middle and last entries,  */
/* which recurses into the smaller part only (so no deeper than        */
/* log2(n)) and leaves short stretches to an insertion sort. Entries   */
/* with equal keys may end up in any order.                            */
/*                                                                     */
/* Written for this version of AtomEye in 2026, to replace sorting     */
/* routines taken from other sources.                                  */
/***********************************************************************/

#ifndef _IndexSort_h
#define _IndexSort_h

/* stretches shorter than this are sorted by insertion */
#define INDEXSORT_SMALL 12

#define INDEXSORT_SWAP(idx,a,b,t) ((t)=(idx)[a], (idx)[a]=(idx)[b], (idx)[b]=(t))

#define INDEXSORT_DEFINE(FUNC, BASETYPE, KEYTYPE, KEY)                      \
static void FUNC (BASETYPE *base, int *idx, int lo, int hi)                 \
{                                                                           \
    int i, j, mid, t;                                                       \
    KEYTYPE pivot;                                                          \
    while (hi - lo >= INDEXSORT_SMALL)                                      \
    {                                                                       \
        mid = lo + (hi - lo) / 2;                                           \
        if (KEY(base, idx[mid]) < KEY(base, idx[lo]))                       \
            INDEXSORT_SWAP(idx, lo, mid, t);                                \
        if (KEY(base, idx[hi]) < KEY(base, idx[lo]))                        \
            INDEXSORT_SWAP(idx, lo, hi, t);                                 \
        if (KEY(base, idx[hi]) < KEY(base, idx[mid]))                       \
            INDEXSORT_SWAP(idx, mid, hi, t);                                \
        pivot = KEY(base, idx[mid]);                                        \
        i = lo;                                                             \
        j = hi;                                                             \
        while (i <= j)                                                      \
        {                                                                   \
            while (KEY(base, idx[i]) < pivot) i++;                          \
            while (KEY(base, idx[j]) > pivot) j--;                          \
            if (i <= j)                                                     \
            {                                                               \
                INDEXSORT_SWAP(idx, i, j, t);                               \
                i++;                                                        \
                j--;                                                        \
            }                                                               \
        }                                                                   \
        /* now idx[lo..j] <= pivot <= idx[i..hi], and j < i */              \
        if (j - lo < hi - i)                                                \
        {                                                                   \
            FUNC (base, idx, lo, j);                                        \
            lo = i;                                                         \
        }                                                                   \
        else                                                                \
        {                                                                   \
            FUNC (base, idx, i, hi);                                        \
            hi = j;                                                         \
        }                                                                   \
    }                                                                       \
    for (i = lo + 1; i <= hi; i++)                                          \
    {                                                                       \
        t = idx[i];                                                         \
        pivot = KEY(base, t);                                               \
        for (j = i - 1; j >= lo && KEY(base, idx[j]) > pivot; j--)          \
            idx[j+1] = idx[j];                                              \
        idx[j+1] = t;                                                       \
    }                                                                       \
}

#endif  /* _IndexSort_h */
