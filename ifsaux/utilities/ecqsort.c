#include <stdio.h>
#include <stdlib.h>
#include <limits.h>
#include <signal.h>
#include "raise.h"
#include "drhook.h"

/* ecqsort_() : Fortran-callable quick-sort */

/* 
   by Sami Saarinen, ECMWF, 7/7/2005 : Interface derived from rsort32.c & rsort64.c
                            4/9/2006 : Dr.Hook call for kwiksort_u64_index
*/

/* 
   Methods:

   0 : Unsigned 32-bit ints
   1 :   Signed 32-bit ints
   2 :          64-bit doubles (IEEE) : signbit + 11-bit exp + 52-bits mantissa
   3 :          32-bit floats  (IEEE) : signbit +  8-bit exp + 23-bits mantissa
   4 :   Signed 64-bit ints
   5 : Unsigned 64-bit ints

*/

typedef unsigned long long int  Uint64;
typedef unsigned int            Uint32;
typedef unsigned char           Uchar;

#ifdef __uxppx__
#ifndef VPP
#define VPP
#endif
#endif

#ifdef VPP
#pragma global noalias
#pragma global novrec
#endif

#define SORT_UINT 0
#define SORT_INT  1
#define SORT_R64  2
#define SORT_R32  3
#define SORT_I64  4
#define SORT_U64  5

/* Offset adjustment for 64-bit double handling on big/little endian machines */

#ifdef RS6K
#if defined(__64BIT__)
/* Assume AIX >= 5.1 with 64-bit addressing */
#if defined(INTERCEPT_ALLOC)
#define malloc __malloc
#define free   __free
extern void *__malloc(long long int size); /* getcurheap.c */
extern void __free(void *vptr);   /* getcurheap.c */
#endif
#endif
#endif

#define  ALLOC(x,size)    \
 { int bytes = sizeof(*x) * (size); \
   bytes = (bytes < 1) ? 1 : bytes; \
   x = malloc(bytes); \
   if (!x) { fprintf(stderr, \
		     "malloc() of %s (%d bytes) failed in file=%s, line=%d\n", \
		     #x, bytes, __FILE__, __LINE__); RAISE(SIGABRT); } }

#define FREE(x)           if (x) { free(x); x = NULL; }

#define SIGNBIT32   0x80000000
#define MASKALL32   0xFFFFFFFF
#define ZEROALL32   0x00000000

#define CVMGM(a,b,c) ( ((c) & SIGNBIT32) ? (a) : (b) )

#if 1
#define swap(T, v, i, j) { register T temp = v[i]; v[i] = v[j]; v[j] = temp; }
#define swap_index(idx, i, j) swap(int, idx, i, j)
#else
#define swap_inplace(v, i, j) { v[i] ^= v[j]; v[j] ^= v[i]; v[i] ^= v[j]; }
//#define swap_inplace(v, i, j) { v[i] += v[j]; v[j] = v[i] - v[j]; v[i] = v[j] - v[i]; }
//#define swap_inplace(v, i, j) { v[i] -= v[j] = (v[i] += v[j]) - v[j]; }
#define swap_index(idx, i, j) swap_inplace(idx, i, j)
#endif

static void
kwiksort_u64_index(const Uint64 v[], int left, int right, int index[], 
		   const int offset, const int recur)
{
  if (left < right) {
    int i, last, lrdiv2, n;
    DRHOOK_START_RECUR(kwiksort_u64_index,recur);
    n = right - left + 1;
    lrdiv2 = (left+right)/2;
    swap_index(index, left, lrdiv2);
    last = left;
    for (i=left+1; i<=right; i++) {
      if (v[index[i]+offset] < v[index[left]+offset]) {
	++last;
	swap_index(index, last, i);
      }
    }
    swap_index(index, left, last);
    kwiksort_u64_index(v, left  , last-1, index, offset, recur+1);
    kwiksort_u64_index(v, last+1,  right, index, offset, recur+1);
    DRHOOK_END_RECUR(n,recur);
  }
}

void 
ecqsort_(const    int *Mode,
	 const    int *N,
	 const    int *Inc,
	 const    int *Start_addr,
	       Uint32  Data[],
	          int  index[],
	 const    int *Index_adj,
	          int *retc)
{
  int mode = *Mode;
  int method = mode%10;
  int n = *N;
  int rc = n;
  int inc = *Inc;
  int index_adj = *Index_adj;
  int addr = (*Start_addr) - 1; /* Fortran to C */
  int i, j, jj;
  Uchar xorit = 0;
  Uchar alloc_data = 0;
  Uint32 *data = NULL;
  Uint64 *sort_array = NULL;
  int lsw, msw;

  if (method != SORT_UINT   &&
      method != SORT_INT    &&
      method != SORT_R64    &&
      method != SORT_R32    &&
      method != SORT_I64    &&
      method != SORT_U64 ) {
    rc = -1;
    goto finish;
  }

  if (n <= 0) {
    if (n < 0) rc = -2;
    goto finish;
  }

  if (inc < 1) {
    rc = -3;
    goto finish;
  }

  { /* Little/big-endian selection */
    const Uint32 ulbtest = 0x12345678;
    const unsigned char *clbtest = (const unsigned char *)&ulbtest;

    if (*clbtest == 0x78) { /* We are on little-endian machine */
      lsw   =  0;
      msw   =  1;
    }
    else { /* We are on big-endian machine */
      lsw   =  1;
      msw   =  0;
    }
  }

  if (method == SORT_R64    || 
      method == SORT_I64    ||
      method == SORT_U64) {
    inc  *= 2;
    addr *= 2;
  }

  if (mode < 10) {
    /* index[] needs to be initialized */
    for (i=0; i<n; i++) index[i] = i + index_adj;
  }

  alloc_data = ((inc > 1) 
		|| (method == SORT_R32) 
		|| (method == SORT_R64)
		|| (method == SORT_I64)
		|| (method == SORT_U64)
		);
  if (alloc_data) ALLOC(data, n);

  if (method == SORT_R32) {
    j = addr;
    for (i=0; i<n; i++) {
      Uint32 mask = CVMGM(MASKALL32, SIGNBIT32, Data[j]);
      data[i] = Data[j] ^ mask;
      j += inc;
    }

    method = SORT_UINT;
  }
  else if (method == SORT_R64) {
    int Method = 10 + SORT_UINT;
    const int aStart_addr = 1;
    int aN = n;
    const int aInc = 1;
    int aIndex_adj = index_adj;

    /* Least significant word */
    j  = addr + lsw;
    jj = addr + msw;
    for (i=0; i<n; i++) {
      Uint32 mask = CVMGM(MASKALL32, ZEROALL32, Data[jj]);
      data[i] = Data[j] ^ mask;
      j += inc;
      jj += inc;
    }

    ecqsort_(&Method, &aN, &aInc, &aStart_addr, data, index, &aIndex_adj, &rc);

    if (rc != n) goto finish;

    /* Most significant word */
    jj = addr + msw;
    for (i=0; i<n; i++) {
      Uint32 mask = CVMGM(MASKALL32, SIGNBIT32, Data[jj]);
      data[i] = Data[jj] ^ mask;
      jj += inc;
    }

    method = SORT_UINT;
  }
  else if (method == SORT_I64 || method == SORT_U64) {
    int Method = 10 + SORT_UINT;
    const int aStart_addr = 1;
    int aN = n;
    const int aInc = 1;
    int aIndex_adj = index_adj;

    /* Least significant word */
    jj = addr + lsw;
    for (i=0; i<n; i++) {
      data[i] = Data[jj];
      jj += inc;
    }

    ecqsort_(&Method, &aN, &aInc, &aStart_addr, data, index, &aIndex_adj, &rc);

    if (rc != n) goto finish;

    /* Most significant word */
    if (method == SORT_I64) {
      jj = addr + msw;
      for (i=0; i<n; i++) {
	data[i] = Data[jj] ^ SIGNBIT32;
	jj += inc;
      }
    }
    else { /* unsigned 64-bit ints i.e. method == SORT_U64 */
      jj = addr + msw;
      for (i=0; i<n; i++) {
	data[i] = Data[jj];
	jj += inc;
      }
    }

    method = SORT_UINT;
  }
  else if (inc > 1) {
    j = addr;
    for (i=0; i<n; i++) {
      data[i] = Data[j];
      j += inc;
    }
  }
  else {
    data = &Data[addr];
  }

  xorit = (method == SORT_INT);

  ALLOC(sort_array, n);

  if (xorit) {
    for (i=0; i<n; i++) {
      int idx = index[i] - index_adj;
      sort_array[idx] = ((Uint64)(data[idx] ^ SIGNBIT32) << 32 | i);
    }
  }
  else {
    for (i=0; i<n; i++) {
      int idx = index[i] - index_adj;
      sort_array[idx] = ((Uint64)data[idx] << 32 | i);
    }
  }

  if (alloc_data) FREE(data);

  kwiksort_u64_index(sort_array, 0, n-1, index, -index_adj, 0);

  FREE(sort_array);

 finish:

  *retc = rc;
}
