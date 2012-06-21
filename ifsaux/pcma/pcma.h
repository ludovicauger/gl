#ifndef _PCMA_H_
#define _PCMA_H_

/* #define METHOD_3_NOT_DISABLED */

#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <unistd.h>
#include <errno.h>
#include <limits.h>
#include <math.h>

#include "pcma_extern.h"

#ifdef VPP

static const unsigned int pwr2[32+1] = 
{ 
           1U,            2U,            4U,            8U,
          16U,           32U,           64U,          128U,
         256U,          512U,         1024U,         2048U,
        4096U,         8192U,        16384U,        32768U,
       65536U,       131072U,       262144U,       524288U,
     1048576U,      2097152U,      4194304U,      8388608U,
    16777216U,     33554432U,     67108864U,    134217728U,
   268435456U,    536870912U,   1073741824U,   2147483648U,
  4294967296U
};

#define PWR2(shift) (pwr2[shift])
#else
#define PWR2(shift) (1<<(shift))
#endif

#define N32BITS 32

#define b2   2
#define b4   4
#define b8   8
#define b10 10
#define b16 16
#define b32 32

/* #define SEVENS  926365495U */

#define MAXSHIFT 16777216U
#define MINBLOCK     6144U
#define MAXBLOCK (MAXSHIFT-1U)

#define MINLEN ((int)((HDRLEN+1)*sizeof(unsigned int)))

#define ZERO  0

#define RMDI   -2147483647
#define NMDI    2147483647

#define RMDI_1 3252682751U
#define RMDI_2 4290772992U

#define NMDI_1 1105199103U
#define NMDI_2 4290772992U

#define MAX(a,b) ( ( (a) > (b) ) ? (a) :  (b) )
#define MIN(a,b) ( ( (a) < (b) ) ? (a) :  (b) )
#define ABS(x)   ( ( (x) >= 0  ) ? (x) : -(x) )

#define RNDUP(i,n) (( ( (i) + (n) - 1 ) / (n) ) * (n))

#ifdef CRAY
#define valloc malloc
#endif

#define  ALLOC(x,size)    \
 { int bytes = sizeof(*x) * (size); \
   bytes = MAX(bytes, 1); \
   x = valloc(bytes); \
   if (!x) { pcma_error("valloc()", bytes, #x, __FILE__, __LINE__, 1); } }
#define REALLOC(x,size)   \
 { int bytes = sizeof(*x) * (size); \
   x = realloc(x, sizeof(*x) * (size)); \
   if (!x) { pcma_error("realloc()", bytes, #x , __FILE__, __LINE__, 1); } }
#define FREE(x)           if (x) { free(x); (x) = NULL; }

#define STRDUP(s) strdup(s)

#define FCLOSE(fp)        if (fp) { fclose(fp); fp = NULL; }

#define strequ(s1,s2)   (strcmp(s1,s2) == 0)

extern int
pcma_1_driver(        FILE *fp_out,
	      const double  cma[],
                       int  lencma,
	           Packbuf *pbuf);

extern int
pcma_2_driver(        FILE *fp_out,
	      const double  cma[],
                       int  lencma,
	           Packbuf *pbuf);

extern int
pcma_3_driver(        FILE *fp_out,
	      const double  cma[],
                       int  lencma,
	           Packbuf *pbuf);

extern int
pcma_4_driver(        FILE *fp_out,
	      const double  cma[],
                       int  lencma,
	           Packbuf *pbuf);

extern int
pcma_5_driver(        FILE *fp_out,
	      const double  cma[],
                       int  lencma,
	           Packbuf *pbuf);

extern int
pcma_6_driver(        FILE *fp_out,
	      const double  cma[],
                       int  lencma,
	           Packbuf *pbuf);

extern int
pcma_7_driver(        FILE *fp_out,
	      const double  cma[],
                       int  lencma,
	           Packbuf *pbuf);

extern int
pcma_8_driver(        FILE *fp_out,
	      const double  cma[],
                       int  lencma,
	           Packbuf *pbuf);

extern int
pcma_9_driver(        FILE *fp_out,
	      const double  cma[],
                       int  lencma,
	           Packbuf *pbuf);

extern int
upcma_1_driver(const unsigned int  packed_data[],
	                      int  len_packed_data,	
	                      int  msgbytes,
                	     FILE *fp_out, 
	                   double  cma[], int lencma);

extern int
upcma_2_driver(const unsigned int  packed_data[],
	                      int  len_packed_data,	
	                      int  msgbytes,
                	     FILE *fp_out, 
	                   double  cma[], int lencma);

extern int
upcma_3_driver(const unsigned int  packed_data[],
   	                      int  len_packed_data,	
	                      int  msgbytes,
	                     FILE *fp_out, 
	                   double  cma[], int lencma);


extern int
upcma_4_driver(const unsigned int  packed_data[],
	                      int  len_packed_data,	
	                      int  msgbytes,
                	     FILE *fp_out, 
	                   double  cma[], int lencma);

extern int
upcma_5_driver(const unsigned int  packed_data[],
	                      int  len_packed_data,	
	                      int  msgbytes,
                	     FILE *fp_out, 
	                   double  cma[], int lencma);

extern int
upcma_6_driver(const unsigned int  packed_data[],
	                      int  len_packed_data,	
	                      int  msgbytes,
                	     FILE *fp_out, 
	                   double  cma[], int lencma);

extern int
upcma_7_driver(const unsigned int  packed_data[],
	                      int  len_packed_data,	
	                      int  msgbytes,
                	     FILE *fp_out, 
	                   double  cma[], int lencma);

extern int
upcma_8_driver(const unsigned int  packed_data[],
	                      int  len_packed_data,	
	                      int  msgbytes,
                	     FILE *fp_out, 
	                   double  cma[], int lencma);

extern int
upcma_9_driver(const unsigned int  packed_data[],
	                      int  len_packed_data,	
	                      int  msgbytes,
                	     FILE *fp_out, 
	                   double  cma[], int lencma);

/* Utilities */

extern void 
pcma_zero_uint(unsigned int u[], int n);

extern void 
pcma_copy_uint(unsigned int to[], const unsigned int from[], int n);

extern void 
pcma_copy_dbl(double to[], const double from[], int n);

extern unsigned int *
pcma_alloc(Packbuf *pbuf, int count);

extern int 
pcma_filesize(const char *path);

extern FILE *
pcma_prealloc(const char *filename,
	      int         prealloc,
	      int         extent,
	      int        *blksize,
	      int        *retcode);

#endif
