#ifndef _ALLOC_H_
#define _ALLOC_H_

#include <stdio.h>
#include <sys/types.h>
#include <string.h>
#ifdef USE_MALLOC_H
#include <malloc.h>
#endif
#include <stdlib.h>
#include <signal.h>

#include "privpub.h"

#undef MIN
#define MIN(a,b) ( (a) < (b) ? (a) :  (b) )

#undef MAX
#define MAX(a,b) ( (a) > (b) ? (a) :  (b) )

#undef ABS
#define ABS(x)   ( (x) >= 0  ? (x) : -(x) )

#undef RNDUP
#define RNDUP(i,n) (( ( (i) + (n) - 1 ) / (n) ) * (n))

extern int ODB_std_mem_alloc(int onoff);
extern void *ODB_reserve_zeromem(int size_elem, int num_elem, const char *var, const char *file, int linenum);
extern void *ODB_reserve_mem(int size_elem, int num_elem, const char *var, const char *file, int linenum);
extern void *ODB_re_alloc(void *p, int size_elem, int num_elem, const char *var, const char *file, int linenum);
extern void  ODB_release_mem(void *x, const char *var, const char *file, int linenum);
extern char *ODB_strdup_mem(const char *s, const char *var, const char *file, int linenum);
extern int ODB_freeptr_trace(FILE *fp, const char *routine, const char *file, int line, int onoff);

extern void
codb_strblank_(char *c,
	       /* Hidden arguments */
	       int len_c);
extern void
codb_zerofill_(void *c, const int *nbytes);

/* Some common file I/O utilities */

int file_exist_(const char *s);
int rename_file_(const char *in, const char *out);
int remove_file_(const char *filename);

#if STD_MEM_ALLOC == 1

/* Memory allocation via standard route (not necessarely the default; pls. check config/Makefiles) */

#define ALLOC_ABORT(x, bytes, via) { \
  fprintf(stderr,"***Error: Unable to allocate %d bytes via '%s' for %s at %s:%d\n", \
                  bytes, via, #x, __FILE__, __LINE__); \
  raise(SIGABRT); \
}

#define CALLOC(x,size) { \
  int _nelem_x = MAX(1,(size)); \
  x = calloc(_nelem_x, sizeof(*(x))); \
  if (!x) ALLOC_ABORT(x, _nelem_x * sizeof(*(x)), "calloc()"); }

#define  ALLOC(x,size) { \
  int _nelem_x = MAX(1,(size)); \
  x = malloc(_nelem_x * sizeof(*(x))); \
  if (!x) ALLOC_ABORT(x, _nelem_x * sizeof(*(x)), "malloc()"); }

#define REALLOC(x,size) { \
  int _nelem_x = MAX(1,(size)); \
  x = realloc(x, _nelem_x * sizeof(*(x))); \
  if (!x) ALLOC_ABORT(x, _nelem_x * sizeof(*(x)), "realloc()"); }

#define FREE(x) \
  if (x) { free(x); (x) = NULL; }

#define FREEPTR_TRACE(fp, routine, onoff) 0

#define STRDUP(s) strdup(s ? s : "")

#else

/* Use memory allocation via wrapper library for better control of memory leaks when needed */

#define CALLOC(x,size) \
  x = ODB_reserve_zeromem(sizeof(*(x)), (size), #x, __FILE__, __LINE__)

#define  ALLOC(x,size) \
  x = ODB_reserve_mem(sizeof(*(x)), (size), #x, __FILE__, __LINE__)

#define REALLOC(x,size) \
  x = ODB_re_alloc(x, sizeof(*(x)), (size), #x, __FILE__, __LINE__)

#define FREE(x) \
  if (x) { ODB_release_mem(x, #x, __FILE__, __LINE__); (x) = NULL; }

#define FREEPTR_TRACE(fp, routine, onoff) \
  ODB_freeptr_trace(fp, #routine, __FILE__, __LINE__, onoff)

#define STRDUP(s) ODB_strdup_mem(s,  #s, __FILE__, __LINE__)

#endif

/* Fortran to C character string passing */

#define DECL_FTN_CHAR(x)  char *p_##x = NULL

#define ALLOC_FTN_CHAR(x) { \
  int _plen = x##_len; /* try not to alter the value of x##_len */ \
  /* skip leading blanks */ \
  while ((_plen > 0) && (*x != '\0') && (*x == ' ')) { x++; _plen--; } \
  ALLOC(p_##x, _plen + 1); \
  memcpy(p_##x, x, _plen); \
  p_##x[_plen] = '\0'; \
  /* strip trailing blanks */ \
  while (_plen > 0) { if (p_##x[_plen-1] == ' ' || p_##x[_plen-1] == '\0') _plen--; else break; } \
  p_##x[_plen] = '\0'; }

#define ALLOC_OUTPUT_FTN_CHAR(x) ALLOC(p_##x, x##_len + 1)

#define COPY_2_FTN_CHAR(x) { \
  int _plen = MIN(x##_len, strlen(p_##x)); \
  memset(x, ' ', x##_len); \
  memcpy(x, p_##x, _plen); }

#define FREE_FTN_CHAR(x)  FREE(p_##x)

#ifdef USE_CTRIM
/* Faster macros ; assume FTN input strings are char(0) terminated 
   Assume that -DUSE_CTRIM is used both in C and Fortran90 compilations */

#define ALLOC_FASTFTN_CHAR(x) { \
  int _plen = x##_len;  /* try not to alter the value of x##_len */ \
  p_##x = (char *)x; \
  if (_plen > 0 && p_##x[_plen-1] == '\0') _plen--; \
}

#define FREE_FASTFTN_CHAR(x)  /* do nothing */

#else

#define ALLOC_FASTFTN_CHAR(x) ALLOC_FTN_CHAR(x)
#define FREE_FASTFTN_CHAR(x)  FREE_FTN_CHAR(x)

#endif

#endif



