
/* util_numprod.c */

#include <stdio.h>
#include <string.h>
/* #include <malloc.h> */
#include <stdlib.h>

#include "alloc.h"

extern FILE *pbfp(integer4 khandle);

/* LITTLE endian support/fix on 6-Mar-2001/SS */
#ifdef LITTLE
#define len3oct(p) ( 256*(256*(integer4)*((p+2)) + (integer4)*((p+1)) ) + (integer4)*((p)) )
#else
#define len3oct(p) ( 256*(256*(integer4)*((p)) + (integer4)*((p+1)) ) + (integer4)*((p+2)) )
#endif

#define FORTRAN_CALL

#ifdef CRAY
#include <fortran.h>
#else
#define _fcd         char *
#define _fcdtocp(x)  x
#endif

#define COPY_TO(to,from_ftn,len) \
{ strncpy((to),_fcdtocp((from_ftn)),(len)); (to)[(len)] = '\0'; }

/* Not needed; We use -qextname while linking with Fortran (SS/23.07.2001)
#ifdef RS6K
#define util_numprod_       util_numprod
#define util_numprod_array_ util_numprod_array
#define util_prodlength_    util_prodlength
#define util_stat_          util_stat
#endif
*/

#ifdef CRAY
#define util_numprod_       UTIL_NUMPROD
#define util_numprod_array_ UTIL_NUMPROD_ARRAY
#define util_prodlength_    UTIL_PRODLENGTH
#define util_stat_          UTIL_STAT
#endif


FORTRAN_CALL
void util_numprod_(integer4 *khandle,       /* Already opened file handle */
		   _fcd prodname,       /* Product name, e.g. "BUFR", "GRIB" */
		   integer4 *kret           /* Return value: >= 0 means successful */
#ifndef CRAY
		  , int prodname_len
#endif
) 
{
#ifdef CRAY
  int prodname_len = _fcdlen(prodname);
#endif
  char *p_prodname = NULL;
  unsigned char *memfile = NULL;
  integer4 ifile_size;
  extern FORTRAN_CALL void util_stat_(integer4 *khandle, integer4 *ifile_size);
  FILE *fp = pbfp(*khandle);

  ALLOC(p_prodname, prodname_len+1);

  COPY_TO(p_prodname, prodname, prodname_len);

  rewind(fp);

  util_stat_(khandle, &ifile_size);

  ALLOC(memfile, ifile_size + 1);

  if (fread(memfile, sizeof(*memfile), ifile_size, fp) != ifile_size) {
    perror("UTIL_NUMPROD");
    *kret = -1;
  }
  else {
    int i, inc;
    int numprods = 0;
    unsigned char *p = NULL;
    unsigned char first = *p_prodname;

    memfile[ifile_size] = '\0';

    for (i=0; i<ifile_size; i += inc) {
      p = &memfile[i];
      inc = 1;
      if (*p == first) {
	void *v = p;
	if (strncmp(v,p_prodname,prodname_len) == 0) {
	  /* inc = prodname_len; */
	  inc = len3oct(p+prodname_len);
	  numprods++;
	}
      }
    }

    *kret = numprods;

    /*
    {
      char filename[80];
      FILE *fp;
      sprintf(filename,"numprod.%d.%d",getpid(),ifile_size);
      fp = fopen(filename,"w");
      fwrite(memfile, sizeof(*memfile), ifile_size, fp);
      fclose(fp);
    }
    */

  }

  rewind(fp);

  FREE(memfile);
  FREE(p_prodname);
}


FORTRAN_CALL
void util_numprod_array_(unsigned char *array,         /* Input array containing the product */
			 integer4 *array_len,     /* Length of the array in bytes */
			 _fcd prodname,       /* Product name, e.g. "BUFR", "GRIB" */
			 integer4 *kret           /* Return value: >= 0 means successful */
#ifndef CRAY
		  , int prodname_len
#endif
) 
{
#ifdef CRAY
  int prodname_len = _fcdlen(prodname);
#endif
  char *p_prodname = NULL;
  unsigned char *memfile = array;

  ALLOC(p_prodname, prodname_len+1);

  COPY_TO(p_prodname, prodname, prodname_len);

  {
    int i, inc;
    int maxlen = *array_len;
    int numprods = 0;
    unsigned char *p = NULL;
    unsigned char first = *p_prodname;

    for (i=0; i<maxlen; i += inc) {
      p = &memfile[i];
      inc = 1;
      if (*p == first) {
	void *v = p;
	if (strncmp(v,p_prodname,prodname_len) == 0) {
	  /* inc = prodname_len; */
	  inc = len3oct(p+prodname_len);
	  numprods++;
	}
      }
    }

    *kret = numprods;

  }

  FREE(p_prodname);
}

FORTRAN_CALL
void util_prodlength_(unsigned char *array,         /* Input array containing the product */
		      integer4 *array_len,     /* Length of the array in bytes */
		      _fcd prodname,       /* Product name, e.g. "BUFR", "GRIB" */
		      integer4 *len_vector,    /* Output array containing product lengths in bytes */
		      integer4 *len_vector_len,/* Number of entries in len_vector */
		      integer4 *kret           /* Return value: >= 0 means successful */
#ifndef CRAY
		   , int prodname_len
#endif
) 
{
#ifdef CRAY
  int prodname_len = _fcdlen(prodname);
#endif
  char *p_prodname = NULL;
  unsigned char *memfile = array;

  ALLOC(p_prodname, prodname_len+1);

  COPY_TO(p_prodname, prodname, prodname_len);

  {
    int i, inc;
    int maxlen = *array_len;
    int maxlen_vec = *len_vector_len;
    int numprods = 0;
    unsigned char *p = NULL;
    unsigned char first = *p_prodname;

    for (i=0; i<maxlen && numprods<maxlen_vec; i += inc) {
      p = &memfile[i];
      inc = 1;
      if (*p == first) {
	void *v = p;
	if (strncmp(v,p_prodname,prodname_len) == 0) {
	  /* inc = prodname_len; */
	  inc = len3oct(p+prodname_len);
	  len_vector[numprods] = inc;
	  numprods++;
	}
      }
    }

    *kret = numprods;

  }

  FREE(p_prodname);
}

