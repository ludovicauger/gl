#include "odb.h"

#include "drhook.h" /* from /ccvobs/ifsaux/include/drhook.h */

PRIVATE FILE *fpcached = NULL;
PRIVATE int fprtio = -1;
PRIVATE char *iobuf = NULL;
#define default_iobufsize  1048576
PRIVATE int iobufsize = default_iobufsize;

PUBLIC FILE *
ODB_getprt_FP()
{
  FILE *fp = (fprtio >= 0) ? CMA_get_fp(&fprtio) : NULL;
  DRHOOK_START(ODB_getprt_FP);
  fpcached = fp;
  DRHOOK_END(0);
  return fp;
}

PUBLIC void
codb_closeprt_(int *retcode)
{
  DRHOOK_START(codb_closeprt_);
  *retcode = 0;
  if (fprtio >= 0) {
    cma_close_(&fprtio, retcode);
    FREE(iobuf);
    fprtio = -1;
    fpcached = NULL;
  }
  DRHOOK_END(0);
}

PUBLIC void
codb_openprt_(const char *filename,
	      const int *append_mode,
	      int *retcode,
	      /* Hidden arguments */
	      int filename_len)
{
  int rc = 0;
  DRHOOK_START(codb_openprt_);
  codb_closeprt_(&rc);
  cma_open_(&fprtio, filename, (*append_mode) ? "a" : "w", &rc, filename_len, 1);
  if (rc == 1) {
    FILE *fp = ODB_getprt_FP();
    if (fp) {
      char *env = getenv("ODB_IO_BUFSIZE");
      if (env) iobufsize = atoi(env);
      if (iobufsize < default_iobufsize) iobufsize = default_iobufsize;
      FREE(iobuf);
      ALLOC(iobuf, iobufsize + 8);
      if (iobuf) setvbuf(fp, iobuf, _IOFBF, iobufsize);
    }
  }
  *retcode = rc;
  DRHOOK_END(0);
}


PUBLIC void
codb_lineprt_(const unsigned char *line,
	      int *retcode,
	      /* Hidden arguments */
	      int line_len)
{
  int rc = -1;
  DRHOOK_START(codb_lineprt_);
  if (fprtio >= 0) {
    cma_writeb_(&fprtio, line, &line_len, &rc);
  }
  *retcode = rc;
  DRHOOK_END(line_len);
}


/* -- 
   Much faster C-based formatting for use by 
   prtdata() in module/odbprint.F90 

   See also module/odbshared.F90 for "prt_t" format definitions
   -- */

#define DELIMPRT ((delim && delim_len > 0) ? delim : " ")

void
codb_fill_trueint_(const int *print_immediately,
		   const char *delim,
		   const char *fmt,
		   const int *i,
		   char *buf,
		   int *retcode
		   /* Hidden arguments (ignored) */
		   ,const int delim_len
		   ,const int fmt_len
		   ,const int buf_len)
{
  *retcode = 
    (*print_immediately && fpcached)
    ? fprintf(fpcached,fmt,DELIMPRT,buf_len,(long long int)*i)
    : sprintf(buf,fmt,DELIMPRT,buf_len,(long long int)*i);
}

void
codb_fill_truehex_(const int *print_immediately,
		   const char *delim,
		   const char *fmt,
		   const unsigned int *u,
		   char *buf,
		   int *retcode
		   /* Hidden arguments (ignored) */
		   ,const int delim_len
		   ,const int fmt_len
		   ,const int buf_len)
{
  *retcode = 
    (*print_immediately && fpcached)
    ? fprintf(fpcached,fmt,DELIMPRT,buf_len-10," ",(unsigned long long int)*u)
    : sprintf(buf,fmt,DELIMPRT,buf_len-10," ",(unsigned long long int)*u);
}

void
codb_fill_longlongint_(const int *print_immediately,
		       const char *delim,
		       const char *fmt,
		       const double *d,
		       char *buf,
		       int *retcode
		       /* Hidden arguments (ignored) */
		       ,const int delim_len
		       ,const int fmt_len
		       ,const int buf_len)
{
  *retcode = 
    (*print_immediately && fpcached)
    ? fprintf(fpcached,fmt,DELIMPRT,buf_len,(long long int)*d)
    : sprintf(buf,fmt,DELIMPRT,buf_len,(long long int)*d);
}

void
codb_fill_ulonglongint_(const int *print_immediately,
			const char *delim,
			const char *fmt,
			const double *d,
			char *buf,
			int *retcode
			/* Hidden arguments (ignored) */
			,const int delim_len
			,const int fmt_len
			,const int buf_len)
{
  *retcode = 
    (*print_immediately && fpcached)
    ? fprintf(fpcached,fmt,DELIMPRT,buf_len,(unsigned long long int)*d)
    : sprintf(buf,fmt,DELIMPRT,buf_len,(unsigned long long int)*d);
}

void
codb_fill_dble_(const int *print_immediately,
		const char *delim,
		const char *fmt,
		const double *d,
		char *buf,
		int *retcode
		/* Hidden arguments (ignored) */
		,const int delim_len
		,const int fmt_len
		,const int buf_len)
{
  *retcode = 
    (*print_immediately && fpcached)
    ? fprintf(fpcached,fmt,DELIMPRT,buf_len,*d)
    : sprintf(buf,fmt,DELIMPRT,buf_len,*d);
}

void
codb_fill_string_(const int *print_immediately,
		  const char *delim,
		  const char *fmt,
		  const double *d,
		  char *buf,
		  int *retcode
		  /* Hidden arguments (ignored) */
		  ,const int delim_len
		  ,const int fmt_len
		  ,const int buf_len)
{
  int j;
  char *c;
  union {
    char s[sizeof(double)+1];
    double d;
  } u;
  u.d = *d;
  c = u.s;
  for (j=0; j<sizeof(double); j++) {
    if (!isprint(*c)) *c = '?';
    c++;
  }
  *c = 0;
  *retcode = 
    (*print_immediately && fpcached)
    ? fprintf(fpcached,fmt,DELIMPRT,buf_len-10," ",u.s)
    : sprintf(buf,fmt,DELIMPRT,buf_len-10," ",u.s);
}

void
codb_fill_null_(const int *print_immediately,
		const char *delim,
		const int *len,
		char *buf,
		int *retcode
		/* Hidden arguments (ignored) */
		,const int delim_len
		,const int buf_len)
{
  int ilen = MAX(*len,buf_len);
  *retcode = 
    (*print_immediately && fpcached)
    ? fprintf(fpcached,"%s%*s",DELIMPRT,ilen,"NULL")
    : sprintf(buf,"%s%*s",DELIMPRT,ilen,"NULL");
}

void
codb_fill_unknown_(const int *print_immediately,
		   const char *delim,
		   const int *len,
		   char *buf,
		   int *retcode
		   /* Hidden arguments (ignored) */
		   ,const int delim_len
		   ,const int buf_len)
{
  int ilen = MAX(*len,buf_len);
  *retcode = 
    (*print_immediately && fpcached)
    ? fprintf(fpcached,"%s%*s",DELIMPRT,ilen,"<what>")
    : sprintf(buf,"%s%*s",DELIMPRT,ilen,"<what>");
}

void
codb_fill_bitfield_(const int *print_immediately,
		    const char *delim,
		    const int *len,
		    const unsigned int *u,
		    char *buf,
		    int *retcode
		    /* Hidden arguments (ignored) */
		    ,const int delim_len
		    ,const int buf_len)
{
  char s[MAXBITS+1]; /* MAXBITS == 32 from "odb.h" */
  char *c = s;
  unsigned int one = 1U << (MAXBITS - 1); /* 1 << 31 */
  int ilen = MAX(MAXBITS,buf_len);
  int j;
  for (j=0; j<MAXBITS; j++) {
    *c++ = (*u & one) ? '1' : '0';
    one >>= 1;
  }
  *c = 0;
  *retcode = 
    (*print_immediately && fpcached)
    ? fprintf(fpcached,"%s%*s",DELIMPRT,ilen,s)
    : sprintf(buf,"%s%*s",DELIMPRT,ilen,s);
}
