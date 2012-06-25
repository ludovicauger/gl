/* odbi_shared.c */

/* Intended to be include from odbi_direct.c or odbi_client.c */

#if defined(ODBI_DIRECT) || defined(ODBI_CLIENT)

const char *ODBI_colname(const void *vq, 
			 int jcol)
{
  const ODBI_query_t *q = vq;
  const char *colname = NULL;
  DRHOOK_START(ODBI_colname);
  if (q && q->cols && jcol >= 1 && jcol <= q->ncols_all) {
    colname = q->cols[--jcol].name;
  }
  DRHOOK_END(0);
  return colname;
}


const char *ODBI_colnickname(const void *vq, 
			 int jcol)
{
  const ODBI_query_t *q = vq;
  const char *colnickname = NULL;
  DRHOOK_START(ODBI_colnickname);
  if (q && q->cols && jcol >= 1 && jcol <= q->ncols_all) {
    colnickname = q->cols[--jcol].nickname;
  }
  DRHOOK_END(0);
  return colnickname;
}


const char *ODBI_coltype(const void *vq, 
			 int jcol)
{
  const ODBI_query_t *q = vq;
  const char *coltype = NULL;
  DRHOOK_START(ODBI_coltype);
  if (q && q->cols && jcol >= 1 && jcol <= q->ncols_all) {
    coltype = q->cols[--jcol].type;
  }
  DRHOOK_END(0);
  return coltype;
}


unsigned int ODBI_coltypenum(const void *vq, 
			     int jcol)
{
  const ODBI_query_t *q = vq;
  unsigned int coltypenum = 0;
  DRHOOK_START(ODBI_coltypenum);
  if (q && q->cols && jcol >= 1 && jcol <= q->ncols_all) {
    coltypenum = q->cols[--jcol].dtnum;
  }
  DRHOOK_END(0);
  return coltypenum;
}


int ODBI_ncols(const void *vq)
{
  const ODBI_query_t *q = vq;
  int ncols = 0; /* ODB_maxcols() ?? */
  DRHOOK_START(ODBI_ncols);
  if (q) {
    ncols = q->ncols_fixed;
  }
  DRHOOK_END(0);
  return ncols;
}


int ODBI_is_null(double d)
{
  int is_null;
  static int first_time = 1; /* not thread safe */
  static double nmdi = 0;
  static double rmdi = 0;
  DRHOOK_START(ODBI_is_null);
  if (first_time) {
    pcma_get_mdis_(&nmdi, &rmdi);
    first_time = 0;
  }
  is_null = ((d == rmdi) || (d == nmdi)) ? 1 : 0;
  DRHOOK_END(0);
  return is_null;
}


int ODBI_io_method(void *vdb)
{
  ODBI_db_t *db = vdb;
  int io_method = 0;
  DRHOOK_START(ODBI_io_method);
  if (db) {
    io_method = db->io_method;
  }
  DRHOOK_END(0);
  return io_method;
}


int ODBI_npools(void *vdb)
{
  ODBI_db_t *db = vdb;
  int npools = 0;
  DRHOOK_START(ODBI_npools);
  if (db) {
    npools = db->npools;
  }
  DRHOOK_END(0);
  return npools;
}


void ODBI_swapbytes(void *v,
		    int vlen,
		    int elemsize)
{
  DRHOOK_START(ODBI_swapbytes);
  if (v) {
    switch (elemsize) {
    case 2:
      swap2bytes_(v, &vlen);
      break;
    case 4:
      swap4bytes_(v, &vlen);
      break;
    case 8:
      swap8bytes_(v, &vlen);
      break;
    default: /* do nothing */
      break;
    } /* switch (elemsize) */
  }
  DRHOOK_END(0);
}


void ODBI_printcol(FILE *fp,
		   void *vq,
		   int jcol,
		   const double d,
		   const char *delim,
		   int print_nulls)
{
  ODBI_query_t *q = vq;
  DRHOOK_START(ODBI_printcol);
  if (q && q->cols && jcol >= 1 && jcol <= q->ncols_fixed) {
    /* More later */
    unsigned int dtnum = ODBI_coltypenum(q,jcol);
    if (!delim) delim = ",";
    fprintf(fp,"%s",delim);
    if (dtnum == DATATYPE_STRING) {
      int i;
      union {
	double d;
	char s[sizeof(double)+1];
      } u;
      u.d = d;
      for (i=0; i<sizeof(double); i++) {
	int c = u.s[i];
	if (!isprint(c)) u.s[i] = ' '; /* replace non-printables with spaces */
      }
      u.s[sizeof(double)] = '\0';
      fprintf(fp,"\"%s\"",u.s);
    }
    else {
      if (print_nulls && ODBI_is_null(d)) {
	fprintf(fp,"NULL");
      }
      else {
	if (dtnum == DATATYPE_YYYYMMDD) {
	  yyyymmdd x = d;
	  fprintf(fp,"%8.8d",x);
	}
	else if (dtnum == DATATYPE_HHMMSS) {
	  hhmmss x = d;
	  fprintf(fp,"%6.6d",x);
	}
	else {
	  fprintf(fp,"%.14g",d);
	}
      } /* if (print_nulls && ODBI_is_null(d)) */
    }
  }
  DRHOOK_END(0);
}
			  
#include <sys/time.h>

static 
double cs_walltime()
{
  static double time_init = 0;
  double time_in_secs;
  struct timeval tbuf;
  if (gettimeofday(&tbuf,NULL) == -1) perror("CS_WALLTIME");

  if (time_init == 0) time_init =
    (double) tbuf.tv_sec + (tbuf.tv_usec / 1000000.0);

  time_in_secs =
  (double) tbuf.tv_sec + (tbuf.tv_usec / 1000000.0) - time_init;

  return time_in_secs;
}


double ODBI_timer(const double *reftime)
{
  double delta = 0;
  DRHOOK_START(ODBI_timer);
  delta = cs_walltime();
  if (reftime) delta -= *reftime;
  DRHOOK_END(0);
  return delta;
}

/* The following will check [when implemented] the value of ODBI_errno */

void ODBI_perror(const char *s)
{
  /* To be implemented */
}


const char *ODBI_strerror(int errnum)
{
  return (const char *)NULL; /* To be implemented */
}


#else

/* A dummy, when compiled alone */

void dummy_ODBI_shared() { }

#endif
