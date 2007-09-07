
/* odbi_direct.c */

#include "odb.h"
#define ODBI_DIRECT 1
#include "odbi.h"
#include "pcma_extern.h"

#include "cdrhook.h"

#include "odbi_struct.h"

#include "vparam.h"

#define QDB q->db

/* Local subroutines */

PRIVATE void print_data_and_srcpath(FILE *fp,
				    const char *dbname)
{  
  char *fmt = "ODB_%sPATH%s%s";
  char *env = NULL;
  int slen = strlen(fmt) + 4 + strlen(dbname) + 1; /* 4 for max("DATA","SRC") */
  char *s;
  DRHOOK_START(print_data_and_srcpath);
  ALLOC(s, slen);
  sprintf(s,fmt,"DATA","_",dbname);
  env = getenv(s);
  if (!env) {
    sprintf(s,fmt,"DATA","","");
    env = getenv(s);
  }
  if (env) fprintf(fp,"datapath=%s\n",env);
  sprintf(s,fmt,"SRC","_",dbname);
  env = getenv(s);
  if (!env) {
    sprintf(s,fmt,"SRC","","");
    env = getenv(s);
  }
  if (env) fprintf(fp,"srcpath=%s\n",env);
  FREE(s);
  DRHOOK_END(0);
}


PRIVATE void print_consider_tables(FILE *fp,
				   const char *dbname)
{
  char *fmt = "ODB_CONSIDER_TABLES%s%s";
  char *env = NULL;
  int slen = strlen(fmt) + 1 + strlen(dbname) + 1;
  char *s;
  DRHOOK_START(print_consider_tables);
  ALLOC(s, slen);
  sprintf(s,fmt,"_",dbname);
  env = getenv(s);
  if (!env) {
    sprintf(s,fmt,"","");
    env = getenv(s);
  }
  if (env) fprintf(fp,"consider_tables=%s\n",env);
  FREE(s);
  DRHOOK_END(0);
}


PRIVATE void print_permanent_poolmask(FILE *fp,
				      const char *dbname)
{
  char *fmt = "ODB_PERMANENT_POOLMASK%s%s";
  char *env = NULL;
  int slen = strlen(fmt) + 1 + strlen(dbname) + 1;
  char *s;
  DRHOOK_START(print_permanent_poolmask);
  ALLOC(s, slen);
  sprintf(s,fmt,"_",dbname);
  env = getenv(s);
  if (!env) {
    sprintf(s,fmt,"","");
    env = getenv(s);
  }
  if (env) fprintf(fp,"permanent_poolmask=%s\n",env);
  FREE(s);
  DRHOOK_END(0);
}


PRIVATE void print_setvars(FILE *fp,
			   const char *dbname,
			   const char *viewname)
{
  if (fp && dbname) { /* Print values of the SET-variables */
    int it = viewname ? 1 : 0; /* A "feature" from OpenMP-port ;-( */
    int nsetvar = ODB_get_vars(dbname, viewname, it, 0, NULL);
#if 0
    {
      fprintf(stderr,
	      "print_setvars: dbname='%s', viewname='%s', it=%d : nsetvar=%d\n",
	      dbname ? dbname : NIL,
	      viewname ? viewname : NIL,
	      it, nsetvar);
    }
#endif
    if (nsetvar > 0) {
      int rc, j;
      ODB_Setvar *setvar = NULL;
      ALLOC(setvar, nsetvar);
      rc = ODB_get_vars(dbname, viewname, it, nsetvar, setvar);
      for (j=0; j<rc; j++) {
	char *s = setvar[j].symbol;
	if (s && *s == '$') s++;
	if (s) {
	  fprintf(fp,"set_%s=%.15g\n",s,setvar[j].value);
	  FREE(setvar[j].symbol);
	}
      } /* for (j=0; j<nsetvar; j++) */
      FREE(setvar);
    } /* if (nsetvar > 0) */
  }
}


/* Maximum name length (can be *INCREASED* via ODBI_maxnamelen(newlength)) */
PRIVATE int max_name_len = 64;

int ODBI_maxnamelen(int new_len)
{
  int old_len = max_name_len;
  DRHOOK_START(ODBI_maxnamelen);
  if (new_len >= max_name_len) max_name_len = new_len;
  DRHOOK_END(0);
  return old_len;
}

/* Max int */
#define ODBI_MAX_INT 2147483647

/* For db->poolstat[] */
#define ODBI_POOL_UNLOADED   0
#define ODBI_POOL_LOADED     1
#define ODBI_POOL_RELEASED   2


void ODBI_print_db_metadata(FILE *fp,
			    void *vdb,
			    int complete_info)
{
  ODBI_db_t *db = vdb;
  DRHOOK_START(ODBI_print_db_metadata);

  if (db) { /* Database metadata */
    if (!fp) fp = db->fp;
    fprintf(fp,"ODBI\n");
    fprintf(fp,"database=%s\n",db->name);
    fprintf(fp,"open_mode=%s\n",db->mode);
    fprintf(fp,"number_of_pools=%d\n",db->npools);
    fprintf(fp,"io_method=%d\n",db->io_method);
    print_data_and_srcpath(fp, db->name);
    print_consider_tables(fp, db->name);
    print_permanent_poolmask(fp, db->name);
    if (complete_info) { /* behind a flag, since we don't always need this */
      int jt, jcol;
      fprintf(fp,"number_of_tables=%d\n",db->ntables);
      for (jt=0; jt<db->ntables; jt++) {
	fprintf(fp,"table_%d=%s\n",jt+1,db->tables[jt]);
      }
      for (jt=0; jt<db->ntables; jt++) {
	ODBI_query_t *tq = ODBI_prepare(db,db->tables[jt],NULL);
	ODBI_print_query_metadata(fp,tq);
      }
      print_setvars(fp, db->name, NULL);
    }
  } /* if (db) */
  DRHOOK_END(0);
}


void ODBI_print_query_metadata(FILE *fp,
			       void *vq)
{
  ODBI_query_t *q = vq;
  DRHOOK_START(ODBI_print_metadata);

  if (q) { /* Query metadata */
    int jcol;
    if (!fp) fp = QDB->fp;
    fprintf(fp,"%s=%s\n",
	    /* (q->is_table && is_a_query == 2) ? "table" : "query", q->name); [fix this] */
	    (q->is_table) ? "table" : "query", q->name);
    fprintf(fp,"number_of_columns=%d\n",q->ncols_fixed);

    for (jcol=0; jcol<q->ncols_fixed; jcol++) {
      unsigned int dtnum = ODBI_coltypenum(q,jcol+1);
      const char *coltype = ODBI_coltype(q,jcol+1);
      const char *colname = ODBI_colname(q,jcol+1);
      fprintf(fp,"column_%d=/%s/%s/%u/\n",
	      jcol+1,coltype,colname,dtnum);
    } /* for (jcol=0; jcol<q->ncols_fixed; jcol++) */

    if (q->is_table && /* complete_info && */
	q->ncols_all > q->ncols_fixed) { 
      int jextra = 0;
      fprintf(fp,"number_of_extra_columns=%d\n",q->ncols_all-q->ncols_fixed);
      /* Print excess columns (valid for tables only) */
      for (jcol=q->ncols_fixed; jcol<q->ncols_all; jcol++) {
	unsigned int dtnum = ODBI_coltypenum(q,jcol+1);
	const char *coltype = ODBI_coltype(q,jcol+1);
	const char *colname = ODBI_colname(q,jcol+1);
	fprintf(fp,"extra_column_%d=/%s/%s/%u/\n",
		++jextra,coltype,colname,dtnum);
      } /* for (jcol=0; jcol<q->ncols_fixed; jcol++) */
    }
    if (!q->is_table /* && complete_info */) {
      print_setvars(fp, QDB->name, q->name);
    }
  } /* if (q) */

  DRHOOK_END(0);
}


void *ODBI_connect(const char *dbname,
		   const char *params,
		   ...)
{
  FILE *fp = NULL;
  ODBI_db_t *db = NULL;
  DRHOOK_START(ODBI_connect);

  if (dbname) {
    int npools = 0;
    const char *mode = "READONLY";

    CALLOC(db,1);
    db->cli = NULL; /* this is *not* for client/server-model */

    if (params) { /* Not implemented yet */
      va_list ap;
      va_start(ap, params);
#if 0
      fprintf(stderr,"direct: params='%s'\n",params);
#endif
      {
	char *s, *fmt;
	int fmtlen = STRLEN(params) + 1;
	ALLOC(fmt,fmtlen);
	s = fmt;
	while (*params) {
	  if (!isspace(*params)) *s++ = *params;
	  params++;
	}
	*s = '\0';
	Vparam(db, 0, fmt, ap);
	FREE(fmt);
      }
      va_end(ap);
    }
    fp = db->fp;

    db->fp_opened_here = 0;
    if (!fp) {
      db->fp = fopen("/dev/null","w");
      if (db->fp) db->fp_opened_here = 1;
      else db->fp = stdout;
    }
    db->name = STRDUP(dbname);
    db->mode = STRDUP(mode);

    f_odb_open_(dbname, mode, &npools, &db->handle
		/* Hidden arguments */
		, strlen(dbname), strlen(mode)
		);

    f_odb_io_method_(&db->handle, &db->io_method);

    db->npools = npools;
    CALLOC(db->poolstat, 1+npools); /* Implies ODBI_POOL_UNLOADED; 
				       The "1+" is just to allow direct accessing with poolno=[1..npools] */
    db->nquery = 0;
    db->query = NULL;
    db->swapbytes = 0;
    db->ntables = 0;
    db->tables = NULL;

    {
      char *token = NULL;
      char *saved = NULL;
      int maxcols = ODB_maxcols();
      int jt, len;
      len = max_name_len * maxcols;
      
      ALLOC(saved, len * maxcols + 1);
      f_odb_get_tablenames_(&db->handle, saved, &db->ntables
			    /* Hidden arguments */
			    , len
			    );
      
      CALLOC(db->tables, db->ntables + 1);
      
      token = strtok(saved,"/");
      jt = 0;
      while (token) {
	db->tables[jt++] = STRDUP(token);
	token = strtok(NULL,"/");
      }
      FREE(saved);
    }

  } /* if (dbname) */

  DRHOOK_END(0);
  return db;
}


void *ODBI_prepare(void *vdb,
		   const char *viewname,
		   const char *query_string)
{
  ODBI_db_t *db = vdb;
  ODBI_query_t *q = NULL;
  DRHOOK_START(ODBI_prepare);
  if (db) {
    db->nquery++;
    REALLOC(db->query, db->nquery);
    q = &db->query[db->nquery-1];
    q->name = STRDUP(viewname);
    q->is_table = (*q->name == '@') ? 1 : 0;
    q->query_string = NULL;
    if (!q->is_table && query_string) q->query_string = STRDUP(query_string);
    q->fpcache = NULL; /* for now */
    q->a = NULL;
    q->poolno = 0;
    q->nrows = 0;
    q->ncols = 0;
    q->ncols_fixed = 0;
    q->ncols_all = 0;
    q->start_row = 1;
    q->maxrows = ODBI_MAX_INT;
    q->ntot = 0;
    q->nra = 0;
    q->row_offset = 0;
    q->string_count = 0;
    QDB = db;
    f_odb_addview_(&QDB->handle, q->name, &q->vhandle
		   /* Hidden arguments */
		   , strlen(q->name)
		   );
    {
      char *token = NULL;
      char *saved = NULL;
      int jcol, len;
      int extname;
      int ncols = ODB_maxcols(); /* Quite big ? */

      len = max_name_len * ncols + 1;
      ALLOC(saved, len);

      extname = 0;
      f_odb_get_colnames_(&QDB->handle, q->name, saved, &extname, &q->ncols_fixed
			  /* Hidden arguments */
			  , strlen(q->name), len
			  );

      if (q->is_table) {
	extname = 1;
	f_odb_get_colnames_(&QDB->handle, q->name, saved, &extname, &q->ncols_all
			    /* Hidden arguments */
			    , strlen(q->name), len
			    );
      }
      else {
	q->ncols_all = q->ncols_fixed;
      }

      CALLOC(q->cols, q->ncols_all + 1);

      token = strtok(saved,"/");
      jcol = 0;
      while (token) {
	q->cols[jcol].name = STRDUP(token);
	jcol++;
	token = strtok(NULL,"/");
      }

      f_odb_get_typenames_(&QDB->handle, q->name, saved, &extname, &q->ncols_all
			  /* Hidden arguments */
			  , strlen(q->name), len
			   );

      token = strtok(saved,"/");
      jcol = 0;
      while (token) {
	q->cols[jcol].type = STRDUP(token);
	q->cols[jcol].dtnum = get_dtnum(token);
	jcol++;
	token = strtok(NULL,"/");
      }

      FREE(saved);
    }

  }
  /*  finish: */
  DRHOOK_END(0);
  return q;
}


int ODBI_execute(void *vq)
{
  ODBI_query_t *q = vq;
  int rc = 0;
  DRHOOK_START(ODBI_execute);
  if (q) {
#if 0
    fprintf(stderr,"ODBI_execute(%s):start\n", q->name);
#endif
    do {
      int iret = 0;
      (void) ODBI_finish(q);

      if (q->poolno <= QDB->npools && 
	  QDB->poolstat[q->poolno] == ODBI_POOL_UNLOADED) {

	f_odb_select_(&QDB->handle, q->name, 
		      &q->nrows, &q->ncols, &q->nra, &q->poolno,
		      &rc
		      /* Hidden arguments */
		      , strlen(q->name)
		      );

	QDB->poolstat[q->poolno] = ODBI_POOL_LOADED;

	if (q->fpcache) {
	  fprintf(q->fpcache,"%d %d\n",q->poolno,q->nrows);
	}

#if 0
	  fprintf(stderr,"Changing[#%d]> row_offset=%d, start_row=%d, ntot=%d, nrows=%d\n",
		  q->poolno, q->row_offset, q->start_row, q->ntot, q->nrows);
#endif
	if (q->nrows > 0 && 
	    q->ntot + 1        <= q->start_row &&
	    q->ntot + q->nrows >= q->start_row) {
	  int n = q->nra * (1 + q->ncols);
	  ALLOC(q->a, n);
	  f_odb_get_(&QDB->handle, q->name, q->a, 
		     &q->nrows, &q->ncols, &q->nra, &q->poolno, 
		     &iret
		     /* Hidden arguments */
		     , strlen(q->name)
		     );
	  q->row_offset = q->start_row - q->ntot - 1;
	}
	else {
	  q->row_offset = q->nrows;
	  rc = 0;
	} /* if (q->nrows > 0 ...) else ... */
	q->ntot += q->nrows;
#if 0
	  fprintf(stderr,"Changing[#%d]< row_offset=%d, start_row=%d, ntot=%d, nrows=%d\n",
		  q->poolno, q->row_offset, q->start_row, q->ntot, q->nrows);
#endif

	f_odb_cancel_(&QDB->handle, q->name, &q->poolno, 
		      &iret
		      /* Hidden arguments */
		      , strlen(q->name)
		      );

	f_odb_release_(&QDB->handle, &q->poolno, &iret);
	QDB->poolstat[q->poolno] = ODBI_POOL_RELEASED;
      } /* if (q->poolno <= QDB->npools && ...) */
    } while (rc == 0 && q->poolno < QDB->npools);

#if 0
    {
      fprintf(stderr,"ODBI_execute(%s) : rc=%d ; nrows=%d, ncols=%d, nra=%d, poolno=%d, row_offset=%d, ntot=%d\n",
	      q->name, rc, q->nrows, q->ncols, q->nra, q->poolno, q->row_offset, q->ntot);
    }
#endif
  }
  DRHOOK_END(rc);
  return rc;
}


int ODBI_fetchrow_array(void *vq,
			int *nrows,
			int *ncols,
			double d[],
			int nd)
{
  ODBI_query_t *q = vq;
  int rc = 0;
  DRHOOK_START(ODBI_fetchrow_array);
  if (nrows) *nrows = 0;
  if (ncols) *ncols = 0;
  if (q && d) {
    if (q->row_offset == q->nrows) {
      int rc_exec = ODBI_execute(q);
      if (rc_exec < 0) {
	rc = rc_exec;
	goto finish;
      }
    }

    if (q->a) {
      int maxrows   = nd/q->ncols;
      int row_chunk = MIN(maxrows, q->nrows - q->row_offset);
      row_chunk = MIN(row_chunk, q->maxrows);
      f_odb_copydata_(d, &row_chunk, &q->row_offset, 
		      q->a, &q->nrows, &q->ncols, &q->nra,
		      &QDB->swapbytes,
		      &rc);
#if 0
      {
	fprintf(stderr,
		"ODBI_fetchrow_array@f_odb_copydata_[1]> rc=%d, row_chunk=%d, maxrows=%d, nrows=%d, row_offset=%d\n",
		rc, row_chunk, maxrows, q->nrows, q->row_offset);
      }
#endif
      rc *= q->ncols;
      q->row_offset += row_chunk;
      q->start_row += row_chunk;
      q->maxrows -= row_chunk;
      if (nrows) *nrows = row_chunk;
      if (ncols) *ncols = q->ncols;
#if 0
      {
	fprintf(stderr,
		"ODBI_fetchrow_array@f_odb_copydata_[2]< rc=%d, row_chunk=%d, maxrows=%d, nrows=%d, row_offset=%d\n",
		rc, row_chunk, maxrows, q->nrows, q->row_offset);
      }
#endif
    }
  }
 finish:
  DRHOOK_END(nrows ? *nrows : 0);
  return rc;
}


int ODBI_finish(void *vq)
{
  ODBI_query_t *q = vq;
  int rc = 0;
  DRHOOK_START(ODBI_finish);
  if (q) {
    FREE(q->a);
    if (q->poolno >= 1 && q->poolno <= QDB->npools) {
#if 0
      {
	fprintf(stderr,
		"ODBI_finish(%s at pool#%d) ; nrows=%d, ncols=%d, nra=%d, row_offset=%d, ntot=%d\n",
		q->name, q->poolno, q->nrows, q->ncols, q->nra, q->row_offset, q->ntot);
      }
#endif
      if (QDB->poolstat[q->poolno] == ODBI_POOL_LOADED) {
	/* To circumvent a bug in ODB ; the bug naturally to be fixed soon ! */
	f_odb_release_(&QDB->handle, &q->poolno, &rc);
      }
    }
    if (q->poolno <= QDB->npools) q->poolno++;
    q->nrows = 0;
    q->ncols = 0;
    q->nra = 0;
    q->row_offset = 0;
  }
  DRHOOK_END(0);
  return rc;
}


int ODBI_disconnect(void *vdb)
{
  ODBI_db_t *db = vdb;
  int rc = 0;
  DRHOOK_START(ODBI_disconnect);
  if (db) {
    int j;
    const int save = 0;
    f_odb_close_(&db->handle, &save, &rc);
    FREE(db->name);
    FREE(db->mode);
    for (j=0; j<db->nquery; j++) {
      ODBI_query_t *q = &db->query[j];
      (void) ODBI_finish(q);
      FREE(q->name);
      FREE(q->query_string);
      if (q->cols) {
	int jcol;
	for (jcol=0; jcol<q->ncols_all; jcol++) {
	  FREE(q->cols[jcol].name);
	  FREE(q->cols[jcol].type);
	}
	FREE(q->cols);
      }
    }
    FREE(db->query);
    FREE(db->poolstat);
    if (db->fp_opened_here) fclose(db->fp);
    FREE(db);
  }
  DRHOOK_END(0);
  return rc;
}


double ODBI_bind_param(void *vq, 
		       const char *param_name, 
		       double new_value)
{
  ODBI_query_t *q = vq;
  double old_value = 0;
  DRHOOK_START(ODBI_bind_param);
  if (param_name && q && q->name) {
    f_odb_setval_(&QDB->handle, q->name, param_name, 
		  &new_value, &old_value
		  /* Hidden arguments */
		  , strlen(q->name), strlen(param_name)
		  );
    if (*param_name == '$') param_name++;
    fprintf(QDB->fp,"set_%s=%.15g\n",param_name,new_value);
  }
  DRHOOK_END(0);
  return old_value;
}


void ODBI_limits(void *vq,
		 int *start_row,
		 int *maxrows,
		 int *bufsize)
{
  ODBI_query_t *q = vq;
  DRHOOK_START(ODBI_limits);
  if (q) {
    if (start_row) {
      if (*start_row <= 0) *start_row = 1;
      q->start_row = *start_row;
      fprintf(QDB->fp,"start_row=%d\n",q->start_row);
    }
    if (maxrows) {
      if (*maxrows < 0) *maxrows = ODBI_MAX_INT;
      q->maxrows = *maxrows;
      fprintf(QDB->fp,"maxrows=%d\n",q->maxrows);
    }
    if (bufsize) {
      if (*bufsize < q->ncols_fixed) *bufsize = q->ncols_fixed;
      (*bufsize)++; /* Accomodate one slot for binary data */
      fprintf(QDB->fp,"buffer_size=%d\n",*bufsize);
    }
  }
  DRHOOK_END(0);
}
			  
#include "odbi_shared.c"
