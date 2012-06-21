
/* codb.c: 

   Fortran callable C-interface layer to the ODB-software:

   Layers: (DDL = Data Definition Language)

   Fortran-Application
      --> Fortran modules (odb.F)
      (*)--> C-interface layer (codb.c)
	    --> Low level link between C-interface and DDL (odbpools.c)
               --> Automatically generated C-code(s) from DDL(s)

*/
       
#define ODB_POOLS 1

#include "odb.h"

#include "drhook.h" /* from /ccvobs/ifsaux/include/drhook.h */

#define IT (it-1)

#define POOLMASK_SET (p->pm && p->pm->poolmask[IT][0] == 1)

#define MATCHING \
  (p->inuse \
   && p->handle == Handle \
   && (AnyPool || Poolno == p->poolno) \
   && (!POOLMASK_SET || (p->pm && p->pm->poolmask[IT][p->poolno])) \
   )

void 
ODB_iolock(int onoff) {
  extern void iolockdb_(int *onoff); /* Fortran-routine */
  iolockdb_(&onoff);
}

void
codb_init_omp_locks_()
{
  /* Initializes all OMP-locks */
  static int first_time = 1;
  if (first_time) {
    coml_init_lock_(); /* master lock (i.e. M_LOCK in ifsaux/module/yomoml.F90) */
    /* specific locks */
    init_VAR_lock();         /* odb/lib/var.c      */
    init_HASHING_lock();     /* odb/lib/hashing.c  */
    init_FORFUNC_lock();     /* odb/lib/forfunc.c  */
    init_CMDBKEYS_lock();    /* odb/lib/cmdbkeys.c */
    init_CTX_lock();         /* odb/lib/ctx.c      */
    first_time = 0;
  }
}

extern void
codb_versions_(int *major, int *minor)
{  
  if (major) *major = VERSION_MAJOR;
  if (minor) *minor = VERSION_MINOR;
}

PUBLIC char *
odb_datetime_(int *date_out, int *time_out)
{
  int Date=0, Time=0;
  time_t tp;
  const int bufsize = 80;
  static char buf[80];
  
  time(&tp);
  strftime(buf, bufsize, "%Y%m%d %H%M%S", localtime(&tp));
  sscanf(buf,"%d %d", &Date, &Time);

  if (date_out) *date_out = Date;
  if (time_out) *time_out = Time;

  return buf;
}


PUBLIC void
codb_datetime_(int *date_out, int *time_out)
{
  (void) odb_datetime_(date_out, time_out);
}


PUBLIC void
codb_analysis_datetime_(int *date_out, int *time_out)
{
  int Date=19700101, Time=000000;
  char buf[80];
  char *env_date, *env_time;
  boolean valid_date = 0;
  
  env_date = getenv("ODB_ANALYSIS_DATE");
  if (env_date) Date = atoi(env_date);

  env_time = getenv("ODB_ANALYSIS_TIME");
  if (env_time) Time = atoi(env_time);

  if (!env_date && !env_time) {
    /* Last resort: Try from the BASETIME environment variable */
    char *basetime = getenv("BASETIME");
    int len = basetime ? strlen(basetime) : 0;
    if (len >= 10) { /* Some hope now ... */
      int d,t;
      int nel = sscanf(basetime, "%8d%2d", &d, &t);
      if (nel == 2) {
	Date = d; /* YYYYMMDD */
	Time = t * 10000; /* HH0000 */
      }
    }
  }
  
  sprintf(buf,"%8.8d %6.6d", &Date, &Time);

  if (date_out) *date_out = Date;
  if (time_out) *time_out = Time;

  valid_date = ODB_twindow(Date, Time,
			   Date, Time,
			   0, 0);

  if (!valid_date) {
    fprintf(stderr,
	    "*** Warning: Invalid analysis date=%8.8d and/or time=%6.6d\n",
	    Date, Time);
  }
}


PUBLIC int
ODB_min_alloc()
{
  static int min_alloc = 0;
  if (min_alloc == 0) {
    char *p = getenv("ODB_MIN_ALLOC");
    if (p) min_alloc = atoi(p);
    if (min_alloc < 1) min_alloc = MIN_ALLOC;
  }
  return min_alloc;
}


PUBLIC int
ODB_inc_alloc(int nalloc, int min_alloc)
{
  static int inc_alloc = 0;
  int rc = 0;
  if (inc_alloc == 0) {
    char *p = getenv("ODB_INC_ALLOC");
    if (p) inc_alloc = atoi(p);
    if (inc_alloc < 1) inc_alloc = INC_ALLOC;
  }
  if (nalloc > min_alloc) rc = inc_alloc;
  return rc;
}


PUBLIC int
ODB_error(const char *where,
	  int how_much,
	  const char *what,
	  const char *srcfile,
	  int srcline,
	  int perform_abort)
{
  int rc = errno;
  
  fprintf(stderr,
          "ODB_error: %s has failed to allocate %d bytes for '%s' (in \"%s\":%d)\n",
          where, how_much, what,
          srcfile, srcline);

  if (perform_abort) {
    char msg[] = "ODB_error: Aborting ...";
    codb_abort_func_(msg, strlen(msg));
    exit(rc);
  }

  return rc;
}


PUBLIC void
codb_write_metadata_(const int  *handle,
		     const int  *iounit,
		     const int  *npools,
		     const int   CreationDT[],
		     const int   AnalysisDT[],
		     const int  *major,
		     const int  *minor,
		     const int  *io_method,
		     int *retcode)
{
  int rc = 0;
  int Version_Major = (!major || *major <= 0) ? VERSION_MAJOR : *major;
  int Version_Minor = (!minor || *minor <= 0) ? VERSION_MINOR : *minor;
  int Handle = *handle;
  int Npools = *npools;
  int IO_method = *io_method;
  FILE *fp = CMA_get_fp(iounit);
  ODB_Pool *p;

  if (!fp) { rc = -1; goto finish; }

  FORPOOL {
    if (p->inuse && p->handle == Handle) {
      int Ntables = 0;
      int CrDate = CreationDT[0];
      int CrTime = CreationDT[1];
      int UDate, UTime;
      int AnDate = AnalysisDT[0];
      int AnTime = AnalysisDT[1];
      ODB_Funcs *pf;

      FORFUNC { if (pf->is_table) Ntables++; }

      codb_datetime_(&UDate, &UTime);

      fprintf(fp,"%d %d %d\n",Version_Major, Version_Minor, IO_method);
      fprintf(fp,"%8.8d %6.6d\n",CrDate, CrTime); /* Date created */
      fprintf(fp,"%8.8d %6.6d\n",UDate, UTime);   /* Date last updated */
      fprintf(fp,"%8.8d %6.6d\n",AnDate, AnTime); /* Analysis date */
      fprintf(fp,"%d\n",Npools);
      fprintf(fp,"%d\n",Ntables);

      rc = Ntables;

      break; /* The first occurence would do */
    }
  }

 finish:
  *retcode = rc;
}


PUBLIC void
codb_write_metadata2_(const int  *handle,
		      const int  *iounit,
		      const int  *npools,
		      const int  *ntables,
		      /* const int   fsize[], */ /* Npools x Ntables */
		      int *retcode)
{
  int rc = 0;
  int Handle = *handle;
  int Npools = *npools;
  /* int Ntables = *ntables; */
  FILE *fp = CMA_get_fp(iounit);
  ODB_Pool *p;

  if (!fp) { rc = -1; goto finish; }

  FORPOOL {
    if (p->inuse && p->handle == Handle) {
      ODB_Funcs *pf;
      int j, k = 0;

      FORFUNC {
	if (pf->is_table) {
	  char *name = pf->name;
	  k++;
	  /*
	  fprintf(fp, "%d %s %d", k, name, Npools);
	  for (j=0; j<Npools; j++) {
	    fprintf(fp, " %d",fsize[(k-1)*Npools + j]); 
	  }
	  fprintf(fp, "\n"); 
	  */
	  /* We don't care about file sizes anymore */
	  fprintf(fp, "%d %s -1\n", k, name);
	}
      }

      rc = k;

      FORFUNC {
	if (pf->is_table) {
	  int ncols = pf->ncols;
	  char *name = pf->name;
	  ODB_Tags *tags = pf->tags;
	  fprintf(fp, "%s %d\n", name, ncols);
	  for (k=0; k<ncols; k++) {
	    int i, nmem = tags[k].nmem;
	    if (nmem > 0) {
	      char *m = tags[k].memb[nmem-1];
	      if (strequ(m,UNUSED)) nmem--;
	    }
	    fprintf(fp,"  %s  %d\n", tags[k].name, nmem);
	    for (i=0; i<nmem; i++) fprintf(fp,"    %s\n",tags[k].memb[i]);
	  }
	}
      }

      break; /* The first occurence would do */
    }
  }

 finish:
  *retcode = rc;
}


PUBLIC void
codb_write_metadata3_(const int  *handle,
		      const int  *iounit,
		      int *retcode)
     /* Write SET-information */
{
  int rc = 0;
  int Handle = *handle;
  FILE *fp = CMA_get_fp(iounit);
  ODB_Pool *p;

  if (!fp) { rc = -1; goto finish; }

  FORPOOL {
    if (p->inuse && p->handle == Handle) {
      char *dbname = p->dbname;
      ODB_Setvar *setvar = NULL;
      int nsetvar = ODB_get_vars(dbname, NULL, 0, 0, NULL);
      fprintf(fp,"%d\n",nsetvar);
      if (nsetvar > 0) {
	ALLOC(setvar, nsetvar);
	rc = ODB_get_vars(dbname, NULL, 0, nsetvar, setvar);
	if (rc == nsetvar) {
	  int j;
	  for (j=0; j<nsetvar; j++) {
	    fprintf(fp,"%s %.15g\n",setvar[j].symbol,setvar[j].value);
	    FREE(setvar[j].symbol);
	  }
	}
	else {
	  rc = -2; 
	}
	FREE(setvar);
	if (rc < 0) goto finish; 
      }

      break; /* The first occurence would do */
    }
  }

 finish:
  *retcode = rc;
}


PUBLIC void
codb_read_metadata_(const int  *handle,
		    const int  *iounit,
		    int  *npools,
		    int   CreationDT[],
		    int   AnalysisDT[],
		    int  *major,
		    int  *minor,
		    int  *io_method,
		    int  *retcode)
{
  int rc = 0;
  /* int Handle = *handle; */
  int Version_Major, Def_Version_Major = VERSION_MAJOR;
  int Version_Minor, Def_Version_Minor = VERSION_MINOR;
  int IO_method = 1;
  int Npools = 0;
  int Ntables = 0;
  int CrDate, CrTime;
  int UDate, UTime;
  int AnDate, AnTime;
  int nel;
  char line[256];
  FILE *fp = CMA_get_fp(iounit);

  if (!fp) { rc = -1; goto finish; }

  if (fgets(line, sizeof(line), fp)) {
    nel = sscanf(line,"%d %d %d",&Version_Major, &Version_Minor, &IO_method);
    if (nel >= 3) { /* since-25r4 */
      *io_method = IO_method;
    }
    else {
      *io_method = 1; /* the only I/O-method prior to 25r4 */
    }
  }
  else { rc = -2; goto finish; }

  if (Version_Major != Def_Version_Major ||
      Version_Minor != Def_Version_Minor) {
    fprintf(stderr,
	    "***Warning: Recovering the software version mismatch: Expected CY%dR%d, found=CY%dR%d\n",
	    Def_Version_Major, Def_Version_Minor,
	    Version_Major, Version_Minor);
  }
  fscanf(fp,"%d %d\n",&CrDate, &CrTime); /* Date created */
  fscanf(fp,"%d %d\n",&UDate, &UTime);   /* Date last updated/accessed */
  fscanf(fp,"%d %d\n",&AnDate, &AnTime); /* Analysis date */
  fscanf(fp,"%d\n",&Npools);
  fscanf(fp,"%d\n",&Ntables);

  CreationDT[0] = CrDate;
  CreationDT[1] = CrTime;
  AnalysisDT[0] = AnDate;
  AnalysisDT[1] = AnTime;

  if (major) *major = Version_Major;
  if (minor) *minor = Version_Minor;

  *npools = Npools;
  rc = Ntables;

 finish:
  *retcode = rc;
}


PUBLIC void
codb_read_metadata2_(const int  *handle,
		     const int  *iounit,
		     const int  *npools,
		     const int  *ntables,
		     /*      int   fsize[], *//* Npools x Ntables */
		     int *retcode)
{
  int rc = 0;
  int Handle = *handle;
  int Npools = *npools;
  /* int Ntables = *ntables; */
  FILE *fp = CMA_get_fp(iounit);
  ODB_Pool *p;

  if (!fp) { rc = -1; goto finish; }

  FORPOOL {
    if (p->inuse && p->handle == Handle) {
      ODB_Funcs *pf;
      char tname[MAXVARLEN+1];
      int j, k = 0;

      FORFUNC {
	if (pf->is_table) {
	  char *name = pf->name;
	  int kchk, npchk;
	  k++;
	  fscanf(fp, "%d %s %d", &kchk, tname, &npchk);
	  if (kchk != k || !strequ(tname,name)) {
	    /* Error */
	    rc = -2;
	    goto finish;
	  }
	  /*
	  for (j=0; j<Npools; j++) {
	    fscanf(fp, "%d",&fsize[(k-1)*Npools + j]); 
	  }
	  */
	}
      }

      rc = k;

      break; /* The first occurence would do */
    }
  }

 finish:
  *retcode = rc;
}


PUBLIC void
codb_envtransf_(const char *in,
		      char *out,
		       int *retcode,
		/* Hidden arguments */
		      int  in_len,
		const int  out_len)
{
  int rc = 0;
  DECL_FTN_CHAR(in);
  DECL_FTN_CHAR(out);

  if (out_len > 0) {
    extern char *IOresolve_env(const char *str); /* from libioassign.a */
    char *s;
    ALLOC_FTN_CHAR(in);
    ALLOC_OUTPUT_FTN_CHAR(out);

    s = IOresolve_env(p_in);
    if (!s) s = STRDUP(p_in);

    rc = strlen(s);
    rc = MIN(rc, out_len);
    strncpy(p_out, s, rc);
    p_out[rc] = '\0';
    FREE(s);

    COPY_2_FTN_CHAR(out);
    FREE_FTN_CHAR(out);
    FREE_FTN_CHAR(in);
  }

  *retcode = rc;
}


PUBLIC void
codb_pc_filter_(const char *in,
		char *out,
		const int *procid,
		int *retcode,
		/* Hidden arguments */
		int in_len,
		const int out_len)
{
  int rc = 0;

  if (out_len > 0) {
    char *s;
    DECL_FTN_CHAR(in);
    DECL_FTN_CHAR(out);

    ALLOC_FTN_CHAR(in);
    ALLOC_OUTPUT_FTN_CHAR(out);

    if (strchr(p_in,'%')) {
      rc = in_len + 50;
      ALLOC(s,rc);
      sprintf(s,p_in,*procid);
    }
    else {
      s = STRDUP(p_in);
    }

    rc = strlen(s);
    rc = MIN(rc, out_len);
    strncpy(p_out, s, rc);
    p_out[rc] = '\0';
    FREE(s);

    COPY_2_FTN_CHAR(out);
    FREE_FTN_CHAR(out);
    FREE_FTN_CHAR(in);
  }

  *retcode = rc;
}


PUBLIC void
codb_consider_table_(const int *handle,
		     const char *tblname, /* Must begin with '@' in front of */
		     int *option_code,
		     int *retcode,
		     /* Hidden arguments */
		     int tblname_len)
{
  int rc = -1;
  int Handle = *handle;
  int Opcode = *option_code; /* -1=get info, 1/0=set consider/not_consider'ness */
  DECL_FTN_CHAR(tblname);

  ALLOC_FTN_CHAR(tblname);

  if (IS_TABLE(p_tblname) && (Opcode == -1 || Opcode == 0 || Opcode == 1)) {
    boolean all_done = 0;
    int Poolno = -1;
    boolean AnyPool = (Poolno == -1);
    int it = get_thread_id_();
    ODB_Pool *p;
    const int off = 0;
    int oldvalue;

    /* switch off poolmasking temporarely */
    codb_toggle_poolmask_(&Handle, &off, &oldvalue);

    FORPOOL {
      if (MATCHING) {
	ODB_Funcs *pf = get_forfunc(p->handle, p->poolno, it, p_tblname, 1);

	if (pf && pf->is_table && strequ(pf->name, p_tblname)) {
	  rc = pf->is_considered; /* get existing value for rc */
	  if (Opcode == -1) { /* get info */
	    all_done = 1;
	  }
	  else if (Opcode == 0 || Opcode == 1) { /* set value */
	    pf->is_considered = Opcode; /* Update */
	  }
	} /* if (pf && pf->is_table && strequ(pf->name, p_tblname)) */

	if (all_done) break; /* FORPOOL */
      } /* if (MATCHING) */
    } /* FORPOOL */

    /* reset poolmasking status to whatever it was before */
    codb_toggle_poolmask_(&Handle, &oldvalue, NULL);

  } /* if (IS_TABLE(p_tblname) && (Opcode == ... */

  FREE_FTN_CHAR(tblname);
  *retcode = rc;
}


PUBLIC void 
codb_create_pool_(const int  *handle,
		  const char *dbname,
		  const int  *poolno,
		  const int  *is_new,
		  int *retcode,
		  /* Hidden arguments */
		  int dbname_len)
{
  int rc = 0;
  int Handle = *handle;
  int Poolno = *poolno;
  int Is_new = *is_new;
  DECL_FTN_CHAR(dbname);

  ALLOC_FTN_CHAR(dbname);

  if (Poolno > 0) { 
    ODB_Pool *pool = ODB_create_pool(Handle, p_dbname, Poolno, Is_new);
    if (!pool) { 
      rc = -Poolno; 
      goto finish; 
    }
    rc = Poolno;
  }

 finish:
  FREE_FTN_CHAR(dbname);

  *retcode = rc;
}


PUBLIC void
codb_close_(const int *handle,
	    const int *save,
	          int *retcode)
{
  int rc = 0;
  int nbytes = 0;
  int Handle = *handle;
  int Save = *save;
  char *dbname = NULL;
  ODB_Pool *p;
  int trace_on = 0;

  trace_on = FREEPTR_TRACE(stdout, codb_close_, 1); /* PTR-trace ON, if ODB_MEMORY_FREEPTR_TRACE=1 */

  FORPOOL {
    if (p->inuse && p->handle == Handle) {
      ODB_Funcs *pf;

      if (Save) {
	rc = p->store(p);
	if (rc < 0) goto finish;
	nbytes += rc;
      }

      FORFUNC { /* correct coding (as of 9-Jan-2004/SS) */
	pf->swapout(pf->data);
	/* if (trace_on) */ FREE(pf->data);
      }

#ifdef WRONG_CODING
      FORFUNC { /* it is wrong to release tags, 
		   since they maybe needed upon re-opening of the same database */
	ODB_Tags *tags = pf->tags;
	int ntag = *pf->ntag;

	pf->swapout(pf->data);
	/* if (trace_on) */ FREE(pf->data);

	if (ntag > 0 && pf->is_table) { 
	  /* Do only once per TABLE, since they may have a no. of pools */
	  int j;
	  for (j=0; j<ntag; j++) {
	    int nmem = tags[j].nmem;
	    if (nmem > 0) {
	      int k;
	      for (k=0; k<nmem; k++) {
		FREE(tags[j].memb[k]);
	      }
	      FREE(tags[j].memb);
	      tags[j].nmem = 0;
	    }
	    FREE(tags[j].name);
	  } /* for (j=0; j<ntag; j++) */
	  FREE(tags);
	}
	pf->tags = NULL;
       *pf->ntag = 0;
      } /* FORFUNC */
#endif /* WRONG_CODING */

      /* Remove the funcs-chain */
      {
	ODB_Funcs **chain;
	int j, nchain = 0;

	for (pf = p->funcs; pf; pf = pf->next) {
	  nullify_forfunc(p->handle, p->poolno, pf->it, pf->name);
	  nchain++;
	} /* for (pf = p->funcs; pf; pf = pf->next) */

	ALLOC(chain, nchain);
	j = 0;
	for (pf = p->funcs; pf; pf = pf->next) {
	  chain[j++] = pf;
	} /* for (pf = p->funcs; pf; pf = pf->next) */
	
	for (j=0; j<nchain; j++) {
	  FREE(chain[j]->name);
	  FREE(chain[j]);
	} /* for (j=0; j<nchain; j++) */

	FREE(chain);
	p->funcs = NULL;
      }

      if (!dbname) dbname = STRDUP(p->dbname);

      FREE(p->dbname);
      FREE(p->srcpath);

      p->inuse = 0;
    }
  }

  trace_on = FREEPTR_TRACE(stdout, codb_close_, 0); /* PTR-trace OFF */

  if (dbname) {
    /* Unlink from dynamic views */
    rc = ODB_undo_dynlink(dbname, 1);
    if (rc < 0) goto finish;

    /* Unlink from DBase itself */
    rc = ODB_undo_dynlink(dbname, 0);
    if (rc < 0) goto finish;

    FREE(dbname);
  }

 finish:
  *retcode = (rc < 0) ? rc : nbytes;
}


PUBLIC void
codb_swapout_(const int  *handle,
	      const int  *poolno,
	      const char *dataname,
	      const int  *save,
	      int  *retcode,
	      /* Hidden arguments */
	      int dataname_len)
{
  int rc = 0;
  int nbytes = 0;
  int Handle = *handle;
  int Poolno = *poolno;
  boolean AnyPool = (Poolno == -1);
  boolean Save = *save;
  ODB_Pool *p;
  int it = get_thread_id_();
  DECL_FTN_CHAR(dataname);

  ALLOC_FASTFTN_CHAR(dataname);

  Save &= IS_TABLE(p_dataname);

  FORPOOL {
    if (MATCHING) { 
      ODB_Funcs *pf = get_forfunc(p->handle, p->poolno, it, p_dataname, 1);
      
      if (pf) {
	void *data = pf->data;
	  
	if (Save) {
	  rc = pf->store(data);
	  if (rc < 0) goto finish;
	  nbytes += rc;
	}
	
	pf->swapout(pf->data); /* Swap out */
      } /* if (pf) */
    }
  }

 finish:  
  FREE_FASTFTN_CHAR(dataname);

  *retcode = (rc < 0) ? rc : nbytes;
}


PUBLIC void
codb_remove_(const int  *handle,
	     const int  *poolno,
	     const char *dataname,
	     int  *retcode,
	     /* Hidden arguments */
	     int dataname_len)
{
  int rc = 0;
  int nbytes = 0;
  int Handle = *handle;
  int Poolno = *poolno;
  boolean AnyPool = (Poolno == -1);
  ODB_Pool *p;
  int it = get_thread_id_();
  DECL_FTN_CHAR(dataname);

  ALLOC_FASTFTN_CHAR(dataname);

  if (!IS_TABLE(p_dataname)) goto finish;

  FORPOOL {
    if (MATCHING) { 
      ODB_Funcs *pf = get_forfunc(p->handle, p->poolno, it, p_dataname, 1);
      
      if (pf) {
	void *data = pf->data;
	rc = pf->remove(data);  /* Remove data table and fill it with an empty dataset */
	if (rc < 0) goto finish;
	nbytes += rc;
      } /* if (pf) */
    }
  }

 finish:  
  FREE_FASTFTN_CHAR(dataname);

  *retcode = (rc < 0) ? rc : nbytes;
}


PUBLIC void
codb_store_(const int *handle,
	    const int *poolno,
	    int *retcode)
{
  int rc = 0;
  int nbytes = 0;
  int Handle = *handle;
  int Poolno = *poolno;
  boolean AnyPool = (Poolno == -1);
  ODB_Pool *p;
  int it = get_thread_id_();

  FORPOOL {
    if (MATCHING) {
      rc = p->store(p);
      if (rc < 0) goto finish;
      nbytes += rc;
    }
  }

 finish:
  *retcode = (rc < 0) ? rc : nbytes;
}
	
  
PUBLIC void
codb_load_(const int *handle,
	   const int *poolno,
	   int *retcode)
{
  int rc = 0;
  int nbytes = 0;
  int Handle = *handle;
  int Poolno = *poolno;
  boolean AnyPool = (Poolno == -1);
  ODB_Pool *p;
  int it = get_thread_id_();

  FORPOOL {
    if (MATCHING) {
      rc = p->load(p);
      if (rc < 0) goto finish;
      nbytes += rc;
    }
  }

 finish:
  *retcode = (rc < 0) ? rc : nbytes;
}
	
  

PUBLIC void
codb_select_(const int *handle,
             const int *poolno,
	     const char *dataname,
	     int *nrows,
	     int *ncols,
	     int *retcode,
	     /* Hidden arguments */
	     int dataname_len)
{
  int rc = 0;
  int Handle = *handle;
  int Nrows = 0;
  int Ncols = 0;
  int Poolno = *poolno;
  boolean AnyPool = (Poolno == -1);
  ODB_Pool *p;
  int it = get_thread_id_();
  DECL_FTN_CHAR(dataname);
  DRHOOK_START(codb_select_);

  ALLOC_FASTFTN_CHAR(dataname);

  FORPOOL {
    if (MATCHING) {
      ODB_Funcs *pf = get_forfunc(p->handle, p->poolno, it, p_dataname, 1);

      if(pf) {
	void *data = pf->data;
	int nc;
	
	pf->dim(data, NULL, &nc, NULL, -1);
	rc = pf->select(data, NULL, -1, NULL);
	
	if (rc < 0) goto finish;
	
	Nrows += rc;
	Ncols  = nc;
      } /* if (pf) */
    } /* if (MATCHING) */
  }

 finish:

  if (rc >=0 && Ncols == 0) { 
    /* If no match so far, then must get the correct Ncols */
    const int some_pool = -1;
    int dummy;
    codb_getsize_(handle,
		  &some_pool,
		  p_dataname,
		  &dummy,
		  &Ncols,
		  &dummy,
		  /* Hidden arguments */
#ifdef USE_CTRIM
		  strlen(p_dataname)+1
#else
		  strlen(p_dataname)
#endif
		  );
  }

  FREE_FASTFTN_CHAR(dataname);

  *nrows = Nrows;
  *ncols = Ncols;

  *retcode = (rc >= 0) ? Nrows : rc;
  DRHOOK_END(Nrows);
}


void
codb_mp_select_(const int *handle,
		const int *poolno,
		const char *dataname,
		int nrows[],
		int *ncols,
		int *retcode,
		const char *pevar,
		const int *npes,
		const int *replicate_PE,
		/* Hidden arguments */
		int dataname_len,
		int pevar_len)
{
  int rc = 0;
  int Handle = *handle;
  int Nrows = 0;
  int Ncols = 0;
  int PE, Npes;
  int Poolno = *poolno;
  boolean is_table = 0;
  boolean AnyPool = (Poolno == -1);
  double oldvalue = 0;
  char *dbname = NULL;
  ODB_PE_Info PEinfo;
  ODB_Pool *p;
  int it = get_thread_id_();
  DECL_FTN_CHAR(dataname);
  DECL_FTN_CHAR(pevar);
  DRHOOK_START(codb_mp_select_);

  ALLOC_FASTFTN_CHAR(dataname);
  ALLOC_FASTFTN_CHAR(pevar);

  Npes = *npes;
  for (PE=1; PE<=Npes; PE++) nrows[PE-1] = 0;

  is_table = IS_TABLE(p_dataname);

  dbname = NULL;
  PEinfo.npes = Npes;
  ALLOC(PEinfo.nrowvec, PEinfo.npes);
  for (PE=1; PE<=Npes; PE++) PEinfo.nrowvec[PE-1] = 0;
  PEinfo.varname = p_pevar;
  PEinfo.varname_len = strlen(p_pevar);
  PEinfo.addr = NULL;
  PEinfo.replicate_PE = *replicate_PE;

  FORPOOL {
    if (MATCHING) {
      ODB_Funcs *pf = get_forfunc(p->handle, p->poolno, it, p_dataname, 1);
	
      if (pf) {
	void *data = pf->data;
	int nc;
	
	dbname = STRDUP(p->dbname);
	PEinfo.addr = ODB_alter_var(dbname, p_pevar, 
				    is_table ? NULL : p_dataname,
				    it,
				    NULL, &oldvalue);

	rc = pf->select(data, &PEinfo, -1, NULL);

	if (rc < 0) goto finish;
	
	Nrows += rc;
	
	pf->dim(data, NULL, &nc, NULL, -1);
	Ncols = nc;

	if (PEinfo.addr) {
	  (void) ODB_alter_var(dbname, p_pevar, 
			       is_table ? NULL : p_dataname,
			       it,
			       &oldvalue, NULL);
	}
      } /* if (pf) */
    } /* if (MATCHING) */
  } /* FORPOOL */
    
 finish:
  if (rc >= 0) {
    Npes = PEinfo.npes;
    for (PE=1; PE<=Npes; PE++) nrows[PE-1] = PEinfo.nrowvec[PE-1];
    FREE(PEinfo.nrowvec);
    FREE(dbname);
  }
  else {
    nrows[0] = Nrows;
  }

  if (rc >=0 && Ncols == 0) { 
    /* If no match so far, then must get the correct Ncols */
    const int some_pool = -1;
    int dummy;
    codb_getsize_(handle,
		  &some_pool,
		  p_dataname,
		  &dummy,
		  &Ncols,
		  &dummy,
		  /* Hidden arguments */
#ifdef USE_CTRIM
		  strlen(p_dataname)+1
#else
		  strlen(p_dataname)
#endif
		  );
  }

  *ncols = Ncols;

  FREE_FASTFTN_CHAR(dataname);
  FREE_FASTFTN_CHAR(pevar);
    
  *retcode = (rc >= 0) ? Nrows : rc;
  DRHOOK_END(Nrows);
}


PUBLIC void
codb_get_npes_(const int *handle,
	       const int *poolno,
	       const char *dataname,
	       int *replicate_PE,
	       int *retcode,
	       /* Hidden arguments */
	       int dataname_len)
{
  int rc = 0;
  int Handle = *handle;
  int Poolno = *poolno;
  int Npes = 0;
  int Replicate_PE = 0;
  boolean AnyPool = (Poolno == -1);
  ODB_Pool *p;
  int it = get_thread_id_();
  DECL_FTN_CHAR(dataname);

  ALLOC_FASTFTN_CHAR(dataname);

  FORPOOL {
    if (MATCHING) {
      ODB_Funcs *pf = get_forfunc(p->handle, p->poolno, it, p_dataname, 1);

      if (pf) {
	void *data = pf->data;
	ODB_PE_Info *PEinfo = pf->peinfo(data);
	if (PEinfo) {
	  Npes = MAX(Npes, PEinfo->npes);
	  Replicate_PE = PEinfo->replicate_PE;
	}
      } /* if (pf) */
    } /* MATCHING */
  } /* FORPOOL */

 finish:
  FREE_FASTFTN_CHAR(dataname);

  *replicate_PE = Replicate_PE;

  *retcode = (rc >= 0) ? Npes : rc;
}


PUBLIC void
codb_get_rowvec_(const int *handle,
		 const int *poolno,
		 const char *dataname,
		 int  nrows[],
		 const int *npes,
		 int *retcode,
		 /* Hidden arguments */
		 int dataname_len)
{
  int rc = 0;
  int Handle = *handle;
  int Poolno = *poolno;
  int Npes = *npes;
  int PE;
  boolean AnyPool = (Poolno == -1);
  ODB_Pool *p;
  int it = get_thread_id_();
  DECL_FTN_CHAR(dataname);

  ALLOC_FASTFTN_CHAR(dataname);

  for (PE=1; PE<=Npes; PE++) nrows[PE-1] = 0;

  FORPOOL {
    if (MATCHING) {
      ODB_Funcs *pf = get_forfunc(p->handle, p->poolno, it, p_dataname, 1);

      if (pf) {
	void *data = pf->data;
	ODB_PE_Info *PEinfo = pf->peinfo(data);
	if (PEinfo) {
	  if (PEinfo->npes > 0 && PEinfo->nrowvec) {
	    Npes = MIN(*npes, PEinfo->npes);
	    for (PE=1; PE<=Npes; PE++) {
	      nrows[PE-1] += PEinfo->nrowvec[PE-1];
	    }
	  }
	} /* if (PEinfo) */
      } /* if (pf) */
    } /* MATCHING */
  } /* FORPOOL */

 finish:
  FREE_FASTFTN_CHAR(dataname);

  *retcode = (rc >= 0) ? *npes : rc;
}


PUBLIC void
codb_cancel_(const int *handle,
             const int *poolno,
	     const char *dataname,
	     int *retcode,
	     /* Hidden arguments */
	     int dataname_len)
{
  int rc = 0;
  int Handle = *handle;
  int Poolno = *poolno;
  boolean AnyPool = (Poolno == -1);
  ODB_Pool *p;
  int it = get_thread_id_();
  DECL_FTN_CHAR(dataname);

  ALLOC_FASTFTN_CHAR(dataname);

  FORPOOL {
    if (MATCHING) {
      ODB_Funcs *pf = get_forfunc(p->handle, p->poolno, it, p_dataname, 1);

      if (pf) {
	void *data = pf->data;
	pf->cancel(data);
      } /* if (pf) */
    } /* if (MATCHING) */
  } /* FORPOOL */

 finish:
  FREE_FASTFTN_CHAR(dataname);

  *retcode = rc;
}


PUBLIC void
codb_getindex_(const int *handle,
	       const int  *poolno,
	       const char *viewname,
	       const char *tablename,
	       const int *idxlen,
	       int idx[],
	       int *retcode,
	       /* Hidden arguments */
	       int viewname_len,
	       int tablename_len)
{
  int rc = 0;
  int Handle = *handle;
  int Poolno = *poolno;
  boolean AnyPool = (Poolno == -1); /* Actually works only for one pool at a time */
  ODB_Pool *p;
  int it = get_thread_id_();
  DECL_FTN_CHAR(viewname);
  DECL_FTN_CHAR(tablename);

  ALLOC_FASTFTN_CHAR(viewname);
  ALLOC_FASTFTN_CHAR(tablename);

  FORPOOL {
    if (MATCHING) {
      ODB_Funcs *pf = get_forfunc(p->handle, p->poolno, it, p_viewname, 1);

      if (pf) {
	void *data = pf->data;
	int *this_idx = pf->getindex(data, p_tablename, &rc);
	if (rc <= *idxlen && this_idx) {
	  int i;
	  for (i=0; i<rc; i++) {
	    idx[i] = this_idx[i];
	  }
	}
	else if (!this_idx) {
	  rc = -2; /* No index vector was not found */
	  goto finish;
	}
	else {
	  rc = -1; /* Not enough space left for outgoing index-vector */
	  goto finish;
	}
	break;  /* for now (... since works only for one pool at a time) */
      } /* if (pf) */
    } /* if (MATCHING) */
  } /* FORPOOL */

 finish:
  FREE_FASTFTN_CHAR(viewname);
  FREE_FASTFTN_CHAR(tablename);

  *retcode = rc;
}

/* 
   A very dangerous routine: 
   == With the following routine you can easily destroy/crash
   your database handling software 

 */

PUBLIC void
codb_putindex_(const int *handle,
	       const int  *poolno,
	       const char *viewname,
	       const char *tablename,
	       const int *idxlen,
	       const int idx[],
	       int *retcode,
	       /* Hidden arguments */
	       int viewname_len,
	       int tablename_len)
{
  int rc = 0;
  int Handle = *handle;
  int Poolno = *poolno;
  boolean AnyPool = (Poolno == -1); /* Actually works only for one pool at a time */
  ODB_Pool *p;
  int it = get_thread_id_();
  DECL_FTN_CHAR(viewname);
  DECL_FTN_CHAR(tablename);

  ALLOC_FASTFTN_CHAR(viewname);
  ALLOC_FASTFTN_CHAR(tablename);

  FORPOOL {
    if (MATCHING) {
      ODB_Funcs *pf = get_forfunc(p->handle, p->poolno, it, p_viewname, 1);

      if (pf) {
	if (*idxlen > 0) {
	  void *data = pf->data;
	  rc = pf->putindex(data, p_tablename, *idxlen, (int *)idx, 0);
	  break; /* for now (... since works only for one pool at a time) */
	}
      } /* if (pf) */
    } /* if (MATCHING) */
  } /* FORPOOL */

 finish:
  FREE_FASTFTN_CHAR(viewname);
  FREE_FASTFTN_CHAR(tablename);

  *retcode = rc;
}

/* Put & Get functions */

#undef INT_VERSION
#undef REAL_VERSION

#define INT_VERSION 4
#include "codb.h"
#undef INT_VERSION

#define REAL_VERSION 8
#include "codb.h"
#undef REAL_VERSION


PUBLIC void
codb_getsize_(const int *handle,
              const int *poolno,
	      const char *dataname,
	      int *nrows,
	      int *ncols,
	      int *retcode,
	      /* Hidden arguments */
	      int dataname_len)
{
  static int recur = 0; /* Not thread-safe */
  int rc = 0;
  int Handle = *handle;
  int Poolno = *poolno;
  boolean AnyPool = (Poolno == -1);
  ODB_Pool *p;
  int it = get_thread_id_();
  int Nrows = 0;
  int Ncols = 0;
  DECL_FTN_CHAR(dataname);

  ALLOC_FASTFTN_CHAR(dataname);

  FORPOOL {
    if (MATCHING) {
      ODB_Funcs *pf = get_forfunc(p->handle, p->poolno, it, p_dataname, 1);

      if (pf) {
	void *data = pf->data;
	int nr, nc;
	
	pf->dim(data, &nr, &nc, NULL, -1);
	
	Nrows += nr;
	Ncols  = nc;
      } /* if (pf) */
    } /* if (MATCHING) */
  } /* FORPOOL */

 finish:

  if (rc >=0 && Ncols == 0 && ncols && recur == 0) { 
    /* If no match so far, then must get the correct Ncols at least */
    const int off = 0;
    int oldvalue;
    const int some_pool = -1;
    int dummy;

    /* switch off poolmasking temporarely */
    codb_toggle_poolmask_(&Handle, &off, &oldvalue);

    recur++; /* Increase recursion level to prevent infinite call-nesting */
    codb_getsize_(handle,
		  &some_pool,
		  p_dataname,
		  &dummy,
		  &Ncols,
		  &dummy,
		  /* Hidden arguments */
#ifdef USE_CTRIM
		  strlen(p_dataname)+1
#else
		  strlen(p_dataname)
#endif
		  );
    recur--;

    /* reset poolmasking status to whatever it was before */
    codb_toggle_poolmask_(&Handle, &oldvalue, NULL);
  }

  FREE_FASTFTN_CHAR(dataname);

  *nrows = Nrows;
  *ncols = Ncols;

  *retcode = Nrows;
}


PRIVATE char *
map2ftntype(const char *s, boolean *is_flp, int *maxbits)
{
  char *p = NULL;
  char *cmp;
  boolean Flpnt = 0;
  int Maxbits = 0;

  ALLOC(cmp,strlen(s) + 3);
  sprintf(cmp,"/%s/",s);

  if (strstr("/int/uint/integer4/pk1int/pk2int/pk3int/pk5int/pk9int/",cmp)) {
    p = STRDUP("INTEGER(4)");
    Flpnt = 0;
    Maxbits = 32;
  }
  else if (strstr("/pk255int/linkoffset_t/linklen_t/",cmp)) {
    p = STRDUP("INTEGER(4)");
    Flpnt = 0;
    Maxbits = 32;
  }
  else if (strstr("/double/real8/pk2real/pk3real/pk5real/pk9real/real/pk255real/",cmp)) {
    p = STRDUP("REAL(8)");
    Flpnt = 1;
    Maxbits = 64;
  }
  else if (strstr("/string/",cmp)) {
    p = STRDUP("REAL(8)");
    Flpnt = 1;
    Maxbits = 64;
  }
  else if (strstr("/pk11real/pk12real/pk13real/pk14real/pk15real/pk16real/pk17real/pk18real/pk19real/",cmp)) {
    p = STRDUP("REAL(8)");
    Flpnt = 1;
    Maxbits = 64;
  }
  else if (strstr("/pk21real/pk22real/pk23real/pk24real/pk25real/pk26real/pk27real/pk28real/pk29real/",cmp)) {
    p = STRDUP("REAL(8)");
    Flpnt = 1;
    Maxbits = 64;
  }
  else if (strstr("/Bitfield/hex4/yyyymmdd/hhmmss/integer/bufr/grib/",cmp)) {
    p = STRDUP("INTEGER(4)");
    Flpnt = 0;
    Maxbits = 32;
  }
  else if (strstr("/integer2/short/ushort/",cmp)) {
    p = STRDUP("INTEGER(2)");
    Flpnt = 0;
    Maxbits = 32;
  }
  else if (strstr("/byte/integer1/uchar/char/boolean/",cmp)) {
    p = STRDUP("INTEGER(1)");
    Flpnt = 0;
    Maxbits = 32;
  }
  else if (strstr("/float/real4/",cmp)) {
    p = STRDUP("REAL(4)");
    Flpnt = 1;
    Maxbits = 32;
  }
  else {
    ALLOC(p, 20);
    strcpy(p,"UNKNOWN");
    Flpnt = 0;
    Maxbits = 0;
  }

  FREE(cmp);

  if (is_flp)   *is_flp  = Flpnt;
  if (maxbits)  *maxbits = Maxbits;

  return p;
}


PRIVATE char *
parse_name(int what, const char *in, boolean *is_flp, int *maxbits)
{
  char *s = STRDUP(in);
  char *pstart = s;
  char *x = NULL;
  char *ftntype = NULL;
  boolean found = 0;

  if (what == 1 || what == 11) { /* get datatype or ftntype */
    char *pend = pstart;

    while (*pend) {
      if (*pend == ':') {
	*pend = '\0';
	break;
      }
      pend++;
    } /* while (*pend) */

    found = 1;

    if (what == 11) { /* Map type to FORTRAN-type */
      pstart = ftntype = map2ftntype(pstart, is_flp, maxbits);
    }
  }
  else if (what == 2) { /* get varname */
    char *pend = strchr(pstart, ':');
    if (pend) {
      pstart = ++pend;
      found = 1;
    } /* if (pend) */
  }
  else if (what == 3 || what == 33) { /* get tablename */
    char *pend = strchr(pstart, '@');
    if (pend) {
      pstart = pend;
      found = 1;
    } /* if (pend) */
  }

  x = (found) ? STRDUP(pstart) : STRDUP(in);

  FREE(s);
  FREE(ftntype);

  return x;
}


PUBLIC void 
codb_getnames_(const int *handle,
	       const char *dataname,
	       const int *what, /* 1  = datatype, 
				   2  = varname, 
				   3  = tablename,
				   4  = viewname,
				   11 = ftntype */
	       char *output,    /* Output string: "/xxx/yyy/zzz/" */
	       int *retcode,    /* # of cols resolved */
	       /* Hidden arguments */
	       int dataname_len,
	       const int output_len)
{
  int rc = 0;
  int Handle = *handle;
  ODB_Pool *p;
  int What = *what;
  DECL_FTN_CHAR(dataname);
  DECL_FTN_CHAR(output);

  ALLOC_FASTFTN_CHAR(dataname);
  ALLOC_OUTPUT_FTN_CHAR(output);

  if (What == 3 && (*p_dataname != '*' && *p_dataname != '@')) {
    /* Get table names associated with this view */
    What = 33;
  }

  FORPOOL {
    if (p->inuse && p->handle == Handle) {
      ODB_Funcs *pf;

      if (What == 3 || What == 4) {
	/* Get all table or view names available in the DB */
	/* Tables always start with '@' */

	int len = 1;
	int kcols = 0;

	FORFUNC {
	  char *s = pf->name;
	  int lens = strlen(s);
	  if ((What == 3 &&  pf->is_table)||
	      (What == 4 && !pf->is_table && pf->it == 1)) {
	    len += lens + 1;
	    kcols++;
	  }
	} /* FORFUNC */

	if (output_len <= 0) {
	  rc = kcols;
	  goto finish;
	}

	if (output_len > len) {
	  strcpy(p_output, "/");
	  FORFUNC {
	    char *s = pf->name;
	    if ((What == 3 &&  pf->is_table)||
		(What == 4 && !pf->is_table && pf->it == 1)) {
	      strcat(p_output,s);
	      strcat(p_output,"/");
	    }
	  } /* FORFUNC */
	  rc = kcols;
	}
	else {
	  rc = output_len - len; /* This many chars too short */
	}

	goto finish;
      }
      else if (What == 33) {
	FORFUNC {
	  if (strequ(pf->name, p_dataname)) {
	    void *data = pf->data;
	    int k, ncols, len;
	    ODB_Tags *tags = pf->tags;
	    
	    pf->dim(data, NULL, &ncols, NULL, -1);

	    len = 1;
	    rc = 0;
	    init_alist(NULL);
	    for (k=0; k<ncols; k++) {
	      char *ptag = parse_name(What, tags[k].name, NULL, NULL);
	      if (!in_alist(ptag)) {
		int lens = strlen(ptag);
		len += lens + 1;
		add_alist(ptag);
		rc++;
	      }
	      FREE(ptag);
	    }
	    destroy_alist();
	    
	    if (output_len <= 0) {
	      goto finish;
	    }

	    if (output_len > len) {
	      strcpy(p_output, "/");
	      rc = 0;
	      init_alist(NULL);
	      for (k=0; k<ncols; k++) {
		char *ptag = parse_name(What, tags[k].name, NULL, NULL);
		if (!in_alist(ptag)) {
		  add_alist(ptag);
		  strcat(p_output,ptag);
		  strcat(p_output,"/");
		  rc++;
		}
		FREE(ptag);
	      }
	      destroy_alist();
	    }
	    else {
	      rc = output_len - len; /* This many chars too short */
	    }
	    
	    goto finish;
	  }
	} /* FORFUNC */
      } 
      else {
	FORFUNC {
	  if (strequ(pf->name, p_dataname)) {
	    void *data = pf->data;
	    int k, ncols, len;
	    ODB_Tags *tags = pf->tags;
	    
	    pf->dim(data, NULL, &ncols, NULL, -1);
	    
	    if (output_len <= 0) {
	      rc = ncols;
	      goto finish;
	    }

	    len = 1;
	    for (k=0; k<ncols; k++) {
	      char *ptag = parse_name(What, tags[k].name, NULL, NULL);
	      int lens = strlen(ptag);
	      len += lens + 1;
	      FREE(ptag);
	    }
	    
	    if (output_len > len) {
	      strcpy(p_output, "/");
	      for (k=0; k<ncols; k++) {
		char *ptag = parse_name(What, tags[k].name, NULL, NULL);
		strcat(p_output,ptag);
		strcat(p_output,"/");
		FREE(ptag);
	      }
	      rc = ncols;

	    }
	    else {
	      rc = output_len - len; /* This many chars too short */
	    }
	    
	    goto finish;
	  }
	} /* FORFUNC */
      } 
    } /* if (p->inuse && p->handle == Handle) */
  }

 finish:
  FREE_FASTFTN_CHAR(dataname);
  if (output_len > 0) {
    COPY_2_FTN_CHAR(output);
  }
  FREE_FTN_CHAR(output);

  *retcode = rc;
}


PRIVATE boolean
Digital(const char *s)
{
  int len = strlen(s);
  int count = 0;

  while ( *s ) {
    if (isdigit(*s)) count++;
    s++;
  }

  return (count == len);
}



PUBLIC void 
codb_getprecision_(const int *handle,
		   const char *dataname,
		   int *maxbits,
		   int *anyflp,
		   int *retcode,
		   /* Hidden arguments */
		   int dataname_len)
{
  int rc = 0;
  int Handle = *handle;
  ODB_Pool *p;
  int it = get_thread_id_();
  DECL_FTN_CHAR(dataname);

  ALLOC_FASTFTN_CHAR(dataname);

  *maxbits = 0;
  *anyflp = 0;

  FORPOOL {
    if (p->inuse && p->handle == Handle) {
      ODB_Funcs *pf = get_forfunc(p->handle, p->poolno, it, p_dataname, 1);

      if (pf) {
	void *data = pf->data;
	int k, ncols;
	boolean Anyflp;
	int Maxbits;
	ODB_Tags *tags = pf->tags;
	
	pf->dim(data, NULL, &ncols, NULL, -1);
	
	Anyflp = 0;
	Maxbits = 0;
	
	for (k=0; k<ncols; k++) {
	  boolean xAnyflp;
	  int xMaxbits;
	  int What = 11;
	  char *ftntype = parse_name(What, tags[k].name, &xAnyflp, &xMaxbits);
	  
	  Anyflp |= xAnyflp;
	  Maxbits = MAX(Maxbits, xMaxbits);
	  FREE(ftntype);
	}
	
	*maxbits = Maxbits;
	*anyflp = Anyflp;
	
	rc = ncols;
	  
	goto finish;
      } /* if (pf) */
    } /* if (p->inuse && p->handle == Handle) */
  }

 finish:
  FREE_FASTFTN_CHAR(dataname);

  *retcode = rc;
}


PUBLIC void
codb_getval_(const char   *dbname,
	     const char   *varname,
	     const char   *viewname,
	     double *value,
	     /* Hidden arguments */
	     int dbname_len,
	     int varname_len,
	     int viewname_len)
{
  if (value) {
    int vlen;
    int it = get_thread_id_();
    DECL_FTN_CHAR(dbname);
    DECL_FTN_CHAR(varname);
    DECL_FTN_CHAR(viewname);
    
    ALLOC_FASTFTN_CHAR(dbname);
    ALLOC_FASTFTN_CHAR(varname);
    ALLOC_FASTFTN_CHAR(viewname);
    
    vlen = p_viewname ? strlen(p_viewname) : 0;
    *value = ODB_getval_var(p_dbname, 
			    p_varname, 
			    (vlen > 0) ? p_viewname : NULL,
			    it);
    
    FREE_FASTFTN_CHAR(dbname);
    FREE_FASTFTN_CHAR(varname);
    FREE_FASTFTN_CHAR(viewname);
  }
}


PUBLIC void
codb_setval_(const char   *dbname,
	     const char   *varname,
	     const char   *viewname,
	     const double *newvalue,
	           double *oldvalue,
	     /* Hidden arguments */
	     int dbname_len,
	     int varname_len,
	     int viewname_len)
{
  int vlen;
  int it = get_thread_id_();
  DECL_FTN_CHAR(dbname);
  DECL_FTN_CHAR(varname);
  DECL_FTN_CHAR(viewname);

  ALLOC_FASTFTN_CHAR(dbname);
  ALLOC_FASTFTN_CHAR(varname);
  ALLOC_FASTFTN_CHAR(viewname);

  vlen = p_viewname ? strlen(p_viewname) : 0;
  (void) ODB_alter_var(p_dbname, 
		       p_varname, 
		       (vlen > 0) ? p_viewname : NULL, 
		       it,
		       newvalue,
		       oldvalue);

  FREE_FASTFTN_CHAR(dbname);
  FREE_FASTFTN_CHAR(varname);
  FREE_FASTFTN_CHAR(viewname);
}


PUBLIC void	     
codb_packer_(const int  *handle,
             const int  *poolno,
	     const char *dataname,
	     const int  *pack_it,
	     int *retcode,
	     /* Hidden arguments */
	     int dataname_len)
{
  int rc = 0;
  int Poolno = *poolno;
  boolean AnyPool = (Poolno == -1);
  int it = get_thread_id_();
  DECL_FTN_CHAR(dataname);

  ALLOC_FASTFTN_CHAR(dataname);

  if (IS_TABLE(p_dataname)) {
    int Handle = *handle;
    boolean Pack = (*pack_it > 0) ? 1 : 0;
    ODB_Pool *p;
    int Nbytes = 0;

    FORPOOL {
      if (MATCHING) {
	ODB_Funcs *pf = get_forfunc(p->handle, p->poolno, it, p_dataname, 1);
	
	if (pf) {
	  void *data = pf->data;  
	  int (*func)(void *p) = Pack ? pf->pack : pf->unpack;
	  rc = func(data);
	  if (rc < 0) goto finish; /* Error */
	  Nbytes += rc;
	} /* if (pf) */
      } /* if (MATCHING) */
    } /* FORPOOL */

    rc = Nbytes;
  } /* if (IS_TABLE(p_dataname)) */

 finish:
  FREE_FASTFTN_CHAR(dataname);

  *retcode = rc;
}


PUBLIC int
ODB_add_funcs(ODB_Pool *p, ODB_Funcs *funcs, int it)
{
  int nfuncs = 0;

  if (p) {
    nfuncs = p->nfuncs;

    if (funcs) {
      boolean is_table = IS_TABLE(funcs->name);
      ODB_Funcs *plast  = NULL;
      ODB_Funcs *pf, *this = NULL, *next;
      int ret = 0;

      FORFUNC {
	if (strequ(pf->name,funcs->name) &&
	    (is_table || (!is_table && pf->it == it))) {
	  this = pf;
	  break;
	}
	plast = pf;
      }

      funcs->it = it;

      if (!this) { /* Create a new entry */
	this = funcs;
	next = NULL;
	nfuncs++;
      }
      else { /* Replace an existing entry */
	next = this->next;
	this = funcs;
      }

      ret = put_forfunc(this, p->handle, p->poolno, funcs->it, funcs->name);
      if (ret < 0) {
	char msg[] = "put_forfunc failed";
	codb_abort_func_(msg, strlen(msg));
      }

      this->next = next;

      if (plast) plast->next = this;
      
      if (!p->funcs) p->funcs = this; /* Start chaining now */
	
      p->nfuncs = nfuncs;
    } /* if (funcs) */
  } /* if (p) */

  return nfuncs;
}


PUBLIC void 
codb_gethandle_(const int *handle,
		const char *dataname,
		int *retcode,
		/* Hidden arguments */
		int dataname_len)
{
  int rc = -1;
  int Handle = *handle;
  ODB_Pool *p;
  int it = get_thread_id_();
  DECL_FTN_CHAR(dataname);

  ALLOC_FASTFTN_CHAR(dataname);
  
  FORPOOL {
    if (p->inuse && p->handle == Handle) {
      ODB_Funcs *pf = get_forfunc(p->handle, p->poolno, it, p_dataname, 0);

      if (pf) {
	rc = pf->vhandle; /* Return VIEW or TABLE handle */
	goto finish;
      } /* if (pf) */
    } /* if (p->inuse && p->handle == Handle) */
  } /* FORPOOL */
  
 finish:
  FREE_FASTFTN_CHAR(dataname);
  
  *retcode = rc;
}


PUBLIC void 
codb_get_view_info_(const int *handle,
		    const char *dataname,
		    int view_info[],
		    const int *nview_info,
		    int *retcode,
		    /* Hidden arguments */
		    int dataname_len)
{
  int rc = 0;
  int Nview_info = *nview_info;
  int Handle = *handle;
  ODB_Pool *p;
  int it = get_thread_id_();
  DECL_FTN_CHAR(dataname);

  ALLOC_FASTFTN_CHAR(dataname);

  FORPOOL {
    if (p->inuse && p->handle == Handle) {
      ODB_Funcs *pf = get_forfunc(p->handle, p->poolno, it, p_dataname, 1);
	
      if (pf) {
	if (Nview_info >= 1) {
	  view_info[0] = pf->has_select_distinct; /* Fortran index#1 */
	  rc++;
	}
	goto finish;
      } /* if (pf) */
    } /* if (p->inuse && p->handle == Handle) */
  } /* FORPOOL */
  
 finish:
  FREE_FASTFTN_CHAR(dataname);
  
  *retcode = rc;
}


PUBLIC void 
codb_sortkeys_(const int *handle,
	       const char *dataname,
	       int *nkeys,
	       int  mkeys[],
	       int *retcode,
	       /* Hidden arguments */
	       int dataname_len)
{
  int rc = 0;
  int Nkeys = *nkeys;
  int Handle = *handle;
  ODB_Pool *p;
  int it = get_thread_id_();
  DECL_FTN_CHAR(dataname);

  ALLOC_FASTFTN_CHAR(dataname);

  if (!IS_TABLE(p_dataname)) {
    FORPOOL {
      if (p->inuse && p->handle == Handle) {
	ODB_Funcs *pf = get_forfunc(p->handle, p->poolno, it, p_dataname, 1);
	
	if (pf) {
	  void *data = pf->data;
	  int *keys = pf->sortkeys(data, &rc);
	  if (keys && rc > 0) {
	    int j, minkeys = MIN(rc, Nkeys);
	    for (j=0; j<minkeys; j++) {
	      /* Usually short(ish) loop */
	      mkeys[j] = keys[j];
	    } /* for (j=0; j<minkeys; j++) */
	  }
	  goto finish;
	} /* if (pf) */
      } /* if (p->inuse && p->handle == Handle) */
    } /* FORPOOL */
  }
  
 finish:
  FREE_FASTFTN_CHAR(dataname);
  
  *retcode = rc;
}


PUBLIC void 
codb_update_info_(const int *handle,
		  const char *dataname,
		  const int *ncols,
		  int  can_UPDATE[],
		  int *retcode,
		  /* Hidden arguments */
		  int dataname_len)
{
  int rc = 0;
  int Ncols = *ncols;
  int Handle = *handle;
  ODB_Pool *p;
  int it = get_thread_id_();
  DECL_FTN_CHAR(dataname);

  ALLOC_FASTFTN_CHAR(dataname);

  if (!IS_TABLE(p_dataname)) {
    FORPOOL {
      if (p->inuse && p->handle == Handle) {
	ODB_Funcs *pf = get_forfunc(p->handle, p->poolno, it, p_dataname, 1);
	
	if (pf) {
	  void *data = pf->data;
	  rc = pf->update_info(data, &Ncols, can_UPDATE);
	  goto finish;
	} /* if (pf) */
      } /* if (p->inuse && p->handle == Handle) */
    } /* FORPOOL */
  }
  else {
    int j;
    for (j=0; j<Ncols; j++) can_UPDATE[j] = 1; /* All updatable */
    rc = Ncols;
  }
  
 finish:
  FREE_FASTFTN_CHAR(dataname);
  
  *retcode = rc;
}


PUBLIC void
codb_sqlprint_(const int *handle,
	       const char *dataname,
	       int *retcode,
	       /* Hidden arguments */
	       int dataname_len)
{
  int rc = 0;
  char *env = getenv("ODB_PRINT_SQL");
  int print_sql = 1;

  if (env) print_sql = atoi(env);
  
  if (print_sql == 1) {
    FILE *fp = ODB_getprt_FP();

    if (fp) {
      int Handle = *handle;
      int Poolno = -1;
      boolean AnyPool = 1;
      ODB_Pool *p;
      int it = get_thread_id_();
      DECL_FTN_CHAR(dataname);
      
      ALLOC_FTN_CHAR(dataname);
      
      FORPOOL {
	if (MATCHING) {
	  ODB_Funcs *pf = get_forfunc(p->handle, p->poolno, it, p_dataname, 1);
	  
	  if (pf) {
	    rc = pf->sql(fp, 0, ": ", NULL, NULL);
	    goto finish;
	  } /* if (pf) */
	} /* if (MATCHING) */
      } /* FORPOOL */
      
    finish:
      FREE_FTN_CHAR(dataname);
    } /* if (fp) */
  } /* if (print_sql == 1) */

  *retcode = rc;
}

PUBLIC void
codb_filesize_(const char *filename,
	       int *retcode,
	       /* Hidden arguments */
	       int filename_len)
{
  /* from libioassign.a */
  extern char *IOtruename(const char *name);
  extern int   IOgetsize(const char *path, int *filesize, int *blksize);

  char *p;
  int size = 0;
  DECL_FTN_CHAR(filename);

  ALLOC_FTN_CHAR(filename);

  p = IOtruename(p_filename); 
  (void) IOgetsize(p, &size, NULL); 
  FREE(p);
  
  FREE_FTN_CHAR(filename);

  *retcode = size;
}

PUBLIC void
codb_remove_file_(const char *filename,
		  int *retcode,
                  /* Hidden arguments */
                  int filename_len)
{
  int rc;
  DECL_FTN_CHAR(filename);

  ALLOC_FTN_CHAR(filename);

  rc = remove_file_(p_filename);
  if (retcode) *retcode = rc;

  FREE_FTN_CHAR(filename);
}

PUBLIC void
codb_rename_file_(const char *oldfile,
		  const char *newfile,
		  int *retcode,
                  /* Hidden arguments */
                  int oldfile_len,
                  int newfile_len)
{
  int rc;
  DECL_FTN_CHAR(oldfile);
  DECL_FTN_CHAR(newfile);

  ALLOC_FTN_CHAR(oldfile);
  ALLOC_FTN_CHAR(newfile);

  rc = rename_file_(p_oldfile, p_newfile);
  if (retcode) *retcode = rc;

  FREE_FTN_CHAR(oldfile);
  FREE_FTN_CHAR(newfile);
}

PUBLIC void
codb_remove_tablefile_(const char *dbname,
		       const char *table,
		       const int  *poolno,
		       int *retcode,
		       /* Hidden arguments */
		       int dbname_len,
		       int table_len)
{
  char *name;
  int rc, Poolno = *poolno;
  DECL_FTN_CHAR(dbname);
  DECL_FTN_CHAR(table);

  ALLOC_FTN_CHAR(dbname);
  ALLOC_FTN_CHAR(table);

  MakeFileName(name, p_dbname, p_table, Poolno); /* A macro */

  FREE_FTN_CHAR(dbname);
  FREE_FTN_CHAR(table);

  rc = remove_file_(name);

  FREEX(name);
  *retcode = rc;
}

PUBLIC void
codb_tablesize_(const char *dbname,
		const char *table,
		const int  *poolno,
		int *retcode,
		/* Hidden arguments */
		int dbname_len,
		int table_len)
{
  char *name;
  int size;
  int Poolno = *poolno;
  DECL_FTN_CHAR(dbname);
  DECL_FTN_CHAR(table);

  ALLOC_FTN_CHAR(dbname);
  ALLOC_FTN_CHAR(table);

  MakeFileName(name, p_dbname, p_table, Poolno); /* A macro */

  FREE_FTN_CHAR(dbname);
  FREE_FTN_CHAR(table);

  codb_filesize_(name, &size, strlen(name));

  FREEX(name);
  *retcode = size;
}


PUBLIC void
codb_d2u_(const double *d, uint *u) 
{ 
  /* RS6K does this wrong for negative *d's : *u = (uint) *d; ==> need an alternative */
  int tmp = *d;
  *u = tmp;
}

/* Byte stream distribution */

#ifdef INCLUDE_THIS
PUBLIC void
codb_dist_(char s[],
	   void (*func)(char *s, const int *len, const int *with, int *rc),
	   const int *with,
	   const int *dim2len,
	   int *retcode,
	   /* Hidden arguments */
	   const int s_len)
{
  int rc = 0;
  if (func) {
    int len = s_len * (*dim2len);
    func(s, &len, with, &rc);
  }
  else {
    rc = -1; /* Error */
  }
  *retcode = rc;
}
#endif
