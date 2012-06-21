#if INT_VERSION == 4

#define GEN_TYPE       int
#define GEN_TYPE_CAST  int
#define GEN_GET        codb_iget_
#define GEN_PUT        codb_iput_
#define GEN_GETFUNC    iget
#define GEN_PUTFUNC    iput
#define GEN_GETNAME    "codb_iget_"
#define GEN_PUTNAME    "codb_iput_"
#define GEN_BYTES      4

#elif REAL_VERSION == 8

#define GEN_TYPE       double
#define GEN_TYPE_CAST  GEN_TYPE
#define GEN_GET        codb_dget_
#define GEN_PUT        codb_dput_
#define GEN_GETFUNC    dget
#define GEN_PUTFUNC    dput
#define GEN_GETNAME    "codb_dget_"
#define GEN_PUTNAME    "codb_dput_"
#define GEN_BYTES      8

#else

#error No datatype given

#endif

#if defined(INT_VERSION) || defined(REAL_VERSION)

PUBLIC void
GEN_GET(const int *handle,
	const int *poolno,
	const char *dataname,
	GEN_TYPE d[],
	const int *doffset,
	const int *ldimd,
	const int *nrows,
	const int *ncols,
	const int *scalef,
	const int  flag[],
	const int *procid,
	int *retcode,
	/* Hidden arguments */
	int dataname_len)
{
  int rc = 0;
  int Handle = *handle;
  int Poolno = *poolno;
  int ProcID = *procid;
  boolean AnyPool = (Poolno == -1);
  int LdimD = *ldimd;
  int Doffset = *doffset;
  int Nrows = *nrows;
  int Ncols = *ncols;
  int Neff_rows = 0;
  int Neff_cols = 0;
  int Scalef = *scalef;
  int Nrows_total = 0;
  int k1 = Doffset;
  ODB_Pool *p;
  int it = get_thread_id_();
  static int myproc = 0;
  DECL_FTN_CHAR(dataname);
  static char *env = NULL;
  static int first_time = 1;
  static int do_debug = 0;
  DRHOOK_START_BY_STRING(GEN_GETNAME);

  if (first_time) {
    env = getenv("ODB_DEBUG_CODB_H");
    if (env) {
      int value = atoi(env);
      codb_procdata_(&myproc, NULL, NULL, NULL, NULL);
      if (value == -1 || value == myproc) do_debug = 1;
    }
    first_time = 0;
  }

  ALLOC_FASTFTN_CHAR(dataname);

  if (do_debug) {
    printf("\n>>>%s(view=%s, myproc=%d, Poolno=%d, ProcID=%d, LdimD=%d, Doffset=%d, Nrows=%d, Ncols=%d)\n",
	   GEN_GETNAME, p_dataname, myproc, Poolno, ProcID, LdimD, Doffset, Nrows, Ncols);
    fflush(stdout);
  }

  if (LdimD - Doffset < Nrows) { rc = -3; goto finish; }

  FORPOOL {
    if (MATCHING) {
      ODB_Funcs *pf = get_forfunc(p->handle, p->poolno, it, p_dataname, 1);

      if (pf) {
	void *data = pf->data;
	int nr, nc, noffset;
	int pool = p->poolno;
	
	pf->dim(data, &nr, &nc, &noffset, ProcID);
	
	if (Ncols < nc) nc = Ncols;
	Nrows -= nr;

	if (do_debug) {
	  printf("<1>%s(myproc=%d): pf=0x%x, data=0x%x, d=0x%x, pool=%d : k1=%d, noffset=%d, Nrows=%d, nc=%d\n",
		 p_dataname, myproc, pf, data, d, pool, k1, noffset, Nrows, nc);
	  fflush(stdout);
	}

	if (Nrows < 0) { rc = -2; goto finish; }

	if (nr > LdimD) { rc = -5; goto finish; }
	
	if (nr > 0) {
	  int k2 = k1 + nr;

	  if (do_debug) {
	    printf("<2>%s(myproc=%d): k1=%d, k2=%d, nr=%d, nc=%d ; LdimD=%d, LdimD + k1=%d ; getfunc()=0x%x\n",
		   p_dataname, myproc, k1, k2, nr, nc, LdimD, LdimD + k1, pf->GEN_GETFUNC);
	    fflush(stdout);
	  }

	  rc = pf->GEN_GETFUNC(data, (GEN_TYPE_CAST *)&d[LdimD + k1], 
			       LdimD, nr, nc, 
			       ProcID, flag);
	  
	  if (rc != nr) {
	    rc = -1;
	    goto finish;
	  }
	  else {
	    int jj;
	    int offset = 0;
	    int kk1=0, kk2=nr;
	    int *intd = NULL;
	    ALLOC(intd, nr);
	    
	    codb_put_control_word_(intd, 
				   &kk1, 
				   &kk2, 
				   &offset, 
				   &pool, 
				   &Scalef, 
				   &noffset);

	    for (jj=k1; jj<k2; jj++) d[jj] = intd[jj-k1];

	    FREE(intd);
	  }
	  
	  Nrows_total += rc;
	  k1 += rc;
	} /* if (nr > 0) */
      } /* if (pf) */
    } /* if (MATCHING) */
  } /* FORPOOL */

  rc = Nrows_total;

 finish:
  if (do_debug) {
    printf("<<<%s(view=%s, myproc=%d, Poolno=%d, ProcID=%d, LdimD=%d, Doffset=%d, Nrows=%d, Ncols=%d, rc=%d)\n",
	   GEN_GETNAME, p_dataname, myproc, Poolno, ProcID, LdimD, Doffset, Nrows, Ncols, rc);
    fflush(stdout);
  }

  FREE_FASTFTN_CHAR(dataname);

  *retcode = rc;

  if (drhook_lhook && rc >= 0) {
    int jf;
    Neff_rows = rc;
    for (jf=0; jf<Ncols; jf++) {
      if (flag[jf] & 0x1) Neff_cols++;
    }
  }
  DRHOOK_END(Neff_rows * Neff_cols * GEN_BYTES);
}


PUBLIC void
GEN_PUT(const int *handle,
	const int  *poolno,
	const char *dataname,
	const GEN_TYPE d[],
	const int *doffset,
	const int *ldimd,
	const int *nrows,
	const int *ncols,
	const int *scalef,
	const int  flag[],
	const int *procid,
	int *retcode,
	/* Hidden arguments */
	int dataname_len)
{
  int rc = 0;
  int Handle = *handle;
  int Poolno = *poolno;
  int ProcID = *procid;
  boolean AnyPool = (Poolno == -1);
  int LdimD = *ldimd;
  int Doffset = *doffset;
  int Nrows_in = *nrows;
  int Nrows = *nrows;
  int Ncols = *ncols;
  int Neff_rows = 0;
  int Neff_cols = 0;
  int Scalef = *scalef;
  int Nrows_total = 0;
  int k1 = Doffset;
  ODB_Pool *p;
  int it = get_thread_id_();
  static int myproc = 0;
  DECL_FTN_CHAR(dataname);
  static char *env = NULL;
  static int first_time = 1;
  static int do_debug = 0;
  DRHOOK_START_BY_STRING(GEN_PUTNAME);

  if (first_time) {
    env = getenv("ODB_DEBUG_CODB_H");
    if (env) {
      int value = atoi(env);
      codb_procdata_(&myproc, NULL, NULL, NULL, NULL);
      if (value == -1 || value == myproc) do_debug = 1;
    }
    first_time = 0;
  }

  ALLOC_FASTFTN_CHAR(dataname);

  if (do_debug) {
    printf("\n>>>%s(view=%s, myproc=%d, Poolno=%d, ProcID=%d, LdimD=%d, Doffset=%d, Nrows=%d, Ncols=%d)\n",
	   GEN_PUTNAME, p_dataname, myproc, Poolno, ProcID, LdimD, Doffset, Nrows, Ncols);
    fflush(stdout);
  }
  
  if (LdimD - Doffset < Nrows) { rc = -3; goto finish; }

  FORPOOL {
    if (MATCHING) {
      ODB_Funcs *pf = get_forfunc(p->handle, p->poolno, it, p_dataname, 1);

      if (pf) {
	void *data = pf->data;
	boolean is_table = pf->is_table;
	int nr, nc;
	int pool = p->poolno;
	int Npools = 1;
	int offset = 0;

	if (do_debug) {
	  printf("<1>%s(myproc=%d): pf=0x%x, data=0x%x, d=0x%x, pool=%d, is_table=%d : k1=%d\n",
		 p_dataname, myproc, pf, data, d, pool, (int)is_table, k1);
	  fflush(stdout);
	}

	pf->dim(data, &nr, &nc, NULL, ProcID);
	if (is_table) {
	  nr = Nrows_in; /* by definition we do this pool only for TABLEs; Poolno cannot be -1 for TABLEs */
	}

	if (do_debug) {
	  printf("<2>%s(myproc=%d): nr=%d, nc=%d\n", p_dataname, myproc, nr, nc);
	  fflush(stdout);
	}

	if (nr > LdimD) { rc = -5; goto finish; }

	if (nr > 0) {
	  if (Ncols < nc) nc = Ncols;
	  
	  if (!is_table) {
	    int jj;
	    int k2 = k1 + nr;
	    int kk1=0, kk2=nr;
	    int count = 0;
	    int *intd = NULL;
	    ALLOC(intd, nr);

	    for (jj=k1; jj<k2; jj++) intd[jj-k1] = d[jj];

	    codb_get_pool_count_(intd, 
				 &kk1, 
				 &kk2,
				 &offset,
				 &Npools, 
				 &pool, 
				 &Scalef,
				 &count);

	    FREE(intd);

	    if (do_debug) {
	      printf("<3>%s(myproc=%d): k1=%d, k2=%d, nr=%d, nc=%d, count=%d ; LdimD=%d, LdimD + k1=%d ; putfunc()=0x%x\n",
		     p_dataname, myproc, k1, k2, nr, nc, count, LdimD, LdimD + k1, pf->GEN_PUTFUNC);
	      fflush(stdout);
	    }

	    if (count != nr) { rc = -2; goto finish; }
	  }

	  Nrows -= nr;

	  if (pf->GEN_PUTFUNC) {
	    rc = pf->GEN_PUTFUNC(data, (const GEN_TYPE_CAST *)&d[LdimD + k1],
				 LdimD, nr, nc, 
				 ProcID, flag);
	  }
	  else
	    rc = nr;

	  if (is_table) {
	    /* ... since "rc" denotes total no. of rows in TABLE so far */
	    if (rc < 0) { rc = -4; goto finish; }
	  }
	  else {
	    if (rc != nr) { rc = -1; goto finish; }
	  }
	  if (pf->GEN_PUTFUNC) Neff_rows += nr;
	    
	  Nrows_total += rc;
	  k1 += rc; /* Meaningful for VIEWs only */
	} /* if (nr > 0) */
      } /* if (pf) */
    } /* if (MATCHING) */
  } /* FORPOOL */

  rc = Nrows_total;

 finish:
  if (do_debug) {
    printf("<<<%s(view=%s, myproc=%d, Poolno=%d, ProcID=%d, LdimD=%d, Doffset=%d, Nrows=%d, Ncols=%d, rc=%d)\n",
	   GEN_PUTNAME, p_dataname, myproc, Poolno, ProcID, LdimD, Doffset, Nrows, Ncols, rc);
    fflush(stdout);
  }

  FREE_FASTFTN_CHAR(dataname);

  *retcode = rc;

  if (drhook_lhook && rc >= 0) {
    int jf;
    for (jf=0; jf<Ncols; jf++) {
      if (flag[jf] & 0x1) Neff_cols++;
    }
  }
  DRHOOK_END(Neff_rows * Neff_cols * GEN_BYTES);
}

#undef GEN_TYPE
#undef GEN_TYPE_CAST
#undef GEN_GET
#undef GEN_PUT
#undef GEN_GETFUNC
#undef GEN_PUTFUNC
#undef GEN_GETNAME
#undef GEN_PUTNAME
#undef GEN_BYTES

#endif

