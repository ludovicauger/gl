#if INT_VERSION == 4

#define GEN_TYPE       uint
#define GEN_GET        codb_iget_
#define GEN_PUT        codb_iput_
#define GEN_GETFUNC    iget
#define GEN_PUTFUNC    iput
#define GEN_INC        1

#elif REAL_VERSION == 4

#define GEN_TYPE       float
#define GEN_GET        codb_rget_
#define GEN_PUT        codb_rput_
#define GEN_GETFUNC    rget
#define GEN_PUTFUNC    rput
#define GEN_INC        1

#elif REAL_VERSION == 8

#define GEN_TYPE       double
#define GEN_GET        codb_dget_
#define GEN_PUT        codb_dput_
#define GEN_GETFUNC    dget
#define GEN_PUTFUNC    dput
#define GEN_INC        2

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
  int Scalef = *scalef;
  int Nrows_total = 0;
  ODB_Pool *p;
  int it = get_thread_id_();
  DECL_FTN_CHAR(dataname);

  ALLOC_FTN_CHAR(dataname);

  if (LdimD - Doffset < Nrows) { rc = -3; goto finish; }

  FORPOOL {
    if (MATCHING) {
      ODB_Funcs *pf = get_forfunc(p->handle, p->poolno, it, p_dataname);

      if (pf) {
	void *data = pf->data;
	int nr, nc, noffset;
	int pool = p->poolno;
	
	pf->dim(data, &nr, &nc, &noffset, ProcID);
	
	if (Ncols < nc) nc = Ncols;
	
	Nrows -= nr;
	
	if (Nrows < 0) { rc = -2; goto finish; }
	
	if (nr > 0) {
	  int Inc = GEN_INC;
	  int count = nr;
	  
	  rc = pf->GEN_GETFUNC(data, d, 
			       LdimD, Doffset + LdimD, 
			       nr, nc, ProcID, flag);
	  
	  if (rc != count) { rc = -3; goto finish; }
	  
	  {
	    int k1 = 0;
	    int k2 = rc;
	    
	    codb_put_control_word_((uint *)d, 
				   &Inc, 
				   &k1, 
				   &k2, 
				   &Doffset, 
				   &pool, 
				   &Scalef, 
				   &noffset);
	  }
	  
	  Nrows_total += rc;
	  Doffset += rc;
	}
      } /* if (pf) */
    } /* if (p->inuse && p->handle == Handle) */
  }

  rc = Nrows_total;

 finish:
  FREE_FTN_CHAR(dataname);

  *retcode = rc;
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
  int Nrows = *nrows;
  int Ncols = *ncols;
  int Scalef = *scalef;
  int Nrows_total = 0;
  int k1 = Doffset;
  int k2 = Nrows;
  ODB_Pool *p;
  int it = get_thread_id_();
  DECL_FTN_CHAR(dataname);

  ALLOC_FTN_CHAR(dataname);

  if (LdimD - Doffset < Nrows) { rc = -3; goto finish; }

  FORPOOL {
    if (MATCHING) {
      ODB_Funcs *pf = get_forfunc(p->handle, p->poolno, it, p_dataname);

      if (pf) {
	void *data = pf->data;
	boolean is_table = pf->is_table;
	int nr, nc;
	int pool = p->poolno;
	int count = 0;
	int Inc = GEN_INC;
	int Npools = 1;
	int offset = 0;

	codb_get_pool_count_((uint *)d, 
			     &Inc, 
			     &k1, 
			     &k2,
			     &offset,
			     &Npools, 
			     &pool, 
			     &Scalef,
			     &count);

	if (count > 0) {
	  pf->dim(data, &nr, &nc, NULL, ProcID);
	  
	  if (Ncols < nc) nc = Ncols;
	  
	  if (is_table) {
	    nr = count;
	  }
	  else {
	    if (nr != count) { rc = -2; goto finish; }
	  }
	    
	  Nrows -= nr;
	    
	  rc = pf->GEN_PUTFUNC(data, d, 
			       LdimD, Doffset + LdimD, 
			       nr, nc, ProcID, flag);
	  
	  if (rc != count) { rc = -3; goto finish; }
	    
	  Nrows_total += count;
	  Doffset += count;
	  k1 += count;
	}
      } /* if (pf) */
    } /* if (MATCHING) */
  }

  rc = Nrows_total;

 finish:
  FREE_FTN_CHAR(dataname);

  *retcode = rc;
}

#undef GEN_TYPE
#undef GEN_GET
#undef GEN_PUT
#undef GEN_GETFUNC
#undef GEN_PUTFUNC
#undef GEN_INC

#endif

