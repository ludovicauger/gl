
/* dca.c */

#include "odb.h"
#include "dca.h"
#include "alloc.h"
#include "cmaio.h"
#include "magicwords.h"
#include "swapbytes.h"
#include "pcma_extern.h"

#ifdef LITTLE
/* for example Pentium/Linux, Dec/Compaq Alpha */
const int i_am_little = 1;
#else
/* the rest of the machine. like SGI, IBM RS6000, HP, Sun, Fujitsu VPP */
const int i_am_little = 0;
#endif

PRIVATE int dca_debug = -1;

#define DCA_DEBUG(hex) ((dca_debug > 0) && (dca_debug & (hex)))

PRIVATE dca_chain_t *dca_chain = NULL;
PRIVATE dca_chain_t *dca_chain_last = NULL;
  

#define fast_physproc(poolno,nproc) (((poolno)-1)%nproc + 1)

extern void ODB_monitor_memory_addr(const void *p, const char *pwhat, const char *file, int linenum);
#define SETMEMOWR(p,pwhat) ODB_monitor_memory_addr(p,pwhat,__FILE__,__LINE__)

extern void ODB_check_memory_overwrite(const char *file, int linenum);
#define CHKMEMOWR() ODB_check_memory_overwrite(__FILE__, __LINE__)

PRIVATE uint 
HashIs(const char *s)
{
  const uint hashsize = 1031U;
  uint hashval = 0;
  for (; s && *s ; s++) {
    hashval = (*s) + 31U * hashval;
  }
  hashval = hashval % hashsize;
  return hashval;
}


PRIVATE void
DCA_Trace(int mode,
	  const char *name,
	  const dca_t *pdca,
	  const dca_chain_t *pchain,
	  int misc)
{
  if (pdca && pchain) {
    FILE *do_trace = ODB_trace_fp();
    if (do_trace) {
      char msg[65536]; /* Enough ? */
      ODB_Trace TracE;
      TracE.handle = pchain->handle;
      TracE.msglen = sizeof(msg);
      TracE.msg = msg;
      TracE.args[0] = pdca->poolno;
      TracE.args[1] = pdca->colnum;
      TracE.args[2] = pdca->nrows;
      TracE.args[3] = pdca->nmdis;
      TracE.args[4] = pdca->offset;
      TracE.args[5] = pdca->length;
      TracE.args[6] = pdca->dtnum;
      TracE.args[7] = pdca->pmethod;
      TracE.args[8] = pdca->pmethod_actual;
      TracE.args[9] = pdca->is_little;
      TracE.args[10] = pdca->hash;
      TracE.args[11] = misc;
      TracE.numargs = 12; 
      TracE.mode = mode;
      sprintf(TracE.msg,
	      "%s(%s): %s:%s@%s, (min,max,avg)=(%.15g,%.15g,%.15g)",
	      name, pdca->filename,
	      pdca->dtname, pdca->colname, pchain->tblname,
	      pdca->min,pdca->max,pdca->avg);
      codb_trace_(&TracE.handle, &TracE.mode,
		  TracE.msg, TracE.args, 
		  &TracE.numargs, TracE.msglen);
    } /* if (do_trace) */
  }
}
  

PRIVATE void
IODCA_close(iodca_t *iodca)
{
  if (iodca) {
    if (iodca->unit != -1) {
      int iret;
      cma_close_(&iodca->unit, &iret);
      if (DCA_DEBUG(0x1)) {
	fprintf(stderr,
		"IODCA_close[file='%s', unit=%d, rewind=%d, offset=%d : iret=%d]\n",
		iodca->file, iodca->unit, iodca->can_rewind, iodca->offset, iret);
      }
    }
    iodca->unit = -1;
    iodca->offset = 0;
    iodca->can_rewind = 0;
    FREE(iodca->file);
  }
}


PRIVATE int
IODCA_open(const char *file,
	   iodca_t *iodca)
{
  int rc = 0;
  IODCA_close(iodca);
  if (file) {
    int unit,iret;
    cma_open_(&unit, file, "r", &iret, strlen(file), 1);
    if (iret != 1) {
      fprintf(stderr,"***Error in IODCA_open: Unable to open file '%s'\n",file);
      unit = -1;
      rc = -1;
    }
    else {
      rc = iret;
      if (iodca) {
	int index = IOINDEX(unit);
	IOcma *pcmaio = &cmaio[index];
	if (pcmaio && pcmaio->io.is_inuse) {
	  iodca->can_rewind = (pcmaio->io.scheme == external) ? 0 : 1;
	}
	else {
	  iodca->can_rewind = 0;
	}
	iodca->unit = unit;
	iodca->offset = 0;
	iodca->file = STRDUP(file);
      }
    }
  }
  return rc;
}


PRIVATE int 
IODCA_getpos(const char *file,
	     int offset,
	     int length,
	     iodca_t *iodca,
	     const char *colname,
	     const char *tblname,
	     int poolno,
	     dca_chain_t *pchain)
{
  int rc = 0;
  if (file && iodca) {
    if (iodca->unit == -1 || 
	(!iodca->can_rewind && offset < iodca->offset) ||
	!strequ(iodca->file,file)) {
      if (DCA_DEBUG(0x1)) {
	fprintf(stderr,
		"IODCA_getpos[file='%s' for %s@%s, pool#%d, cur.off=%d, off:len=%d:%d, chain=0x%x]\n",
		file,
		colname,tblname,poolno,iodca->offset,
		offset,length,pchain);
      }
      rc = IODCA_open(file,iodca);
      if (DCA_DEBUG(0x4)) {
	fprintf(stderr,
		">IODCA_getpos[Just (re?)opened='%s', unit=%d, rewind=%d : rc=%d]\n",
		iodca->file, iodca->unit, iodca->can_rewind, rc);
      }
    }
  }
  return rc;
}


PRIVATE dca_chain_t *
Next_Free()
{
  dca_chain_t *pchain = dca_chain;
  while (pchain) {
    if (pchain->handle < 1) {
      break; /* Found an unused slot */
    }
    pchain = pchain->next;
  } /* while (pchain) */
  if (!pchain) {
    CALLOC(pchain,1);
    if (!dca_chain) {
      dca_chain = dca_chain_last = pchain;
    }
    else {
      dca_chain_last->next = pchain;
      dca_chain_last = dca_chain_last->next;
    }
    pchain->next = NULL;
  }
  return pchain;
}


PUBLIC dca_chain_t *
DCA_alloc(int handle,
	  const char *dbname,
	  const char *tblname,
	  int *retcode)
     /* Read & allocate a DCA-file into internal data structures */
{
  int rc = 0;
  dca_chain_t *pchain = NULL;
  char *dcafile = NULL;
  if (tblname && *tblname == '@') tblname++;

  if (handle > 0 && dbname && tblname) {
    int dcafile_len = strlen(dbname) + 1 + strlen(tblname) + 1 + 3 + 1;
    if (dca_debug < 0) {
      char *env = getenv("ODB_DCA_DEBUG");
      if (env) dca_debug = atoi(env);
      if (dca_debug < 0) dca_debug = 0;
    }
    pchain = Next_Free();
    ALLOC(pchain->iodca,1);
    pchain->iodca->unit = -1;
    pchain->iodca->offset = 0;
    pchain->iodca->can_rewind = 0;
    pchain->iodca->file = NULL;
    pchain->handle = 0; /* Not yet allocated (but ok'ayed) */
    pchain->dbname = NULL;
    pchain->tblname = NULL;
    ALLOC(dcafile,dcafile_len);
    sprintf(dcafile,"%s.%s.dca",dbname,tblname);
    pchain->dcafile = NULL;
    pchain->dca = NULL;
    pchain->dcalen = 0;
    pchain->ncols = 0;
    pchain->min_poolno = 2147483647;
    pchain->max_poolno = 0;
    pchain->min_hash = 2147483647U;
    pchain->max_hash = 0;
  } /* if (handle > 0 && dbname && tblname) */

  if (DCA_DEBUG(0x1)) {
    fprintf(stderr, 
	    "DCA_alloc(pchain=0x%x, handle=%d, dbname='%s', tblname='%s' : dcafile='%s')\n",
	    pchain, handle, 
	    dbname ? dbname : NIL,
	    tblname ? tblname : NIL,
	    dcafile ? dcafile : NIL);
  }

  if (pchain) {
    int unit, iret;
    FILE *fp = NULL;
    void (*old_perror)(const char *s) = NULL;

    old_perror = cma_perror;
    cma_perror = NULL; /* Temporarely disable error messages from cma_-routines */

    cma_open_(&unit, dcafile, "r", &iret,
	      strlen(dcafile), 1);
    fp = (iret == 1) ? CMA_get_fp(&unit) : NULL;

    if (fp) {
      dca_t this_dca;
      char colname[MAXLINE+1];
      char dtname[MAXLINE+1];
      char filename[MAXLINE+1];
      char line[MAXLINE+1];
      int iter = 1;
      int j = 0;
      int myproc = 1, nproc = 1;
      codb_procdata_(&myproc, &nproc, NULL, NULL, NULL);

      do {
	if (iter == 2) {
	  cma_rewind_(&unit, &iret);
	  pchain->dcalen = rc;
	  CALLOC(pchain->dca,rc);
	  j = 0;
	}

	while (!feof(fp) && fgets(line, MAXLINE, fp)) {
	  char *p = line;
	  if (*p != '#') {
	    dca_t *pdca = (iter == 1) ? &this_dca : &pchain->dca[j];
	    int nelem = sscanf(line, 
			       "%d %s %s %u %s %d %llu %d %d %d %d %d %lf %lf %lf %lf %lf %d",
			       &pdca->colnum, colname, dtname, &pdca->dtnum,
			       filename, &pdca->poolno, &pdca->offset, &pdca->length,
			       &pdca->pmethod, &pdca->pmethod_actual,
			       &pdca->nrows, &pdca->nmdis,
			       &pdca->avg, &pdca->min, &pdca->max,
			       &pdca->res[0], &pdca->res[1], &pdca->is_little);
	    if (iter == 1) {
	      if (nelem == 18 && 
		  pdca->poolno > 0 &&
		  fast_physproc(pdca->poolno,nproc) == myproc) rc++;
	    }
	    else { /* iter == 2 */
	      if (nelem == 18 && 
		  pdca->poolno > 0 &&
		  fast_physproc(pdca->poolno,nproc) == myproc) {
		char *at = strchr(colname,'@');
		if (at) *at = '\0';
		pdca->hash     = HashIs(colname);
		pdca->colname  = STRDUP(colname);
		pdca->dtname   = STRDUP(dtname);
		pdca->filename = STRDUP(filename);
		if (pdca->colnum + 1 > pchain->ncols) pchain->ncols = pdca->colnum + 1;
		if (pdca->poolno < pchain->min_poolno) pchain->min_poolno = pdca->poolno;
		if (pdca->poolno > pchain->max_poolno) pchain->max_poolno = pdca->poolno;
		if (pdca->hash < pchain->min_hash) pchain->min_hash = pdca->hash;
		if (pdca->hash > pchain->max_hash) pchain->max_hash = pdca->hash;
		j++;
		if (j >= pchain->dcalen) break; /* while (!feof(fp) && fgets(line, MAXLINE, fp)) */
	      }
	    }
	  }
	} /* while (!feof(fp) && fgets(line, MAXLINE, fp)) */
	iter++;
	clearerr(fp);
      } while (rc > 0 && iter <= 2);

      cma_close_(&unit, &iret);

      if (rc > 0 && j == rc) { /* now all ok */
	dca_t *pdca = pchain->dca;
	pchain->handle = handle;
	pchain->dbname = STRDUP(dbname);
	pchain->tblname = STRDUP(tblname);
	pchain->dcafile = STRDUP(dcafile);
	if (DCA_DEBUG(0x16)) {
	  int poolno = -1;
	  char *env = getenv("ODB_DCA_DEBUG_POOLNO");
	  if (env) poolno = atoi(env);
	  DCA_debugprt(stderr, handle, dbname, tblname, NULL, poolno);
	}
      }
      else if (pchain->dcalen > 0) { /* not ok, but try to reclaim some space anyway */
	dca_t *pdca = pchain->dca;
	for (j=0; j<pchain->dcalen; j++) {
	  FREE(pdca->colname);
	  FREE(pdca->dtname);
	  FREE(pdca->filename);
	  pdca++;
	}
      }
    } /* if (fp) */
    cma_perror = old_perror; /* Restore error output in cma_-routines */
  } /* if (pchain) */
  FREE(dcafile);

  if (pchain && rc == 0) { /* still nothing found ; 
			      perhaps DCA-file not there or 
			      no data available for this tblname ? */
    /* Find at least number of column -- in a hard way then 
       (the info is indeed buried in each table's data struc) */
    int Ncols = 0;
    int poolno = -1;
    int len;
    char *at_tblname;
    if (*tblname == '@') tblname++;
    len = strlen(tblname) + 1;
    ALLOCX(at_tblname,len+1);
    sprintf(at_tblname,"@%s",tblname);
    codb_getsize_(&handle,
		  &poolno,
		  at_tblname,
		  NULL,
		  &Ncols,
		  NULL,
		  /* Hidden arguments */
		  len);
    FREEX(at_tblname);
    if (DCA_DEBUG(0x1)) {
      fprintf(stderr, ">DCA_alloc(pchain=0x%x : Ncols=%d)\n", pchain, Ncols);
    }
    if (Ncols > 0) {
      pchain->handle = handle;
      pchain->dbname = STRDUP(dbname);
      pchain->tblname = STRDUP(tblname);
      pchain->dcafile = STRDUP(dcafile);
      pchain->ncols = Ncols;
      rc = 1;
    }
  }

  if (retcode) *retcode = rc;
  if (DCA_DEBUG(0x1)) {
    fprintf(stderr, ">DCA_alloc(pchain=0x%x : rc=%d)\n", pchain, rc);
  }
  return (rc > 0) ? pchain : NULL;
}


PUBLIC int
DCA_free(int handle)
{
  int num_freed = 0;
  if (dca_chain) {
    if (DCA_DEBUG(0x8)) {
      fprintf(stderr,"DCA_free: handle=%d\n",handle);
    }
    if (handle > 0) {
      dca_chain_t *pchain = dca_chain;
      while (pchain) {
	if (pchain->handle == handle) {
	  if (DCA_DEBUG(0x8)) {
	    fprintf(stderr,"DCA_free: Freeing handle=%d, chain=0x%x\n",handle,pchain);
	  }
	  IODCA_close(pchain->iodca);
	  FREE(pchain->iodca);
	  pchain->handle = -handle; /* Free'd handle */
	  FREE(pchain->dbname);
	  FREE(pchain->tblname);
	  FREE(pchain->dcafile);
	  if (pchain->dca && pchain->dcalen > 0) {
	    dca_t *pdca = pchain->dca;
	    int j;
	    for (j=0; j<pchain->dcalen; j++) {
	      FREE(pdca->colname);
	      FREE(pdca->dtname);
	      FREE(pdca->filename);
	      pdca++;
	    }
	  }
	  FREE(pchain->dca);
	  pchain->dcalen = 0;
	  num_freed++;
	} /* if (pchain->handle == handle) */
	pchain = pchain->next;
      } /* while (pchain) */
    } /* if (handle > 0) */
  }
  return num_freed;
}


PUBLIC int
DCA_getsize(int handle,
	    const char *dbname,
	    const char *tblname,
	    int poolno,
	    int *nrows,
	    int *ncols)
{
  int found = 0;
  int Nrows = 0;
  int Ncols = 0;
  if ((nrows || ncols) && handle > 0 && dbname && tblname) {
    dca_chain_t *pchain = dca_chain;
    if (*tblname == '@') tblname++;
    while (pchain) {
      if (pchain->handle == handle &&
	  strequ(pchain->dbname, dbname) &&
	  strequ(pchain->tblname, tblname)) {
	break;
      }
      pchain = pchain->next;
    }
    if (DCA_DEBUG(0x64)) {
      fprintf(stderr, 
	      "DCA_getsize(handle=%d,dbname='%s',tblname='%s',poolno=%d) : pchain=0x%x\n",
	      handle, dbname?dbname:NIL, tblname?tblname:NIL,
	      poolno, pchain);
    }
    if (pchain && 
	poolno >= pchain->min_poolno && poolno <= pchain->max_poolno) { /* found */
      dca_t *pdca = pchain->dca;
      int j;
      for (j=0; j<pchain->dcalen; j++) {
	if (pdca->poolno == poolno) { /* The first match is already sufficient */
	  Nrows  = pdca->nrows;
	  found = 1;
	  break;
	}
	pdca++;
      } /* for (j=0; j<pchain->dcalen; j++) */
    }
    if (pchain) {
      Ncols = pchain->ncols; /* Note: given independently of the pool range */
      if (!found) found = 2;
    }
    if (DCA_DEBUG(0x64)) {
      fprintf(stderr, 
	      ">DCA_getsize : Nrows=%d, Ncols=%d, found=%d\n",
	      Nrows, Ncols, found);
    }
  }
  if (nrows) *nrows = Nrows;
  if (ncols) *ncols = Ncols;
  return found;
}


PRIVATE int
Fetch_Raw_Data(const char *dbname,
	       void *ptr,
	       dca_t *pdca,
	       dca_chain_t *pchain)
{
  int rc = 0;
  if (dbname && ptr && pchain && pdca &&
      pdca->filename && pdca->length > 0) {
    char *filename = NULL;
    int allocated_filename;

    if (*pdca->filename == '$' || 
	*pdca->filename == '.' ||
	*pdca->filename == '/') {
      filename = pdca->filename;
      allocated_filename = 0;
    }
    else {
      char *env;
      char *s = NULL;
      int slen = strlen("ODB_DATAPATH_") + strlen(dbname) + 1;
      ALLOC(s,slen);
      sprintf(s,"%s%s","ODB_DATAPATH_",dbname);
      env = getenv(s);
      FREE(s);
      if (env) {
	int len = strlen("$ODB_DATAPATH_") + strlen(dbname) + 1 + strlen(pdca->filename) + 1;
	ALLOC(filename,len);
	sprintf(filename,"%s%s/%s","$ODB_DATAPATH_",dbname,pdca->filename);
      }
      else {
	env = getenv("ODB_DATAPATH");
	if (env) {
	  int len = strlen("$ODB_DATAPATH") + 1 + strlen(pdca->filename) + 1;
	  ALLOC(filename,len);
	  sprintf(filename,"%s/%s","$ODB_DATAPATH",pdca->filename);
	}
	else {
	  int len = 2 + strlen(pdca->filename) + 1;
	  ALLOC(filename,len);
	  sprintf(filename,"./%s",pdca->filename);
	}
      }
      allocated_filename = 1;
    }

    if (pchain->iodca && filename) {
      int errflg = 0;
      int iret;
      u_ll_t offset = pdca->offset;

      if (DCA_DEBUG(0x2)) {
	fprintf(stderr,
      "Fetch_Raw_Data[db=%s, var=%s:%s%s%s, pool#%d, file=%s, off=%llu, len=%d, nrows=%d]\n",
		dbname,
		pdca->dtname, pdca->colname,
		(pchain && pchain->tblname) ? "@" : "",
		(pchain && pchain->tblname) ? pchain->tblname : "",
		pdca->poolno, filename, pdca->offset, pdca->length, pdca->nrows);
      }

      iret = IODCA_getpos(filename, offset, pdca->length, pchain->iodca, 
			  pdca->colname, pchain->tblname, pdca->poolno, pchain);
      if (iret >= 0) {
	const int whence = 1; /* SEEK_CUR */
	int ioff = offset - pchain->iodca->offset;

	cma_seekb_(&pchain->iodca->unit, &ioff, &whence, &iret);
	if (iret < 0) {
	  errflg = -3;
	  goto error_processing;
	}

	cma_readb_(&pchain->iodca->unit, ptr, &pdca->length, &iret);
	if (iret != pdca->length) {
	  errflg = -4;
	  goto error_processing;
	}

	pchain->iodca->offset = offset + pdca->length; /* current data position */
	rc = pdca->length;
      } 
      else {
	errflg = -1;
	goto error_processing;
      }

    error_processing:
      if (errflg) {
	fprintf(stderr,
"***Error: Unable to fetch data column='%s%s%s' of pool#%d from file='%s' : last iret=%d, errflg=%d\n",
		pdca->colname, 
		(pchain && pchain->tblname) ? "@" : "",
		(pchain && pchain->tblname) ? pchain->tblname : "",
		pdca->poolno, filename, iret, errflg);
	return errflg;
      }
    }
    if (allocated_filename) { /* for the next time */
      char *refname = STRDUP(pdca->filename);
      /*
      fprintf(stderr,"Fetch_Raw_Data(pchain=0x%x,pdca=0x%x):",pchain,pdca);
      fprintf(stderr," filename (truename) ='%s', refname='%s'\n",filename,refname);
      */
      /* do the favor for every file that has the same char. string in pdca->filename */
      if (pchain) {
	dca_t *Pdca = pchain->dca;
	int j;
	for (j=0; j<pchain->dcalen; j++) {
	  if (strequ(Pdca->filename,refname)) {
	    FREE(Pdca->filename);
	    Pdca->filename = STRDUP(filename);
	  }
	  Pdca++;
	}
      }
      FREE(refname);
      FREE(filename);
    } /* if (allocated_filename) */
  }
  return rc;
}

PRIVATE void
swap_nothing(void *v, const int *vlen) { }

#define SWAPIT(type, nonfpe_type, swapfunc) \
{ \
  if (idx && idxlen > 0) { \
    int j; \
    /* Using types that do not trigger SIGFPEs when doing d[j] = vdata[idx[j]] */ \
    /* SIGFPEs are possible especially when getting data from different endian */ \
    /* Please note that sizeof(type) must be the the same as sizeof(nonfpe_type) !! */ \
    const nonfpe_type *vdata = data; \
    nonfpe_type *d = NULL; \
    if (sizeof(type) != sizeof(nonfpe_type)) { \
      fprintf(stderr,"***Programming error: sizeof(%s) = %d not equal to sizeof(%s) = %d\n", \
                     #type, sizeof(type), #nonfpe_type, sizeof(nonfpe_type)); \
      RAISE(SIGABRT); \
    } \
    ALLOC(d,idxlen); \
    for (j=0; j<idxlen; j++) { \
      d[j] = vdata[idx[j]]; \
    } \
    data = d; \
    nrows = idxlen; \
  } \
  if (swp) swapfunc(data, &nrows); \
}

PRIVATE void *
Byte_Swap(void *data, 
	  int nrows, 
	  uint dtnum,
	  int swp,
	  const int idx[],
	  int idxlen,
	  const char *dtname,
	  const char *colname,
	  const char *tblname)
{
  if (nrows > 0) {
    if (dtnum == DATATYPE_REAL8) {
      SWAPIT(double, u_ll_t, swap8bytes_);
    }
    else if (dtnum == DATATYPE_INT4) {
      SWAPIT(int, int, swap4bytes_);
    }
    else if (dtnum == DATATYPE_LINKOFFSET) {
      SWAPIT(linkoffset_t, linkoffset_t, swap4bytes_);
    }
    else if (dtnum == DATATYPE_LINKLEN) {
      SWAPIT(linklen_t, linklen_t, swap4bytes_);
    }
    else if (dtnum == DATATYPE_YYYYMMDD) {
      SWAPIT(yyyymmdd, yyyymmdd, swap4bytes_);
    }
    else if (dtnum == DATATYPE_HHMMSS) {
      SWAPIT(hhmmss, hhmmss, swap4bytes_);
    }
    else if (dtnum == DATATYPE_BITFIELD) {
      SWAPIT(int, int, swap4bytes_);
    }
    else if (dtnum == DATATYPE_STRING) {
      SWAPIT(string, u_ll_t, swap8bytes_);
    }
    else if (dtnum == DATATYPE_BUFR) {
      SWAPIT(bufr, bufr, swap4bytes_);
    }
    else if (dtnum == DATATYPE_GRIB) {
      SWAPIT(grib, grib, swap4bytes_);
    }
    else if (dtnum == DATATYPE_UINT4) {
      SWAPIT(unsigned int, unsigned int, swap4bytes_);
    }
    else if (dtnum == DATATYPE_REAL4) {
      SWAPIT(float, unsigned int, swap4bytes_);
    }
    else if (dtnum == DATATYPE_INT2) {
      SWAPIT(short int, short int, swap2bytes_);
    }
    else if (dtnum == DATATYPE_UINT2) {
      SWAPIT(unsigned short int, unsigned short int, swap2bytes_);
    }
    else if (dtnum == DATATYPE_INT1) {
      SWAPIT(char, char, swap_nothing);
    }
    else if (dtnum == DATATYPE_UINT1) {
      SWAPIT(unsigned char, unsigned char, swap_nothing);
    }
    else {
      fprintf(stderr,
	      "***Fatal error in Byte_Swap[%s:%d]: Unsupported type; dtnum=0x%x for %s:%s@%s\n",
	      __FILE__,__LINE__,dtnum,
	      dtname,colname,tblname);
      raise(SIGABRT);
    }
  }
  return data;
}

#define CONVIT(type) \
{ \
  type *d; \
  if (idx && idxlen > 0) { \
    ALLOC(d,idxlen); \
    if (const_value) { \
      type c = *const_value; \
      for (j=0; j<idxlen; j++) d[j] = c; \
    } \
    else { \
      for (j=0; j<idxlen; j++) d[j] = data[idx[j]]; \
    } \
    nrows = idxlen; \
  } \
  else { \
    if (const_value) { \
      type c = *const_value; \
      ALLOC(d,nrows); \
      for (j=0; j<nrows; j++) d[j] = c; \
    } \
    else { \
      if (!fill_zeroth_cma && \
          (dtnum == DATATYPE_REAL8  || dtnum == DATATYPE_STRING)) { \
        d = (type *)data; \
      } \
      else { \
        ALLOC(d,nrows); \
        for (j=0; j<nrows; j++) d[j] = data[j]; \
      } \
    } \
  } \
  out_ptr = d; \
}

PRIVATE void *
Data_Conv(int fill_zeroth_cma,
	  double *Data, 
	  int nrows,
	  uint dtnum,
	  const double *const_value,
	  const int idx[],
	  int idxlen,
	  const char *dtname,
	  const char *colname,
	  const char *tblname)
{
  void *out_ptr = NULL;
  if (nrows > 0) {
    double *data = Data ? &Data[fill_zeroth_cma] : NULL;
    int j;
    if (dtnum == DATATYPE_REAL8) {
      CONVIT(double);
    }
    else if (dtnum == DATATYPE_INT4) {
      CONVIT(int);
    }
    else if (dtnum == DATATYPE_LINKOFFSET) {
      CONVIT(linkoffset_t);
    }
    else if (dtnum == DATATYPE_LINKLEN) {
      CONVIT(linklen_t);
    }
    else if (dtnum == DATATYPE_YYYYMMDD) {
      CONVIT(int);
    }
    else if (dtnum == DATATYPE_HHMMSS) {
      CONVIT(int);
    }
    else if (dtnum == DATATYPE_BITFIELD) {
      CONVIT(int);
    }
    else if (dtnum == DATATYPE_STRING) {
      CONVIT(string);
    }
    else if (dtnum == DATATYPE_BUFR) {
      CONVIT(bufr);
    }
    else if (dtnum == DATATYPE_GRIB) {
      CONVIT(grib);
    }
    else if (dtnum == DATATYPE_UINT4) {
      CONVIT(unsigned int);
    }
    else if (dtnum == DATATYPE_REAL4) {
      CONVIT(float);
    }
    else if (dtnum == DATATYPE_INT2) {
      CONVIT(short int);
    }
    else if (dtnum == DATATYPE_UINT2) {
      CONVIT(unsigned short int);
    }
    else if (dtnum == DATATYPE_INT1) {
      CONVIT(char);
    }
    else if (dtnum == DATATYPE_UINT1) {
      CONVIT(unsigned char);
    }
    else {
      fprintf(stderr,
  "***Fatal error in Data_Conv[%s:%d]: Unsupported datatype; dtnum=0x%x for %s:%s@%s\n",
	      __FILE__,__LINE__,dtnum,
	      dtname,colname,tblname);
      raise(SIGABRT);
    }
  }
  return out_ptr;
}


PRIVATE int
IsConst(const dca_t *pdca,
	const dca_chain_t *pchain,
	double *value)
{
  int rc = 0;
  double Value = 0;
  if (pdca && pchain) {
    if (pdca->nrows > 0) {
      FILE *do_trace = ODB_trace_fp();
      if (pdca->min == pdca->max) { 
	/* all values the same */
	Value = pdca->min;
	rc = 3;
	if (do_trace) DCA_Trace(-1,"IsConst: min == max",pdca,pchain,rc);
      }
      else if (pdca->nrows == pdca->nmdis) { 
	/* all values are (some sort of) missing data */
	int basetype = EXTRACT_BASETYPE(pdca->dtnum);
	if (basetype == 1) { /* an integer of some kind ==> NMDI */
	  pcma_get_mdis_(&Value, NULL); /* NMDI */
	  rc = 1;
	  if (do_trace) DCA_Trace(-1,"IsConst: all NMDI",pdca,pchain,rc);
	}
	else if (basetype == 2) { /* a real of some kind ==> RMDI */
	  pcma_get_mdis_(NULL, &Value); /* RMDI */
	  rc = 2;
	  if (do_trace) DCA_Trace(-1,"IsConst: all RMDI",pdca,pchain,rc);
	}
      }
    } /* if (pdca->nrows > 0) */
  }
  if (value) *value = Value;
  return rc;
}


PUBLIC void *
DCA_fetch(int handle,
	  const char *dbname,
	  const char *tblname,
	  const char *colname,
	  int poolno,
	  int unpack,
	  const int idx[],
	  int idxlen,
	  int *nrows,
	  int *nbytes)
{
  void *ptr = NULL;
  int Nrows = 0;
  int Nbytes = 0;
  if (handle > 0 && dbname && tblname && colname) {
    dca_chain_t *pchain = dca_chain;
    while (pchain) {
      if (pchain->handle == handle &&
	  strequ(pchain->dbname, dbname) &&
	  strequ(pchain->tblname, tblname)) {
	break;
      }
      pchain = pchain->next;
    }
    if (pchain && 
	poolno >= pchain->min_poolno && 
	poolno <= pchain->max_poolno) { /* poolno range found */
      uint hash = HashIs(colname);
      if (pchain->dca && pchain->dcalen > 0 &&
	  hash >= pchain->min_hash && hash <= pchain->max_hash) { /* even better! */
	FILE *do_trace = ODB_trace_fp();
	int errflg = 0;
	dca_t *pdca = pchain->dca;
	int j;
	for (j=0; j<pchain->dcalen; j++) {
	  if (pdca->poolno == poolno &&
	      pdca->hash == hash &&
	      strequ(pdca->colname, colname)) { /* ... and this is the exact match */
	    double value = 0;
	    int is_const = IsConst(pdca, pchain, &value);
	    if (is_const) {
	      /* Constant data is found based on DCA-record */
	      Nbytes = 0; /* indicates that no I/O was performed */
	      Nrows = pdca->nrows;
	      ptr = Data_Conv(0,NULL,Nrows,pdca->dtnum,&value,idx,idxlen,
			      pdca->dtname,pdca->colname,pchain->tblname);
	      if (idx && idxlen > 0) Nrows = idxlen;
	      if (DCA_DEBUG(0x2)) {
		fprintf(stderr,
"IsConst[db=%s, var=%s:%s%s%s, pool#%d, value=%.15g, nrows=%d, idx=0x%x, idxlen=%d] : ptr=0x%x (dtnum=0x%x)\n",
			dbname,
			pdca->dtname, pdca->colname,
			(pchain && pchain->tblname) ? "@" : "",
			(pchain && pchain->tblname) ? pchain->tblname : "",
			pdca->poolno, value, pdca->nrows,
			idx, idxlen,
			ptr, pdca->dtnum);
	      }
	    }
	    else {
	      char *chptr = NULL;
	      ALLOC(chptr,pdca->length);
	      Nrows = pdca->nrows;
	      if (do_trace) DCA_Trace(1,"Fetch_Raw_Data",pdca,pchain,pdca->length);
	      Nbytes = Fetch_Raw_Data(dbname,chptr,pdca,pchain);
	      if (do_trace) DCA_Trace(0,"Fetch_Raw_Data",pdca,pchain,Nbytes);
	      if (Nbytes != pdca->length) {
		/* error */
		Nbytes = -pdca->length;
		FREE(chptr);
		errflg = -1;
		goto error_processing;
	      }
	      if (chptr && Nrows > 0) {
		if (unpack) { /* unpack data into type-specific array */
		  /* the "logic" borrowed from ../tools/dcagen.c */
		  void *vptr = NULL;
		  uint pmethod = pdca->pmethod_actual;
		  uint dtnum = pdca->dtnum;
		  uint word = pmethod + 256U * dtnum;
		  int can_swp_data = EXTRACT_SWAPPABLE(word);
		  int column_is_big_endian = (pdca->is_little == 0) ? 1 : 0;
		  int column_is_little_endian = (pdca->is_little == 1) ? 1 : 0;
		  int byteswap_needed = ((i_am_little && column_is_big_endian) || 
					 (!i_am_little && column_is_little_endian));
		  int swp = byteswap_needed;
		  if (swp) swp = can_swp_data;
		  if (pmethod == 0) { /* data is not packed */
		    if (swp || (idx && idxlen > 0)) {
		      if (do_trace) DCA_Trace(1,"Byte_Swap",pdca,pchain,idxlen);
		      vptr = Byte_Swap(chptr,Nrows,dtnum,swp,idx,idxlen,
				       pdca->dtname,pdca->colname,pchain->tblname);
		      if (idx && idxlen > 0) {
			Nrows = idxlen;
			FREE(chptr);
		      }
		      if (do_trace) DCA_Trace(0,"Byte_Swap",pdca,pchain,swp);
		    }
		    else {
		      vptr = chptr;
		    }
		  }
		  else { /* data is indeed packed */
		    int iret, packed_count;
		    double *cma = NULL;
		    int lencma = Nrows + 1;
		    const int fill_zeroth_cma = 0;
		    ALLOC(cma,lencma);
		    if (do_trace) DCA_Trace(1,"pcma2cma_",pdca,pchain,lencma);
		    pcma2cma_(&can_swp_data,
			      (const unsigned int *)chptr,
			      &Nbytes,
			      idx, &idxlen, &fill_zeroth_cma,
			      cma,
			      &lencma,
			      &packed_count,
			      &iret);
		    if (do_trace) DCA_Trace(0,"pcma2cma_",pdca,pchain,packed_count);
		    FREE(chptr);
		    if (iret < 0) {
		      /* error */
		      fprintf(stderr,
			      "***Error: Cannot unpack column='%s%s%s' : iret=%d, errflg=%d\n",
			      pdca->colname,
			      pchain->tblname ? "@" : "",
			      pchain->tblname ? pchain->tblname : "",
			      iret, errflg);
		      errflg = -2;
		      FREE(cma);
		      goto error_processing;
		    }
		    swp = 0; /* All byteswapping already done */
		    if (DCA_DEBUG(0x32)) {
		      int jj, jjmax = MIN(3,Nrows);
		      fprintf(stderr,
			      "Start of cma[] follows for %s:%s@%s at pool#%d (dtnum=0x%x): nrows=%d, lencma=%d\n\tcma[jj]/swap=",
			      pdca->dtname,pdca->colname,pchain->tblname,pdca->poolno,
			      pdca->dtnum,Nrows,lencma);
		      for (jj=0; jj<=jjmax; jj++) {
			const int one = 1;
			double cmaswap = cma[jj];
			swap8bytes_(&cmaswap, &one);
			fprintf(stderr," [jj=%d:%.20g/%.20g]",jj,cma[jj],cmaswap);
		      }
		      fprintf(stderr,"\n");
		    } /* if (DCA_DEBUG(0x32)) */
		    if (do_trace) DCA_Trace(1,"Data_Conv",pdca,pchain,idxlen);
		    vptr = Data_Conv(fill_zeroth_cma,cma,Nrows,dtnum,NULL,idx,idxlen,
				     pdca->dtname,pdca->colname,pchain->tblname);
		    if (idx && idxlen > 0) Nrows = idxlen;
		    if (do_trace) DCA_Trace(0,"Data_Conv",pdca,pchain,can_swp_data);
		    if (DCA_DEBUG(0x32)) {
		      if (pdca->dtnum == DATATYPE_REAL8) {
			double *dptr = vptr;
			int jj, jjmax = MIN(3,Nrows);
			fprintf(stderr,
"Start of vptr[]@0x%x (cma@0x%x) follows for %s:%s@%s at pool#%d (REAL8:dtnum=0x%x): nrows=%d, idxlen=%d\n\tvptr[jj]/swap=",
				vptr, cma,
				pdca->dtname,pdca->colname,pchain->tblname,pdca->poolno,
				pdca->dtnum,Nrows,idxlen);
			for (jj=0; jj<jjmax; jj++) {
			  const int one = 1;
			  double dswap = dptr[jj];
			  swap8bytes_(&dswap, &one);
			  fprintf(stderr," [jj=%d:%.20g/%.20g]",jj,dptr[jj],dswap);
			}
			fprintf(stderr,"\n");
		      }
		      else if (pdca->dtnum == DATATYPE_INT4) {
			int *dptr = vptr;
			int jj, jjmax = MIN(3,Nrows);
			fprintf(stderr,
"Start of vptr[]@0x%x (cma@0x%x) follows for %s:%s@%s at pool#%d (INT4:dtnum=0x%x): nrows=%d, idxlen=%d\n\tvptr[jj]/swap=",
				vptr, cma,
				pdca->dtname,pdca->colname,pchain->tblname,pdca->poolno,
				pdca->dtnum,Nrows,idxlen);
			for (jj=0; jj<jjmax; jj++) {
			  const int one = 1;
			  int dswap = dptr[jj];
			  swap4bytes_(&dswap, &one);
			  fprintf(stderr," [jj=%d:%d/%d]",jj,dptr[jj],dswap);
			}
			fprintf(stderr,"\n");
		      }
		    } /* if (DCA_DEBUG(0x32)) */
		    if (cma != vptr) FREE(cma);
		  }
		  ptr = vptr;
		}
		else {
		  ptr = chptr;
		}
	      }
	      else {
		ptr = chptr;
	      } /* if (chptr && Nrows > 0) ... else ... */
	    }
	    break; /* for (j=0; j<pchain->dcalen; j++) */
	  } /* if (pdca->poolno == poolno && ... */
	  pdca++;
	} /* for (j=0; j<pchain->dcalen; j++) */
      error_processing:
	if (errflg) {
	  fprintf(stderr,"***Error in DCA_fetch: errflg = %d\n",errflg);
	  raise(SIGABRT);
	}
      } /* if (pchain->dca && pchain->dcalen > 0) */
    } /* if (pchain) */
  }
  if (nrows)  *nrows  = Nrows;
  if (nbytes) *nbytes = Nbytes;
  return ptr;
}


PUBLIC void
DCA_debugprt(FILE *fp,
	     int handle,
	     const char *dbname,
	     const char *tblname,
	     const char *colname,
	     int poolno)
{
  if (fp && handle > 0 && dbname && tblname) {
    dca_chain_t *pchain = dca_chain;
    if (*tblname == '@') tblname++;
    while (pchain) {
      if (pchain->handle == handle &&
	  strequ(pchain->dbname, dbname) &&
	  strequ(pchain->tblname, tblname)) {
	break;
      }
      pchain = pchain->next;
    }
    if (pchain) { /* found it !! */
      int j;
      dca_t *pdca = pchain->dca;
      fprintf(fp,
	      "DCA_debugprt(handle=%d, dbname=%s, tblname=%s, poolno=%d, colname=%s)\n",
	      handle, dbname, tblname, poolno, colname ? colname : "<any>");
      for (j=0; j<pchain->dcalen; j++) {
	if ((poolno == -1 || pdca->poolno == poolno) &&
	    (!colname || strequ(pdca->colname,colname))) {
	  fprintf(fp,
		  "col#%d, hash=%u, name='%s', type='%s', typenum=(0x%x;%u), file='%s', pool#%d\n",
		  pdca->colnum, pdca->hash, pdca->colname, pdca->dtname, pdca->dtnum, pdca->dtnum,
		  pdca->filename, pdca->poolno);
	  fprintf(fp,
		  "\t(offset,length)=(%llu,%d), pmethods=(%d,%d), nrows=%d, nMDIs=%d\n",
		  pdca->offset, pdca->length,
		  pdca->pmethod, pdca->pmethod_actual,
		  pdca->nrows, pdca->nmdis);
	  fprintf(fp,
		  "\t(avg,min,max)=(%.15g,%.15g,%.15g), is little-endian ? %s\n",
		  pdca->avg, pdca->min, pdca->max, 
		  pdca->is_little ? "yes" : "no");
	}
	pdca++;
      } /* for (j=0; j<pchain->dcalen; j++) */
    } /* if (pchain) */
  }
}
