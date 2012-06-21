#include "odb.h"

PRIVATE int ignore_poolmasking = 1; /* After 7/3/2002/SS must be ACTIVATED by
				       export ODB_IGNORE_POOLMASKING=0 */

XPRIVATE ODB_PoolMask *first_pm = NULL;
XPRIVATE ODB_PoolMask *last_pm = NULL;

#define IT (it-1)

PRIVATE int nperm = 0;
PRIVATE int *perm_list = NULL;

#define SETPM(poolno, onoff) \
( (perm_list && (poolno >= 1 && poolno <= nperm)) ? \
  (perm_list[poolno] & onoff) : ((nperm > 0) ? 0 : onoff ) )

PRIVATE int
permanent_poolmask(const char *dbname,
		   int npools)
{
  /* 
     This routine will enable to set the PERMANENT poolmask for the given execution;
     Set f.ex. export ODB_PERMANENT_POOLMASK="1 7 8 10"
     and in the given run you will NEVER access any other pool than specified in the list ;
     Applies to ALL opened databases at the same time ;

     ** Refine this into per dbname later **
   */

  int maxval = 0;
  char *perm_pm = getenv("ODB_PERMANENT_POOLMASK");
  int myproc = 0;
  codb_procdata_(&myproc, NULL, NULL);

  if (perm_pm) {
    int cnt, val;
    int n = 0;
    char *ca = STRDUP(perm_pm);
    int ca_len = strlen(ca);
    char *c;

    c = ca;
    if (c) {
      while (*c) {
	if (isspace(*c) || *c == ',') *c = ' ';
	c++;
      }
    }

    c = ca;
    if (c) {
      while (*c) {
	while (*c == ' ') c++;
	if (!*c) break;
	cnt = sscanf(c, "%d", &val);
	if (cnt != 1) break;
	if (val > 0) n++;
	maxval = MAX(maxval, val);
	c++; 
	if (!*c || (int)(c - ca) >= ca_len) break;
	c = strchr(c,' ');
      } /* while (*c) */
    }

    nperm = MIN(maxval, npools);
    FREE(perm_list);
    CALLOC(perm_list, nperm+1);

    if (n > 0) {
      int j;

      n = 0;
      c = ca;
      while (*c) {
	while (*c == ' ') c++;
	if (!*c) break;
	cnt = sscanf(c, "%d", &val);
	if (cnt != 1) break;
	if (val > 0 && val <= nperm) {
	  perm_list[val] = 1;
	  n++;
	}
	c++; 
	if (!*c || (int)(c - ca) >= ca_len) break;
	c = strchr(c+1,' ');
      } /* while (*c) */

      if (myproc == 1) {
	fprintf(stderr,
	"***Warning: Only the following pools will be accessed (dbname='%s', count=%d, nperm=%d)\n", 
	dbname, n, nperm);
	fprintf(stderr,
		"            ODB_PERMAMENT_POOLMASK=%s\n==>",perm_pm);
	for (j=1; j<=nperm; j++) {
	  if (perm_list[j]) fprintf(stderr," %d", j);
	} /* for (j=0; j<nperm; j++) */
	fprintf(stderr,"\n");
      }
    } /* if (n > 0) */

    FREE(ca);
  }
  else {
    /*
    if (myproc == 1) 
      fprintf(stderr,"***Warning: No permanent poolmask supplied (dbname='%s', npools=%d)\n", 
	      dbname, npools);
    */
  }
  return maxval;
}

ODB_PoolMask *
ODB_get_poolmask_by_handle(int handle)
{
  ODB_PoolMask *pm = NULL;
  ODB_PoolMask *p = first_pm;
  while (p) {
    if (p->handle == handle) {
      pm = p;
      break;
    }
    p = p->next;
  }
  return pm;
}


void
codb_toggle_poolmask_(const int *handle, const int *onoff, int *oldvalue)
{
  /* Disable/enable poolmask testing w/o touching poolmask[] itself */
  ODB_PoolMask *pm = ODB_get_poolmask_by_handle(*handle);
  if (oldvalue) *oldvalue = -1; /* undefined */
  if (pm) {
    int it = get_thread_id_();
    if (oldvalue) *oldvalue = pm->poolmask[IT][0]; /* old value */
    pm->poolmask[IT][0] = (*onoff > 0) ? 1 : 0;
  }
}

void
codb_print_poolmask_(const int *handle, const int *ithread)
{
  ODB_PoolMask *pm = ODB_get_poolmask_by_handle(*handle);
  if (pm) {
    char *buf;
    int buflen;
    int it = *ithread;
    int inumt = get_max_threads_();
    int j, npools;
    int j1, j2;
    int myproc = 0;
    codb_procdata_(&myproc, NULL, NULL);
    npools = pm->npools;
    if (it >= 1 && it <= inumt) { j1 = it; j2 = it;    }
    else                        { j1 =  1; j2 = inumt; }
    fprintf(stderr,
	    "%d: codb_print_poolmask_() for h=%d, thread range [%d..%d]; pm=0x%x; nperm=%d\n",
	    myproc, *handle, j1, j2, pm, nperm);
    buflen = (1 + npools) * 12 + 200;
    ALLOC(buf, buflen);
    for (it=j1; it<=j2; it++) {
      char *c = buf;
      int inc = sprintf(c,
			"%d: it=%d: pm[0]=%d --> pm[1..%d]=\n%d:  ",
			myproc,it,pm->poolmask[IT][0],npools,myproc);
      c += inc;
      for (j=1; j<=npools; j++) {
	inc = sprintf(c,"%d ",pm->poolmask[IT][j]);
	c += inc;
	if (j%32 == 0 && j<npools) {
	  inc = sprintf(c,"\n%d:  ",myproc);
	  c += inc;
	}
      }
      fprintf(stderr,"%s\n", buf);
    }
    FREE(buf);
  }
}

void
codb_reset_poolmask_(const int *handle, const int *ithread)
{
  ODB_PoolMask *pm = ODB_get_poolmask_by_handle(*handle);
  if (pm) {
    int it = *ithread;
    int j, npools;
    npools = pm->npools;
    if (pm->poolmask[IT][0] != 0) {
      /* Poolmasking is OFF by default i.e. poolmask is NOT checked, 
	 unless permanent poolmask has been employed */
      pm->poolmask[IT][0] = (nperm > 0) ? 1 : 0;
      for (j=1; j<=npools; j++) {
	/* If Poolmasking was ON, then EXCLUDE all pools by default */
	/* Pool number j will NOT be processed, unless poolmasking is OFF */
	pm->poolmask[IT][j] = SETPM(j,0);
      }
    } /* if (pm->poolmask[IT][0] != 0) */
  }
}

void
codb_end_poolmask_(const int *handle)
{
  ODB_PoolMask *pm = ODB_get_poolmask_by_handle(*handle);
  if (pm) {
    const int version = 0;
    const int idummy = -1;

    /* Release pool_list-space(s), if allocated, with version == 0 */

    apply_poolmasking_(handle, &version, 
		       "", &idummy,
                       &idummy, &idummy, &idummy, &idummy,
		       &idummy, &idummy, &idummy
		       ,0);

    FREE(pm->dbname);
  }
}

void
codb_init_poolmask_(const int *handle,
		    const char *dbname,
		    const int *num_poolnos_in
		    /* Hidden arguments */
		    ,int dbname_len)
{
  int it, inumt, j, npools;
  ODB_PoolMask *pm;
  static boolean first_time = 1;
  DECL_FTN_CHAR(dbname);

  ALLOC_FTN_CHAR(dbname);

  npools = *num_poolnos_in;

  if (first_time) {
    char *p = getenv("ODB_IGNORE_POOLMASKING");
    int value = p ? atoi(p) : ignore_poolmasking;
    ignore_poolmasking = (value != 0) ? 1 : 0;
    if (ignore_poolmasking) {
      int myproc = 0;
      codb_procdata_(&myproc, NULL, NULL);
      if (myproc == 1) fprintf(stderr,"***Warning: Poolmasking ignored altogether\n");
    }
    first_time = 0;
  }

  if (!ignore_poolmasking) (void) permanent_poolmask(p_dbname, npools);

  /* Pointer pm doesn't get initialized at all 
     ==> behaves as if poolmasking doesn't exist at all */
  if (ignore_poolmasking) goto finish;

  inumt = get_max_threads_();

  pm = ODB_get_poolmask_by_handle(*handle);
  if (!pm) {
    ALLOC(pm, 1);
    pm->handle = *handle;
    pm->dbname = NULL;
    pm->inumt = inumt;
    pm->npools = 0;
    pm->poolmask = NULL;
    pm->next = last_pm;
    last_pm = pm;
    if (!first_pm) first_pm = pm;
  }

  FREE(pm->dbname);
  pm->dbname = STRDUP(p_dbname);
  pm->inumt = inumt;
  pm->npools = npools;

  if (pm->poolmask) {
    for (it=1; it<=inumt; it++) {
      FREE(pm->poolmask[IT]);
    }
    FREE(pm->poolmask);
  }

  ALLOC(pm->poolmask, inumt);
  for (it=1; it<=inumt; it++) {
    ALLOC(pm->poolmask[IT], 1 + npools);
    /* Poolmasking is still uninitialized, but the
       subsequent codb_reset_poolmask_() will do the job */
    pm->poolmask[IT][0] = -1;
    codb_reset_poolmask_(handle, &it);
  }

 finish:
  FREE_FTN_CHAR(dbname);
}


void
codb_get_poolmask_(const int *handle,
		   const int *num_poolnos_in,
		         int  poolnos[],
		         int *poolmask_set,
		         int *num_poolnos_out)
{
  ODB_PoolMask *pm = ODB_get_poolmask_by_handle(*handle);
  *poolmask_set = -1;
  *num_poolnos_out = 0;
  if (pm) {
    int it = get_thread_id_();
    int j, npools;
    npools = MIN(*num_poolnos_in, pm->npools);
    for (j=1; j<=npools; j++) {
      poolnos[j-1] = pm->poolmask[IT][j];
    }
    *poolmask_set = pm->poolmask[IT][0];
    *num_poolnos_out = npools;
  }
}


void
codb_set_poolmask_(const int *handle,
		   const int *num_poolnos_in,
		   const int  poolnos[],
		   const int *onoff)
{
  ODB_PoolMask *pm = ODB_get_poolmask_by_handle(*handle);
  if (pm) {
    int OnOff = *onoff;
    int it = get_thread_id_();
    int j, npools;
    codb_reset_poolmask_(handle, &it);
    npools = *num_poolnos_in;
    for (j=0; j<npools; j++) {
      int poolno = poolnos[j];
      if (poolno >= 1 && poolno <= pm->npools) {
	/* include (= On i.e. 1) / exclude (= Off i.e. 0) 
	   the pool number "poolno" from the execution */
	pm->poolmask[IT][poolno] = SETPM(poolno,OnOff); 
      }
    }
    pm->poolmask[IT][0] = 1;
  }
}

void
codb_poolmasking_status_(const int *handle,
			 int *retcode)
{
  int rc = 0; /* i.e. poolmasking is OFF */
  if (!ignore_poolmasking) {
    ODB_PoolMask *pm = ODB_get_poolmask_by_handle(*handle);
    if (pm) rc = 1; /* is ON */
  }
  *retcode = rc;
}
