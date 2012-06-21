#include "odb.h"

XPRIVATE ODB_PoolMask *first_pm = NULL;
XPRIVATE ODB_PoolMask *last_pm = NULL;

#define IT (it-1)

PRIVATE int nperm = 0;
PRIVATE int *perm_list = NULL;

#define SETPM(poolno, onoff) \
( (perm_list && (poolno >= 1 && poolno <= nperm)) ? \
  (perm_list[poolno] & onoff) : ((nperm > 0) ? 0 : onoff ) )

PRIVATE int
permanent_poolmask()
{
  /* 
     This routine will enable to set the PERMANENT poolmask for the given execution;
     Set f.ex. export ODB_PERMANENT_POOLMASK="1 7 8 10"
     and in the given run you will NEVER access any other pool than specified in the list ;
     Applies to ALL opened databases at the same time ;

     *** Not implemented yet ***
   */

  int maxval = 0;
  char *perm_pm = getenv("ODB_PERMANENT_POOLMASK");
  if (perm_pm) {
    int cnt, val;
    int n = 0;
    char *c = perm_pm;

    while (c) {
      while (c && (*c == ' ')) c++;
      cnt = sscanf(c, "%d", &val);
      if (cnt != 1) break;
      if (val > 0) n++;
      maxval = MAX(maxval, val);
      c = strchr(c+1,' ');
    } /* while (c) */

    nperm = maxval;
    CALLOC(perm_list, nperm+1);

    if (n > 0) {
      int j;
      int myproc = 0;
      codb_procdata_(&myproc, NULL, NULL);

      n = 0;
      c = perm_pm;
      while (c) {
	while (c && (*c == ' ')) c++;
	cnt = sscanf(c, "%d", &val);
	if (cnt != 1) break;
	if (val > 0 && val <= nperm) {
	  perm_list[val] = 1;
	  n++;
	}
	c = strchr(c+1,' ');
      } /* while (c) */

      if (myproc == 1) {
	fprintf(stderr,"***Warning: Only the following pools will be accessed (count=%d, nperm=%d)\n", n, nperm);
	fprintf(stderr,"            ODB_PERMAMENT_POOLMASK=%s\n==>",perm_pm);
	for (j=1; j<=nperm; j++) {
	  if (perm_list[j]) fprintf(stderr," %d", j);
	} /* for (j=0; j<nperm; j++) */
	fprintf(stderr,"\n");
      }
    } /* if (n > 0) */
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
  /* Applicable only if NO permanent poolmask has been defined */
  ODB_PoolMask *pm = ODB_get_poolmask_by_handle(*handle);
  *oldvalue = -1; /* undefined */
  if (pm && nperm == 0) {
    int it = get_thread_id_();
    *oldvalue = pm->poolmask[IT][0]; /* old value */
    pm->poolmask[IT][0] = (*onoff > 0) ? 1 : 0;
  }
}


void
codb_reset_poolmask_(const int *handle)
{
  ODB_PoolMask *pm = ODB_get_poolmask_by_handle(*handle);
  if (pm) {
    int it = get_thread_id_();
    int j, npools;
    npools = pm->npools;
    if (pm->poolmask[IT][0] != 0) {
      /* Poolmasking is OFF by default i.e. poolmask is NOT checked, unless permanent poolmask exists */
      pm->poolmask[IT][0] = (nperm > 0) ? 1 : 0;
      for (j=1; j<=npools; j++) {
	/* If Poolmasking was ON, then EXCLUDE all pools by default */
	pm->poolmask[IT][j] = SETPM(j,0);  /* Means: pool#j will NOT be processed, unless poolmasking is OFF */
      }
    } /* if (pm->poolmask[IT][0] != 0) */
  }
}


void
codb_init_poolmask_(const int *handle,
		    const int *poolnos_in)
{
  int it;
  int inumt = get_max_threads_();
  int j;
  ODB_PoolMask *pm;
  static boolean first_time = 1;
  static int ignore_poolmasking = 0;

  if (first_time) {
    char *p = getenv("ODB_IGNORE_POOLMASKING");
    int value = p ? atoi(p) : ignore_poolmasking;
    ignore_poolmasking = (value != 0) ? 1 : 0;
    if (ignore_poolmasking) {
      int myproc = 0;
      codb_procdata_(&myproc, NULL, NULL);
      if (myproc == 1) fprintf(stderr,"***Warning: Poolmasking ignored altogether\n");
    }
    if (!ignore_poolmasking) (void) permanent_poolmask();
    first_time = 0;
  }

  if (ignore_poolmasking) return; /* Pointer pm doesn't get initialized at all
				     ==> behaves as if poolmasking doesn't exist  at all */

  pm = ODB_get_poolmask_by_handle(*handle);
  if (!pm) {
    ALLOC(pm, 1);
    pm->handle = *handle;
    pm->inumt = inumt;
    pm->npools = 0;
    pm->poolmask = NULL;
    pm->next = last_pm;
    first_pm = last_pm = pm;
  }

  pm->npools = *poolnos_in;

  if (pm->poolmask) {
    for (it=1; it<=inumt; it++) {
      FREE(pm->poolmask[IT]);
    }
    FREE(pm->poolmask);
  }

  ALLOC(pm->poolmask, inumt);
  for (it=1; it<=inumt; it++) {
    ALLOC(pm->poolmask[IT], 1 + pm->npools);
    pm->poolmask[IT][0] = -1; /* Means: Poolmasking uninitialized; subsequent reset will do the job */
  }

  codb_reset_poolmask_(handle);
}


void
codb_get_poolmask_(const int *handle,
		   const int *poolnos_in,
		         int  poolnos[],
		         int *poolmask_set,
		         int *poolnos_out)
{
  int it = get_thread_id_();
  ODB_PoolMask *pm = ODB_get_poolmask_by_handle(*handle);
  *poolmask_set = -1;
  *poolnos_out = 0;
  if (pm) {
    int j, npools;
    npools = MIN(*poolnos_in, pm->npools);
    for (j=1; j<=npools; j++) {
      poolnos[j-1] = pm->poolmask[IT][j];
    }
    *poolmask_set = pm->poolmask[IT][0];
    *poolnos_out = npools;
  }
}


void
codb_set_poolmask_(const int *handle,
		   const int *poolnos_in,
		   const int  poolnos[])
{
  ODB_PoolMask *pm = ODB_get_poolmask_by_handle(*handle);
  if (pm) {
    int it = get_thread_id_();
    int j, npools;
    codb_reset_poolmask_(handle);
    npools = *poolnos_in;
    for (j=0; j<npools; j++) {
      if (poolnos[j] >= 1 && poolnos[j] <= pm->npools) {
	pm->poolmask[IT][poolnos[j]] = SETPM(poolnos[j],1); /* i.e. include pool# poolnos[j] in the execution */
      }
    }
    pm->poolmask[IT][0] = 1;
  }
}



