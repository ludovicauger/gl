
/* cmdbkeys.c */

#include "odb.h"

/* Fortran-callable functions to associate Fortran MDBxxx -keys
   with table/view columns at run-time */

/*--- Defines functions:

  Initialization (a scalar):
  CALL cmdb_reg('lat@hdr', 'MDBLAT', MDBLAT, it, rc)

  Initialization (a vector):
  CALL cmdb_vecreg('initial@update', 'MDBIOM0', MDBIOM0, 1, JPMXUP, it, rc)
  CALL cmdb_vecreg('LINK(body)@hdr', 'MLNK_hdr2body', MLNK_hdr2body, 1, 2, it, rc)

  Set MDBLAT to actual_column_index:
  CALL cmdb_set('lat@hdr', actual_column_index, it, rc)

  Reset all MDBxxx -keys to MDIDB:
  CALL cmdb_reset('*', reset_value, it, rc)

  Resets particular columns MDBxxx value to MDIDB:
  CALL cmdb_reset('lat@hdr', reset_value, it, rc)

  Inquire current value of MDBxxx -key:
  CALL cmdb_get('lat@hdr', get_value, it, rc)

  Debug printout to STDERR:
  CALL cmdb_debug(enforce=[0|1],message)

  Returns string 'MDBxxx' for a given column :
  character(len=*) cMDBxxx
  CALL cmdb_name('lat@hdr', cMDBxxx, rc)

 */


#ifndef MDB_HASHSIZE
#define MDB_HASHSIZE 1000
#endif

PRIVATE uint hashsize = 0;

typedef struct _MDB_Hash_Table {
  char *colname;
  char *mdbname;
  int *mdbkey; /* Note: Fortran INTEGER address */
  int it; /* thread id */
  struct _MDB_Hash_Table *collision;
} MDB_Hash_Table;

PRIVATE MDB_Hash_Table **hashtable = NULL;

PRIVATE uint hashmin = INT_MAX;
PRIVATE uint hashmax = 0;

PRIVATE uint
Hash(const uint u, const char *s)
{ 
  uint hashval = u;
  for (hashval = 0; *s ; s++) {
    hashval = (*s) + 31U * hashval;
  }
  hashval = hashval % hashsize;
  return hashval;
}


PRIVATE void
HashInit()
{
  if (!hashtable) {
    char *p = getenv("ODB_MDB_HASHSIZE");
    if (p) {
      hashsize = atoi(p);
      if (hashsize <= 0) hashsize = MDB_HASHSIZE;
    }
    else
      hashsize = MDB_HASHSIZE;
    CALLOC(hashtable, hashsize);
  }
}

PRIVATE MDB_Hash_Table *
NewEntry(void)
{
  MDB_Hash_Table *p;
  ALLOC(p, 1);
  p->colname = NULL;
  p->mdbname = NULL;
  p->mdbkey  = NULL;
  p->it = -1;
  p->collision = NULL;
  return p;
}


/*
  Returns string 'MDBxxx' for a given column :
  character(len=*) cMDBxxx
  CALL cmdb_name('lat@hdr', cMDBxxx, rc)
 */

PUBLIC void 
cmdb_name_(const char *colname,
	   char mdbname[],
	   int *retcode,
	   /* Hidden arguments */
	         int colname_len,
	   const int mdbname_len)
{
  int rc = 0;
  int it = 1;

  DECL_FTN_CHAR(colname);
  DECL_FTN_CHAR(mdbname);

  if (mdbname_len > 0) {
    uint index;
    MDB_Hash_Table *p;

    ALLOC_FTN_CHAR(colname);
    ALLOC_OUTPUT_FTN_CHAR(mdbname);

    if (!hashtable) HashInit();

    rc = index = Hash(it, p_colname);
    p = hashtable[index];

    if (p) {
      while (p->colname) {
	if (p->it == it && strequ(p->colname, p_colname)) {
	  strncpy(p_mdbname, p->mdbname, mdbname_len);
	  break; /* The first occurence will do */
	}
	if (p->collision) 
	  p = p->collision;
	else {
	  rc = -2;
	  goto finish; /* Unrecognized column name */
	}
      } /* while (p->colname) */  
    } /* if (p) */
    else {
      rc = -1;
      goto finish; /* Column not registered */
    }

  finish:
    COPY_2_FTN_CHAR(mdbname);
    FREE_FTN_CHAR(colname);
  }

  *retcode = rc;
}

/*
 */

/*---
  Initialization (a scalar):
  CALL cmdb_reg('lat@hdr', 'MDBLAT', MDBLAT, it, rc)
  ---*/

PUBLIC void
cmdb_reg_(const char *colname,
	  const char *mdbname,
	  int *mdbkey,
	  const int *it,
	  int *retcode,
	  /* Hidden arguments */
	  int colname_len,
	  int mdbname_len)
{
  int rc = 0;
  uint index;
  MDB_Hash_Table *p;
  DECL_FTN_CHAR(colname);
  DECL_FTN_CHAR(mdbname);

  if (!hashtable) HashInit();

  ALLOC_FTN_CHAR(colname);
  ALLOC_FTN_CHAR(mdbname);

  rc = index = Hash(*it, p_colname);
  hashmin = MIN(hashmin, index);
  hashmax = MAX(hashmax, index);

  p = hashtable[index];

  if (!p) {
    p = NewEntry();
    hashtable[index] = p;
  }
  
  while (p->colname) {
    if (p->it == *it && strequ(p->colname, p_colname)) {
      if (strequ(p->mdbname, p_mdbname)) {
	fprintf(stderr,
		"cmdb_reg_: colname='%s' on mdbname='%s' already registered at 0x%x\n",
		p_colname, p_mdbname, p->mdbkey);
	rc = -1;
	goto finish; /* Already in list */
      }
    }
    if (p->collision) 
      p = p->collision;
    else {
      p->collision = NewEntry();
      p = p->collision;
    }
  } /* while (p->colname) */

  p->colname = STRDUP(p_colname);
  p->mdbname = STRDUP(p_mdbname);
  p->mdbkey  = mdbkey;
  p->it      = *it;

 finish:
  FREE_FTN_CHAR(mdbname);
  FREE_FTN_CHAR(colname);

  *retcode = rc;
}

/*---
  Initialization (a vector):
  CALL cmdb_vecreg('initial@update', 'MDBIOM0', MDBIOM0, 1, JPMXUP, it, rc)
  CALL cmdb_vecreg('LINK(body)@hdr', 'MLNK_hdr2body', MLNK_hdr2body, 1, 2, it, rc)
  ---*/

PUBLIC void
cmdb_vecreg_(const char *colname,
	     const char *mdbname,
	     int vecmdbkey[],
	     const int *low,
	     const int *high,
	     const int *it,
	     int *retcode,
	     /* Hidden arguments */
	     int colname_len,
	     int mdbname_len)
{
  int rc = 0;
  int k1 = *low;
  int k2 = *high;
  DECL_FTN_CHAR(colname);
  DECL_FTN_CHAR(mdbname);

  ALLOC_FTN_CHAR(colname);
  ALLOC_FTN_CHAR(mdbname);

  if (k1 == 1 && k2 == 2 && strnequ(p_colname,"LINK(",5)) {
    /* We have to set up for LINKOFFSET (=1) and LINKLEN (=2) */
    char *col, *mdb;
    int *addr;
    int lencol, lenmdb;
    char *s = strchr(p_colname,'(');
    
    lencol = strlen("LINKOFFSET") + strlen(s) + 1;
    ALLOC(col, lencol);
    sprintf(col,"LINKOFFSET%s",s);
    lenmdb = strlen(p_mdbname) + 4;
    ALLOC(mdb, lenmdb);
    sprintf(mdb,"%s(1)",p_mdbname);
    addr = &vecmdbkey[k1-1];
    cmdb_reg_(col, mdb, addr, it, &rc, lencol, lenmdb);
    FREE(col);
    FREE(mdb);
    if (rc < 0) goto finish;

    lencol = strlen("LINKLEN") + strlen(s) + 1;
    ALLOC(col, lencol);
    sprintf(col,"LINKLEN%s",s);
    lenmdb = strlen(p_mdbname) + 4;
    ALLOC(mdb, lenmdb);
    sprintf(mdb,"%s(2)",p_mdbname);
    addr = &vecmdbkey[k2-1];
    cmdb_reg_(col, mdb, addr, it, &rc, lencol, lenmdb);
    FREE(col);
    FREE(mdb);
    if (rc < 0) goto finish;
  }
  else if (k1 <= k2) {
    char *col, *mdb;
    int *addr;
    int lencol, lenmdb;
    int k;
    char *s = strchr(p_colname,'@');
    char *str;
    char *p;
    double d;
    int numdigits;

    if (!s) {
      fprintf(stderr,
	      "cmdb_vecreg_: colname='%s' for mdbname='%s' has no '@'-sign\n",
	      p_colname, p_mdbname);
      rc = -1;
      goto finish;
    }

    str = STRDUP(p_colname);
    p = strchr(str,'@');
    *p = '\0';

    d = ABS(MAX(ABS(k1), ABS(k2)));
    d = MAX(d,1);
    numdigits = log10(d) + 1;

    lencol = strlen(str) + strlen(p+1) + numdigits + 4;
    ALLOC(col, lencol);

    lenmdb = strlen(p_mdbname) + numdigits + 3;
    ALLOC(mdb, lenmdb);

    if (k1 < 0) {
      int kend = MIN(k2,-1);
      for (k=k1; k<=kend; k++) {
	sprintf(col,"%s__%d@%s",str,ABS(k),p+1);
	sprintf(mdb,"%s(%d)",p_mdbname,ABS(k));
	addr = &vecmdbkey[k-1];
	cmdb_reg_(col, mdb, addr, it, &rc, strlen(col), strlen(mdb));
	if (rc < 0) break;
      }
      k1 = 0;
    }

    if (rc == 0 && k1 >= 0) {
      for (k=k1; k<=k2; k++) {
	sprintf(col,"%s_%d@%s",str,k,p+1);
	sprintf(mdb,"%s(%d)",p_mdbname,k);
	addr = &vecmdbkey[k-1];
	cmdb_reg_(col, mdb, addr, it, &rc, strlen(col), strlen(mdb));
	if (rc < 0) break;
      }
    }

    FREE(mdb);
    FREE(col);
    FREE(str);

    if (rc < 0) goto finish;
  }
  else {
    fprintf(stderr,
	    "cmdb_vecreg_: start index=%d greater than end index=%d in colname='%s', mdbname='%s'\n",
	    k1, k2,
	    p_colname, p_mdbname);
    rc = -2;
    goto finish;
  }

 finish:
  FREE_FTN_CHAR(mdbname);
  FREE_FTN_CHAR(colname);

  *retcode = rc;
}

/*---
  Set MDBLAT to actual_column_index:
  CALL cmdb_set('lat@hdr', actual_column_index, it, rc)
  ---*/


PUBLIC void
cmdb_set_(const char *colname,
	  const int *actual_column_index,
	  const int *it,
	  int *retcode,
	  /* Hidden arguments */
	  int colname_len)
{
  int rc = 0;
  int count = 0;
  uint index;
  MDB_Hash_Table *p;
  DECL_FTN_CHAR(colname);

  if (!hashtable) HashInit();

  ALLOC_FTN_CHAR(colname);

  rc = index = Hash(*it, p_colname);
  p = hashtable[index];

  if (!p) {
    fprintf(stderr,
	    "cmdb_set_: Unregistered column '%s'\n",
	    p_colname);
    rc = -1;
    goto finish; /* Unregistered column name */
  }
  
  while (p->colname) {
    if (p->it == *it && strequ(p->colname, p_colname)) {
      *p->mdbkey = *actual_column_index;
      count++;
    }
    if (p->collision) p = p->collision;
    else break;
  } /* while (p->colname) */

  if (count == 0) {
    fprintf(stderr,
	    "cmdb_set_: Column '%s' not registered\n",
	    p_colname);
    rc = -2;
    goto finish; /* Column not found */
  }

 finish:
  FREE_FTN_CHAR(colname);

  *retcode = rc;
}



/*---
  Reset all MDBxxx -keys to MDIDB:
  CALL cmdb_reset('*', reset_value, it, rc)

  Resets particular columns MDBxxx value to MDIDB:
  CALL cmdb_reset('lat@hdr', reset_value, it, rc)
  ---*/


PUBLIC void
cmdb_reset_(const char *colname,
	    int *reset_value,
	    const int *it,
	    int *retcode,
	    /* Hidden arguments */
	    int colname_len)
{
  int rc = 0;
  DECL_FTN_CHAR(colname);

  if (!hashtable) HashInit();

  ALLOC_FTN_CHAR(colname);

  if (strequ(p_colname,"*")) {
    uint j;
    for (j=hashmin; j<=hashmax; j++) {
      MDB_Hash_Table *p = hashtable[j];
      while (p) {
	if (p->it == *it && p->mdbkey) *p->mdbkey = *reset_value;
	p = p->collision;
      } /* while (p) */
    } /* for (j=hashmin; j<=hashmax; j++) */
  }
  else {
    cmdb_set_(p_colname, reset_value, it, &rc, strlen(p_colname));
  }

 finish:
  FREE_FTN_CHAR(colname);

  *retcode = rc;
}


/*---
  Inquire current value of MDBxxx -key:
  CALL cmdb_get('lat@hdr', get_value, it, rc)
  ---*/


PUBLIC void
cmdb_get_(const char *colname,
	  int *get_value,
	  const int *it,
	  int *retcode,
	  /* Hidden arguments */
	  int colname_len)
{
  int rc = 0;
  uint index;
  MDB_Hash_Table *p;
  DECL_FTN_CHAR(colname);

  if (!hashtable) HashInit();

  ALLOC_FTN_CHAR(colname);

  rc = index = Hash(*it, p_colname);
  p = hashtable[index];

  if (!p) {
    fprintf(stderr,
	    "cmdb_get_: Unregistered column '%s'\n",
	    p_colname);
    rc = -1;
    goto finish; /* Unrecognized column name */
  }
  
  while (p->colname) {
    if (p->it == *it && strequ(p->colname, p_colname)) break; /* The first occurence will do */
    if (p->collision) 
      p = p->collision;
    else {
      fprintf(stderr,
	      "cmdb_set_: Column '%s' not registered\n",
	      p_colname);
      rc = -2;
      goto finish; /* Unrecognized column name */
    }
  } /* while (p->colname) */
  
  *get_value = *p->mdbkey;

 finish:
  FREE_FTN_CHAR(colname);

  *retcode = rc;
}

/*---
  Debug printout to STDERR:
  CALL cmdb_debug(enforce=[0|1],message)
  ---*/

PUBLIC void
cmdb_debug_(const int *enforce,
	    const char *msg,
	    /* Hidden arguments */
	    int msg_len)
{
  DECL_FTN_CHAR(msg);
  int print_it = *enforce;
  int j;
  int entries=0;
  int hits=0;
  char *env = getenv("ODB_MDB_DEBUG");
  
  if (env) {
    int ienv = atoi(env);
    ienv = MAX(0,MIN(1,ienv));
    print_it |= ienv;
  }

  if (!print_it) return;

  ALLOC_FTN_CHAR(msg);

  if (msg_len > 0) fprintf(stderr,"cmdb_debug_: %s\n",p_msg);
  fprintf(stderr,
	  "cmdb_debug_: hashsize=%u, hashmin=%u, hashmax=%u, hashtable at 0x%x\n",
	  hashsize, hashmin, hashmax, hashtable);

  if (hashtable) {
    for (j=hashmin; j<=hashmax; j++) {
      MDB_Hash_Table *p = hashtable[j];
      int k=1;
      if (p) entries++;
      while (p) {
	fprintf(stderr,
		"hash#%d [hit#%d, thread#%d] : '%s' alias '%s' = %d (0x%x) at 0x%x\n",
		j,k,p->it,
		p->colname ? p->colname : NIL, 
		p->mdbname ? p->mdbname : NIL,
		*p->mdbkey, *p->mdbkey,
		p->mdbkey);
	p = p->collision;
	k++;
	hits++;
      } /* while (p) */
    } /* for (j=hashmin; j<=hashmax; j++) */
  } /* if (hashtable) */

  fprintf(stderr,"cmdb_debug_: Total %d hits in %d hash-entries\n",hits,entries);

  FREE_FTN_CHAR(msg);
}
