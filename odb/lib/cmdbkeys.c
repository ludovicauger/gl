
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

  Print 'MDBxxx' and their values and references to STDERR (unit=0; default) or STDOUT (unit=6)
  CALL cmdb_print(unit, message, only_active, it, rc)

 */


#ifndef MDB_HASHSIZE
#define MDB_HASHSIZE 1021U
#endif

XPRIVATE uint CMDBKEYS_hashsize = 0;

typedef struct _MDB_Hash_Table {
  char *colname;
  char *mdbname;
  int *mdbkey; /* Note: Fortran INTEGER address */
  int it; /* thread id */
  int active_cnt;
  struct _MDB_Hash_Table *collision;
} MDB_Hash_Table;

XPRIVATE MDB_Hash_Table **CMDBKEYS_hashtable = NULL;

XPRIVATE uint CMDBKEYS_hashmin = INT_MAX;
XPRIVATE uint CMDBKEYS_hashmax = 0;

PRIVATE uint
Hash(const uint u, const char *s)
{ 
  uint hashval = u;
  for (hashval = 0; *s ; s++) {
    hashval = (*s) + 31U * hashval;
  }
  hashval = hashval % CMDBKEYS_hashsize;
  return hashval;
}


PRIVATE void
HashInit()
{
  if (!CMDBKEYS_hashtable) {
    char *p = getenv("ODB_MDB_HASHSIZE");
    if (p) {
      CMDBKEYS_hashsize = atoi(p);
      if (CMDBKEYS_hashsize <= 0) CMDBKEYS_hashsize = MDB_HASHSIZE;
    }
    else
      CMDBKEYS_hashsize = MDB_HASHSIZE;
    CALLOC(CMDBKEYS_hashtable, CMDBKEYS_hashsize);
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
  p->active_cnt = 0;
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

  if (mdbname_len > 0) {
    int it = 1;
    uint index;
    MDB_Hash_Table *p;
    DECL_FTN_CHAR(colname);
    DECL_FTN_CHAR(mdbname);

    ALLOC_FTN_CHAR(colname);
    ALLOC_OUTPUT_FTN_CHAR(mdbname);

    if (!CMDBKEYS_hashtable) HashInit();

    rc = index = Hash(it, p_colname);
    p = CMDBKEYS_hashtable[index];

    if (p) {
      while (p->colname) {
	if (p->it == it && strequ(p->colname, p_colname)) {
	  strncpy(p_mdbname, p->mdbname, mdbname_len);
	  break; /* The first occurence will do */
	}
	if (p->collision) 
	  p = p->collision;
	else {
	  fprintf(stderr,
		  "cmdb_name_:  Unrecognized column name '%s'\n",
		  p_colname);
	  rc = -2;
	  raise(SIGABRT);
	  goto finish; /* Unrecognized column name */
	}
      } /* while (p->colname) */  
    } /* if (p) */
    else {
      rc = -1;
      fprintf(stderr,
	      "cmdb_name_:  Column '%s' not registered\n",
	      p_colname);
      raise(SIGABRT);
      goto finish; /* Column not registered */
    }

  finish:
    COPY_2_FTN_CHAR(mdbname);
    FREE_FTN_CHAR(colname);
  } /* if (mdbname_len > 0) */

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

  if (!CMDBKEYS_hashtable) HashInit();

  ALLOC_FTN_CHAR(colname);
  ALLOC_FTN_CHAR(mdbname);

  rc = index = Hash(*it, p_colname);
  CMDBKEYS_hashmin = MIN(CMDBKEYS_hashmin, index);
  CMDBKEYS_hashmax = MAX(CMDBKEYS_hashmax, index);

  p = CMDBKEYS_hashtable[index];

  if (!p) {
    p = NewEntry();
    CMDBKEYS_hashtable[index] = p;
  }
  
  while (p->colname) {
    if (p->it == *it && strequ(p->colname, p_colname)) {
      if (strequ(p->mdbname, p_mdbname)) {
	fprintf(stderr,
		"cmdb_reg_: colname='%s' on mdbname='%s' already registered at 0x%x\n",
		p_colname, p_mdbname, p->mdbkey);
	rc = -1;
	raise(SIGABRT);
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
  p->active_cnt = 0;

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
      raise(SIGABRT);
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
    raise(SIGABRT);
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

  if (!CMDBKEYS_hashtable) HashInit();

  ALLOC_FTN_CHAR(colname);

  rc = index = Hash(*it, p_colname);
  p = CMDBKEYS_hashtable[index];

  if (!p) {
    fprintf(stderr,
	    "cmdb_set_: Unregistered column '%s'\n",
	    p_colname);
    rc = -1;
    raise(SIGABRT);
    goto finish; /* Unregistered column name */
  }
  
  while (p->colname) {
    if (p->it == *it && strequ(p->colname, p_colname)) {
      *p->mdbkey = *actual_column_index;
      p->active_cnt++;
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
    raise(SIGABRT);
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

  if (!CMDBKEYS_hashtable) HashInit();

  ALLOC_FTN_CHAR(colname);

  if (strequ(p_colname,"*")) {
    uint j;
    for (j=CMDBKEYS_hashmin; j<=CMDBKEYS_hashmax; j++) {
      MDB_Hash_Table *p = CMDBKEYS_hashtable[j];
      while (p) {
	if (p->it == *it && p->mdbkey) {
	  *p->mdbkey = *reset_value;
	  p->active_cnt = 0;
	}
	p = p->collision;
      } /* while (p) */
    } /* for (j=CMDBKEYS_hashmin; j<=CMDBKEYS_hashmax; j++) */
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

  if (!CMDBKEYS_hashtable) HashInit();

  ALLOC_FTN_CHAR(colname);

  rc = index = Hash(*it, p_colname);
  p = CMDBKEYS_hashtable[index];

  if (!p) {
    fprintf(stderr,
	    "cmdb_get_: Unregistered column '%s'\n",
	    p_colname);
    rc = -1;
    raise(SIGABRT);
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
      raise(SIGABRT);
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
	  CMDBKEYS_hashsize, CMDBKEYS_hashmin, CMDBKEYS_hashmax, CMDBKEYS_hashtable);

  if (CMDBKEYS_hashtable) {
    for (j=CMDBKEYS_hashmin; j<=CMDBKEYS_hashmax; j++) {
      MDB_Hash_Table *p = CMDBKEYS_hashtable[j];
      int k=1;
      if (p) entries++;
      while (p) {
	fprintf(stderr,
		"hash#%d [hit#%d, thread#%d] : '%s' alias '%s' = %d (0x%x) at addr=0x%x (active_cnt=%d)\n",
		j,k,p->it,
		p->colname ? p->colname : NIL, 
		p->mdbname ? p->mdbname : NIL,
		*p->mdbkey, *p->mdbkey,
		p->mdbkey, p->active_cnt);
	p = p->collision;
	k++;
	hits++;
      } /* while (p) */
    } /* for (j=CMDBKEYS_hashmin; j<=CMDBKEYS_hashmax; j++) */
  } /* if (CMDBKEYS_hashtable) */

  fprintf(stderr,"cmdb_debug_: Total %d hits in %d hash-entries\n",hits,entries);

  FREE_FTN_CHAR(msg);
}

/*---
  Print 'MDBxxx' and their values and references to STDERR (unit=0; default) or STDOUT (unit=6)
  CALL cmdb_print(unit, message, only_active, it, rc)
  ---*/

PUBLIC void
cmdb_print_(const int *unit,
	    const char *msg,
	    const int *only_active,
	    const int *it,
	    int *retcode
	    /* Hidden arguments */
	    ,int msg_len)
{
  DECL_FTN_CHAR(msg);
  int Unitno = *unit;
  FILE *fp = (Unitno == 6) ? stdout : stderr;
  int Only_Active = (*only_active > 0) ? 1 : 0;
  int j;
  int nlp = 0;

  ALLOC_FTN_CHAR(msg);

  if (!fp) goto finish;

  fprintf(fp,
	  "cmdb_print_(%s, only_active=%d, it#%d): hash: (size,min,max,table-addr)=(%u,%u,%u,0x%x)\n",
	  p_msg, Only_Active, *it,
	  CMDBKEYS_hashsize, CMDBKEYS_hashmin, CMDBKEYS_hashmax, CMDBKEYS_hashtable);
  fflush(fp);

  if (CMDBKEYS_hashtable) {
    for (j=CMDBKEYS_hashmin; j<=CMDBKEYS_hashmax; j++) {
      MDB_Hash_Table *p = CMDBKEYS_hashtable[j];
      while (p) {
	int print_it = (Only_Active == 0);
	print_it |= (Only_Active == 1 && (p->active_cnt > 0));
	print_it &= (*it == -1 || *it == p->it);
	if (print_it) {
	  fprintf(fp,
		  "\t[%s;#%d] : '%s' => '%s' = %d (0x%x) at addr=0x%x (active#%d)\n",
		  p_msg, p->it,
		  p->colname ? p->colname : NIL, 
		  p->mdbname ? p->mdbname : NIL,
		  *p->mdbkey, *p->mdbkey,
		  p->mdbkey, p->active_cnt);
	  fflush(fp);
	  nlp++;
	} /* if (print_it) */
	p = p->collision;
      } /* while (p) */
    } /* for (j=CMDBKEYS_hashmin; j<=CMDBKEYS_hashmax; j++) */
  } /* if (CMDBKEYS_hashtable) */

  fprintf(fp,"End of cmdb_print_(%s): Total lines printed = %d.\n",
	  p_msg, nlp);
  fflush(fp);

 finish:
  FREE_FTN_CHAR(msg);

  *retcode = nlp;
}
