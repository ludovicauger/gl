
/* forfunc.c */

#include "odb.h"

/* Routines to ensure faster access to triplet (handle, poolno, "dataname") */

/*--- Defines functions:

  Registration: [returns hash index]
  put_forfunc(funcs, handle, poolno, it, "dataname");

  Get funcs pointer:
  funcs = get_forfunc(handle, poolno, it, "dataname");

  Disable particular funcs at triplet: [returns nothing; may become active again (dyn.linking)]
  nullify_forfunc(handle, poolno, it, "dataname");
  
  Print contents of hash-tables: (is also Fortran-callable)
  integer enforce
  character(len=*),parameter :: msg = 'Print message'
  enforce = 1
  CALL print_forfunc(enforce, msg)

  ---*/

#ifndef FORFUNC_HASHSIZE
#define FORFUNC_HASHSIZE 1000
#endif

PRIVATE uint hashsize = 0;

typedef struct _FORFUNC_Hash_Table {
  int handle;
  int poolno;
  int it; /* thread id */
  char *dataname;
  ODB_Funcs *key;
  struct _FORFUNC_Hash_Table *collision;
} FORFUNC_Hash_Table;

PRIVATE FORFUNC_Hash_Table **hashtable = NULL;

PRIVATE uint hashmin = INT_MAX;
PRIVATE uint hashmax = 0;

PRIVATE uint
Hash(int handle, int poolno, int *it, const char *s)
{ 
  uint hashval;
  if (IS_TABLE(s)) *it = 0;
  hashval = poolno + 100 * (handle + 100 * (*it)); /* it & handle typically << 100 */
  for (; *s ; s++) {
    hashval = (*s) + 31U * hashval;
  }
  hashval = hashval % hashsize;
  return hashval;
}


PRIVATE void
HashInit()
{
  if (!hashtable) {
    char *p = getenv("ODB_FORFUNC_HASHSIZE");
    if (p) {
      hashsize = atoi(p);
      if (hashsize <= 0) hashsize = FORFUNC_HASHSIZE;
    }
    else
      hashsize = FORFUNC_HASHSIZE;
    CALLOC(hashtable, hashsize);
  }
}

PRIVATE FORFUNC_Hash_Table *
NewEntry(void)
{
  FORFUNC_Hash_Table *p;
  ALLOC(p, 1);
  p->handle    = 0;
  p->poolno    = 0;
  p->it        = -1;
  p->dataname  = NULL;
  p->key       = NULL;
  p->collision = NULL;
  return p;
}

/*---
  Registration: [returns hash index]
  put_forfunc(funcs, handle, poolno, "dataname");
  ---*/

PUBLIC int
put_forfunc(ODB_Funcs *funcs,
            int handle, 
            int poolno, 
	    int it,
            const char *dataname)
{
  int rc = 0;
  uint index;
  FORFUNC_Hash_Table *p;

  if (!hashtable) HashInit();

  rc = index = Hash(handle, poolno, &it, dataname);
  hashmin = MIN(hashmin, index);
  hashmax = MAX(hashmax, index);

  p = hashtable[index];

  if (!p) {
    p = NewEntry();
    hashtable[index] = p;
  }
  
  while (p->dataname) {
    if (p->handle == handle &&
	p->poolno == poolno &&
	p->it == it &&
	strequ(p->dataname, dataname)) {
      extern int static_mode;
      if (p->key && static_mode) {
	/* Do not allow reassignment in static mode; be more relaxed in dynamic one */
	fprintf(stderr,
		"put_forfunc: (handle,poolno,it,dataname)=(%d,%d,%d,'%s') already assigned to address=0x%x\n",
		p->handle, p->poolno, p->it, p->dataname, p->key);
	rc = -1;
	goto finish; /* Already in list */
      }
      else {
	/* otherwise: Re-use this entry (had been disabled) */
	FREE(p->dataname);
	break;
      }
    }
    if (p->collision) 
      p = p->collision;
    else {
      p->collision = NewEntry();
      p = p->collision;
    }
  } /* while (p->dataname) */

  p->handle   = handle;
  p->poolno   = poolno;
  p->it       = it;
  p->dataname = STRDUP(dataname);
  p->key      = funcs;

 finish:
  return rc;
}


/*---
  Get funcs pointer:
  funcs = get_forfunc(handle, poolno, it, "dataname");
  ---*/


PUBLIC ODB_Funcs *
get_forfunc(int handle, 
            int poolno, 
            int it, 
            const char *dataname)
{
  ODB_Funcs *retfunc = NULL;
  uint index;
  FORFUNC_Hash_Table *p;

  if (!hashtable) HashInit();

  index = Hash(handle, poolno, &it, dataname);
  p = hashtable[index];

  if (!p) {
    fprintf(stderr,
	    "get_forfunc: Unregistered (handle,poolno,it,dataname)=(%d,%d,%d,'%s')\n",
	    handle,poolno,it,dataname);
  }
  else {
    while (p->dataname) {
      if (p->handle == handle &&
	  p->poolno == poolno &&
	  p->it == it &&
	  strequ(p->dataname, dataname)) {
	if (!p->key) {
	  fprintf(stderr,
		  "get_forfunc: In (handle,poolno,it,dataname)=(%d,%d,%d,'%s') key-address was NULL\n",
		  handle,poolno,it,dataname);
	}
	else {
	  /* Valid and found */
	  retfunc = p->key;
	}
	break;
      }
      if (p->collision) 
	p = p->collision;
      else {
	fprintf(stderr,
		"get_forfunc: (handle,poolno,dataname)=(%d,%d,%d,'%s') unregistered\n",
		handle,poolno,it,dataname);
	break;
      }
    } /* while (p->dataname) */
  }

  return retfunc;
}

/*---
  Disable particular funcs at triplet: [returns nothing; may become active again (dyn.linking)]
  nullify_forfunc(handle, poolno, it, "dataname");
  ---*/

PUBLIC void
nullify_forfunc(int handle, 
		int poolno, 
		int it,
		const char *dataname)
{
  uint index;
  FORFUNC_Hash_Table *p;

  if (!hashtable) HashInit();

  index = Hash(handle, poolno, &it, dataname);
  p = hashtable[index];

  if (p) {
    while (p->dataname) {
      if (p->handle == handle &&
	  p->poolno == poolno &&
	  p->it == it &&
	  strequ(p->dataname, dataname)) {
	p->key = NULL; /* Disable (this entry should be the only one) */
	break;
      }
      if (p->collision) 
	p = p->collision;
      else {
	break;
      }
    } /* while (p->dataname) */
  }
}

/*---
  Print contents of hash-tables: (is also Fortran-callable)
  CALL print_forfunc(enforce, msg)
  print_forfunc_(&enforce, msg, strlen(msg));
  ---*/

PUBLIC void
print_forfunc_(const int *enforce,
	       const char *msg,
	       /* Hidden arguments */
	       int msg_len)
{
  DECL_FTN_CHAR(msg);
  int print_it = *enforce;
  int j;
  int entries=0;
  int hits=0;
  char *env = getenv("ODB_FORFUNC_DEBUG");
  
  if (env) {
    int ienv = atoi(env);
    ienv = MAX(0,MIN(1,ienv));
    print_it |= ienv;
  }

  if (!print_it) return;

  ALLOC_FTN_CHAR(msg);

  if (msg_len > 0) fprintf(stderr,"print_forfunc_: %s\n",p_msg);
  fprintf(stderr,
	  "print_forfunc_: hashsize=%u, hashmin=%u, hashmax=%u, hashtable at 0x%x\n",
	  hashsize, hashmin, hashmax, hashtable);

  if (hashtable) {
    for (j=hashmin; j<=hashmax; j++) {
      FORFUNC_Hash_Table *p = hashtable[j];
      int k=1;
      if (p) entries++;
      while (p) {
	fprintf(stderr,
		"hash#%d [hit#%d] : (hdle=%d,pool=%d,it=%d,'%s') maps to address=0x%x\n",
		j,k,
		p->handle, 
		p->poolno, 
		p->it, 
		p->dataname ? p->dataname : NIL, 
		p->key);
	p = p->collision;
	k++;
	hits++;
      } /* while (p) */
    } /* for (j=hashmin; j<=hashmax; j++) */
  } /* if (hashtable) */

  fprintf(stderr,"print_forfunc_: Total %d hits in %d hash-entries\n",hits,entries);

  FREE_FTN_CHAR(msg);
}
