
/* var.c */

#include "odb.h"

/* Routines to maintain SET-variables via hashing */

/*--- Defines functions: (per database, and (possibly) per view)

  * Add/register variable
  * Change the value of variable
  * Get the current address of variable
  * Get the current value of variable
  * Delete variables
  * Print variables (debug)
  * Transfer list of variables back to calling program

  ---*/

#ifndef VAR_HASHSIZE
#define VAR_HASHSIZE 223U
#endif

XPRIVATE uint VAR_hashsize = 0;

typedef struct _VAR_Hash_Table {
  char *dbname;
  char *symbol;
  char *viewname;
  double *addr;
  struct _VAR_Hash_Table *collision;
} VAR_Hash_Table;

XPRIVATE VAR_Hash_Table **VAR_hashtable = NULL;

XPRIVATE uint VAR_hashmin = INT_MAX;
XPRIVATE uint VAR_hashmax = 0;

PRIVATE uint
Hash(const char *s1, const char *s2, const char *s3)
{ 
  uint hashval = 0;
  for (; *s1 ; s1++) {
    hashval = (*s1) + 31U * hashval;
  }
  for (; *s2 ; s2++) {
    hashval = (*s2) + 31U * hashval;
  }
  if (s3) {
    for (; *s3 ; s3++) {
      hashval = (*s3) + 31U * hashval;
    }
  }
  hashval = hashval % VAR_hashsize;
  return hashval;
}


PRIVATE void
HashInit()
{
  if (!VAR_hashtable) {
    char *p = getenv("ODB_VAR_HASHSIZE");
    if (p) {
      VAR_hashsize = atoi(p);
      if (VAR_hashsize <= 0) VAR_hashsize = VAR_HASHSIZE;
    }
    else
      VAR_hashsize = VAR_HASHSIZE;
    CALLOC(VAR_hashtable, VAR_hashsize);
  }
}

PRIVATE VAR_Hash_Table *
NewEntry(void)
{
  VAR_Hash_Table *p;
  ALLOC(p, 1);
  p->dbname = NULL;
  p->symbol = NULL;
  p->viewname = NULL;
  p->addr = NULL;
  p->collision = NULL;
  return p;
}

/*--- Add/register variable ---*/

PUBLIC void
ODB_add_var(const char *dbname, 
            const char *symbol, 
            const char *viewname,
            double *addr)
{
  int found = 0;
  uint index;
  VAR_Hash_Table *p;

  if (!dbname || !symbol) return;

  if (!VAR_hashtable) HashInit();

  index = Hash(dbname,symbol,viewname);
  VAR_hashmin = MIN(VAR_hashmin, index);
  VAR_hashmax = MAX(VAR_hashmax, index);

  p = VAR_hashtable[index];

  if (!p) {
    p = NewEntry();
    VAR_hashtable[index] = p;
  }
  
  found = 0;
  while (p->symbol) {
    if (strequ(p->symbol, symbol) && strequ(p->dbname, dbname) &&
	(!viewname || 
	 (viewname && p->viewname && strequ(p->viewname, viewname))
	)
       ) {
      p->addr = addr;
      found++;
    }

    if (p->collision) 
      p = p->collision;
    else {
      if (!found) {
	p->collision = NewEntry();
	p = p->collision;
      }
      break;
    }
  } /* while (p->symbol) */

  if (!found && p) {
    FILE *do_trace = ODB_trace_fp();
    p->dbname = STRDUP(dbname);
    p->symbol = STRDUP(symbol);
    p->viewname = viewname ? STRDUP(viewname) : NULL;
    p->addr = addr;
    if (do_trace) {
      ODB_Trace TracE;
      TracE.handle = -1;
      TracE.msglen = 256;
      TracE.msg = NULL;
      ALLOC(TracE.msg, TracE.msglen);
      TracE.numargs = 0; 
      TracE.mode = -1;
      if (p->viewname) {
	sprintf(TracE.msg,
		"Added '%s' at 0x%x, value=%.15g, db=%s, [%s] : hash#%d",
		p->symbol, p->addr, *p->addr,
		p->dbname, p->viewname, index);
      }
      else {
	sprintf(TracE.msg,
		"Added '%s' at 0x%x, value=%.15g, db=%s : hash#%d",
		p->symbol, p->addr, *p->addr,
		p->dbname, index);
      }
      codb_trace_(&TracE.handle, &TracE.mode,
		  TracE.msg, TracE.args, 
		  &TracE.numargs, TracE.msglen);
      FREE(TracE.msg);
    } /* if (do_trace) */
  }
}

/*--- Change the value of variable ---*/

PUBLIC double *
ODB_alter_var(const char   *dbname, 
	      const char   *symbol,
	      const char   *viewname,
	      const double *newvalue,
	      double       *oldvalue)
{
  double *addr = NULL;
  uint index;
  VAR_Hash_Table *p;
  FILE *do_trace = ODB_trace_fp();
  ODB_Trace TracE;

  if (do_trace) {
    TracE.handle = -1;
    TracE.msglen = 256;
    TracE.msg = NULL;
    ALLOC(TracE.msg, TracE.msglen);
    TracE.numargs = 0; 
    TracE.mode = -1;
  }

  if (!dbname || !symbol) goto finish;

  if (!VAR_hashtable) HashInit();

  index = Hash(dbname,symbol,viewname);
  VAR_hashmin = MIN(VAR_hashmin, index);
  VAR_hashmax = MAX(VAR_hashmax, index);

  p = VAR_hashtable[index];

  if (!p) {
    /*
    fprintf(stderr,
	    "ODB_alter_var: Unregistered symbol '%s', database '%s'%s%s%s\n",
	    symbol, dbname,
	    viewname ? ", in view '" : "",
	    viewname ? viewname : "",
	    viewname ? "'" : "");
     */
    goto finish;
  }

  while (p && p->symbol) {
    if (p->addr &&
	strequ(p->symbol, symbol) && strequ(p->dbname, dbname) &&
	(!viewname || 
	 (viewname && p->viewname && strequ(p->viewname, viewname))
	)
       ) {
      if (oldvalue) *oldvalue = *p->addr;
      if (newvalue) {
	if (do_trace) {
	  if (p->viewname) {
	    sprintf(TracE.msg,
		    "'%s' at 0x%x, db=%s, (old,new)=(%.15g,%.15g) [%s] : hash#%d",
		    p->symbol, p->addr, p->dbname, 
		    *p->addr, *newvalue,
		    p->viewname, index);
	  }
	  else {
	    sprintf(TracE.msg,
		    "'%s' at 0x%x, db=%s, (old,new)=(%.15g,%.15g) : hash#%d",
		    p->symbol, p->addr, p->dbname, 
		    *p->addr, *newvalue,
		    index);
	  }
	  codb_trace_(&TracE.handle, &TracE.mode,
		      TracE.msg, TracE.args, 
		      &TracE.numargs, TracE.msglen);
	} /* if (do_trace) */
	*p->addr = *newvalue;
      }
      /* Only one (appropriate) address assignment is enough */
      if (!addr) {
	if (!viewname) {
	  addr = p->addr;
	}
	else if (viewname && p->viewname && strequ(p->viewname, viewname)) {
	  addr = p->addr;
	}
      }
      /* Do NOT *break* here, since the value has to be kept 
	 coherent across all known views for this database */
    }
    p = p->collision;
  } /* while (p && p->symbol) */

 finish:
  if (do_trace) FREE(TracE.msg);

  return addr;
}

/*--- Get the current address of variable ---*/

PUBLIC double *
ODB_getaddr_var(const char   *dbname, 
		const char   *symbol,
		const char   *viewname)
{
  double *addr = NULL;
  uint index;
  VAR_Hash_Table *p;

  if (!dbname || !symbol) goto finish;

  if (!VAR_hashtable) HashInit();

  index = Hash(dbname,symbol,viewname);
  VAR_hashmin = MIN(VAR_hashmin, index);
  VAR_hashmax = MAX(VAR_hashmax, index);

  p = VAR_hashtable[index];

  while (p && p->symbol) {
    if (p->addr &&
	strequ(p->symbol, symbol) && strequ(p->dbname, dbname) &&
	(!viewname || 
	 (viewname && p->viewname && strequ(p->viewname, viewname))
	)
       ) {
      if (!addr) {
	if (!viewname) {
	  addr = p->addr;
	}
	else if (viewname && p->viewname && strequ(p->viewname, viewname)) {
	  addr = p->addr;
	}
      }
      /* One appropriately found address is enough */
      if (addr) break;
    }
    p = p->collision;
  } /* while (p && p->symbol) */

  if (!p) {
    /*
    fprintf(stderr,
	    "ODB_getaddr_var: Unregistered symbol '%s', database '%s'%s%s%s\n",
	    symbol, dbname,
	    viewname ? ", in view '" : "",
	    viewname ? viewname : "",
	    viewname ? "'" : "");
     */
    goto finish;
  }

 finish:
  return addr;
}

/*--- Get the current value of variable ---*/

PUBLIC double
ODB_getval_var(const char   *dbname, 
	       const char   *symbol,
	       const char   *viewname)
{
  double value = 0; /* Note: the default value */
  double *addr = ODB_getaddr_var(dbname, symbol, viewname);
  if (addr) value = *addr;
  return value;
}


/*--- Delete variables ---*/

PUBLIC void
ODB_del_vars(const char *dbname,
	     const char *viewname)
{
  if (!dbname) return;

  if (VAR_hashtable) {
    int j;
    for (j=VAR_hashmin; j<=VAR_hashmax; j++) {
      VAR_Hash_Table *p = VAR_hashtable[j];
      while (p) {
	if (p->addr &&
	    strequ(p->dbname, dbname) &&
	    (!viewname ||
	     (viewname && p->viewname && strequ(p->viewname, viewname))
	    )
	   ) {
	  p->addr = NULL;
	}
	p = p->collision;
      } /* while (p) */
    } /* for (j=VAR_hashmin; j<=VAR_hashmax; j++) */
  } /* if (VAR_hashtable) */
}

/*--- Print variables (debug) ---*/

/* Can be called from Fortran, too */

PUBLIC void
codb_print_vars_(const int *enforce,
		 const char *msg,
		 /* Hidden arguments */
		 int msg_len)
{
  DECL_FTN_CHAR(msg);
  int print_it = *enforce;
  int j;
  int entries=0;
  int hits=0;
  char *env = getenv("ODB_VAR_DEBUG");
  
  if (env) {
    int ienv = atoi(env);
    ienv = MAX(0,MIN(1,ienv));
    print_it |= ienv;
  }

  if (!print_it) return;

  ALLOC_FTN_CHAR(msg);

  if (msg_len > 0) fprintf(stderr,"codb_print_vars_: %s\n",p_msg);
  fprintf(stderr,
	  "codb_print_vars_: hashsize=%u, hashmin=%u, hashmax=%u, hashtable at 0x%x\n",
	  VAR_hashsize, VAR_hashmin, VAR_hashmax, VAR_hashtable);

  if (VAR_hashtable) {
    for (j=VAR_hashmin; j<=VAR_hashmax; j++) {
      VAR_Hash_Table *p = VAR_hashtable[j];
      int k=1;
      if (p) entries++;
      while (p) {
	fprintf(stderr,
		"hash#%d [hit#%d] : db='%s', symbol='%s', view='%s' : value=%.15g at 0x%x\n",
		j,k,
		p->dbname ? p->dbname : NIL, 
		p->symbol ? p->symbol : NIL, 
		p->viewname ? p->viewname : NIL,
		p->addr ? *p->addr : 0,
		p->addr ?  p->addr : 0);
	p = p->collision;
	k++;
	hits++;
      } /* while (p) */
    } /* for (j=VAR_hashmin; j<=VAR_hashmax; j++) */
  } /* if (VAR_hashtable) */

  fprintf(stderr,"codb_print_vars_: Total %d hits in %d hash-entries\n",hits,entries);

  FREE_FTN_CHAR(msg);
}

/*--- Transfer variables and their values back to calling program ---*/

PUBLIC int
ODB_get_vars(const char *dbname,
	     const char *viewname,
	     int nsetvar,
	     ODB_Setvar setvar[])
{
  int count = 0;

  if (VAR_hashtable) {
    int j;
    for (j=VAR_hashmin; j<=VAR_hashmax; j++) {
      VAR_Hash_Table *p = VAR_hashtable[j];
      while (p) {
	if (p->symbol && p->addr &&
	    (!dbname || (dbname && p->dbname && strequ(dbname,p->dbname))) &&
	    (!viewname || (viewname && p->viewname && strequ(viewname, p->viewname)))) {
	  /*
	  fprintf(stderr,"ODB_get_vars(dbname='%s', nsetvar=%d): p->symbol='%s', value=%g\n",
		  dbname, nsetvar, p->symbol, *p->addr);
		  */
	  if (setvar && count < nsetvar) {
	    setvar[count].symbol = STRDUP(p->symbol);
	    setvar[count].value = *p->addr;
	  }
	  count++;
	}
	p = p->collision;
      } /* while (p) */
    } /* for (j=VAR_hashmin; j<=VAR_hashmax; j++) */
  } /* if (VAR_hashtable) */

  return count;
}
