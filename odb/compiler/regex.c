#include "defs.h"
#include <libgen.h>

int 
ODB_regex(const char *s, ODB_Table **from, int nfrom)
{
  int count = 0;
  int len;
  char *rex = NULL;
  char *p;
  Boolean neg = 0;
  Boolean ignore_case = 0;

  if (*s == '/') {
    rex = STRDUP(s+1);
  }
  else if (strnequ(s,"!/",2)) {
    rex = STRDUP(s+2);
    neg = 1;
  }
  else {
    return 0;
  }

  len = strlen(rex);
  ignore_case = (len > 3 && strnequ(&rex[len-2],"/i",2)); 

  p = strrchr(rex,'/');
  if (p) *p = '\0';

  /* 
     fprintf(stderr,
     "*** Warning: Regular expression for '%s' is under development.\n",
     rex); */

  if (ignore_case) {
    char *c = ODB_lowercase(rex);
    FREE(rex);
    rex = c;
  }
  p = regcmp(rex, NULL);

  if (p) {
    int j;
    /* fprintf(stderr,"$$$ regex-analyzing '%s'; nfrom=%d\n",s,nfrom); */
    for (j=0; j<nfrom; j++) {
      ODB_Table *pfrom = from[j];
      if (pfrom && pfrom->expname) {
	int k;
	for (k=0; k<pfrom->nsym; k++) {
	  char *c = ignore_case ? 
	    ODB_lowercase(pfrom->expname[k]) : STRDUP(pfrom->expname[k]);
	  char *found = regex(p, c);
	  FREE(c);
	  if ((!neg && found) || (neg && !found)) {
	    char *pvar = strchr(pfrom->expname[k],':');
	    if (pvar) {
	      char *var = STRDUP(pvar + 1);
	      ODB_push(var);
	      count++;
	      /*
	      fprintf(stderr,"\t$$$ table='%s': match#%d for '%s'\n",pfrom->table->name,count,var);
	      {
		int kk;
		for (kk=0; kk<pfrom->nsym; kk++) {
		  fprintf(stderr,"\t  >>> '%s': col#%d = '%s'\n",pfrom->table->name,kk+1,pfrom->expname[kk]);
		}
	      }
	      */
	    }
	  } /* if ((!neg && found) || (neg && !found)) */
	} /* for (k=0; k<pfrom->nsym; k++) */
      } /* if (pfrom && pfrom->expname) */
    } /* for (j=0; j<nfrom; j++) */
  }
  
  /* FREE(p); */
  /* if (p) regfree(p); */

  FREE(rex);

  return count;
}
