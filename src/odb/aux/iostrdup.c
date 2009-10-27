#include "iostuff.h"
#include "cmaio.h"

char *
IOstrdup(const char *str, const int *len_str)
{
  char *salloc, *s;
  char *p = NULL;
  const char *invalid_filename = ":invalid_filename:";

  if (len_str) {
    int len = *len_str;
    ALLOC(salloc, len + 1);
    strncpy(salloc,str,len);
    salloc[len] = '\0';
  }
  else {
    salloc = STRDUP(str);
  }

  s = salloc;
  while (*s) { /* Strip off any leading blanks */
    if (*s != ' ') break;
    s++;
  }

  /* Strip off any trailing blanks */
  p = strchr(s,' ');
  if (p) *p = '\0';
  
  if (*s) {
    p = (strlen(s) > 0) ? STRDUP(s) : STRDUP(invalid_filename);
  }
  else {
    p = STRDUP(invalid_filename);
  }

  FREE(salloc);

  return p;
}

char *
IOstrdup_int(const char *str, int binno)
{
  char *p = NULL;
  char *salloc = IOstrdup(str,NULL);
  int len = strlen(salloc) + 20;

  ALLOC(p, len);
  snprintf(p,len,"%s,%d",salloc,binno);
  FREE(salloc);

  return p;
}

char *
IOstrdup_fmt(const char *fmt, int nproc)
{
  char *p = NULL;
  int len = strlen(fmt) + 20;

  ALLOC(p, len);
  snprintf(p, len, fmt, nproc);

  return p;
}


int
IOstrequ(const char *fmt, 
	 int maxproc, 
	 const char *str, 
	 int *nproc)
{
  /* New version as of 12-Dec-2005 by SS */
  /* This version does not use maxproc, but figures out
     the no. of proc (nproc) automatically, if format (fmt) contains
     '%....d', like '%d', '%4d' or '%3.3d' (treated as %3d, though) */
  /* After this mod we do not have to worry about the last element (=maxproc)
     of every row in the IOASSIGN-file being too small !! */

  int match = 0;
  const char *p = strchr(fmt,'%');
  if (nproc) *nproc = 0;

  if ((p = strchr(fmt,'%')) != NULL) {
    char *pd = strchr(p+1,'d'); /* locate "d" in "xxx.%???d.zzz" */
    int len = p - fmt;
    match = (pd && (len == 0 || (len > 0 && strnequ(fmt,str,len))));

    if (match) {
#if 0
      /* obsolete coding ; depended on maxproc and potentially very slow (sequential search) */
      int j;
      int len = strlen(fmt) + 20;
      for (j=1; j<=maxproc; j++) {
	ALLOC(p, len);
	snprintf(p, len, fmt, j);
	match = strequ(p, str);
	if (match) {
	  if (nproc) *nproc = j;
	  break;
	}
	FREE(p);
	if (match) break;
      } /* for (j=1; j<=maxproc; j++) */
#else
      /* the new version */
      char *dfmt = STRDUP(p);
      pd = strchr(dfmt,'d'); /* the ending 'd' */
      match = 0; /* reset to no-match for the time being */
      if (pd) {
	char *dot;
	int nelem = 0;
	int j = 0;
	*++pd = 0;
	dot = strchr(dfmt,'.');
	if (dot) { *dot++ = 'd'; *dot = 0; }
	/* fprintf(stderr, "str='%s' : str+len='%s', dfmt='%s'\n",str,str+len,dfmt); */
	nelem = sscanf(str+len,dfmt,&j);
	if (nelem == 1) {
	  match = 1;
	  if (nproc) *nproc = j;
	}
      }
      FREE(dfmt);
#endif
    } /* if (match) */
  }
  else {
    match = strequ(fmt, str);
  }

  return match;
}


/* Crack enviroment variables from a given string */

static int 
getit(const char *p, int *step, char **out, const char *target)
{
  char *salloc = STRDUP(p);
  char *s      = salloc;
  int count = 0;
  int Step = 0;
  int finish = 0;
  int curl = ( *s == '{' );
  char *e;
  char *env;

  if (curl) {
    Step++;
    s++;
  }

  if (out) *out = NULL;

  e = s;

  while ( *s && !finish ) {
    if (curl) {
      if (*s == '}') {
	Step++;
	finish = 1;
      }
    }
    else {
      int c = *s;
      if (!isalnum(c) && !(c == '_')) finish = 1;
    }
    if (!finish) {
      Step++;
      s++;
    }
  }

  *s = '\0';

  env = getenv(e);
  if (env) {
    count = strlen(env);
    if (out) *out = STRDUP(env);
  }
  else if (target) {
    int rc = 1;
    cma_get_perror_(&rc);
    if (rc) {
      fprintf(stderr,
	      "*** Warning: Cannot resolve the environment variable '%s' in '%s'\n",
	      e, target);
    }
  }

  FREE(salloc);

  if (step) *step = Step;

  return count;
}

static char *
crack(const char *s)
{
  char *r = NULL;

  if (strchr(s,'$')) {
    int count = 0;
    char *palloc = STRDUP(s);
    char *p = palloc;
    char *pr;

    /* fprintf(stderr,"(1) s='%s'\n",s); */

    while ( *p ) {
      /* fprintf(stderr,"\t at current *p = '%s'\n",p); */
      if ( *p != '$' ) {
	count++;
	p++;
      }
      else {
	int step;
	count += getit(++p,&step,NULL,s);
	p += step;
      }
    }

    p = palloc;
    ALLOC(r, count + 1);

    pr = r;

    /* fprintf(stderr,"(2) s='%s'\n",s); */
    while ( *p ) {
      /* fprintf(stderr,"\t at current *p = '%s'\n",p); */
      if ( *p != '$' ) {
	*pr++ = *p++;
      }
      else {
	int step;
	char *out;
	count = getit(++p,&step,&out,NULL);
	if (out) {
	  strcpy(pr,out);
	  pr += count;
	  FREE(out);
	}
	p += step;
      }
    }

    *pr = '\0';

    FREE(palloc);
  }
  else {
    r = STRDUP(s);
  }

  return r;
}


char *
IOresolve_env(const char *str)
{
  char *p = NULL;
    
  if (str) {
    if (!strchr(str,'$')) {
      p = STRDUP(str);
    }
    else {
      /* Scan for $'s and resolve (getenv()) them, if possible */
      
      p = crack(str);
    }
  }
    
  return p;
}
