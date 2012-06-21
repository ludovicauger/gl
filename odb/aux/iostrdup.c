#include "iostuff.h"

char *
IOstrdup(const char *str)
{
  char *salloc = STRDUP(str);
  char *s = salloc;
  char *p;
  char *invalid_filename = "<invalid_filename>";

  while (s) { /* Strip off any leading blanks */
    if (*s != ' ') break;
    s++;
  }

  /* Strip off any trailing blanks */
  p = strchr(s,' ');
  if (p) *p = '\0';

  if (s) {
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
  char *salloc = IOstrdup(str);
  int len = strlen(salloc) + 20;

  ALLOC(p, len);
  sprintf(p,"%s,%d",salloc,binno);
  FREE(salloc);

  return p;
}

char *
IOstrdup_fmt(const char *fmt, int nproc)
{
  char *p = NULL;
  int len = strlen(fmt) + 20;

  ALLOC(p, len);
  sprintf(p, fmt, nproc);

  return p;
}

int
IOstrequ(const char *fmt, 
	 int maxproc, 
	 const char *str, 
	 int *nproc)
{
  int match = 0;
  if (nproc) *nproc = 0;

  if (maxproc > 0 && has_percent_sign(fmt)) {
    char *p = NULL;

    /* check whether the string matches at all before the '%' */
    p = strchr(fmt,'%');
    if (p) { 
      int len = p - fmt;
      match = (len == 0 || (len > 0 && strnequ(fmt,str,len)));
    }

    if (match) {
      int j;
      int len = strlen(fmt) + 20;
      for (j=1; j<=maxproc; j++) {
	ALLOC(p, len);
	sprintf(p, fmt, j);
	match = strequ(p, str);
	if (match) {
	  if (nproc) *nproc = j;
	  FREE(p);
	  break;
	}
	else {
	  FREE(p);
	}
      } /* for (j=1; j<=maxproc; j++) */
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
    fprintf(stderr,
	    "*** Warning: Cannot resolve the environment variable '%s' in '%s'\n",
	    e, target);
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
