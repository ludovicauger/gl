#include "odb.h"

#if defined(LINUX) || defined(SUN4)
/* Watch for this; This GNU-thing may now be okay for other systems, too */
#include <regex.h>
#define REGEX_DEF(p)      regex_t p
#define REGCMP(p,pattern) status = regcomp(&p,pattern,REG_EXTENDED | REG_NOSUB)
#define REGEX(p,s)        status = regexec(&p,s,0,NULL,0)
#define REGFREE(p)        regfree(&p)
#else
#ifdef ALPHA
#define _XOPEN_SOURCE_EXTENDED 1
#endif
#include <libgen.h>
#define REGEX_DEF(p)      char *p
#define REGCMP(p,pattern) p = regcmp(pattern,NULL), status = (p ? 0 : 1)
#define REGEX(p,s)        status = (regex(p,s) ? 0 : 1)
#define REGFREE(p)
#endif

int 
ODB_WildCard(const double *d, const char *s2)
{
  int rc = 0;
  int status;
  REGEX_DEF(p);
  char *rex = STRDUP(s2);

  REGCMP(p,rex);
  FREE(rex);

  if (status == 0) {
    char s1[sizeof(*d)+1];
    memcpy(s1,d,sizeof(*d));
    s1[sizeof(*d)] = 0;
    REGEX(p, s1);
    rc = (status == 0);
  }
  
  return rc;
}
