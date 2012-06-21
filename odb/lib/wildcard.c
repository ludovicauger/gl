#include "odb.h"
#include <libgen.h>

typedef struct _save_t_ {
  const char *last_s2;
  char *last_p;
} Save_t;

PRIVATE Save_t recall = { NULL, NULL };

int 
ODB_WildCard(const double *d, const char *s2)
{
  char *p = NULL;
  int rc = 0;

  if (recall.last_s2 == s2) {
    p = recall.last_p;
  }
  else {
    char *rex = STRDUP(s2);
    FREE(recall.last_p);
    p = regcmp(rex, NULL); /* p is now malloc()'ed */
    FREE(rex);
  }

  if (p) {
    char *found;
    static char s1[sizeof(*d)+1];
    memcpy(s1,d,sizeof(*d));
    s1[sizeof(*d)] = '\0';
    found = regex(p, s1);
    rc = (found != NULL);
  }
  
  recall.last_s2 = s2;
  recall.last_p = p;

  return rc;
}
