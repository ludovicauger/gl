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
