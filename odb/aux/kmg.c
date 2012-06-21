#include "hdr.h"

void
kmg_(const char s_in[],
           char s_out[],
     /* Hidden lengths */
           int  len_in,
           int  len_out)
{
  const double maxint = 2147483647.0;
  char *s = STRDUP(s_in);
  char *p = s;
  int   len = strlen(s);
  char *last = &s[len-1];
  double num;
  unsigned char allocated = 0;

  if (*last == 'k' || *last == 'K') {
    *last = '\0';
    num = atoi(s) * 1024.0; /* multiplier: 1kB */
    num = MIN(num, maxint);
    num = MAX(0, num);
    ALLOC(p, 20);
    allocated = 1;
    sprintf(p,"%0.f",num);
  }
  else if (*last == 'm' || *last == 'M') {
    *last = '\0';
    num = atoi(s) * 1048576.0; /* multiplier: 1MB */
    num = MIN(num, maxint);
    num = MAX(0, num);
    ALLOC(p, 20);
    allocated = 1;
    sprintf(p,"%.0f",num);
  }
  else if (*last == 'g' || *last == 'G') {
    *last = '\0';
    num = atoi(s) * 1073741824.0; /* multiplier: 1GB */
    num = MIN(num, maxint);
    num = MAX(0, num);
    ALLOC(p, 20);
    allocated = 1;
    sprintf(p,"%.0f",num);
  }

  if (allocated) {
    int len_p = strlen(p);

    memset(s_out,' ',len_out);

    len_p = MIN(len_out, len_p);
    strncpy(s_out, p, len_p);

    memset(&s_out[len_p], ' ', len_out - len_p);

    FREE(p);
  }

  FREE(s);
}
