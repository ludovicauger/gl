/* abortx.c */

#include <stdio.h>
#include <stdlib.h>
#include <signal.h>

void abortx_(const char *s
	     /* Hidden arguments */
	     ,int s_len)
{
  fprintf(stderr,"abortx()");
  if (s) {
    fprintf(stderr,": %*s",s_len,s);
  }
  fprintf(stderr,"\n\tAborting...\n");
  raise(SIGABRT);
  exit(1);
}

void abortx(const char *s
	    /* Hidden arguments */
	    ,int s_len)
{
  abortx_(s,s_len);
}
