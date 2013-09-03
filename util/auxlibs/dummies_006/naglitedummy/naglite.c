#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <unistd.h>
#include <signal.h>

void
e02bcf_()
{
  fprintf(stderr,"e02bcf_()@%s: You were not supposed to call this NAG routine\n",__FILE__);
  raise(SIGABRT);
}

void
f02faf_()
{
  fprintf(stderr,"f02faf_()@%s: You were not supposed to call this NAG routine\n",__FILE__);
  raise(SIGABRT);
}
