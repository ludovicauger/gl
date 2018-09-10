#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <unistd.h>
#include <signal.h>

void
dgbf_()
{
  fprintf(stderr,"dgbf_()@%s: You were not supposed to call this IBM ESSL library routine\n",__FILE__);
  raise(SIGABRT);
}

void
dgbs_()
{
  fprintf(stderr,"dgbs_()@%s: You were not supposed to call this IBM ESSL library routine\n",__FILE__);
  raise(SIGABRT);
}

void
dspevx_essl_()
{
  fprintf(stderr,"dspev_essl_)@%s: You were not supposed to call this IBM ESSL library routine\n",__FILE__);
  raise(SIGABRT);
}

isortx_()
{
  fprintf(stderr,"isortx_()@%s: You were not supposed to call this IBM ESSL library routine\n",__FILE__);
  raise(SIGABRT);
}
