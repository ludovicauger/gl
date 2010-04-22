#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <unistd.h>
#include <signal.h>

void
incdate_()
{
  fprintf(stderr,"incdate_()@%s: You were not supposed to call this ECMWF wave model routine\n",__FILE__);
  raise(SIGABRT);
}

void
wavemdl_()
{
  fprintf(stderr,"wavemdl_()@%s: You were not supposed to call this ECMWF wave model routine\n",__FILE__);
  raise(SIGABRT);
}

void
wvalloc_()
{
  fprintf(stderr,"wvalloc_()@%s: You were not supposed to call this ECMWF wave model routine\n",__FILE__);
  raise(SIGABRT);
}

void
wvdealloc_()
{
  fprintf(stderr,"wvdealloc_()@%s: You were not supposed to call this ECMWF wave model routine\n",__FILE__);
  raise(SIGABRT);
}
void
wvwaminit_()
{
  fprintf(stderr,"wvwaminit_()@%s: You were not supposed to call this ECMWF wave model routine\n",__FILE__);
  raise(SIGABRT);
}
