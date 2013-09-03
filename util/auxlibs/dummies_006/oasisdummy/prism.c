#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <unistd.h>
#include <signal.h>

void
inioasis3_()
{
  fprintf(stderr,"inioasis3_()@%s: You were not supposed to use this OASIS subroutine\n",__FILE__);
  raise(SIGABRT);
}

void
endoasis3_()
{
  fprintf(stderr,"endoasis3_()@%s: You were not supposed to use this OASIS subroutine\n",__FILE__);
  raise(SIGABRT);
}

void
getoasis3_()
{
  fprintf(stderr,"getoasis3_()@%s: You were not supposed to use this OASIS subroutine\n",__FILE__);
  raise(SIGABRT);
}

void
setoasis3_()
{
  fprintf(stderr,"setoasis3_()@%s: You were not supposed to use this OASIS subroutine\n",__FILE__);
  raise(SIGABRT);
}

void
putoasis3_()
{
  fprintf(stderr,"mod_prism_grids_writing_()@%s: You were not supposed to use this OASIS subroutine\n",__FILE__);
  raise(SIGABRT);
}

