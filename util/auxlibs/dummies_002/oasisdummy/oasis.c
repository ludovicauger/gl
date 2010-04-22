#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <unistd.h>
#include <signal.h>

void
clim_import_()
{
  fprintf(stderr,"clim_import_()@%s: You were not supposed to call this ECMWF wave model routine\n",__FILE__);
  raise(SIGABRT);
}

void
clim_export_()
{
  fprintf(stderr,"clim_export_()@%s: You were not supposed to call this ECMWF wave model routine\n",__FILE__);
  raise(SIGABRT);
}

void
clim_stepi_()
{
  fprintf(stderr,"clim_stepi_()@%s: You were not supposed to call this ECMWF wave model routine\n",__FILE__);
  raise(SIGABRT);
}

void
clim_start_()
{
  fprintf(stderr,"clim_start_()@%s: You were not supposed to call this ECMWF wave model routine\n",__FILE__);
  raise(SIGABRT);
}

void
clim_init_mod_()
{
  fprintf(stderr,"clim_init_mod_()@%s: You were not supposed to call this ECMWF wave model routine\n",__FILE__);
  raise(SIGABRT);
}

void
clim_define_()
{
  fprintf(stderr,"clim_define_()@%s: You were not supposed to call this ECMWF wave model routine\n",__FILE__);
  raise(SIGABRT);
}
