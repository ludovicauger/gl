#include "odb.h"

/* Dummy entry point of ECMASCR for libodbdummy.a */

void 
ECMASCR_static_init()
{
  char *msg = "ECMASCR_static_init(): You were not supposed to call this routine";
  int len = strlen(msg);
  fprintf(stderr,"%s\n",msg);
  codb_abort_func_(msg,len);
}

void 
ECMASCR_print_flags_file()
{
  char *msg = "ECMASCR_print_flags_file(): You were not supposed to call this routine";
  int len = strlen(msg);
  fprintf(stderr,"%s\n",msg);
  codb_abort_func_(msg,len);
}
