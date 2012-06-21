#include "odb.h"

/* Dummy entry point of ECMA for libodbdummy.a */

void 
ECMA_static_init()
{
  char *msg = "ECMA_static_init(): You were not supposed to call this routine";
  int len = strlen(msg);
  fprintf(stderr,"%s\n",msg);
  codb_abort_func_(msg,len);
}

void 
ECMA_print_flags_file()
{
  char *msg = "ECMA_print_flags_file(): You were not supposed to call this routine";
  int len = strlen(msg);
  fprintf(stderr,"%s\n",msg);
  codb_abort_func_(msg,len);
}
