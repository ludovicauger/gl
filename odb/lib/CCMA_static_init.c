#include "odb.h"

/* Dummy entry point of CCMA for libodbdummy.a */

void 
CCMA_static_init()
{
  char *msg = "CCMA_static_init(): You were not supposed to call this routine";
  int len = strlen(msg);
  fprintf(stderr,"%s\n",msg);
  codb_abort_func_(msg,len);
}

void 
CCMA_print_flags_file()
{
  char *msg = "CCMA_print_flags_file(): You were not supposed to call this routine";
  int len = strlen(msg);
  fprintf(stderr,"%s\n",msg);
  codb_abort_func_(msg,len);
}
