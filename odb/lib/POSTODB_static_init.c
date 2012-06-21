#include "odb.h"

/* Dummy entry point of POSTODB for libodbdummy.a */

void 
POSTODB_static_init()
{
  char *msg = "POSTODB_static_init(): You were not supposed to call this routine";
  int len = strlen(msg);
  fprintf(stderr,"%s\n",msg);
  codb_abort_func_(msg,len);
}

void 
POSTODB_print_flags_file()
{
  char *msg = "POSTODB_print_flags_file(): You were not supposed to call this routine";
  int len = strlen(msg);
  fprintf(stderr,"%s\n",msg);
  codb_abort_func_(msg,len);
}
