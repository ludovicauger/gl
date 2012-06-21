#include "odb.h"

/* Dummy entry point of PREODB for libodbdummy.a */

void 
PREODB_static_init()
{
  char *msg = "PREODB_static_init(): You were not supposed to call this routine";
  int len = strlen(msg);
  fprintf(stderr,"%s\n",msg);
  codb_abort_func_(msg,len);
}
