#include "odb.h"

/* Dummy entry point of ECMA for libodb_dummy.a */

void 
ECMA_static_init()
{
  char *msg = "ECMA_static_init(): You were not supposed to call this routine";
  int len = strlen(msg);
  codb_abort_func_(msg,len);
}
