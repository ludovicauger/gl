#include "odb.h"

/* Dummy entry point of PREODB for libodb_dummy.a */

void 
PREODB_static_init()
{
  char *msg = "PREODB_static_init(): You were not supposed to call this routine";
  int len = strlen(msg);
  codb_abort_func_(msg,len);
}
