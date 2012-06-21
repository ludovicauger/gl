
/* orlist.c */

#include "odb.h"

PUBLIC boolean
odb_inlist_(const double target, int n, ...)
{
  boolean found = 0;
  int j;
  double d;
  va_list ap;
  va_start(ap, n);
  for (j=0; j<n; j++) {
    d = va_arg(ap, double);
    if (Func_uintequal(d, target)) {
      found = 1;
      break;
    }
  }
  va_end(ap);
  return found;
}

PUBLIC boolean
odb_notinlist_(const double target, int n, ...)
{
  boolean notfound = 1;
  int j;
  double d;
  va_list ap;
  va_start(ap, n);
  for (j=0; j<n; j++) {
    d = va_arg(ap, double);
    if (Func_uintequal(d, target)) {
      notfound = 0;
      break;
    }
  }
  va_end(ap);
  return notfound;
}
