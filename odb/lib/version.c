
/* version.c */

/* Keeps track of ODB-version */

#include "alloc.h"
#include "magicwords.h"

#define VERSION_MAJOR 32     /* A positive integer; Number(s) after possible decimal point are ignored */
#define VERSION_MINOR 3.000  /* Four digits precision/three decimal points (e.q. 2.068) here, please */
			     /* Please make also sure the last digit is between 1 and 9 i.e. not 0 */

const char *
codb_versions_(double *major, double *minor, int *numeric)
{
  static char *cycle_str = NULL;
  if (!cycle_str) { /* first time */
    ALLOC(cycle_str, 20);
    snprintf(cycle_str, 20, "CY%.0fR%.3f", (double)VERSION_MAJOR, (double)VERSION_MINOR);
  }
  if (major) *major = (int)VERSION_MAJOR;
  if (minor) *minor = VERSION_MINOR;
  if (numeric) *numeric = ((int)VERSION_MAJOR) * 10000 + (int)(VERSION_MINOR * 1000);
  return (const char *)cycle_str;
}
