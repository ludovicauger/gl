
/* version.c */

/* Keeps track of ODB-version */

#include "odb.h"

PUBLIC const char *
codb_versions_(double *major, double *minor)
{
  /* Keep the following consistent with the 2 following values below, please !! */
  static const char cycle_str[] = "CY31R0.0"; 
  const double Version_Major = 31;
  const double Version_Minor = 0.0; /* Two digits precision (X.Y) here, please !! */
  if (major) *major = Version_Major;
  if (minor) *minor = Version_Minor;
  return cycle_str;
}
