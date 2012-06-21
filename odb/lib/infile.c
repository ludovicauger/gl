
/* infile.c */

/* A very slow implementation for the moment */

#include "odb.h"

PRIVATE boolean
get_next(FILE *fp, double *d)
{
  int n = fscanf(fp, "%lf", d);
  return (n == 1);
}

PUBLIC boolean
odb_infile_(const char *filename, const double target)
{
  FILE *fp = NULL;
  boolean found = 0;
  boolean is_pipe = (*filename == '|');
  if (is_pipe) {
    filename++;
    fp = popen(filename,"r");
  }
  else {
    fp = fopen(filename,"r");
  }
  while (fp) {
    double d;
    if (!get_next(fp, &d)) break;
    if (Func_uintequal(d, target)) {
      found = 1;
      break;
    }
  }
  if (fp) {
    if (is_pipe) {
      pclose(fp);
    }
    else {
      fclose(fp);
    }
  }
  return found;
}

PUBLIC boolean
odb_notinfile_(const char *filename, const double target)
{
  FILE *fp = NULL;
  boolean notfound = 1;
  boolean is_pipe = (*filename == '|');
  if (is_pipe) {
    filename++;
    fp = popen(filename,"r");
  }
  else {
    fp = fopen(filename,"r");
  }
  while (fp) {
    double d;
    if (!get_next(fp, &d)) break;
    if (Func_uintequal(d, target)) {
      notfound = 0;
      break;
    }
  }
  if (fp) {
    if (is_pipe) {
      pclose(fp);
    }
    else {
      fclose(fp);
    }
  }
  return notfound;
}
