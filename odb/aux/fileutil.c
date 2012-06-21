
#include "alloc.h"

#include <sys/types.h>
#include <sys/stat.h>

int
file_exist_(const char *s)
{
  int exist = 0;
  if (s) {
    extern char *IOresolve_env(const char *str); /* from libioassign.a */
    struct stat buf;
    char *file = IOresolve_env(s);
    exist = (stat(file, &buf) == -1) ? 0 : 1;
    FREE(file);
  } /* if (s) */
  return exist;
}

int
rename_file_(const char *in, const char *out)
{
  int rc = 0;
  if (in && out) {
    extern char *IOresolve_env(const char *str); /* from libioassign.a */
    int exist_infile = file_exist_(in);
    if (exist_infile) {
      int exist_outfile = file_exist_(out);
      char *in_resolved = IOresolve_env(in);
      char *out_resolved = IOresolve_env(out);
      if (exist_outfile) {
	if (remove(out_resolved) != 0) {
	  perror(out_resolved);
	  rc = 2;
	}
      } /* if (exist_outfile) */
      if (rc == 0 && rename(in_resolved, out_resolved) != 0) {
	perror("rename_file: rename()");
	fprintf(stderr,"***Warning: Unable to rename '%s' to '%s'\n",
		in_resolved, out_resolved);
	rc = 3;
      } /* if (rename(in_resolved, out_resolved) != 0) */
      FREE(in_resolved);
      FREE(out_resolved);
    }
    else {
      fprintf(stderr,"***Warning: Unable to locate (in)file '%s'\n",in);
      rc = 1;
    } /* if (exist_infile) */
  }
  return rc;
}

int
remove_file_(const char *filename)
{
  int rc = 0;
  if (filename) {
    /* from libioassign.a */
    extern char *IOtruename(const char *name);
    char *p = IOtruename(filename); 
    if (p) rc = remove(p);
    FREE(p);
  }
  return rc;
}
