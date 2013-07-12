/* muldefs.c */

#include "defs.h"

PRIVATE int C_blacklist(const char *name)
{
  fprintf(stderr,
	  "*** Error: Attempt to run the dummy version of C_blacklist%s()-routine.\n",
	  name);
  fprintf(stderr,
	  "           Re-run 'bl95 BLACKLIST' with 'setenv BL_GEN_C' and\n");
  fprintf(stderr,"    re-link BLACKBOX with the just created 'C_code.c' -file.\n");
  fprintf(stderr,"    Or use 'blcomp'-script with option '-c'.\n");
  exit(1);
  return 1;
}

PUBLIC int C_blacklist_header()
{
  return C_blacklist("_header");
}

PUBLIC int C_blacklist_body_entry()
{
  return C_blacklist("_body_entry");
}
