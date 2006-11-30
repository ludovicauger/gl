
/* magicwords.c */

#include "magicwords.h"
#include <stdio.h>
#include <stdlib.h>

/* Access functions; also Fortran-callable */

void get_magic_pcma_(const int *reversed, unsigned int *value)
{
  *value = (!*reversed) ? PCMA : AMCP;
}

void get_magic_odb__(const int *reversed, unsigned int *value)
{
  *value = (!*reversed) ? ODB_ : _BDO;
}

void get_magic_odbi_(const int *reversed, unsigned int *value)
{
  *value = (!*reversed) ? ODBI : IBDO;
}

void get_magic_mr2d_(const int *reversed, unsigned int *value)
{
  *value = (!*reversed) ? MR2D : D2RM;
}

void get_magic_hc32_(const int *reversed, unsigned int *value)
{
  *value = (!*reversed) ? HC32 : _23CH;
}

void get_magic_algn_(const int *reversed, unsigned int *value)
{
  *value = (!*reversed) ? ALGN : NGLA;
}

void get_magic_mmry_(const int *reversed, unsigned int *value)
{
  *value = (!*reversed) ? MMRY : YRMM;
}

void get_magic_idxb_(const int *reversed, unsigned int *value)
{
  *value = (!*reversed) ? IDXB : BXDI;
}

void get_magic_dca2_(const int *reversed, unsigned int *value)
{
  *value = (!*reversed) ? DCA2 : _2ACD;
}

/* Maximum # of columns permitted */

/* Note: Shared between ODB/SQL compiler and libodb.a
   If you make sure you're consistent, use the same ODB_MAXCOLS to override */

int ODB_maxcols()
{
  static int Maxcols = 99999; /* Reasonably big, ugh ? */
  static int first_time = 1;
  if (first_time) { /* Not thread safe, but used by ODB/SQL compiler, too */
    char *env = getenv("ODB_MAXCOLS");
    int value = Maxcols;
    if (env) value = atoi(env);
    if (value > 1000 && value < 1000000000) Maxcols = value;
    first_time = 0;
  }
  return Maxcols;
}

void codb_maxcols_(int *maxcols)
{
  if (maxcols) *maxcols = ODB_maxcols();
}
