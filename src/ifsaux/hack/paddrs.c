#include <stdio.h>

/*
 * Used to get a string representation of an address from FORTRAN.
 * Useful to generate unique ids.
 */

void paddrs_ (char * s, void * p, int slen)
{
  int n = snprintf (s, slen, "0x%llx", p);
  int i;
  for (i = n; i < slen; i++)
    s[i] = ' ';
}
