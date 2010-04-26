/* 
   Missing external for OULAN (CALL SWAB)
   Adopted from ODB's swapbytes.{c,h} files
   Author: Sami Saarinen, CSC/Finland, 26-Mar-2010
*/

#include <stdio.h>

/* Swap bytes in 32 bit value.  */
#define bswap32bits(x) \
     (  (((x) & 0xff000000) >> 24) \
      | (((x) & 0x00ff0000) >>  8) \
      | (((x) & 0x0000ff00) <<  8) \
      | (((x) & 0x000000ff) << 24) )

void
swab_(void *v, const int *vlen)
{
  unsigned int *u = v;
  int j,ulen = vlen ? *vlen : 0;
  for (j=0; j<ulen; j++) {
    u[j] = bswap32bits(u[j]);
  }
}

void
swab(void *v, const int *vlen)
{
    swab_(v, vlen);
}

