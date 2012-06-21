#ifdef PBFP_IS_NOT_OBSOLETE
#include <stdio.h>

extern FILE** fptable;
extern int fptableSize;

FILE * pbfp_not_used(long index) {
  /* Use the one from pbio.c */
  if( (fptable == NULL) || ((int)index < 0) || ((int)index >= fptableSize) )
    return (FILE *) NULL;
  else
    return fptable[index];
}

#else /* pbfp is indeed obsolete */
static void dummy_pbfp()
{
}
#endif
