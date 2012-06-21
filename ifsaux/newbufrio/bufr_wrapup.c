#include "bufrio.h"

/* Close any files that have been opened via BUFR-lib */

FORTRAN_CALL void
bufr_wrapup_(integer4  *retcode)
{
  int rc = 0;
  int i;

  if (iostuff_debug) fprintf(stderr,"bufr_wrapup\n");

  for (i=0; i<MAXBUFRIO; i++) {
    IObufr *pbufrio = &bufrio[i];
    if (pbufrio->io.is_inuse) {
      integer4 unit = i;
      integer4 retc;
      bufr_close_(&unit, &retc);
      rc++;
    }
  }

  if (iostuff_debug) fprintf(stderr," : rc=%d\n",rc);

  *retcode = rc;
}
