#include "bufrio.h"

void 
bufr_on_mrfs_(const integer4 *unit,
	      integer4 *retcode)
{
  int rc = 0;
  int index = IOINDEX(*unit);

  if (index >= 0 && index < MAXBUFRIO) {
    IObufr *pbufrio = &bufrio[index];

    rc = pbufrio->io.on_mrfs;
  }
  else {
    /* Error : Invalid internal file unit  */
    rc = -2;
  }

  *retcode = rc;
}

