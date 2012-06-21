#include "bufrio.h"

FORTRAN_CALL void
bufr_bin_info_(const integer4 *unit,
	       integer4       *numbins,
	       integer4       *binfactor)
{
  int index = IOINDEX(*unit);

  if (iostuff_debug) fprintf(stderr,"bufr_bin_info(%d)\n", *unit);

  *binfactor = IOBINFACTOR;

  if (index >= 0 && index < MAXBUFRIO) {
    IObufr *pbufrio = &bufrio[index];
    *numbins = pbufrio->io.is_inuse ? pbufrio->io.numbins : 0;
  }
  else {
    *numbins = -1;
  }
}
