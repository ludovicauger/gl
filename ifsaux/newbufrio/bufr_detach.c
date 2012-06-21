#include "bufrio.h"

FORTRAN_CALL void 
bufr_detach_(const integer4 *unit, integer4 *retcode)
{
  int rc = 0;
  int index = IOINDEX(*unit);

  if (iostuff_debug) fprintf(stderr,"bufr_detach(%d) ",index);

  if (index >= 0 && index < MAXBUFRIO) {
    IObufr *pbufrio = &bufrio[index];

    if (pbufrio->io.is_inuse) {
      if (!pbufrio->io.read_only) {
	/* If WRITE-ONLY -file, then flush the current contents of the I/O-buf */
	int numbins = pbufrio->io.numbins;
	int j;

	for (j=0; j<numbins; j++) {
	  IObin *pbin = &pbufrio->io.bin[j];
	  FILE  *fp   =  pbin->fp;

	  /* fflush() */
	  if (iostuff_stat) IOtimes(NULL);
	  (void)fflush(fp);
	  if (iostuff_stat) {
	    IOtimes(&pbin->stat.t);
	    pbin->stat.num_trans++;
	  }

	} /* for (j=0; j<numbins; j++) */
      }

      pbufrio->io.is_detached = true;

      if (iostuff_debug)
	fprintf(stderr," file='%s', alias='%s%s', numbins=%d\n",
		pbufrio->io.logical_name, 
		pbufrio->io.leading_part,
		(pbufrio->io.numbins == 1) ? "\0" : ",*",
		pbufrio->io.numbins);
      rc = 0;
    }
    else {
      /* Error : File not in use i.e. reference not found */
      rc = -1;
    }
  }
  else {
    /* Error: Invalid internal file unit */
    rc = -2;
  }

  if (iostuff_debug) fprintf(stderr," : rc=%d\n",rc);

  *retcode = rc;
}
