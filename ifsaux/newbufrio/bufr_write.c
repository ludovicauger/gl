#include "bufrio.h"

FORTRAN_CALL void 
bufr_write_(const integer4 *unit,
	    const integer4  pbuf[],
	    const integer4 *kbufsize,
	    integer4       *retcode)
{
  int rc = 0;
  int index = IOINDEX(*unit);
  int bin = IOBIN(*unit);

  if (iostuff_debug) fprintf(stderr,"%s(%d,w=%d) ", "bufr_write", *unit, *kbufsize);

  if (index >= 0 && index < MAXBUFRIO) {
    IObufr *pbufrio = &bufrio[index];

    if (pbufrio->io.is_inuse) {
      if (pbufrio->io.read_only) {
	/* Error : File was open for read only */
	rc = -3;
	goto finish;
      }

      if (bin >= 0 && bin < pbufrio->io.numbins) {
	IObin *pbin = &pbufrio->io.bin[bin];
	FILE *fp = pbin->fp;
	int bufsize = *kbufsize;
	
	/* fwrite() */
	if (iostuff_stat) IOtimes(NULL);
	rc = fwrite(pbuf, sizeof(integer4), bufsize, fp);
	if (iostuff_stat) IOtimes(&pbin->stat.t);
	
	if (iostuff_debug) fprintf(stderr," : fwrite(%d:%s)",rc,"BUFR");
	
	pbin->filepos += rc * sizeof(integer4);
	
	if (iostuff_stat) {
	  pbin->stat.bytes += rc * sizeof(integer4);
	  pbin->stat.num_trans++;
	}
	
	if (rc != bufsize) {
	  /* Error while writing data */
	  rc = -1;
	}
      }  
      else {
	/* Error : Attempt to use an invalid bin */
	rc = -5;
      }
     }
    else {
      /* Error : File was not in use */
      rc = -4;
    }
  }
  else {
    /* Error : Invalid internal file unit */
    rc = -2;
  }

 finish:

  if (iostuff_debug) fprintf(stderr," : rc=%d\n",rc);

  *retcode = rc;
}
