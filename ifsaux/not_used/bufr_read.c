#include "bufrio.h"


FORTRAN_CALL void 
bufr_read_(const integer4 *unit,
	   integer4        pbuf[],
	   const integer4 *kbufsize,
	   integer4       *nummsg_read,
	   integer4       *retcode)
{
  int rc = 0;
  int index = IOINDEX(*unit);

  if (iostuff_debug) 
    fprintf(stderr,"%s(%d,w=%d) ", "bufr_read", *unit, *kbufsize);

  *nummsg_read = 0;

  if (index >= 0 && index < MAXBUFRIO) {
    IObufr *pbufrio = &bufrio[index];

    if (pbufrio->io.is_inuse) {
      if (!pbufrio->io.read_only) {
	/* Error : File was open for write only */
	rc = -3;
	goto finish;
      }
      else {
	int bufsize = *kbufsize;

	if (!pbufrio->jinfo) {
	  int retc = Bufr_gather_info(unit, pbufrio);
	  if (retc != 0) {
	    rc = retc;
	    goto finish;
	  }
	}

	/* Bufr_memread() : Puts as many messages as possible into the pbuf[] */
	rc = Bufr_memread(unit, pbufrio, pbuf, bufsize, nummsg_read);
	
	if (iostuff_debug) fprintf(stderr," : Bufr_memread(%d:%s)",rc,"BUFR");
	
	if (rc == 0 && *nummsg_read == 0) {
	  /* EOF */
	  rc = -1;
	  goto finish;
	}

	if (rc < 0) {
	  /* Error while extracting data */
	  rc = -6;
	  goto finish;
	}
      }
    }
    else {
      /* Error : File was not in use */
      rc = -4;
    }
  }
  else {
    /* Error : Invalid internal file unit  */
    rc = -2;
  }

 finish:

  if (iostuff_debug) fprintf(stderr," : rc=%d, *nummsg_read=%d\n",
			     rc, *nummsg_read);

  *retcode = rc;
}
