#include "bufrio.h"

FORTRAN_CALL void
bufr_get_msg_(const integer4 *unit,
	      integer4        pbuf[],
	      const integer4 *kbufsize,
	      integer4       *nummsg_read,
	      integer4       *retcode)
{
  int rc = 0;
  int index = IOINDEX(*unit);

  if (iostuff_debug) fprintf(stderr,"bufr_get_msg(%d)\n",*unit);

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
	int nextmsg;

	if (!pbufrio->jinfo) {
	  int retc = Bufr_gather_info(unit, pbufrio);
	  if (retc != 0) {
	    rc = retc;
	    goto finish;
	  }
	}
	
	nextmsg = pbufrio->nextmsg;

	if (nextmsg < pbufrio->global.nummsg) {
	  int offset  = pbufrio->msgoffset[nextmsg];
	  int lenmsg  = pbufrio->msglen[nextmsg];
	  int lenint  = RNDUP(lenmsg, sizeof(integer4))/sizeof(integer4);
	  int bufsize = MIN(lenint, *kbufsize);
	  
	  /* Bufr_memread() here: Put the next and only the message to the pbuf[] */
	  rc = Bufr_memread(unit, pbufrio, pbuf, bufsize, nummsg_read);
	  
	  if (rc != bufsize && *nummsg_read != 1) {
	    /* Error while extracting data */
	    rc = -6;
	    goto finish;
	  }
	}
	else {
	  /* EOF */
	  rc = -1;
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
  if (iostuff_debug) fprintf(stderr," : rc=%d, nummsg=%d\n",
			     rc, *nummsg_read);

  *retcode = rc;
}
