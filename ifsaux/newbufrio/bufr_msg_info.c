#include "bufrio.h"

#ifdef FUJITSU
#pragma global noalias
#pragma global novrec
#endif

void 
bufr_msg_info_(const integer4 *unit, 
	       integer4        msglen[],
	       integer4        msgsubsets[],
	       const integer4 *nummsg,
	       integer4       *retcode)
{
  int rc = 0;
  int index = IOINDEX(*unit);
  int bin = IOBIN(*unit);

  if (iostuff_debug) fprintf(stderr,"%s(%d) ", "bufr_msg_info", *unit);

  if (index >= 0 && index < MAXBUFRIO) {
    IObufr *pbufrio = &bufrio[index];

    if (pbufrio->io.is_inuse) {
      if (!pbufrio->io.read_only) {
	/* Error : File was open for write only */
	rc = -3;
	goto finish;
      }
      else {
	int lenmsg, lenint;
	int j, n = MIN(*nummsg, pbufrio->global.nummsg);

	for (j=0; j<n; j++) {
	  lenmsg = pbufrio->msglen[j];
	  lenint = RNDUP(lenmsg, sizeof(integer4))/sizeof(integer4);
	  msglen[j] = lenint;
	}
	
	for (j=0; j<n; j++) {
	  msgsubsets[j] = pbufrio->msgsubsets[j];
	}

	rc = n;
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
  *retcode = rc;

  return;
}
