#include "bufrio.h"

FORTRAN_CALL void 
bufr_rewind_(integer4 *unit,
	     integer4 *retcode)
{
  int rc = 0;
  int index = IOINDEX(*unit);
  int bin = IOBIN(*unit); /* Ignored, since ALL units will be rewound */

  if (iostuff_debug) fprintf(stderr,"bufr_rewind(%d) ",*unit);

  if (index >= 0 && index < MAXBUFRIO) {
    IObufr *pbufrio = &bufrio[index];

    if (pbufrio->io.is_inuse) {
      if (pbufrio->io.read_only) {
	/* For read-only files the rewind is trivial */
	pbufrio->nextmsg = 0;
      }
      else {
	int j, numbins = pbufrio->io.numbins;

	for (j=0; j<numbins; j++) {
	  IObin *pbin = &pbufrio->io.bin[j];

	  if (pbufrio->io.scheme == none) {
	    FILE *fp = pbin->fp;
	  
	    /* Safe to seek at the beginning since regular, non-piped I/O */
	    rewind(fp);
	  
	    pbin->filepos = 0;
	    rc = 0;
	  }
	  else {
	    /* The following may eventually lead to a truncated file
	       if not used correctly */
	    integer4 retc;
	    char *file = IOstrdup(pbufrio->io.logical_name);
	    char *mode = "w";
	  
	    bufr_close_(unit, &retc);
	    rc = retc;
	  
	    if (rc == 0) {
	      bufr_open_(unit, file, mode, &retc, strlen(file), strlen(mode));
	      rc = retc;
	      if (rc == 0) {
		FREE(file);
		break;
	      }
	    }
	  }
	} /* for (j=0; j<numbins; j++) */
      } /* if (pbufrio->io.read_only) */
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

  if (iostuff_debug) fprintf(stderr," : rc=%d\n",rc);

  *retcode = rc;
}
