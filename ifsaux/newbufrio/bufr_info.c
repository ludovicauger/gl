#include "bufrio.h"

#define JINFOLEN  8

/* Info-vector :

   1) Total length of the BUFR-file(s) in bytes
   2) No. of BUFR-messages in total
   3) No. of subsets in total
   4) Longest BUFR-message in bytes
   5) No. of integers needed to hold the BUFR-file(s) in memory
      [ *NOT* simply info(1) divided by sizeof(int) ]
   6) No. of integers needed to hold the longest BUFR-msg in memory
      [ *NOT* simply info(4) divided by sizeof(int) ] 
   7) The largest subset found
   8) =1 if the actual file on memory resident file system

*/

#ifdef FUJITSU
#pragma global noalias
#pragma global novrec
#endif


FORTRAN_CALL void 
bufr_info_(const integer4 *unit, 
	   integer4        info[],
	   const integer4 *infolen,
	   integer4       *retcode)
{
  int rc = 0;
  int index = IOINDEX(*unit);

  if (iostuff_debug) fprintf(stderr,"bufr_info(%d)\n",index);

  if (index >= 0 && index < MAXBUFRIO) {
    IObufr *pbufrio = &bufrio[index];

    if (pbufrio->io.is_inuse && 
	pbufrio->io.read_only) {
      int mininfo = 0;

      if (!pbufrio->jinfo) {
	/* Read BUFR-files in-core */

	int bin;
	int total_size = 0;
	int j, nummsg, numsubsets, numints;
	int largest_subset, maxmsglen;
	int jinfo[JINFOLEN]; 
	int numbins = pbufrio->io.numbins;
	byte1 *pstart;
	
	for (bin=0; bin<numbins; bin++) {
	  IObin *pbin = &pbufrio->io.bin[bin];
	  total_size += pbin->filesize;
	}
	
	pbufrio->bufrdata.len = total_size;
	ALLOC(pbufrio->bufrdata.p, pbufrio->bufrdata.len);
	
	pstart = pbufrio->bufrdata.p;
	
	for (bin=0; bin<numbins; bin++) {
	  IObin *pbin = &pbufrio->io.bin[bin];

	  /* Read data straight into the memory */
	  if (iostuff_stat) IOtimes(NULL);      
	  rc = fread(pstart, sizeof(*pstart), pbin->filesize, pbin->fp);
	  if (iostuff_stat) IOtimes(&pbin->stat.t);

	  if (rc != pbin->filesize) {
	    rc = -6; /* Error: Unable to read all data */
	    goto finish;
	  }

	  pbin->filepos = pbin->filesize;

	  if (iostuff_stat) {
	    pbin->stat.bytes += pbin->filesize;
	    pbin->stat.num_trans += 1;
	  }

	  pstart += pbin->filesize;
	}

	/* File(s) are read; lets close them and release possibly
	   some I/O-buffer space */
	
	for (bin=0; bin<numbins; bin++) {
	  IObin *pbin = &pbufrio->io.bin[bin];
	  int (*close_func)(FILE *stream) = 
	    (pbufrio->io.scheme == external) ? pclose : fclose;
	  
	  if (iostuff_stat) IOtimes(NULL);
	  close_func(pbin->fp);
	  if (iostuff_stat) {
	    IOtimes(&pbin->stat.t);
	    pbin->stat.num_trans++;
	  }

	  time(&pbin->stat.close_time); 
  
	  /* Free I/O-buffer space, but do not touch the 
	     "pbin->readbuf.len" since there is use for it 
	     in bufr_close() */
	  FREE(pbin->readbuf.p);
	}
	
	Bufr_msg_scan_1(&pbufrio->bufrdata, 
			&pbufrio->global.nummsg, 
			&pbufrio->global.maxmsglen);

	ALLOC(pbufrio->msglen, pbufrio->global.nummsg);
	ALLOC(pbufrio->msgoffset, pbufrio->global.nummsg);
	ALLOC(pbufrio->msgsubsets, pbufrio->global.nummsg);
	
	Bufr_msg_scan_2(&pbufrio->bufrdata, 
			pbufrio->global.nummsg,
			pbufrio->msglen, 
			pbufrio->msgoffset,
			pbufrio->msgsubsets);

	/* Global values */

	nummsg = pbufrio->global.nummsg;

	numints = 0;
	for (j=0; j<nummsg; j++) {
	  int lenmsg = pbufrio->msglen[j];
	  int lenint = RNDUP(lenmsg, sizeof(integer4))/sizeof(integer4);
	  numints += lenint;
	}
	pbufrio->global.numints = numints;

	numsubsets = 0;
	for (j=0; j<nummsg; j++) {
	  numsubsets += pbufrio->msgsubsets[j];
	}
	pbufrio->global.numsubsets = numsubsets;

	largest_subset = 0;
	for (j=0; j<nummsg; j++) {
	  largest_subset = MAX(largest_subset, pbufrio->msgsubsets[j]);
	}
	pbufrio->global.largest_subset = largest_subset;

	maxmsglen = pbufrio->global.maxmsglen;
	pbufrio->global.maxmsglen_ints = 
	  RNDUP(maxmsglen, sizeof(integer4))/sizeof(integer4);

	/* Per bin values */

	if (numbins > 1) {
	  int bin_offset = 0;
	  int j_offset = 0;

	  for (bin=0; bin<numbins; bin++) {
	    IObin *pbin = &pbufrio->io.bin[bin];
	    IObuf tmp; 
	    int bin_length = pbin->filesize;

	    tmp.p   = &pbufrio->bufrdata.p[bin_offset];
	    tmp.len = bin_length;

	    Bufr_msg_scan_1(&tmp, 
			    &nummsg, 
			    &maxmsglen);

	    pbufrio->per_bin[bin].nummsg = nummsg;
	    pbufrio->per_bin[bin].maxmsglen = maxmsglen;
	    
	    numints = 0;
	    for (j=0; j<nummsg; j++) {
	      int lenmsg = pbufrio->msglen[j+j_offset];
	      int lenint = RNDUP(lenmsg, sizeof(integer4))/sizeof(integer4);
	      numints += lenint;
	    }
	    pbufrio->per_bin[bin].numints = numints;

	    numsubsets = 0;
	    for (j=0; j<nummsg; j++) {
	      numsubsets += pbufrio->msgsubsets[j+j_offset];
	    }
	    pbufrio->per_bin[bin].numsubsets = numsubsets;
	    
	    largest_subset = 0;
	    for (j=0; j<nummsg; j++) {
	      largest_subset = 
		MAX(largest_subset, pbufrio->msgsubsets[j+j_offset]);
	    }
	    pbufrio->per_bin[bin].largest_subset = largest_subset;

	    maxmsglen = pbufrio->per_bin[bin].maxmsglen;
	    pbufrio->per_bin[bin].maxmsglen_ints = 
	      RNDUP(maxmsglen, sizeof(integer4))/sizeof(integer4);

	    bin_offset += bin_length;
	    j_offset += nummsg;
	  }
	}
	else {
	  pbufrio->per_bin[0].nummsg = pbufrio->global.nummsg;
	  pbufrio->per_bin[0].numsubsets = pbufrio->global.numsubsets;
	  pbufrio->per_bin[0].maxmsglen = pbufrio->global.maxmsglen;
	  pbufrio->per_bin[0].numints = pbufrio->global.numints;
	  pbufrio->per_bin[0].maxmsglen_ints = pbufrio->global.maxmsglen_ints;
	  pbufrio->per_bin[0].largest_subset = pbufrio->global.largest_subset;
	}

	pbufrio->nextmsg = 0;

	jinfo[1-1] = pbufrio->bufrdata.len;
	jinfo[2-1] = pbufrio->global.nummsg;
	jinfo[3-1] = pbufrio->global.numsubsets;
	jinfo[4-1] = pbufrio->global.maxmsglen;
	jinfo[5-1] = pbufrio->global.numints;
	jinfo[6-1] = pbufrio->global.maxmsglen_ints;
	jinfo[7-1] = pbufrio->global.largest_subset;
	jinfo[8-1] = pbufrio->io.on_mrfs;

	pbufrio->jinfolen = JINFOLEN;
	ALLOC(pbufrio->jinfo, pbufrio->jinfolen);

	IOicopy(pbufrio->jinfo, jinfo, JINFOLEN);
      }
	
      mininfo = MIN(*infolen, pbufrio->jinfolen);
      IOicopy(info, pbufrio->jinfo, mininfo);

      rc = mininfo;
    }
    else {
      /* Error : File was not in use or was not opened for read only */
      rc = -4;
    }
  }
  else {
    /* Error : Invalid internal file unit  */
    rc = -2;
  }

 finish:

  if (iostuff_debug) fprintf(stderr," : rc=%d\n",rc);

  *retcode = rc;
  
}
