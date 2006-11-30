/*

   mrfs2disk : 

   Copies a file from the memory resident file system of a PE
   to the disk.

   Usage: mrfs2disk $MRFSDIR/file[.%d] /disk/path/file[.%d]

   * Each processor writes its output file independently,
   but a lock step.

   * If the output file does NOT contain the '%' sign, 
   CONCATENATION of input files from each PE to the
   output file will automatically take place with a special 
   starting address information prepended to the file.
   The CONCATENATION order is from PE=NPROC down to PE=1.

   * Only full pathnames (i.e. no dots '.') are accepted

   
   Author: Sami Saarinen, ECMWF, 12/12/1997

 */
   
#include "hdr.h"

#define READ_IN(mype, d, dlen, str, lockstep) \
{ \
   if (dlen > 0) { \
   fp_in = mrfsio_fopen(input, \
			'r', \
			&in, \
			mype, \
			readsize, \
			0, \
			0, \
			lockstep); \
   rc = mrfsio_fread(fp_in, \
		     (unsigned char *)(d), \
		     dlen, \
		     str, \
		     lockstep); \
   mrfsio_fclose(fp_in, &in, lockstep); \
   } \
}

#define WRITE_OUT(mype, d, dlen, str, lockstep) \
{ \
   if (dlen > 0) { \
   fp_out = mrfsio_fopen(output, \
			 'w', \
			 &out, \
			 mype, \
			 (writesize == -1) ? dlen : writesize, \
			 (prealloc == -1)  ? dlen : prealloc, \
			 (extent == -1)    ? prealloc : extent, \
			 lockstep); \
   rc = mrfsio_fwrite(fp_out, \
		      (const unsigned char *)(d), \
		      dlen, \
		      str, \
		      lockstep); \
   mrfsio_fclose(fp_out, &out, lockstep); \
   } \
}


#define J j-1

int 
mrfs2disk(const char *input,
	  const char *output)
{
  int rc = 0;
  int retlock = 0;
  unsigned char concat = 0;
  int vnpes;
  IObuf in  = { 0, NULL };
  IObuf out = { 0, NULL };
  FILE *fp_in, *fp_out;
  int target, tag, type, len;
  int comm = 0;
  int sync = 0;
  int block = 0;
  int recv_len, recv_from, recv_tag;
  int j, k;
  unsigned char *d = NULL;

  concat = strchr(output,'%') ? 0 : 1;

  vnpes = vnproc;

  if (myproc == 1) {
    fprintf(stderr,
	    "From MRFS to DISK: %s ==> %s %s\n",
	    input, output,
	    concat ? "with concatenation" : "\0");
  }

  /* Find out the maximum file size on any PEs
     to be able to allocate largest possible incore-buffer
     on PE#1 */

  if (concat) {
    int ack;
    int acklen = 0;
    int acktype = 0;
    int root = 1;
    
    int *fsizes;
    int fstotal, fsmax;

    ALLOC(fsizes, vnpes);

    /* Get file size information */

    target = 1;
    type = 1;
    tag = 100;
    len = 1;

    if (myproc == 1) {
      k = 0;
      for (j=1; j<=vnpes; j++) {
	int physpe = PHYSPROC(j);

	if (physpe == myproc) {
	  int fs;
	  int mype = j;
	  char *ifile = mrfsio_convname(input, mype);

	  if (lockstep) MPE_LOCK(&lock_id, &retlock);
	  fs = filesize(ifile);
	  if (lockstep) MPE_UNLOCK(&lock_id, &retlock);
	  if (fs < 0) ABEND(ifile);

	  FREE(ifile);

	  fsizes[J] = fs;
	}
	else {
	  tag = 100 + j;
	  RECV(&fsizes[J], len, type, physpe);
	}
      }

      fstotal = 0;
      for (j=1; j<=vnpes; j++) {
	fstotal += fsizes[J];
      }

    }
    else {
      target = 1;

      for (k=0; k<nrrpes; k++) {
	int fs;
	int mype = myrrpe[k];
	char *ifile = mrfsio_convname(input, mype);

	if (lockstep) MPE_LOCK(&lock_id, &retlock);
	fs = filesize(ifile);
	if (lockstep) MPE_UNLOCK(&lock_id, &retlock);
	if (fs < 0) ABEND(ifile);

	FREE(ifile);

	tag = 100 + mype;
	SEND(&fs, len, type, target);
      }
    }

    type = 1;
    tag = 10;

    MPE_BROADCAST(fsizes, &vnpes, &type, &root, &tag,
		  &comm, &sync, &block,
		  &rc);

    fsmax = 0;
    for (j=1; j<=vnpes; j++) {
      fsmax = MAX(fsmax,fsizes[J]);
    }

    if (verbose && myproc == 1) {
      MPE_LOCK(&lock_vb, &retlock);
      for (j=1; j<=vnpes; j++) {
	fprintf(stderr,"%d(%d) ==> fsize=%d\n",j,PHYSPROC(j),fsizes[J]);
      }
      fprintf(stderr,"fsmax = %d\n",fsmax);
      MPE_UNLOCK(&lock_vb, &retlock);
    }

    ALLOC(d, fsmax);

    /* Each PE performs read asynchronously from $MRFSDIR 
       and then sends incore data over to PE#1.
       PE#1 concatenates it into a single file
       in a descending PE-order [VNPROC..1] 
       with special concatenation information at the 
       beginning of the new file */

    target = 1;
    type = 0;
    tag = 200;

    if (myproc == 1) {
      /* On PE#1 only: receive data and write it out in a descending PE-order */

      int i;
      int full_len;
      unsigned int *initbuf;
      int initbufr_len = 1 + 1 + 2*vnpes;

      full_len = fstotal + initbufr_len * sizeof(*initbuf);

      fp_out = mrfsio_fopen(output,
			    'w',
			    &out,
			    myproc,
			    (writesize == -1) ? full_len : writesize,
			    (prealloc == -1)  ? full_len : prealloc,
			    (extent == -1)    ? prealloc : extent,
			    lockstep);

      /* Write the initial information */

      ALLOC(initbuf, initbufr_len);
      
      initbuf[0] = MR2D;
      initbuf[1] = vnpes;
      i = 2;
      for (j=vnpes; j>=1; j--) {
	initbuf[i  ] = j;
	initbuf[i+1] = fsizes[J];
	i += 2;
      }

      rc = mrfsio_fwrite(fp_out,
			 (const unsigned char *)initbuf,
			 sizeof(*initbuf) * initbufr_len, 
			 "fwrite(initbuf)",
			 lockstep);

      for (j=vnpes; j>=1; j--) {
	int i, nblocks, ntot, nrem;
	int physpe = PHYSPROC(j);
	
	if (physpe == myproc) {
	  int mype = j;

	  nblocks = 1;
	  len = fsizes[J];
	  nrem = 0;

	  READ_IN(mype, d, len, "fread(mype)", lockstep);
	}
	else {
	  if (mailbox_size > 0) {
	    ntot = fsizes[J];
	    nblocks = RNDUP(ntot,mailbox_size)/mailbox_size;
	    len = mailbox_size;
	    nrem = ntot%mailbox_size;
	  }
	  else {
	    nblocks = 1;
	    len = fsizes[J];
	    nrem = 0;
	  }
	}

	tag = 200 + j;

	if (verbose) {
	  MPE_LOCK(&lock_vb, &retlock);
	  fprintf(stderr,
		  "%d: Total datalen = %d, communicating with virtual-PE#%d, phys-PE#%d\n",
		  myproc, fsizes[J], j, physpe);
	  MPE_UNLOCK(&lock_vb, &retlock);
	}

	for (i=1; i<=nblocks; i++) {
	  if (i == nblocks && nrem > 0) len = nrem;

	  if (physpe != myproc) {
	    SEND(&ack, acklen, acktype, physpe);
	    RECV(d, len, type, physpe);
	  }
	  else {
	    recv_len = len;
	  }

	  if (verbose) {
	    MPE_LOCK(&lock_vb, &retlock);
	    fprintf(stderr,
		    "%d: %s block#%d of length %d (maxlen=%d)\n",
		    myproc,
		    (physpe == myproc) ? "Copied" : "Received",
		    i, recv_len, len);
	    MPE_UNLOCK(&lock_vb, &retlock);
	  }

	  rc = mrfsio_fwrite(fp_out,
			     (const unsigned char *)d, 
			     sizeof(*d) * recv_len,
			     "fwrite(d)",
			     lockstep);
	} /* for (i=1; i<=nblocks; i++) */
      } /* for (j=vnpes; j>=1; j--) */

      mrfsio_fclose(fp_out, &out, lockstep);
    }
    else {
      /* myproc > 1 : send data to master */

      target = 1;
      type = 0;

      for (k=nrrpes-1; k>=0; k--) {
	int i, nblocks, ntot, nrem;
	unsigned char *pd = d;
	int mype = myrrpe[k];
	int fs = fsizes[mype-1];

	READ_IN(mype, d, fs, "fread(myrrpe)", lockstep);

	if (mailbox_size > 0) {
	  ntot = fs;
	  nblocks = RNDUP(ntot,mailbox_size)/mailbox_size;
	  len = mailbox_size;
	  nrem = ntot%mailbox_size;
	}
	else {
	  nblocks = 1;
	  len = fs;
	  nrem = 0;
	}

	tag = 200 + mype;

	for (i=1; i<=nblocks; i++) {
	  if (i == nblocks && nrem > 0) len = nrem;

	  RECV(&ack, acklen, acktype, target);

	  if (verbose) {
	    MPE_LOCK(&lock_vb, &retlock);
	    fprintf(stderr,
		    "%d(%d): Sending block#%d of length %d to %d\n",
		    mype, myproc, i, len, target);
	    MPE_UNLOCK(&lock_vb, &retlock);
	  }

	  SEND(pd, len, type, target);
	  
	  pd += len;
	} /* for (i=1; i<=nblocks; i++) */
      } /* for (k=nrrpes-1; k>=0; k--) */
    }

    FREE(fsizes);
    FREE(d);
  }
  else {
    /* Not a "concat" */

    for (k=0; k<nrrpes; k++) {
      int mype = myrrpe[k];
      int myfs;
      char *ifile = mrfsio_convname(input, mype);
      
      if (lockstep) MPE_LOCK(&lock_id, &retlock);
      myfs = filesize(ifile);
      if (lockstep) MPE_UNLOCK(&lock_id, &retlock);
      if (myfs < 0) ABEND(ifile);
      
      FREE(ifile);
      
      ALLOC(d, myfs);

      /* Each PE reads asynchronously from $MRFSDIR (or from disk ;-(), but all
	 writes to a disk occur in a lock step to avoid possible
	 congestion at the I/O-PE. No message passing is involved */
      
      READ_IN(mype, d, myfs, "fread(async)", lockstep);
      
      /* Write the in-memory file to the disk in a lock step */
      
      WRITE_OUT(mype, d, myfs, "fwrite(async)", 1);
      
      FREE(d);
    } /* for (k=0; k<nrrpes; k++) */
  }

  return rc;
}



