/*

   disk2mrfs : 

   Copies a file from disk into the PE's memory resident 
   file system of a PE.

   Usage: disk2mrfs /disk/path/file $MRFSDIR/file[.%d]

   * PE#1 reads input file from a disk and distributes 
   its full contents to other PEs

   * Each processor writes its output file independently
   without lockstep (unless explicitly requested via -L flag)

   * Furthermore, if the input file happens to be a 
   CONCATENATED file scatters rather than copies its 
   contents to other PEs.

   * Only full filenames (i.e. no dots '.') are accepted

   
   Author: Sami Saarinen, ECMWF, 16/12/1997

 */
   
#include "hdr.h"

#define WRITE_OUT(mype, d, dlen, str, lockstep) \
{ \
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
}


#define J j-1

int 
disk2mrfs(const char *input,
	  const char *output)
{
  int rc = 0;
  int retlock = 0;
  int vnpes;
  unsigned char scatter = 0;
  int fs, myfs;
  IObuf in  = { 0, NULL };
  IObuf out = { 0, NULL };
  /* unsigned char *p_out; */
  /* int outlen; */
  FILE *fp_in, *fp_out;
  int *fsizes;
  int *fproc;
  int target, tag, type, len;
  int comm = 0;
  int sync = 0;
  int block = 0;
  int recv_len, recv_from, recv_tag;
  int j, k;
  int buf[3];
  int ack;
  int acklen = 0;
  int acktype = 0;
  unsigned char *d = NULL;

  if (strchr(input,'%')) {
    ABEND("Input file is not allowed to have a '%'-sign");
  }

  if (myproc == 1) {
    fs = filesize(input);
    if (fs < 0) ABEND(input);

    fp_in = mrfsio_fopen(input,
			 'r',
			 &in,
			 myproc,
			 readsize,
			 0,
			 0,
			 0);
  }

  target = 1;
  tag = 100;

  if (myproc == 1) {
    /* PE#1 scans for concatenated data */
    int jlast;
    unsigned int first_word;

    rc = mrfsio_fread(fp_in,
		      (unsigned char *)&first_word,
		      sizeof(first_word),
		      "fread(first_word)",
		      0);

    scatter = (first_word == MR2D) ? 1 : 0;

    if (verbose) {
      fprintf(stderr,"scatter = %d, first_word = %u, MR2D = %u\n",
	      scatter, first_word, MR2D);
    }

    fprintf(stderr,
	    "From DISK to MRFS: %s ==> %s %s\n",
	    input, output,
	    scatter ? "  (with scattering)" : "  (with replication)");

    vnpes = scatter ? vnproc : nproc;
    
    ALLOC(fsizes, vnpes);
    ALLOC(fproc, vnpes);

    for (j=1; j<=vnpes; j++) {
      fsizes[J] = 0;
      fproc[J] = 0;
    }

    if (scatter) {
      /* Data has to be scattered, 'cause it had been concatenated */
	
      unsigned int nchunks;
      int hdrlen;
      unsigned int sum;
      
      rc = mrfsio_fread(fp_in,
			(unsigned char *)&nchunks,
			sizeof(nchunks),
			"fread(nchunks)",
			0);
      
      hdrlen = (1 + 1 + 2 * nchunks) * sizeof(unsigned int);
      
      if (verbose) {
	fprintf(stderr,"nchunks = %d, hdrlen = %d\n",nchunks, hdrlen);
      }
      
      if (nchunks != vnpes) {
	fprintf(stderr,
		"*** Error: No. of chunks (%d) not equal to virtual no. of PEs (%d)\n",
		nchunks, vnpes);
	fprintf(stderr,
		"    Re-run possibly with '-n <vnproc>'\n");
	fprintf(stderr,
		"      or alternatively\n");
	fprintf(stderr,
		"    Use 'mr2d_split' -tool to split the data to the disk first\n");
	ABEND("nchunks != vnproc");
      }

      /* Not needed: nchunks = MIN(nchunks, vnpes); */
      
      for (j=1; j<=nchunks; j++) {
	unsigned int nbytes;
	unsigned int pair[2];
	
	rc = mrfsio_fread(fp_in,
			  (unsigned char *)pair, 
			  2 * sizeof(unsigned int), 
			  "fread(pair)",
			  0);
	
	k      = pair[0];
	nbytes = pair[1];
	
	fsizes[J] = nbytes;
	fproc[J]  = k;
      }

      /* Cross-check that the sum of hdrlen and fsizes equals to filesize */

      sum = hdrlen;
      for (j=1; j<=nchunks; j++) {
	sum += fsizes[J];
      }

      if (sum != fs) ABEND("Sum of chunksizes do not equal to scatter file size");
    }
    else {
      /* No scatter; everybody gets the whole file (replication) */

      rc = fseek (fp_in, 0L, SEEK_SET);
      CHECK_ERROR("fseek/rewind",0);
      
      for (j=1; j<=vnpes; j++) {
	fsizes[J] = fs;
	fproc[J] = j;
      }
    }

    if (verbose) {
      for (j=1; j<=vnpes; j++) {
	fprintf(stderr,"virtual-PE#%d, phys-PE#%d, size=%d\n",
		fproc[J], PHYSPROC(fproc[J]), fsizes[J]);
      }
    }

    /* Distribute individual files/chunks */

    tag = 100;
    type = 1;
    len = 3;

    if (!scatter) {
      buf[0] = scatter;
      for (j=1; j<=vnpes; j++) {
	int physpe;
	target = fproc[J];
	
	physpe = PHYSPROC(target);
	
	if (physpe != myproc) {
	  buf[1] = fsizes[J];
	  if (verbose) {
	    MPE_LOCK(&lock_vb, &retlock);
	    fprintf(stderr,"Sending to #%d(%d): scatter=%d, fs=%d\n",
		    target, physpe, (int)scatter, fsizes[J]);
	    MPE_UNLOCK(&lock_vb, &retlock);
	  }
	  
	  buf[2] = target;
	  
	  SEND(buf, len, type, physpe);
	}
      } /* for (j=1; j<=vnpes; j++) */
    }

    /* Scatter or copy data */
    
    tag  = 200;
    type = 0;
    
    jlast = scatter ? vnpes : 1;

    for (j=1; j<=jlast; j++) {
      int i, ntot, nblocks, nrem;
      int dsize = fsizes[J];
      int physpe;
      unsigned char *dd = NULL;
      
      target = fproc[J];
      physpe = PHYSPROC(target);

      if (scatter) {
	tag = 100;
	type = 1;
	len = 3;

	buf[0] = scatter;
	if (physpe != myproc) {
	  buf[1] = dsize;
	  if (verbose) {
	    MPE_LOCK(&lock_vb, &retlock);
	    fprintf(stderr,"Sending to #%d(%d): scatter=%d, fs=%d\n",
		    target, physpe, (int)scatter, dsize);
	    MPE_UNLOCK(&lock_vb, &retlock);
	  }
	  
	  buf[2] = target;
	  
	  SEND(buf, len, type, physpe);
	}
      }

      tag  = 200;
      type = 0;

      ALLOC(dd, dsize);

      rc = mrfsio_fread(fp_in,
			(unsigned char *)dd, 
			sizeof(*dd) * dsize,
			"fread(dd)",
			0);

      if (physpe != myproc || !scatter) {
	unsigned char *pd = dd;

	if (mailbox_size > 0) {
	  ntot = dsize; 
	  nblocks = RNDUP(ntot,mailbox_size)/mailbox_size;
	  len = mailbox_size;
	  nrem = ntot%mailbox_size;
	}
	else {
	  nblocks = 1;
	  len = dsize;
	  nrem = 0;
	}

	for (i=1; i<=nblocks; i++) {
	  int k1, k2;

	  if (i == nblocks && nrem > 0) len = nrem;
	  
	  if (scatter) {
	    k1 = target;
	    k2 = target;
	  }
	  else {
	    k1 = 1;
	    k2 = nproc;
	  }

	  for (k=k1; k<=k2; k++) {
	    int ppe = PHYSPROC(k);

	    if (ppe != myproc) {
	      RECV(&ack, acklen, acktype, ppe);
	      if (verbose) {
		MPE_LOCK(&lock_vb, &retlock);
		fprintf(stderr,
			"%d: Sending block#%d of length %d to virtual-PE#%d, phys-PE#%d\n",
			myproc, i, len, k, ppe);
		MPE_UNLOCK(&lock_vb, &retlock);
	      }
	      SEND(pd, len, type, ppe);
	    }
	  } /* for (k=k1; k<=k2; k++) */

	  pd += len;
	} /* for (i=1; i<=nblocks; i++) */

	WRITE_OUT(myproc, dd, dsize, "fwrite(dd/own)", lockstep);

      } /* if (PHYSPROC(target) != myproc || !scatter) */

      else if (physpe == myproc) {
	/* Open and write output file, preferably to the $MRFSDIR */
	
	int mype = target;

	WRITE_OUT(mype, dd, dsize, "fwrite(dd)", lockstep);
      }

      FREE(dd);
    } /* for (j=1; j<=vnpes; j++) */

    FREE(fsizes);
    FREE(fproc);
    
    mrfsio_fclose(fp_in, &in, lockstep);
  }
  else {
    /* myproc > 1 */

    target = 1;

    for (k=0; k<nrrpes; k++) {
      int i, nblocks, ntot, nrem;
      unsigned char *pd;
      int mype;
      
      tag = 100;
      type = 1;
      len = 3;

      RECV(buf, len, type, target);
      
      scatter = buf[0];
      myfs    = buf[1];
      mype    = buf[2];
      
      if (verbose) {
	MPE_LOCK(&lock_vb, &retlock);
	fprintf(stderr,"%d(%d): scatter=%d, myfs=%d\n",
		mype, myproc, (int)scatter, myfs);
	MPE_UNLOCK(&lock_vb, &retlock);
      }
      
      /* Determine how many blocks to receive */
      
      if (mailbox_size > 0) {
	ntot = myfs; 
	nblocks = RNDUP(ntot,mailbox_size)/mailbox_size;
	len = mailbox_size;
	nrem = ntot%mailbox_size;
      }
      else {
	nblocks = 1;
	len = myfs;
	nrem = 0;
      }
      
      ALLOC(d, myfs);
      pd = d;
      
      tag  = 200;
      type = 0;
      
      for (i=1; i<=nblocks; i++) {
	if (i == nblocks && nrem > 0) len = nrem;
	
	if (verbose) {
	  MPE_LOCK(&lock_vb, &retlock);
	  fprintf(stderr,"%d(%d): Receiving block#%d of length %d from %d\n",
		  mype, myproc, i, len, target);
	  MPE_UNLOCK(&lock_vb, &retlock);
	}
	
	SEND(&ack, acklen, acktype, target);
	RECV(pd, len, type, target);
	
	pd += len;
      }

      /* Open and write output file, preferably to the $MRFSDIR */

      WRITE_OUT(mype, d, myfs, "fwrite(d)", lockstep);

      FREE(d);

      if (!scatter) break;
    }

  }

  
  return rc;
}



