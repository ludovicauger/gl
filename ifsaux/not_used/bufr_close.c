#include "bufrio.h"

FORTRAN_CALL void 
bufr_close_(const integer4 *unit, integer4 *retcode)
{
  int rc = 0;
  int index = IOINDEX(*unit);
  int bin = IOBIN(*unit); /* Ignore, since closing ALL bins */

  if (iostuff_debug) fprintf(stderr,"bufr_close(%d)\n",index);

  if (index >= 0 && index < MAXBUFRIO) {
    IObufr *pbufrio = &bufrio[index];

    if (pbufrio->io.is_inuse) {
      int j, numbins = pbufrio->io.numbins;
      int (*close_func)(FILE *stream) = 
	(pbufrio->io.scheme == external) ? pclose : fclose;
      integer4 nummsg[2], maxmsglen[2], bufrlen[2];
      integer4 numints[2], numsubsets[2], maxmsglen_ints[2];
      integer4 largest_subset[2];

      if (pbufrio->io.read_only) {
	nummsg[0]         = pbufrio->global.nummsg;
	maxmsglen[0]      = pbufrio->global.maxmsglen;
	bufrlen[0]        = pbufrio->bufrdata.len;
	numints[0]        = pbufrio->global.numints;
	numsubsets[0]     = pbufrio->global.numsubsets;
	maxmsglen_ints[0] = pbufrio->global.maxmsglen_ints;
	largest_subset[0] = pbufrio->global.largest_subset;
      }
      
      for (j=0; j<numbins; j++) {
	IObin *pbin = &pbufrio->io.bin[j];

	if (!pbufrio->io.read_only) {
	  if (iostuff_stat) IOtimes(NULL);
	  close_func(pbin->fp);
	  if (iostuff_stat) {
	    IOtimes(&pbin->stat.t);
	    pbin->stat.num_trans++;
	  }
	}
	else {
	  /* For R/O-files: Already closed at bufr_info() 
	     ... called by bufr_open() */
	  nummsg[1]         = pbufrio->per_bin[j].nummsg;
	  maxmsglen[1]      = pbufrio->per_bin[j].maxmsglen;
	  bufrlen[1]        = pbin->filesize;
	  numints[1]        = pbufrio->per_bin[j].numints;
	  numsubsets[1]     = pbufrio->per_bin[j].numsubsets;
	  maxmsglen_ints[1] = pbufrio->per_bin[j].maxmsglen_ints;
	  largest_subset[1] = pbufrio->per_bin[j].largest_subset;
	}

	if (iostuff_stat && iostuff_stat_ftn_unit >= 0) {
	  char *p;
	  char *str_open_time, *str_close_time;
	  char *logical_name, *true_name;
	  char *pipecmd, *cmd;
	  integer4 binno = j;
	  integer4 read_only = pbufrio->io.read_only ? 1 : 0;
	  real8 xfer_speed = (pbin->stat.t.walltime > 0) ?
	    (pbin->stat.bytes/pbin->stat.t.walltime)/MEGABYTE : 0;
	  integer4 readbuf_is_alloc  = (pbin->readbuf.len > 0)  ? 1 : 0;
	  integer4 writebuf_is_alloc =  pbin->writebuf.p ? 1 : 0;
	  integer4 mrfs_flag = (pbufrio->io.on_mrfs == true) ? 1 : 0;
	  
	  if (!pbufrio->jinfo) {
	    time(&pbin->stat.close_time); 
	  }
	  
	  if (!read_only && pbin->true_name) {
	    (void) IOgetsize(pbin->true_name, &pbin->filesize, &pbin->blksize);
	  }
	  
	  str_open_time  = STRDUP(ctime(&pbin->stat.open_time));
	  p = strchr(str_open_time,'\n'); if (p) *p = '\0';
	  str_close_time = STRDUP(ctime(&pbin->stat.close_time));
	  p = strchr(str_close_time,'\n'); if (p) *p = '\0';
	  logical_name   = STRDUP(TRIM(pbufrio->io.logical_name));
	  true_name      = STRDUP(TRIM(pbin->true_name));
	  pipecmd        = STRDUP(TRIM(pbin->pipecmd));
	  cmd            = STRDUP(TRIM(pbin->cmd));
	  
	  bufr_prt_stat_(&iostuff_stat_ftn_unit, &index,
			 &binno, &pbufrio->io.numbins,
			 &pbin->fileno,
			 str_open_time, str_close_time,
			 logical_name, true_name,
			 pipecmd, cmd,
			 &read_only,
			 nummsg,  maxmsglen, bufrlen,
			 numints, numsubsets, maxmsglen_ints, 
			 largest_subset,
			 &pbin->filesize, &pbin->filepos, &pbin->blksize,
			 &pbin->stat.bytes, &pbin->stat.num_trans,
			 &pbin->readbuf.len, &readbuf_is_alloc,
			 &pbin->writebuf.len, &writebuf_is_alloc,
			 &pbin->prealloc, &pbin->extent,
			 &mrfs_flag,
			 &pbin->stat.t.walltime, &xfer_speed,
			 &pbin->stat.t.usercpu, &pbin->stat.t.syscpu,
			 /* Hidden arguments to Fortran-program */
			 strlen(str_open_time), strlen(str_close_time),
			 strlen(logical_name), strlen(true_name),
			 strlen(pipecmd), strlen(cmd)
			 );
	  
	  FREE(str_open_time);
	  FREE(str_close_time);
	  FREE(logical_name);
	  FREE(true_name);
	  FREE(pipecmd);
	  FREE(cmd);
	}

	IOstuff_bin_reset(pbin);

      } /* for (j=0; j<numbins; j++) */

      IOstuff_reset(&pbufrio->io);

      FREE(pbufrio->jinfo);
      pbufrio->jinfolen = 0;

      pbufrio->global.nummsg     = 0;
      pbufrio->global.maxmsglen  = 0;
      pbufrio->global.numsubsets = 0;
      pbufrio->global.numints    = 0;
      pbufrio->global.maxmsglen_ints = 0;
      pbufrio->global.largest_subset = 0;

      pbufrio->nextmsg    = 0;
      FREE(pbufrio->msglen);
      FREE(pbufrio->msgoffset);
      FREE(pbufrio->msgsubsets);

      FREEIOBUF(pbufrio->bufrdata);
    }
    else {
      /* Error: File not in use i.e. reference not found */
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
