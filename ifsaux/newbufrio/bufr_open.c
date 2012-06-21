#include "bufrio.h"

IObufr bufrio[MAXBUFRIO] = { 0 };

static void
init_bufrio_extra(IObufr_extra *pextra, int count)
{
  IObufr_extra *p;
  int j;

  for (j=0; j<count; j++) {
    p = &pextra[j];
    p->nummsg     = 0;
    p->maxmsglen  = 0;
    p->numsubsets = 0;
    p->numints    = 0;
    p->maxmsglen_ints = 0;
    p->largest_subset = 0;
  }
}


static void 
init_bufrio(IObufr *pbufrio)
{
  IOstuff_init(&pbufrio->io);

  pbufrio->jinfolen  = 0;
  pbufrio->jinfo     = NULL;

  init_bufrio_extra(&pbufrio->global, 1);

  pbufrio->nextmsg    = 0;
  pbufrio->msglen     = NULL;
  pbufrio->msgoffset  = NULL;
  pbufrio->msgsubsets = NULL;

  pbufrio->bufrdata.p   = NULL;
  pbufrio->bufrdata.len = NULL;

  pbufrio->per_bin = NULL;
}


FORTRAN_CALL void 
bufr_open_(integer4       *unit, 
	   const char     *filename,
	   const char     *mode,
	   integer4       *retcode,
	   /* Hidden arguments to Fortran-program */
	   int             len_filename,
	   int             len_mode)
{
  int rc = 0;
  Boolean found = false;
  int i, index = -1;

  *unit = -1;

  for (i=0; i<MAXBUFRIO; i++) {
    IObufr *pbufrio = &bufrio[i];
    if (pbufrio->io.is_inuse == false) {
      found = true;
      index = i;
      break;
    }
  }

  if (iostuff_debug) fprintf(stderr,"bufr_open");

  if (found) {
    IObufr *pbufrio = &bufrio[index];
    char *tmp_filename;
    char Mode;
    int j, numbins, iorc;

    init_bufrio(pbufrio);

    if (!mode) {
      /* Error : Invalid open mode */
      rc = -3;
      goto finish;
    }

    Mode = isupper(*mode) ? tolower(*mode) : *mode;

    if (Mode != 'r' && Mode != 'w') {
      /* Error : Invalid open mode */
      rc = -3;
      goto finish;
    }
    
    pbufrio->io.read_only = (Mode == 'r') ? true : false;
    
    ALLOC(tmp_filename, len_filename+1);
    strncpy(tmp_filename, filename, len_filename);
    tmp_filename[len_filename] = '\0';
    pbufrio->io.logical_name = IOstrdup(tmp_filename);
    FREE(tmp_filename);

    if (iostuff_debug) fprintf(stderr,"('%s') :",pbufrio->io.logical_name);
    
    iorc = IOgetattr(&pbufrio->io);

    numbins = pbufrio->io.numbins;

    if (iostuff_debug) fprintf(stderr," numbins=%d\n",numbins);

    for (j=0; j<numbins; j++) {
      IObin *pbin = &pbufrio->io.bin[j];
      FILE *fp = NULL;
      
      if (j == 0) {
	if (pbin->pipecmd) {
	  pbufrio->io.scheme = external; /* Leave the door open ... */
	  /* Won't work initially because fstat() is applied to a file thru pipe */
	}
	else {
	  pbufrio->io.scheme = none; /* ... since BUFR itself is rather heavily packed! */
	}
      }
      
      if (pbufrio->io.scheme == none) {
	/* Regular file opening; valid for both none or internal compression */
	
	time(&pbin->stat.open_time);	
	if (iostuff_stat) IOtimes(NULL);      
#ifdef FUJITSU
	if (!pbufrio->io.read_only && !pbufrio->io.on_mrfs && pbin->prealloc > 0) {
	  fp = IOprealloc(pbin->true_name,
			  pbin->prealloc,
			  pbin->extent,
			  NULL,
			  &pbin->fileno);
	}
	else {
	  fp = fopen(pbin->true_name, pbufrio->io.read_only ? "r" : "w");
	}
#else
	fp = fopen(pbin->true_name, pbufrio->io.read_only ? "r" : "w");
#endif
	if (!fp) perror(pbin->true_name);
	if (iostuff_stat) IOtimes(&pbin->stat.t);
      }
      else if (pbufrio->io.scheme == external) {
	/* Data to be accessed via pipe */
	char cmd[MAXLINE];
	char *pipecmd = IOknowncmd(pbin->pipecmd, pbufrio->io.read_only);
	
	sprintf(cmd, pipecmd, pbin->true_name);
	
	if (pipecmd) FREE(pipecmd);
	
	time(&pbin->stat.open_time);	
	if (iostuff_stat) IOtimes(NULL);      
	fp = popen(cmd, pbufrio->io.read_only ? "r" : "w");
	if (!fp) perror(pbin->true_name);
	if (iostuff_stat) IOtimes(&pbin->stat.t);
	
	if (fp) pbin->cmd = STRDUP(cmd);
      }

      if (fp) {
	if (iostuff_stat) {
	  pbin->stat.num_trans++;
	}
	
	pbin->fp = fp;
	pbin->fileno = fileno(fp);
	
	/* Set I/O-buffering, if applicable */

	(void) IOsetbuf(fp, pbin->true_name, pbufrio->io.read_only,
			pbufrio->io.read_only ? &pbin->readbuf : &pbin->writebuf,
			pbufrio->io.read_only ? &pbin->filesize : NULL,
			pbufrio->io.read_only ? &pbin->blksize : NULL);

	if (iostuff_debug) {
	  static char 
	    *packname[3] = { "none", "internal", "external" };

	  fprintf(stderr," bin=%d : (packing=%s; method#%d,blk=%d) %s='%s' ; %s",
		  j,
		  packname[pbufrio->io.scheme],
		  (pbufrio->io.scheme == none)     ? 0 : pbufrio->io.packmethod,
		  (pbufrio->io.scheme == none)     ? 0 : pbufrio->io.blocksize,
		  (pbufrio->io.scheme == external) ? "pipe" : "file",
		  (pbufrio->io.scheme == external) ? pbin->cmd : pbin->true_name,
		  pbufrio->io.read_only ? "READ-ONLY" : "WRITE-ONLY");
	}

      }
      else {
	/* Error : Couldn't open the file */
	rc = -1;
	goto finish;
      }

      if (iostuff_debug) fprintf(stderr,"\n");
    } /* for (j=0; j<numbins; j++) */
    
    /* Everything ok */
	
    pbufrio->io.is_inuse = true;
    pbufrio->io.is_detached = false;

    if (pbufrio->io.read_only) {
      ALLOC(pbufrio->per_bin, pbufrio->io.numbins);
      init_bufrio_extra(pbufrio->per_bin, pbufrio->io.numbins);
    }
    
    *unit = index;
    
    rc = pbufrio->io.numbins;
  }
  else {
    /* Error : Invalid internal file unit */
    rc = -2;
  }

 finish:

  if (iostuff_debug) fprintf(stderr," : rc=%d\n",rc);

  /* Upon successful completion now returns no. of bins allocated */
  *retcode = rc;
}
