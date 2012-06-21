#include "iostuff.h"
#include "ioassign.h"

static Ioassign *ioassign = NULL;
static Ioassign *ioassign_start = NULL;
static int pbcount = 0;
static char *mrfs = NULL;

int 
IOgetattr(IOstuff *iostuff)
{
  int rc = 0;

  if (iostuff_debug) fprintf(stderr,"iogetattr");

  if (pbcount < 0) {
    /* Error : IOASSIGN-file didn't exist or is incorrect; do not retry */
    rc = -1;
  }
  else if (pbcount == 0) {
    /* One-off */
    {
      /* Get MRFSDIR, if defined */
      char *MRFSDIR = getenv("MRFSDIR");
      if (MRFSDIR) {
	mrfs = STRDUP(MRFSDIR);
      }
    }

    {
      /* Read IOASSIGN data */
      char *IOASSIGN = getenv("IOASSIGN");
      
      if (!IOASSIGN) IOASSIGN = "IOASSIGN";
      if (iostuff_debug) fprintf(stderr," : IOASSIGN='%s'\n",IOASSIGN);
      
      rc = IOassign_read(IOASSIGN, &pbcount, &ioassign_start, &ioassign);
    }
  }

  if (rc == 0) {
    rc = -4;

    if (ioassign_start) {
      int i = 0;
      Ioassign *p = ioassign_start;
      
      while ( p ) {
	if (strequ(p->filename,iostuff->logical_name)) {
	  int j;

	  iostuff->leading_part = STRDUP(p->aliasname);
	  
	  if (mrfs) {
	    char *lp = iostuff->leading_part;
	    int mrfs_len = strlen(mrfs);

	    iostuff->on_mrfs = 
	      (strncmp(lp,mrfs,mrfs_len) == 0) ?  true : false;
	  }
	  else {
	    iostuff->on_mrfs = false;
	  }
	  
	  iostuff->packmethod = MAX(0,p->compression);
	  iostuff->blocksize = MAX(0,p->blocksize);

	  if (iostuff_debug) {
	    fprintf(stderr,
		    " : assign '%s' to '%s%s' : attr=(%d,%d,%d,%d,%d,%d,%d,%d)\n : on MRFSDIR[%s]=%s",
		    p->filename, p->aliasname,
		    (p->numbins == 1) ? "\0" : ",*",
		    p->numbins,
		    p->readbufsize, p->writebufsize,
		    p->prealloc, p->extent,
		    p->compression, p->blocksize,
		    p->concat,
		    mrfs ? mrfs : "<not defined>",
		    iostuff->on_mrfs ? "YES" : "NO");
	    if (p->pipecmd) fprintf(stderr,"\n : pipe='%s'",p->pipecmd);
	  }

	  iostuff->numbins = MAX(1,p->numbins);
	  ALLOC(iostuff->bin, iostuff->numbins);

	  iostuff->concat = p->concat;

	  for (j=0; j<iostuff->numbins; j++) {
	    IObin *pbin = &iostuff->bin[j];

	    IOstuff_bin_init(pbin);

	    if (iostuff->numbins == 1) {
	      pbin->true_name = STRDUP(iostuff->leading_part);
	    }
	    else {
	      pbin->true_name = IOstrdup_int(iostuff->leading_part, j);
	    }
	    pbin->readbuf.len  = p->readbufsize;
	    pbin->writebuf.len = p->writebufsize;
	    pbin->prealloc = p->prealloc;
	    pbin->extent   = p->extent;
	    pbin->pipecmd = p->pipecmd ? STRDUP(p->pipecmd) : NULL;
	    /* A safety measure to disallow simultaneous internal & external packing */
	    if (pbin->pipecmd) iostuff->packmethod = 0; 
	  }

	  rc = i;
	  break;
	} /* if (strequ(p->filename,iostuff->logical_name)) */
	p = p->next;
	i++;
      } /* while ( p ) */
    } /* if (ioassign_start) */

  } /* if (rc == 0) */

  if (rc < 0) {
    /* Error : Nothing found ; initialize with defaults */      
    int numbins = 1;
    IObin *pbin = NULL;
    
    ALLOC(iostuff->bin, numbins);
    iostuff->numbins = numbins;
    iostuff->leading_part = IOstrdup(iostuff->logical_name);
    
    pbin = iostuff->bin;
    IOstuff_bin_init(pbin);
    pbin->true_name = STRDUP(iostuff->leading_part);
  }

  if (iostuff_debug) fprintf(stderr," : rc=%d\n",rc);

  return rc;
}
