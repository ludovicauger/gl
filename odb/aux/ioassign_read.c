#include "iostuff.h"
#include "ioassign.h"

int 
IOassign_read(const char  *IOASSIGN, 
	             int  *pbcount_out, 
	        Ioassign **ioassign_start_out, 
	        Ioassign **ioassign_out)
{
  int rc = 0;
  Ioassign *ioassign = NULL;
  Ioassign *ioassign_start = NULL;
  int pbcount = 0;

  /* Open IOASSIGN datafile for input */

  FILE *fp = IOASSIGN ? fopen(IOASSIGN, "r") : NULL;
  
  if (!IOASSIGN) {
    /* stream output (-s) i.e. do not check existing IOASSIGN-file at all */
    goto finish;
  }
  else if (!fp) {
    /* Error : IOASSIGN-file could not be located */
    pbcount = -1;
    rc = -2;
  }
  else {
    /* Read IOASSIGN data */
    char oneline[MAXLINE];
    char file[MAXFILELEN];
    char alias[MAXFILELEN];
    
    while ( fgets(oneline, sizeof(oneline), fp) ) {
      char *s;
      Ioassign *tmp;
      int nitems;
      
      ALLOC(tmp, 1);
      
      s = strchr(oneline,'\n');
      if (s) *s = '\0';
      if (iostuff_debug) fprintf(stderr,"\n'%s'",oneline);
      
      if (ioassign) {
	ioassign->next = tmp;
	ioassign       = tmp;
	ioassign->next = NULL;
      }
      else {
	ioassign = ioassign_start = tmp;
	ioassign->next = NULL;
      }
      
      ioassign->filename  = NULL;
      ioassign->aliasname = NULL;
      ioassign->numbins  = 0;
      ioassign->readbufsize  = 0;
      ioassign->writebufsize = 0;
      ioassign->prealloc  = 0;
      ioassign->extent    = 0;
      ioassign->compression = 0;
      ioassign->blocksize = 0;
      ioassign->concat    = 0;
      ioassign->maxproc   = 0;
      ioassign->pipecmd   = NULL;
      
      nitems = sscanf(oneline,"%s %s %d %d %d %d %d %d %d %d %d",
		      file, alias,
		      &ioassign->numbins,
		      &ioassign->readbufsize, &ioassign->writebufsize,
		      &ioassign->prealloc, &ioassign->extent,
		      &ioassign->compression, &ioassign->blocksize,
		      &ioassign->concat, &ioassign->maxproc);
      
      if (nitems != 11) {
	/* Error : Possibly an invalid IOASSIGN-file format encountered */
	pbcount = -abs(pbcount);
	fprintf(stderr,"*** Warning: Invalid IOASSIGN-record encountered; Check format!\n");
	fprintf(stderr,"             '%s'\n",oneline);
	rc = -3;
	goto finish;
      }

      ioassign->hash = IOassign_hash(file);
      ioassign->filename  = IOstrdup(file);
      ioassign->aliasname = IOstrdup(alias);
      
      s = strchr(oneline,'|');
      if (s) ioassign->pipecmd = STRDUP(s+1);
      
      if (iostuff_debug) {
	fprintf(stderr,
		"\n==> hash=%u, file='%s', alias='%s', bins=%d, bufsizes=(%d,%d), prealloc=(%d,%d), compr=(%d,%d), concat=%d, maxproc=%d",
		ioassign->hash,
		ioassign->filename, ioassign->aliasname, ioassign->numbins,
		ioassign->readbufsize, ioassign->writebufsize,
		ioassign->prealloc, ioassign->extent,
		ioassign->compression, ioassign->blocksize,
		ioassign->concat, ioassign->maxproc);
	fprintf(stderr,
		"\n    pipe='%s'",TRIM(ioassign->pipecmd));
      }

      pbcount++;
    }

    fclose(fp);
    if (iostuff_debug) fprintf(stderr,"\n");
  }

 finish:

  *pbcount_out        = pbcount;
  *ioassign_start_out = ioassign_start;
  *ioassign_out       = ioassign;

  return rc;
}
