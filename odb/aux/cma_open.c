#include "cmaio.h"
#include "swapbytes.h"
#include "magicwords.h"
#include <sys/types.h>
#include <sys/stat.h>

#define MAXCMAIO_DEFAULT 200

IOcma *cmaio = NULL;

int CMA_get_MAXCMAIO()
{
  static int maxcmaio = MAXCMAIO_DEFAULT;
  if (!cmaio) {
    /* Potentially a non thread-safe code, but usually enters here
       (only once per execution) from outside any OpenMP parallel region */
    char *env = getenv("MAXCMAIO");
    int value = 0;
    if (env) value = atoi(env);
    if (value <= 0) value = maxcmaio;
    maxcmaio = value;
    CALLOC(cmaio, maxcmaio);
  }
  return maxcmaio;
}

void (*cma_perror)(const char *s) = perror;

FILE *
CMA_get_fp(const integer4 *unit)
{
  /* int rc = 0; */
  int index = IOINDEX(*unit);
  int bin = IOBIN(*unit);
  FILE *fp = NULL;

  if (index >= 0 && index < CMA_get_MAXCMAIO()) {
    IOcma *pcmaio = &cmaio[index];

    if (pcmaio->io.is_inuse) {
      int j, numbins = pcmaio->io.numbins;

      for (j=0; j<numbins; j++) {
	IObin *pbin = &pcmaio->io.bin[j];
	if (j == bin) {
	  fp = pbin->fp;
	  break;
	}
      } /* for (j=0; j<numbins; j++) */
    } /* if (pcmaio->io.is_inuse) */
  } /* if (index >= 0 && index < CMA_get_MAXCMAIO()) */

  return fp;
}


static void 
init_cmaio(IOcma *pcmaio)
{
  if (pcmaio) {
    IOstuff_init(&pcmaio->io);
    
    pcmaio->zinfolen  = 0;
    pcmaio->zinfo     = NULL;
    pcmaio->numddrs   = 0;
    pcmaio->lenddrs   = 0;
    pcmaio->numobs    = 0;
    pcmaio->maxreplen = 0;
    pcmaio->cmalen    = 0;
    pcmaio->ddrs      = NULL;
    
    pcmaio->ddr_read_counter = 0;
    
    pcmaio->chunk     = 0;
  }
}


FORTRAN_CALL void 
cma_open_(integer4       *unit, 
	  const char     *filename,
	  const char     *mode,
	  integer4       *retcode,
	  /* Hidden arguments to Fortran-program */
	  int             len_filename,
	  int             len_mode)
{
  int rc = 0;
  Boolean found = false;
  int maxcmaio = CMA_get_MAXCMAIO();
  int i, index = -1;

  *unit = -1;

  for (i=0; i<maxcmaio; i++) {
    IOcma *pcmaio = &cmaio[i];
    if (pcmaio->io.is_inuse == false) {
      found = true;
      index = i;
      break;
    }
  }

  if (iostuff_debug) fprintf(stderr,"cma_open");

  if (found) {
    IOcma *pcmaio = &cmaio[index];
    char *tmp_filename;
    char Mode;
    int j, numbins;
    Boolean append_mode = false;

    init_cmaio(pcmaio);

    if (!mode) {
      /* Error : Invalid open mode */
      rc = -3;
      goto finish;
    }

    Mode = isupper(*mode) ? tolower(*mode) : *mode;

    if (Mode != 'r' && Mode != 'w' && Mode != 'a' ) {
      /* Error : Invalid open mode */
      rc = -3;
      goto finish;
    }
    
    pcmaio->io.read_only = (Mode == 'r') ? true : false;
    append_mode = (Mode == 'a') ? true : false;
    
    ALLOC(tmp_filename, len_filename+1);
    strncpy(tmp_filename, filename, len_filename);
    tmp_filename[len_filename] = '\0';
    pcmaio->io.logical_name = IOstrdup(tmp_filename);
    FREE(tmp_filename);

    if (iostuff_debug) fprintf(stderr,"('%s') :",pcmaio->io.logical_name);
    
    (void) IOgetattr(&pcmaio->io);

    numbins = pcmaio->io.numbins;

    if (iostuff_debug) fprintf(stderr," numbins=%d\n",numbins);

    for (j=0; j<numbins; j++) {
      IObin *pbin = &pcmaio->io.bin[j];
      FILE *fp = NULL;
      
      if (j == 0) {
	if (pbin->pipecmd) {
	  pcmaio->io.scheme = external;
	}
	else {
	  /* The following is quite useless test for READ-ONLY files,
	     since an automatic sensing will take place later on */
	  pcmaio->io.scheme = (pcmaio->io.packmethod == 0) ? none : internal;
	}
      }
      
      if (j == 0 && !pcmaio->io.read_only) (void) IOmkdir(pbin->true_name);

      if (pcmaio->io.scheme == none || pcmaio->io.scheme == internal) {
	/* Regular file opening; valid for both none or internal compression */
	
	time(&pbin->stat.open_time);	
	if (iostuff_stat) IOtimes(NULL);
#ifdef VPP
	if (!pcmaio->io.read_only && !pcmaio->io.on_mrfs 
	    && pbin->prealloc > 0 && !append_mode) {
	  fp = IOprealloc(pbin->true_name,
			  pbin->prealloc,
			  pbin->extent,
			  NULL,
			  &pbin->fileno);
	}
	else {
	  char *m = pcmaio->io.read_only ? "r" : "w";
	  if (append_mode) m = "a";
	  fp = fopen(pbin->true_name, m);
	}
#else
	{
	  char *m = pcmaio->io.read_only ? "r" : "w";
	  if (append_mode) m = "a";
	  fp = fopen(pbin->true_name, m);
	}
#endif
	if (!fp) { if (cma_perror) cma_perror(pbin->true_name); }
	if (iostuff_stat) IOtimes(&pbin->stat.t);
      }
      else if (pcmaio->io.scheme == external) {
	/* Data to be accessed via pipe */
	int go_ahead = 0;

	if (pcmaio->io.read_only) { 
	  /* When R/O check existence of the true file */
	  struct stat buf;
	  if (stat(pbin->true_name,&buf) == 0) go_ahead = 1;
	}
	else {
	  go_ahead = 1;
	}

	if (go_ahead) {
	  char *m = pcmaio->io.read_only ? "r" : "w";
	  char *cmd = NULL;
	  Boolean has_incore = false;
	  char *pipecmd = IOknowncmd(pbin->pipecmd, pcmaio->io.read_only, &has_incore, NULL);
	  int len = strlen(pipecmd) + strlen(pbin->true_name) + 20;

	  ALLOC(cmd, len);
	  sprintf(cmd, pipecmd, pbin->true_name);
	  
	  if (pipecmd) FREE(pipecmd);
	  
	  time(&pbin->stat.open_time);	
	  if (iostuff_stat) IOtimes(NULL);
	  if (append_mode) m = "a";
	  fp = popen(cmd, m);
	  if (!fp) { if (cma_perror) cma_perror(pbin->true_name); }
	  if (iostuff_stat) IOtimes(&pbin->stat.t);
	  
	  if (fp) pbin->cmd = STRDUP(cmd);
	  FREE(cmd);
	}
	else
	  fp = NULL;
      }

      if (fp) {
	if (iostuff_stat) {
	  pbin->stat.num_trans++;
	}
	
	pbin->fp = fp;
	pbin->fileno = fileno(fp);
	
	/* Set I/O-buffering, if applicable */

	(void) IOsetbuf(fp, pbin->true_name, pcmaio->io.read_only,
			pcmaio->io.read_only ? &pbin->readbuf : &pbin->writebuf,
			pcmaio->io.read_only ? &pbin->filesize : NULL,
			pcmaio->io.read_only ? &pbin->blksize : NULL);

	if (pcmaio->io.scheme == none || pcmaio->io.scheme == internal) {

	  if (pcmaio->io.read_only && j == 0 && pbin->filesize > 0) {
	    Boolean is_mr2d = false;
	    int offset = 0;
	    unsigned int first_word = 0;
	    int num;
	    int swp = 0;
	    
	    if (iostuff_stat) IOtimes(NULL);
	    fread(&first_word, sizeof(unsigned int), 1, fp);
	    if (iostuff_stat) IOtimes(&pbin->stat.t);

	    num = 1;
	    pbin->stat.bytes += num * sizeof(unsigned int);
	    pbin->stat.num_trans++;

	    /* Check for concatenated file */

	    if (first_word == MR2D || first_word == D2RM) {
	      is_mr2d = true;
	      swp = (first_word == D2RM);
	    }
	    else {
	      is_mr2d = false;
	      swp = 0;
	    }
	    pcmaio->io.is_mrfs2disk = is_mr2d;
	    pcmaio->io.req_byteswap = swp;

	    if (is_mr2d) {
	      unsigned int nchunks = 0;

	      if (iostuff_stat) IOtimes(NULL);
	      fread(&nchunks, sizeof(unsigned int), 1, fp);
	      if (swp) {
		int len = 1;
		swap4bytes_(&nchunks, &len);
	      }
	      if (iostuff_stat) IOtimes(&pbin->stat.t);

	      pcmaio->io.concat = nchunks; /* In a normal case remains constant across the bins */

	      pbin->mr2d_infolen = 1 + 2 * nchunks;
	      ALLOC(pbin->mr2d_info, pbin->mr2d_infolen);

	      pbin->mr2d_info[0] = nchunks;

	      if (iostuff_stat) IOtimes(NULL);
	      fread(&pbin->mr2d_info[1], sizeof(unsigned int), pbin->mr2d_infolen - 1, fp);
	      if (swp) {
		int len = pbin->mr2d_infolen - 1;
		swap4bytes_(&pbin->mr2d_info[1], &len);
	      }
	      if (iostuff_stat) IOtimes(&pbin->stat.t);
	      
	      num = 1 + 2 * nchunks;

	      pbin->stat.bytes += num * sizeof(unsigned int);
	      pbin->stat.num_trans += 2;

	      offset = sizeof(unsigned int) * (1 + num);

	      if (iostuff_stat) IOtimes(NULL);
	      fread(&first_word, sizeof(unsigned int), 1, fp);
	      if (iostuff_stat) IOtimes(&pbin->stat.t);

	      num = 1;
	      pbin->stat.bytes += num * sizeof(unsigned int);
	      pbin->stat.num_trans++;
	    }

	    /* Check for internal compression */
	    if (first_word == PCMA || first_word == AMCP) {
	      pcmaio->io.scheme = internal;
	      if (!is_mr2d) swp = (first_word == AMCP);
	    }
	    else {
	      pcmaio->io.scheme = none;
	      if (!is_mr2d) {
		swp = (first_word == _BDO || first_word == _23CH);
	      }
	    }

	    pcmaio->io.req_byteswap = swp;

	    fseek(fp, offset, SEEK_SET);

	    pbin->filepos = offset;
	    pbin->begin_filepos = offset;
	  }
	}

	if (j == 0 && pcmaio->io.scheme == internal) {
	  if (pcmaio->io.read_only) {
	    /* Due to an automatic sensing the R/O files do not need this */
	    pcmaio->io.packmethod = -1; 
	  }
	  /* ... and for W/O-files the pcmaio->io.packmethod was
	     already gathered upon IOgetattr() -phase */

	  pcma_blocksize = MAX(pcma_blocksize, pcmaio->io.blocksize);
	  pcmaio->io.blocksize = pcma_blocksize;
	}

	if (iostuff_debug) {
	  static char 
	    *packname[3] = { "none", "internal", "external" };

	  fprintf(stderr," bin=%d : (packing=%s; method#%d,blk=%d) %s='%s' ; %s",
		  j,
		  packname[pcmaio->io.scheme],
		  (pcmaio->io.scheme == none)     ? 0 : pcmaio->io.packmethod,
		  (pcmaio->io.scheme == none)     ? 0 : pcmaio->io.blocksize,
		  (pcmaio->io.scheme == external) ? "pipe" : "file",
		  (pcmaio->io.scheme == external) ? pbin->cmd : pbin->true_name,
		  pcmaio->io.read_only ? "READ-ONLY" : "WRITE-ONLY");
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
	
    pcmaio->io.is_inuse = true;
    pcmaio->io.is_detached = false;
    
    *unit = index;
    
    rc = pcmaio->io.numbins;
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
