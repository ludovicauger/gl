#include "cmaio.h"
#include "swapbytes.h"
#include "magicwords.h"
#include <sys/types.h>
#include <sys/stat.h>

static o_lock_t CMAIO_mylock = 0; /* A specific OMP-lock; initialized only once in
				     odb/lib/codb.c, routine codb_init_omp_locks_() */

/* Borrowed from gzip-1.2.4 source code, file 'gzip.h' */
#define PACK_MAGIC     "\037\036" /* Magic header for packed files */
#define GZIP_MAGIC     "\037\213" /* Magic header for gzip files, 1F 8B */
#define OLD_GZIP_MAGIC "\037\236" /* Magic header for gzip 0.5 = freeze 1.x */
#define LZH_MAGIC      "\037\240" /* Magic header for SCO LZH Compress files*/
#define PKZIP_MAGIC    "\120\113\003\004" /* Magic header for pkzip files */

#define MAXCMAIO_DEFAULT 1000

IOcma **cmaio = NULL;
int *cmaio_lastfree = NULL;

int CMA_get_MAXCMAIO()
{
  static int maxcmaio = MAXCMAIO_DEFAULT;
  if (!cmaio || !cmaio_lastfree) { /* 1st */
    coml_set_lockid_(&CMAIO_mylock);
    /* We ought to call 1st OpenMP FLUSH here, but we're in C ... */
    /* 
       Can't we do something like 
       int size=sizeof(var);
       coml_flush_(&var,&size);
       ??
    */
    /* For now I have declared cmaio & cmaio_lastfree as volatile */
    if (!cmaio || !cmaio_lastfree) { /* 2nd */
      if (!cmaio) {
	int j, inumt = get_max_threads_();
	char *env = getenv("MAXCMAIO");
	int value = 0;
	if (env) value = atoi(env);
	if (value <= 0) value = maxcmaio;
	maxcmaio = value;
	ALLOC(cmaio, 1+inumt); /* "1+" for convenience i.e. no need to do "--tid" */
	for (j=0; j<=inumt; j++) {
	  CALLOC(cmaio[j], maxcmaio);
	}
      }
      if (!cmaio_lastfree) {
	int inumt = get_max_threads_();
	CALLOC(cmaio_lastfree, 1+inumt); /* "1+" for convenience; see above */
      }
      /* We ought to call 2nd OpenMP FLUSH here, but we're in C ... */
    } /* if (!cmaio || !cmaio_lastfree) 2nd */
    coml_unset_lockid_(&CMAIO_mylock);
  } /* if (!cmaio || !cmaio_lastfree) 1st */
  return maxcmaio;
}

void
init_CMAIO_lock()
{
  coml_init_lockid_(&CMAIO_mylock);
  (void) CMA_get_MAXCMAIO(); /* to avoid possible lack-of-OpenMP FLUSH-conditions/problems later */
  (void) IOgetattr(NULL); /* Read in IOASSIGN unless done already */
}

void cma_set_lock_(void)
{
  coml_set_lockid_(&CMAIO_mylock);
}

void cma_unset_lock_(void)
{
  coml_unset_lockid_(&CMAIO_mylock);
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
    int tid = get_thread_id_();
    IOcma *pcmaio = &cmaio[tid][index];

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
  int tid = get_thread_id_();

  *unit = -1;

  /* for (i=cmaio_lastfree[tid]; i<maxcmaio; i++) { F I X   T H I S , please */
  for (i=0; i<maxcmaio; i++) {
    IOcma *pcmaio = &cmaio[tid][i];
    if (pcmaio->io.is_inuse == false) {
      found = true;
      index = i;
      if (cmaio_lastfree[tid] <= i) cmaio_lastfree[tid] = i+1;
      break;
    }
  }

  if (iostuff_debug) fprintf(stderr,"cma_open");

  if (found) {
    IOcma *pcmaio = &cmaio[tid][index];
    char *tmp_filename;
    char Mode;
    int j, numbins;
    Boolean append_mode = false;
    int scheme_saved = -1;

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

      if (scheme_saved >= 0) pcmaio->io.scheme = scheme_saved;

    redo: /* Jump back here (from bottom), if you detected the file needs an external tool */
      
      if (j == 0) {
	if (pbin->pipecmd) {
	  pcmaio->io.scheme = external;
	}
	else {
	  /* The following is quite useless test for READ-ONLY files,
	     since an automatic sensing will take place later on */
	  pcmaio->io.scheme = (pcmaio->io.packmethod == 0) ? none : internal;
	}
	if (scheme_saved < 0) scheme_saved = pcmaio->io.scheme;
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
	  
	  FREE(pipecmd);
	  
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
	    const unsigned char *magic = (const unsigned char *)&first_word;
	    
	    int num;
	    int swp = 0;
	    const char *scheme_change = NULL;
	    
	    if (iostuff_stat) IOtimes(NULL);
	    fread(&first_word, sizeof(unsigned int), 1, fp);
	    if (iostuff_stat) IOtimes(&pbin->stat.t);

	    if (memcmp(magic, GZIP_MAGIC, 2) == 0 || 
		memcmp(magic, OLD_GZIP_MAGIC, 2) == 0) {
	      /* This looks like a gzipped file !! */
	      scheme_change = "#gzip";
	    }
	    else if (memcmp(magic, PACK_MAGIC, 2) == 0) {
	      /* This looks like a pack'ed file !! */
	      scheme_change = "#pack";
	    }
	    else if (memcmp(magic, LZH_MAGIC, 2) == 0) {
	      /* This looks like a compress'ed file !! */
	      scheme_change = "#compress";
	    }
	    else if (memcmp(magic, PKZIP_MAGIC, 4) == 0) {
	      /* This looks like a pkzip'ed file !! */
	      scheme_change = "#pkzip";
	    }

	    if (scheme_change) {
	      /*
	      fprintf(stderr,
		      "cma_open(%s): scheme_change triggered. Now '%s'\n",
		      pbin->true_name, scheme_change);
	      */
	      FREE(pbin->pipecmd);
	      pbin->pipecmd = STRDUP(scheme_change);
	      pcmaio->io.scheme = external;
	      fclose(fp);
	      goto redo;
	    }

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
