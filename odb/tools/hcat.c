#include "odb.h"
#include "cmaio.h"

/* Routine to manipulate HC32 (Horizontally Concatenated 32-bit/integer) files */

/* Author: Sami Saarinen, ECMWF, 30-Jan-2003
   = with original release: table of contents (toc) output
   = file split added on 30-Jun-2003 by SS
 */

static char vers[] = "v1.01Jul2003";
static char date_str[] = __DATE__;
static char time_str[] = __TIME__;

#define USAGE \
   "\nUsage(s): %s\n" ## \
   "  [-v]  for more verbose output\n" ## \
   "  [-V]  for version number\n" ## \
   "  [-n npools]  for number of (input) pools to scan\n" ## \
   "  [-H hdrsize] for alternative HDRSIZE\n" ## \
   "  [-z]  write zero-length files\n" ## \
   "  [-Z]  do *not* write zero-length files (the default)\n" ## \
   "  [-f]  enforce overwriting existing file(s) [dangerous!]\n" ## \
   "\n" ## \
   "# Scans & prints table of contents (use -m to aid in I/O-map creation):\n" ## \
   "  -t [-i input_filename] [-m]\n\n" ## \
   "# Split (I/O-method#4 to #1 -conversion):\n" ## \
   "  -s [-i input_filename] [-o output_file_template]\n\n" ## \
   "# Concatenate (I/O-method#1 to #4 -conversion) *Not implemented yet*:\n" ## \
   "  -c [-i input_filename] [-o output_file_template] [-S chunk_size_MB] [-G group_size]\n\n" ## \
   "# The default values: -Z ; -H %d ; -S %d ; -G %d\n"

#define FLAGS "cfG:hH:i:mn:o:sS:tvVzZ"

#define HDRSIZE 6
#define SIZE_MB 32
#define GRPSIZE 1

static const int hcat = 1212363570; /* Big-endian string "HC32" */

static int errflg = 0;

static int concat  = 0;
static int overwrite = 0;
static int grpsize = GRPSIZE;
static int hdrsize = HDRSIZE;
static int help = 0;
static char *input = NULL;
static int npools = 1;
static char *output = NULL;
static int split   = 0;
static int size_MB = SIZE_MB;
static int tblcont = 0;
static int verbose = 0;
static int version = 0;
static int write_iomap = 0;
static int zerolen = 0;

/* substitute procid, if '%' was found in input string */

static char *
unmassage_name(const char *in, const int procid)
{
  char *p = NULL;
  char *out = NULL;
  if (strchr(in,'%')) {
    int len = strlen(in) + 50;
    ALLOC(p, len);
    sprintf(p,in,procid);
  }
  else {
    p = STRDUP(in);
  }
  out = IOtruename(p); /* FREE()'able */
  FREE(p);
  return out;
}

/* Shared routine for table of contents printing and file splitting */

static void
toc(int tocmode)
{
  int okay = (( tocmode > 0  && input) ||
	      ( tocmode == 0 && input && output));
  if (okay) {
    int jp;
    if (!strchr(input,'%')) npools = 1;
    for (jp=1; jp<=npools; jp++) {
      int filesize = 0;
      int In = -1;
      int rc = 0;
      char *fin = unmassage_name(input, jp);
      IOgetsize(fin, &filesize, NULL);
      if (verbose || tocmode == 1) 
	printf("Opening input file '%s' for pool=%d (length=%d, logical='%s')\n", 
	       fin, jp, filesize, input);
      if (filesize <= 0) goto next_jp; /* skip to the next "jp" */
      if (tocmode == 2) printf("iomap 1 %s %d %d\n", fin, jp, filesize);
      cma_open_(&In, fin, "r", &rc, strlen(fin), 1);
      if (rc == 1) {
	int icat = 0;
	int len;
	len = 1;
	cma_readi_(&In, &icat, &len, &rc);
	if (rc == len && icat == hcat) {
	  int *hdr;
	  int blk = 0;
	  ALLOC(hdr,hdrsize);
	  for (;;) {
	    unsigned char *p = NULL;
	    int nw, ndata;
	    int ipoolno, igrpsize, nbytes, nrows, ncols, npad;
	    len = hdrsize;
	    cma_readi_(&In, hdr, &len, &rc);
	    if (rc == -1) {
	      if (verbose) printf("Successful EOF reached in input file '%s', after block#%d\n", 
				  fin, blk);
	      break; /* for (;;) */
	    }
	    blk++;
	    if (rc != len) {
	      fprintf(stderr,
		      "***Error: Unable to read hdr-info from file '%s', block#%d\n", fin, blk);
	      errflg++;
	      goto finish; /* Error */
	    }
	    ipoolno = hdr[0];
	    igrpsize = hdr[1];
	    nbytes = hdr[2];
	    nrows = hdr[3];
	    ncols = hdr[4];
	    npad = hdr[5];
	    if (verbose || tocmode == 1) {
	      printf("\tBlock#%d: pool#%d, grpsize=%d, nbytes=%d, nrows=%d, ncols=%d, npad=%d\n",
		     blk, ipoolno, igrpsize, nbytes, nrows, ncols, npad);
	    }
	    if (tocmode == 2) printf("iomap 2 %s %d %d %d %d %d %d %d %d\n", fin, jp,
				     blk, ipoolno, igrpsize, nbytes, nrows, ncols, npad);
	    if ((npad & 0x1) == 1) {
	      nw = (nbytes + sizeof(int) - 1)/sizeof(int);
	      ndata = nw * sizeof(int);
	    }
	    else {
	      ndata = nbytes;
	    }
	    ALLOC(p, ndata);
	    cma_readb_(&In, p, &ndata, &rc);
	    if (!tocmode && rc == ndata && (nbytes > 0 || (zerolen && nbytes == 0))) {
	      int Out = -1;
	      char *fout = unmassage_name(output, ipoolno);
	      IOgetsize(fout, &filesize, NULL);
	      if ((filesize > 0 && overwrite) || filesize <= 0) {
		if (verbose) printf("Opening output file '%s' for pool=%d (logical='%s')\n", 
				    fout, ipoolno, output);
		cma_open_(&Out, fout, "w", &rc, strlen(fout), 1);
		cma_writeb_(&Out, p, &nbytes, &rc);
		if (rc != nbytes) {
		  fprintf(stderr,
			  "***Error: Unable to write data to file '%s' : nbytes=%d, rc=%d\n", 
			  fout, nbytes, rc);
		  errflg++;
		  goto finish; /* Error */
		}
		cma_close_(&Out, &rc);
	      }
	      else {
		fprintf(stderr,
			"***Error: Unable to overwrite existing file '%s'\n", fout);
		fprintf(stderr,
			"          Please remove it first or use option \"-f\" to enforce overwriting\n");
		errflg++;
		goto finish; /* Error */
	      }
	      FREE(fout);
	      rc = ndata;
	    }
	    FREE(p);
	    if (rc != ndata) {
	      fprintf(stderr,
		      "***Error: Unable to read data from file '%s', block#%d : ndata=%d, rc=%d\n", 
		      fin, blk, ndata, rc);
	      errflg++;
	      goto finish; /* Error */
	    }
	  } /* for (;;) */
	  FREE(hdr);
	}
	else {
	  fprintf(stderr,
		  "***Warning: File format in '%s' (logical='%s') was not HC32\n",
		  fin,input);
	} /* if (rc == len && icat == hcat) */
      } /* if (rc == 1) */
      cma_close_(&In, &rc);
    next_jp:
      FREE(fin);
    } /* for (jp=1; jp<=npools; jp++) */
  }
  else {
    fprintf(stderr,
	    tocmode ? 
	    "***Error: Input file not supplied\n" : 
	    "***Error: Input and/or file(s) not supplied\n");
    errflg++;
  } /* if (input) else ... */
 finish:
  return;
}

/*******/
/* toc */
/*******/

static void
print_toc()
{
  toc(1+write_iomap);
}

/*********/
/* split */
/*********/

static void
split_file()
{
  toc(0);
}

/**********/
/* concat */
/**********/

static void
concat_file()
{
  fprintf(stderr,
	  "***Error: Concatenation (I/O-method #1 -> #4) not implemented yet\n");
  errflg++;
}

/********/
/* main */
/********/

main(int argc, char *argv[])
{
  int c;
  errflg = 0;
  while ((c = getopt(argc, argv, FLAGS)) != -1) {
    switch (c) {
    case 'c': /* concatenate (not implemented yet) */
      concat = 1;
      break;
    case 'f': /* force to overwrite -mode */
      overwrite = 1;
      break;
    case 'G': /* group size */
      grpsize = atoi(optarg);
      break;
    case '?':
    case 'h': /* print help */
      help = 1;
      break;
    case 'H': /* override the default HDRSIZE ; must be >= HDRSIZE though */
      hdrsize = atoi(optarg);
      hdrsize = MAX(hdrsize,HDRSIZE);
      break;
    case 'i': /* input file name(s) */
      if (input) FREE(input);
      input = STRDUP(optarg);
      break;
    case 'm': /* write I/O-map */
      write_iomap = 1;
      break;
    case 'n': /* npools */
      npools = atoi(optarg);
      npools = MAX(1,npools);
      break;
    case 'o': /* output file name(s) */
      if (output) FREE(output);
      output = STRDUP(optarg);
      break;
    case 's': /* split */
      split = 1;
      break;
    case 'S': /* preferred file size in MB */
      size_MB = atoi(optarg);
      break;
    case 't': /* table of contents */
      tblcont = 1;
      break;
    case 'v': /* verbose */
      verbose = 1;
      break;
    case 'V': /* print version */
      version = 1;
      break;
    case 'z': /* write zero length files */
      zerolen = 1;
      break;
    case 'Z': /* do *not* write zero length files */
      zerolen = 0;
      break;
    default:
      errflg++;
      break;
    }
  }

  if (version) {
    fprintf(stderr,"hcat -- ODB's Horizontal conCATenate files -tool -- Revision %s, %s, %s\n",
	    vers, date_str, time_str);
    fprintf(stderr,"Copyright (c) 1998-2003 ECMWF. All Rights Reserved. ");
    fprintf(stderr,"Author: Sami Saarinen.\n");
  }

  if (help) {
    fprintf(stderr,USAGE,argv[0],HDRSIZE,SIZE_MB,GRPSIZE);
    exit(errflg);
  }

  if (argc - 1 == optind) { /* wrong ? */
    errflg++;
  }

  if (tblcont + concat + split != 1) { 
    /* conflicting options; mutually exclusive */
    errflg++;
  }

  if (!errflg) {
    if (tblcont)     print_toc();
    else if (split)  split_file();
    else if (concat) concat_file();
  }

  if (errflg) {
    fprintf(stderr,USAGE,argv[0],HDRSIZE,SIZE_MB,GRPSIZE);
    exit(errflg);
  }

  exit(errflg);
  /*
  cma_prt_stat_(NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL,
		NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL,
		NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL,
		NULL,NULL,NULL,NULL,NULL,0,0,0,0,0,0);
  */
}


/*************************/
/* dummy cma_prt_stat_() */
/*************************/

void
cma_prt_stat_(const int *ftn_unit, const int *cma_unit,
              const int *binno, const int *numbins,
              const int *fileno,
              const char *str_open_time,  const char *str_close_time,
              const char *logical_name,   const char *true_name,
              const char *pipecmd,        const char *cmd,
              const int *read_only, const int *packmethod, const int *blocksize,
              const int *numddrs,   const int *lenddrs,
              const int *numobs,    const int *maxreplen,  const int *cmalen,
              const int *filesize,  const int *filepos, const int *blksize,
              const int *bytes,     const int *num_trans,
              const int *readbuf_len, const int *readbuf_is_alloc,
              const int *writebuf_len, const int *writebuf_is_alloc,
              const int *prealloc, const int *extent,
              const int *mrfs_flag,
              const double *walltime,  const double *xfer_speed,
              const double *usercpu,   const double *syscpu,
              /* Hidden arguments */
              int str_open_time_len,  int str_close_time_len,
              int logical_name_len,   int true_name_len,
              int pipecmd_len,        int cmd_len
              )
{
  /* A dummy replacement routine to avoid the need to
     have Fortran I/O library linked into the C-code.
     This routine might be called from cma_close_(),
     called by ODB_fclose() */
  return;
}

