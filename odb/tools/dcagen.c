#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <unistd.h>

#include "alloc.h"
#include "privpub.h"
#include "swapbytes.h"
#include "magicwords.h"
#include "pcma_extern.h"
#include "idx.h"

#define NMYIOBUF 1048576
#define NIBUF 14     /* Do not change this ! Never !!       */
#define NDBUF  4     /* This can however go up to NDBUF_MAX */
#define NDBUF_MAX 50 /* Keep in sync with aux/dca.c         */

static int    debug = 0;
static char **colname = NULL;
static char **datatype = NULL;

static int
read_ddfile(const char *ddfile, const char *tablename, int *npools)
{
  int ncols = 0;
  FILE *fp = fopen(ddfile,"r");
  if (fp) {
    char line[256];
    char tbl[4096];
    int n, jcol;
    int found = 0;
    int lineno = 0;
    while (!feof(fp)) {
      int nel = 0;
      lineno++;
      if (!fgets(line, sizeof(line), fp)) break;
      if (npools && lineno == 5) { /* get npools */
	nel = sscanf(line,"%d",npools);
	continue;
      }
      nel = sscanf(line,"%s %d",tbl,&n);
      if (nel != 2) continue;
      /* fprintf(stderr,"%d: %s %d\n",lineno,tbl,n); */
      if (found && *tbl == '@') break;
      if (*tbl == '@' && strequ(tbl+1,tablename)) {
	ncols = n;
	ALLOC(colname, ncols);
	CALLOC(datatype, ncols);
	found = 1;
	jcol = 0;
      }
      else if (found) {
	char *p = strchr(tbl,':');
	if (p) {
	  char *at = strchr(tbl,'@');
	  if (at) *at = '\0';
	  colname[jcol] = STRDUP(p+1);
	  *p = '\0';
	  datatype[jcol] = STRDUP(tbl);
	  jcol++;
	  if (jcol >= ncols) break;
	}
      }
    } /* while (!feof(fp)) */
    fclose(fp);
  }
  return ncols;
}

#define EVAL(allok, calc_loop, type, swapfunc) \
{ \
  int j; \
  type Mdi = mdi; \
  type *d = data; \
  double *dtmp = allok ? NULL : data; \
  if (allok) ALLOC(dtmp, nrows); \
  if (swap_bytes) swapfunc(d, &nrows); \
  if (calc_loop) { \
    for (j=0; j<nrows; j++) { \
      type tmp = d[j]; \
      if (tmp == Mdi || tmp == -Mdi) Nmdis++; \
      else { \
        if (tmp < Minvalue) Minvalue = tmp; \
        if (tmp > Maxvalue) Maxvalue = tmp; \
        Avg += tmp; N++; \
      } \
    } /* for (j=0; j<nrows; j++) */ \
    if (N > 0) { Avg /= N; } \
  } \
  if (allok) for (j=0; j<nrows; j++) dtmp[j] = d[j]; \
  codb_cardinality_(NULL, &nrows, NULL, dtmp, &Ncard, NULL, NULL, NULL); \
  if (allok) FREE(dtmp); \
}

static void
update_items(void *data, int nrows, unsigned int dtnum,
	     int swap_bytes, int mdi,
	     int *nmdis, 
	     double *avg, double *minvalue, double *maxvalue, int *ncard)
{
  int Nmdis = 0; 
  double Avg = 0;
  double Minvalue = mdi; 
  double Maxvalue = -mdi;
  int Ncard = 0;
  int N = 0;
  if (nrows > 0) {
    if (dtnum == DATATYPE_REAL8) {
      EVAL(0, 1, double, swap8bytes_);
    }
    else if (dtnum == DATATYPE_INT4) {
      EVAL(1, 1, int, swap4bytes_);
    }
    else if (dtnum == DATATYPE_LINKOFFSET) {
      EVAL(1, 1, unsigned int, swap4bytes_);
    }
    else if (dtnum == DATATYPE_LINKLEN) {
      EVAL(1, 1, unsigned int, swap4bytes_);
    }
    else if (dtnum == DATATYPE_YYYYMMDD) {
      EVAL(1, 1, int, swap4bytes_);
    }
    else if (dtnum == DATATYPE_HHMMSS) {
      EVAL(1, 1, int, swap4bytes_);
    }
    else if (dtnum == DATATYPE_UINT4) {
      EVAL(1, 1, unsigned int, swap4bytes_);
    }
    else if (dtnum == DATATYPE_REAL4) {
      EVAL(1, 1, float, swap4bytes_);
    }
    else if (dtnum == DATATYPE_INT2) {
      EVAL(1, 1, short int, swap2bytes_);
    }
    else if (dtnum == DATATYPE_UINT2) {
      EVAL(1, 1, unsigned short int, swap2bytes_);
    }
    else if (dtnum == DATATYPE_BITFIELD) {
      EVAL(1, 1, int, swap4bytes_);
    }
    else if (dtnum == DATATYPE_STRING) {
      EVAL(0, 0, string, swap8bytes_);
    }
  }
  *nmdis = Nmdis; 
  *avg = Avg;
  *minvalue = Minvalue; 
  *maxvalue = Maxvalue;
  *ncard = Ncard;
}

#define FLAGS "bdhf:i:p:t:u"

#define USAGE \
"Usage: %s \n" \
"       [-b]      (create binary DCA-file)\n" \
"       [-d]      (to activate debug output)\n" \
"       [-h]      (suppress printing the header -- the first line)\n" \
"       [-i bufsize] (I/O buffer size in bytes; the default is %d)\n" \
"       [-u]      (update avg/min/max, nmdis, cardinality)\n" \
"       -t table_name\n" \
"       -f dd_input_file\n" \
"       [-p starting_pool_number]\n" \
"       ODB_table_data_file(s) > Direct_Column_Access_file\n"

main(int argc, char *argv[]) {
  FILE *dca = stdout;
  int jarg;
  int poolno = 1;
  int rc = 0;
  const double mdi = 2147483647;
  char *tablename = NULL;
  char *ddfile = NULL;
  int c;
  int errflg = 0;
  int ncols_ref = 0;
  int update = 0;
  int npools = 1;
  int jptot = 1;
  int iobufsize = NMYIOBUF;
  int binary = 0;
  int suppress_header = 0;
  extern int is_little_endian();
  int i_am_little = is_little_endian();
  char *bufsize = NULL;
  
  while ((c = getopt(argc, argv, FLAGS)) != -1) {
    switch (c) {
    case 'b':
      binary = 1;
      break;
    case 'd':
      debug = 1;
      break;
    case 'f':
      FREE(ddfile);
      ddfile = STRDUP(optarg);
      break;
    case 'h':
      suppress_header = 1;
      break;
    case 'i':
      iobufsize = atoi(optarg);
      if (iobufsize <= 0 || iobufsize > 1000000000) iobufsize = NMYIOBUF;
      break;
    case 'p':
      poolno = atoi(optarg);
      jptot = poolno;
      break;
    case 't':
      FREE(tablename);
      tablename = STRDUP(optarg);
      break;
    case 'u':
      update = 1;
      break;
    default:
      errflg++;
      break;
    }
  }

  if (!tablename || !ddfile) errflg++;

  if (errflg) {
    fprintf(stderr,USAGE,argv[0],NMYIOBUF);
    exit(errflg);
  }

  ncols_ref = read_ddfile(ddfile, tablename, &npools);

  /* fprintf(stderr,"optind=%d, argc=%d\n",optind,argc); */

  if (!suppress_header) {
    if (binary) {
      unsigned int magic_word = DCA2;
      short int nbuf[2] = { NIBUF, NDBUF };
      fwrite(&magic_word, sizeof(magic_word), 1, stdout);
      fwrite(nbuf, sizeof(*nbuf), 2, stdout);
    }
    else {
      printf("#DCA2: col# colname dtname dtnum file pool#"
	     " offset length pmethod pmethod_actual"
	     " nrows nmdis avg min max compression_ratio cardinality is_little\n");
    }
  }

  for (jarg=optind; jarg<argc; jarg++) {
    unsigned long long int seekpos = 0;
    int nread;
    unsigned int first_word, word;
    unsigned int hc32_ctrlw[6];
    unsigned int odb1_ctrlw[6];
    unsigned int odb1_colhdr[2];
    int grpsize = 0;
    int jp;
    int nrows = 0;
    int ncols = 0;
    int nbytes = 0;
    int pmethod = 0;
    int pmethod_actual = 0;
    int big_endian = 1;
    int little_endian = 1;
    int is_hcat = 0;
    int is_odbfile = 0;
    int byteswap_needed = 0;
    FILE *fp = NULL;

    if (debug) fprintf(stderr,"Opening ODB_data_file '%s'\n",argv[jarg]);
    fp = fopen(argv[jarg],"r");
    if (!fp) {
      fprintf(stderr,"Error: Cannot open ODB_data_file '%s'\n",argv[jarg]);
      rc++;
      continue;
    } 
    if (!bufsize) ALLOC(bufsize, iobufsize+8);
    (void) setvbuf(fp, bufsize, _IOFBF, iobufsize);

    /* First word */
    word = 0;
    nread = fread(&word, sizeof(word), 1, fp);

    if (debug) fprintf(stderr,"... [%llu:%d] 1st word = %u\n", seekpos, nread, word);
    if (nread != 1) {
      fprintf(stderr,"Error: Unable to read the 1st word\n");
      rc++;
      goto finish;
    }

    first_word = word;
    seekpos += nread * sizeof(word);

    /* Detect big/little endianity and 
       whether file is a normal ODB-file (I/O-method=1) or 
       concatenated ODB-file (I/O-method=4) */

    is_hcat         = (word == HC32 || word == _23CH);

    if (i_am_little) {
      big_endian    = (word == _23CH || word == _BDO);
      little_endian = (word ==  HC32 || word == ODB_);
    }
    else {
      big_endian    = (word ==  HC32 || word == ODB_);
      little_endian = (word == _23CH || word == _BDO);
    }

    is_odbfile = (big_endian || little_endian);

    if (!is_odbfile) {
      fprintf(stderr,"Error: File is not a recognized ODB-file\n");
      rc++;
      goto finish;
    }

    if (debug) fprintf(stderr,"... File is %s-endian, %s ODB-file\n",
		       big_endian ? "big" : "little",
		       is_hcat ? "concatenated (hcat)" : "normal");

    /* The initial "guess" for the need of byte swapping */
    byteswap_needed = ((i_am_little && big_endian) || (!i_am_little && little_endian));

    for (jp=1; jp<=npools; jp++) {
      int byteswap_needed_local = byteswap_needed;
      int j, nelem;
      if (debug && (!is_hcat || jp > 1)) 
	fprintf(stderr,"... Processing pool-chunk#%d of %d\n",jp,npools);
      if (is_hcat) {
	/* Read control word information before ODB1-word */
	nelem = sizeof(hc32_ctrlw)/sizeof(*hc32_ctrlw);
	nread = fread(hc32_ctrlw, sizeof(*hc32_ctrlw), nelem, fp);
	if (nread == 0 && feof(fp)) goto finish;
	if (nread != nelem) {
	  fprintf(stderr,
	  "Error: Unexpected problems to read HC32 control-words at pool-chunk#%d: nread=%d, expected=%d\n",
		  jp,nread,nelem);
	  rc++;
	  goto finish;
	}

	if (byteswap_needed_local) swap4bytes_(hc32_ctrlw, &nelem);
	/* poolno = hc32_ctrlw[0]; */
	grpsize = hc32_ctrlw[1];
	poolno = (grpsize < npools) ? (jptot-1)%npools + 1 : hc32_ctrlw[0]; /* ??? */
	nbytes = hc32_ctrlw[2];
	nrows = hc32_ctrlw[3];
	ncols = hc32_ctrlw[4];
	if (debug && jp == 1) fprintf(stderr,"... Processing pool-chunk#%d of %d/%d\n",jp,npools,grpsize);
	if (debug) fprintf(stderr,
			   "... [%llu:%d] poolno=%d, jptot=%d, grpsize=%d, npools=%d, nbytes=%d, nrows=%d, ncols=%d\n",
			   seekpos,nread,poolno,jptot,grpsize,npools,nbytes,nrows,ncols);
	seekpos += sizeof(hc32_ctrlw);
	jptot++;

	/* Read ODB1-word */
	word = 0;
	nread = fread(&word, sizeof(word), 1, fp);
	if (nread != 1) {
	  fprintf(stderr,"Error: Unable to read the ODB1-word\n");
	  rc++;
	  goto finish;
	}
	seekpos += sizeof(word);
      }
      else
	word = first_word;

      if (word == _BDO) word = ODB_; /* bytes swapped inline */

      if (word != ODB_) {
	fprintf(stderr,
		"Error: Corrupted ODB1-word: was=%u, expected=%u (i.e. %u)\n",
		word,first_word,ODB_);
	rc++;
	goto finish;
      }

      /* Read control information just after ODB1-word */
      nelem = sizeof(odb1_ctrlw)/sizeof(*odb1_ctrlw);
      nread = fread(odb1_ctrlw, sizeof(*odb1_ctrlw), nelem, fp);
      if (nread != nelem) {
	fprintf(stderr,
		"Error: Unexpected problems to read ODB1 control-words at pool-chunk#%d: nread=%d, expected=%d\n",
		jp,nread,nelem);
	rc++;
	goto finish;
      }

      /* 
	 Maybe byteswap is not actually applicable !!
	 Scenario: the first pool has been updated last time on the little-endian machine,
	             but the remaining pools are still from big-endian, but treated as little-endian
		     ==> a big problem
	 We need to fix the obvious problem associated with this scenario !!
      */
	
      ncols = odb1_ctrlw[1];
      byteswap_needed_local = (ncols != ncols_ref) ? 1 : 0;

      if (byteswap_needed_local) swap4bytes_(odb1_ctrlw, &nelem);
      nrows = odb1_ctrlw[0];
      ncols = odb1_ctrlw[1];
      if (debug) fprintf(stderr,"..... [%llu:%d] poolno=%d, npools=%d, nrows=%d, ncols=%d\n",
			 seekpos,nread,poolno,npools,nrows,ncols);
      seekpos += sizeof(odb1_ctrlw);

      if (ncols != ncols_ref) {
	fprintf(stderr,
		"Error: Invalid number of columns: ncols=%d, expected=%d\n",ncols,ncols_ref);
	rc++;
	goto finish;
      }

      /* Loop over column header immediately before data */
      for (j=0; j<ncols; j++) {
	void *data = NULL;
	void *data_alloc = NULL;
	int swp = byteswap_needed_local;
	uint dtnum = DATATYPE_UNDEF;
	uint dtnum_saved = dtnum;
	int can_swp_data = 0;
	int nmdis = 0;
	double avg = 0;
	double minvalue = 1;
	double maxvalue = -1;
	int ncard = 0;
	int jump_over;
	int search_dtnum = 0;
	int is_little = 0;
	double upksize = ((double) nrows) * get_dtsize(datatype[j]); /* Unpacked size */
	double pksize = upksize; /* The default packed size == unpacked size */
	double cr = 1; /* The default compression ratio = upksize:pksize */
	nelem = sizeof(odb1_colhdr)/sizeof(*odb1_colhdr);
	nread = fread(odb1_colhdr, sizeof(*odb1_colhdr), nelem, fp);
	if (nread != nelem) {
	  fprintf(stderr,
		  "Error: Unexpected problems to read ODB1 column header-words at pool-chunk#%d, col#%d: nread=%d, expected=%d\n",
		  jp,j,nread,nelem);
	  rc++;
	  goto finish;
	}
	if (byteswap_needed_local) swap4bytes_(odb1_colhdr, &nelem);
	if (i_am_little) { /* the running machine is little endian */
	  is_little = byteswap_needed_local ? 0 : 1;
	}
	else { /* the running machine is big endian */
	  is_little = byteswap_needed_local ? 1 : 0;
	}
	pksize = nbytes = odb1_colhdr[0];
	cr = (upksize <= 0 || pksize <= 0) ? 0 : (upksize/pksize);
	pmethod = pmethod_actual = EXTRACT_PMETHOD(odb1_colhdr[1]);
	dtnum = EXTRACT_DATATYPE(odb1_colhdr[1]);
	if (dtnum == DATATYPE_UNDEF) {
	  dtnum = get_dtnum(datatype[j]);
	  search_dtnum = 1;
	}
	dtnum_saved = dtnum;
	odb1_colhdr[1] = pmethod + 256U * dtnum;
	can_swp_data = EXTRACT_SWAPPABLE(odb1_colhdr[1]);
	if (debug) {
	  fprintf(stderr,
		  "....... [%llu:%d] col#%d <%s> nbytes=%d, pmethod=%d, dtnum=%u (0x%x)%s, can_swp_data=%d\n",
		  seekpos,nread,j,colname[j],nbytes,pmethod,dtnum,dtnum,
		  search_dtnum ? " searched" : "",
		  can_swp_data);
	}
	seekpos += sizeof(odb1_colhdr);

	jump_over = 
	  (nbytes == 0) ||
	  (!update) || 
	  (dtnum == DATATYPE_UNDEF);

	if (jump_over) {
	  /* Jump over the column data section */
	  nread = fseek(fp, nbytes, SEEK_CUR);
	}
	else {
	  if (pmethod == 0) { /* data just aligned into the 'double'-boundary;
			         data may still be other than a 'double'-type */
	    double *dp;
	    int ndpw = RNDUP(nbytes,sizeof(*dp))/sizeof(*dp); /* Round-up & truncate */
	    ALLOC(dp, ndpw);
	    data = data_alloc = dp;
	    nread = fread(data, 1, nbytes, fp);
	    nread = (nread == nbytes) ? 0 : -1;
	    if (swp) swp = can_swp_data;
	  }
	  else {
	    const int fill_zeroth_cma = 0; /* set this to 1 if in doubt */
	    unsigned int hdr[PCMA_HDRLEN];
	    int bytes_in, bytes_out;
	    int lencma, msgbytes, new_version;
	    double nmdi, rmdi;
	    int swpaux;
	    int rc_hdr = upcma_hdr(fp, &swpaux, hdr, 1,
				   &pmethod_actual, &lencma, &msgbytes,
				   &nmdi, &rmdi, &new_version);
	    int numval;
	    double *cma = NULL;
	    if (rc_hdr >= 0) ALLOC(cma, lencma);
	    numval = upcma(can_swp_data, fp, NULL, 
			   NULL, 0, fill_zeroth_cma,
			   cma, lencma, hdr, &bytes_in, &bytes_out);
	    /* This individual column can still be little endian, despite file being big endian */
	    /* Luckily swpaux gives us this status information */
	    if (i_am_little) { /* the running machine is little endian */
	      is_little = swpaux ? 0 : 1;
	    }
	    else { /* the running machine is big endian */
	      is_little = swpaux ? 1 : 0;
	    }
	    if (debug) {
	      fprintf(stderr,
"\tnumval=%d,lencma=%d,pmethod/act=%d/%d,msgbytes=%d,mdis=%.20g,%.20g,vers=%d,in/out=%d/%d,swpaux=%d,is_little=%d\n",
		      numval,lencma,pmethod,pmethod_actual,msgbytes,nmdi,rmdi,new_version,bytes_in,bytes_out,
		      swpaux,is_little);
	      if (nrows >= 2) {
		fprintf(stderr,"\t(1)=%.20g\t(nrows=%d)=%.20g\n",
			cma[1],nrows,cma[nrows]);
	      }
	    }
	    if (numval != lencma) {
	      fprintf(stderr,
		      "Error: upcma()-error; numval=%d, lencma=%d, nrows=%d\n",
		      numval,lencma,nrows);
	      nread = -1;
	    }
	    else {
	      data_alloc = cma;
	      data = &cma[fill_zeroth_cma];
	      nread = 0;
	    }
	    swp = 0; /* byte swap already performed in upcma => switch off */
	    /* force datatype to be REAL8, unless already a string */
	    if (dtnum != DATATYPE_STRING) dtnum = DATATYPE_REAL8;
	  }
	}

	if (nread != 0) {
	  fprintf(stderr,
		  "Error: Unexpected problems to get over column data at pool-chunk#%d, col#%d: retcode=%d\n",
		  jp,j,nread);
	  rc++;
	  goto finish;
	}

	nmdis = 0;
	avg = 0;
	minvalue = 1;
	maxvalue = -1;
	ncard = 0;

	if (data) {
	  update_items(data, nrows, dtnum,
		       swp, mdi,
		       &nmdis, 
		       &avg, &minvalue, &maxvalue, &ncard);
	  if (debug) {
	    fprintf(stderr,
		    "\tnrows=%d, no. of MDIs=%d, avg=%.20g, min=%.20g, max=%.20g, cardinality=%d\n",
		    nrows, nmdis, avg, minvalue, maxvalue, ncard);
	  }
	  FREE(data_alloc);
	}

	if (binary) {
	  int ibuf[NIBUF];
	  double dbuf[NDBUF];

	  ibuf[0] = poolno; /* Poolno first and upon reading so we can quickly skip this record */

	  ibuf[1] = strlen(colname[j]) + 1 + strlen(tablename);
	  ibuf[2] = strlen(datatype[j]);
	  ibuf[3] = strlen(argv[jarg]);

	  ibuf[4] = dtnum_saved;
	  ibuf[5] = j;
	  ibuf[6] = nbytes;
	  ibuf[7] = pmethod;
	  ibuf[8] = pmethod_actual;
	  ibuf[9] = nrows;
	  ibuf[10] = nmdis;
	  ibuf[11] = cr;
	  ibuf[12] = ncard;
	  ibuf[13] = is_little;

	  dbuf[0] = seekpos;
	  dbuf[1] = avg;
	  dbuf[2] = minvalue;
	  dbuf[3] = maxvalue;

	  fwrite(ibuf, sizeof(*ibuf), NIBUF, stdout);
	  fwrite(dbuf, sizeof(*dbuf), NDBUF, stdout);
	  fwrite(colname[j], 1, strlen(colname[j]), stdout);
	  fwrite("@", 1, 1, stdout);
	  fwrite(tablename, 1, strlen(tablename), stdout);
	  fwrite(datatype[j], 1, strlen(datatype[j]), stdout);
	  fwrite(argv[jarg], 1, strlen(argv[jarg]), stdout);
	}
	else {
	  printf("%d %s@%s %s %u %s %d %llu %d %d %d %d %d %.20g %.20g %.20g %.4f %d %d\n",
	          j, colname[j],tablename,
	                   datatype[j], dtnum_saved, argv[jarg], poolno,
                                    seekpos, nbytes,
	                                    pmethod, pmethod_actual,
                                                  nrows, nmdis,
                                                           avg,minvalue,maxvalue,
	                                                                     cr,  ncard,
	                                                                             is_little);
	}

	seekpos += nbytes;
      } /* for (j=1; j<=ncols; j++) */
      if (!is_hcat) break;
    } /* for (jp=1; jp<=npools; jp++) */
  finish:
    fclose(fp);
    if (!is_hcat) poolno++;
  } /* for (jarg=optind; jarg<=argc; jarg++) */

  FREE(bufsize);

  if (debug) fprintf(stderr,"Exiting with return code = %d\n",rc);
  exit(rc);
}

