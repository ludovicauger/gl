#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <unistd.h>

#include "privpub.h"
#include "swapbytes.h"
#include "magicwords.h"
#include "pcma_extern.h"

#ifdef LITTLE
/* for example Pentium/Linux, Dec/Compaq Alpha */
const int i_am_little = 1;
#else
/* the rest of the machine. like SGI, IBM RS6000, HP, Sun, Fujitsu VPP */
const int i_am_little = 0;
#endif

#define NMYIOBUF 1048576

#undef RNDUP
#define RNDUP(i,n) (( ( (i) + (n) - 1 ) / (n) ) * (n))

#define strequ(s1,s2)     (strcmp(s1,s2) == 0)
#define strnequ(s1,s2,n)  (strncmp(s1,s2,n) == 0)

static int    debug = 0;
static char **colname = NULL;
static char **datatype = NULL;

static int
read_ddfile(const char *ddfile, const char *tablename)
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
      nel = sscanf(line,"%s %d",tbl,&n);
      if (nel != 2) continue;
      /* fprintf(stderr,"%d: %s %d\n",lineno,tbl,n); */
      if (found && *tbl == '@') break;
      if (*tbl == '@' && strcmp(tbl+1,tablename) == 0) {
	ncols = n;
	colname = malloc(sizeof(*colname) * ncols);
	datatype = calloc(sizeof(*datatype), ncols);
	found = 1;
	jcol = 0;
      }
      else if (found) {
	char *p = strchr(tbl,':');
	if (p) {
	  char *at = strchr(tbl,'@');
	  if (at) *at = '\0';
	  colname[jcol] = strdup(p+1);
	  *p = '\0';
	  datatype[jcol] = strdup(tbl);
	  jcol++;
	  if (jcol >= ncols) break;
	}
      }
    } /* while (!feof(fp)) */
    fclose(fp);
  }
  return ncols;
}

static uint
get_dtnum(const char *dt)
{
  int len = strlen(dt);
  if (len >= 6 && strnequ(dt,"pk",2) && strstr(dt,"int")) return DATATYPE_INT4;
  else if (len >= 7 && strnequ(dt,"pk",2) && strstr(dt,"real")) return DATATYPE_INT4;
  else if (strequ(dt,"yyyymmdd")) return DATATYPE_YYYYMMDD;
  else if (strequ(dt,"hhmmss")) return DATATYPE_HHMMSS;
  else if (strequ(dt,"Bitfield")) return DATATYPE_BITFIELD;
  else if (strequ(dt,"linkoffset_t")) return DATATYPE_LINKOFFSET;
  else if (strequ(dt,"linklen_t")) return DATATYPE_LINKLEN;
  else if (strequ(dt,"string")) return DATATYPE_STRING;
  else if (strequ(dt,"int")) return DATATYPE_INT4;
  else if (strequ(dt,"float")) return DATATYPE_REAL4;
  else if (strequ(dt,"real4")) return DATATYPE_REAL4;
  else if (strequ(dt,"double")) return DATATYPE_REAL8;
  else if (strequ(dt,"real")) return DATATYPE_REAL8;
  else if (strequ(dt,"real8")) return DATATYPE_REAL8;
  else if (strequ(dt,"bufr")) return DATATYPE_BUFR;
  else if (strequ(dt,"grib")) return DATATYPE_GRIB;
  else if (strequ(dt,"uint")) return DATATYPE_UINT4;
  else if (strequ(dt,"char")) return DATATYPE_INT1;
  else if (strequ(dt,"uchar")) return DATATYPE_UINT1;
  else if (strequ(dt,"short")) return DATATYPE_INT2;
  else if (strequ(dt,"ushort")) return DATATYPE_UINT2;
  /* else if (strequ(dt,"")) return DATATYPE_; */
  else return DATATYPE_UNDEF;
}

#define EVAL(type, swapfunc) \
{ \
  int j; \
  type Mdi = mdi; \
  type *d = data; \
  if (swap_bytes) swapfunc(d, &nrows); \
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
}

static void
update_items(void *data, int nrows, unsigned int dtnum,
	     int swap_bytes, int mdi,
	     int *nmdis, 
	     double *avg, double *minvalue, double *maxvalue)
{
  int Nmdis = 0; 
  double Avg = 0;
  double Minvalue = mdi; 
  double Maxvalue = -mdi;
  int N = 0;
  if (nrows > 0) {
    if (dtnum == DATATYPE_REAL8) {
      EVAL(double, swap8bytes_);
    }
    else if (dtnum == DATATYPE_INT4) {
      EVAL(int, swap4bytes_);
    }
    else if (dtnum == DATATYPE_LINKOFFSET) {
      EVAL(unsigned int, swap4bytes_);
    }
    else if (dtnum == DATATYPE_LINKLEN) {
      EVAL(unsigned int, swap4bytes_);
    }
    else if (dtnum == DATATYPE_YYYYMMDD) {
      EVAL(int, swap4bytes_);
    }
    else if (dtnum == DATATYPE_HHMMSS) {
      EVAL(int, swap4bytes_);
    }
    else if (dtnum == DATATYPE_UINT4) {
      EVAL(unsigned int, swap4bytes_);
    }
    else if (dtnum == DATATYPE_REAL4) {
      EVAL(float, swap4bytes_);
    }
    else if (dtnum == DATATYPE_INT2) {
      EVAL(short int, swap2bytes_);
    }
    else if (dtnum == DATATYPE_UINT2) {
      EVAL(unsigned short int, swap2bytes_);
    }
    else if (dtnum == DATATYPE_BITFIELD) {
      EVAL(int, swap4bytes_);
    }
  }
  *nmdis = Nmdis; 
  *avg = Avg;
  *minvalue = Minvalue; 
  *maxvalue = Maxvalue;
}

#define FLAGS "df:p:t:u"

#define USAGE \
"Usage: %s \n" \
"       [-d]      (to activate debug output)\n" \
"       [-u]      (update avg/min/max, nmdis)\n" \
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

  while ((c = getopt(argc, argv, FLAGS)) != -1) {
    switch (c) {
    case 'd':
      debug = 1;
      break;
    case 'f':
      if (ddfile) free(ddfile);
      ddfile = strdup(optarg);
      break;
    case 'p':
      poolno = atoi(optarg);
      break;
    case 't':
      if (tablename) free(tablename);
      tablename = strdup(optarg);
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
    fprintf(stderr,USAGE,argv[0]);
    exit(errflg);
  }

  ncols_ref = read_ddfile(ddfile, tablename);

  /* fprintf(stderr,"optind=%d, argc=%d\n",optind,argc); */

  printf("#DCA: col# colname dtname dtnum file pool# offset length pmethod pmethod_actual nrows nmdis avg min max res1 res2 is_little\n");

  for (jarg=optind; jarg<argc; ++jarg) {
    unsigned long long int seekpos = 0;
    int nread;
    unsigned int first_word, word;
    unsigned int hc32_ctrlw[6];
    unsigned int odb1_ctrlw[6];
    unsigned int odb1_colhdr[2];
    int npools = 1;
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
    char bufsize[NMYIOBUF+8];
    FILE *fp = NULL;

    if (debug) fprintf(stderr,"Opening ODB_data_file '%s'\n",argv[jarg]);
    fp = fopen(argv[jarg],"r");
    if (!fp) {
      fprintf(stderr,"Error: Cannot open ODB_data_file '%s'\n",argv[jarg]);
      rc++;
      continue;
    } 
    (void) setvbuf(fp, bufsize, _IOFBF, NMYIOBUF);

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

    byteswap_needed = ((i_am_little && big_endian) || (!i_am_little && little_endian));

    for (jp=1; jp<=npools; ++jp) {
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
		  jp,nread,nelem);	  rc++;
	  goto finish;
	}
	if (byteswap_needed) swap4bytes_(hc32_ctrlw, &nelem);
	poolno = hc32_ctrlw[0];
	npools = hc32_ctrlw[1];
	nrows = hc32_ctrlw[2];
	ncols = hc32_ctrlw[3];
	if (debug && jp == 1) fprintf(stderr,"... Processing pool-chunk#%d of %d\n",jp,npools);
	if (debug) fprintf(stderr,"... [%llu:%d] poolno=%d, npools=%d, nrows=%d, ncols=%d\n",
			   seekpos,nread,poolno,npools,nrows,ncols);
	seekpos += sizeof(hc32_ctrlw);

	/* Read ODB1-word */
	word = 0;
	nread = fread(&word, sizeof(word), 1, fp);
	if (nread != 1) {
	  fprintf(stderr,"Error: Unable to read the ODB1-word\n");
	  rc++;
	  goto finish;
	}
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
      if (is_hcat) seekpos += sizeof(hc32_ctrlw);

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
      if (byteswap_needed) swap4bytes_(odb1_ctrlw, &nelem);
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
      for (j=0; j<ncols; ++j) {
	void *data = NULL;
	void *data_alloc = NULL;
	char *dtype = datatype[j];
	int swp = byteswap_needed;
	uint dtnum = DATATYPE_UNDEF;
	uint dtnum_saved = dtnum;
	int can_swp_data = 0;
	int nmdis = 0;
	double avg = 0;
	double minvalue = 1;
	double maxvalue = -1;
	int jump_over;
	int search_dtnum = 0;
	int is_little = 0;
	nelem = sizeof(odb1_colhdr)/sizeof(*odb1_colhdr);
	nread = fread(odb1_colhdr, sizeof(*odb1_colhdr), nelem, fp);
	if (nread != nelem) {
	  fprintf(stderr,
		  "Error: Unexpected problems to read ODB1 column header-words at pool-chunk#%d, col#%d: nread=%d, expected=%d\n",
		  jp,j,nread,nelem);
	  rc++;
	  goto finish;
	}
	if (byteswap_needed) swap4bytes_(odb1_colhdr, &nelem);
	if (i_am_little) { /* the running machine is little endian */
	  is_little = byteswap_needed ? 0 : 1;
	}
	else { /* the running machine is big endian */
	  is_little = byteswap_needed ? 1 : 0;
	}
	nbytes = odb1_colhdr[0];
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
	  (dtnum == DATATYPE_UNDEF) || 
	  (dtnum == DATATYPE_STRING);

	if (jump_over) {
	  /* Jump over the column data section */
	  nread = fseek(fp, nbytes, SEEK_CUR);
	}
	else {
	  if (pmethod == 0) { /* data just aligned into the 'double'-boundary;
			         data may still be other than a 'double'-type */
	    data = data_alloc = (double *)malloc(nbytes);
	    nread = fread(data, 1, nbytes, fp);
	    nread = (nread == nbytes) ? 0 : -1;
	    if (swp) swp = can_swp_data;
	  }
	  else {
	    unsigned int hdr[PCMA_HDRLEN];
	    int bytes_in, bytes_out;
	    int lencma, msgbytes, new_version;
	    double nmdi, rmdi;
	    int swpaux;
	    int rc_hdr = upcma_hdr(fp, &swpaux, hdr, 1,
				   &pmethod_actual, &lencma, &msgbytes,
				   &nmdi, &rmdi, &new_version);
	    double *cma = (rc_hdr >= 0) ? (double *)malloc(lencma * sizeof(*cma)) : NULL;
	    int numval = upcma(can_swp_data, fp, NULL, cma, lencma, hdr, &bytes_in, &bytes_out);
	    /* This individual column can still be little endian, despite file being big endian */
	    /* Luckily swpaux gives us that status information */
	    if (i_am_little) { /* the running machine is little endian */
	      is_little = swpaux ? 0 : 1;
	    }
	    else { /* the running machine is big endian */
	      is_little = swpaux ? 1 : 0;
	    }
	    if (debug) {
	      fprintf(stderr,
"\tnumval=%d,lencma=%d,pmethod/act=%d/%d,msgbytes=%d,mdis=%.15g,%.15g,vers=%d,in/out=%d/%d,swpaux=%d,is_little=%d\n",
		      numval,lencma,pmethod,pmethod_actual,msgbytes,nmdi,rmdi,new_version,bytes_in,bytes_out,
		      swpaux,is_little);
	      if (nrows >= 2) {
		fprintf(stderr,"\t(1)=%.15g\t(nrows=%d)=%.15g\n",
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
	      data = cma + 1;
	      nread = 0;
	    }
	    swp = 0; /* byte swap already performed in upcma => switch off */
	    dtnum = DATATYPE_REAL8;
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

	if (data) {
	  update_items(data, nrows, dtnum,
		       swp, mdi,
		       &nmdis, 
		       &avg, &minvalue, &maxvalue);
	  if (debug) {
	    fprintf(stderr,
		    "\tnrows=%d, no. of MDIs=%d, avg=%.15g, min=%.15g, max=%.15g\n",
		    nrows, nmdis, avg, minvalue, maxvalue);
	  }
	  free(data_alloc);
	}
	
	printf("%d %s@%s %s %u %s %d %llu %d %d %d %d %d %.15g %.15g %.15g 0 0 %d\n",
	        j, colname[j],tablename,
	                 datatype[j], dtnum_saved, argv[jarg], poolno,
                                  seekpos, nbytes,
	                                  pmethod, pmethod_actual,
                                                nrows, nmdis,
                                                         avg,minvalue,maxvalue,
	                                                                       is_little);

	seekpos += nbytes;
      } /* for (j=1; j<=ncols; ++j) */
    }
  finish:
    fclose(fp);
    if (!is_hcat) poolno++;
  } /* for (jarg=1; jarg<=argc; ++jarg) */

  if (debug) fprintf(stderr,"Exiting with return code = %d\n",rc);
  exit(rc);
}

