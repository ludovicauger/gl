
/* === CMA-packing method#5 === */

#include "pcma.h"

#include <signal.h>
#include <math.h>

#ifdef VPP
/* #pragma global noalias */

/* Alters vectorization pattern to prevent flp exception in certain loops */
static int kdummy = 0; 

#endif

#define LOW    1U
#define HIGH 255U

/* #define IS_DBL_IN_RANGE(d,low,high) (((d) >= (low)) && ((d) <= (high)) && ((d) == (int)(d))) */
static double one = 1;
#define IS_DBL_IN_RANGE(d,low,high) (((d) >= (low)) && ((d) <= (high)) && (fmod(d,one) == 0))

#define DEFMASK(x) unsigned int mask##x = ((IS_DBL_IN_RANGE(cma[i+(x)],LOW,HIGH)) << (x))


/* pcma_5_dbls: Count no. of words that are *not* between [1..255] and creates auxcma[] */

static int
pcma_5_dbls(const double cma[],    /* double CMA[] */
                     int lencma,   /* length of the double CMA[] */
	          double auxcma[]
	     )
{
  int rc = 0;
  int i;
  int count = 0;

  for (i=0; i<lencma; i++)
    if (!IS_DBL_IN_RANGE(cma[i], LOW, HIGH)) {
      auxcma[count] = cma[i];
      count++;
    }

  rc = count;

 finish:
  return rc;
}

static int
pcma_5(const double cma[], 
                int lencma,
       unsigned int bitmap[], 
       unsigned int small_data[], 
                int len_tmpbuf)
{
  int rc = 0;
  int i, j, k, n;
  int istart, iend;
  unsigned int *tmpbuf = NULL;

  istart = 0;
  iend   = lencma - lencma%b32;

  for (i=istart; i<iend; i+=b32) {
    int offset = i/b32;

    DEFMASK(0) ; DEFMASK(1) ; DEFMASK(2) ; DEFMASK(3) ;
    DEFMASK(4) ; DEFMASK(5) ; DEFMASK(6) ; DEFMASK(7) ;
    DEFMASK(8) ; DEFMASK(9) ; DEFMASK(10); DEFMASK(11);
    DEFMASK(12); DEFMASK(13); DEFMASK(14); DEFMASK(15);
    DEFMASK(16); DEFMASK(17); DEFMASK(18); DEFMASK(19);
    DEFMASK(20); DEFMASK(21); DEFMASK(22); DEFMASK(23);
    DEFMASK(24); DEFMASK(25); DEFMASK(26); DEFMASK(27);
    DEFMASK(28); DEFMASK(29); DEFMASK(30); DEFMASK(31);

    bitmap[offset] =   
      mask0  +  mask1 +  mask2 +  mask3 + 
      mask4  +  mask5 +  mask6 +  mask7 +
      mask8  +  mask9 + mask10 + mask11 +
      mask12 + mask13 + mask14 + mask15 +
      mask16 + mask17 + mask18 + mask19 +
      mask20 + mask21 + mask22 + mask23 +
      mask24 + mask25 + mask26 + mask27 +
      mask28 + mask29 + mask30 + mask31;
  }

  if (iend < lencma) {
    int offset = lencma/b32;
    unsigned int sum = 0;

    for (i=iend; i<lencma; i++) {
      int shift = (i - iend);
      unsigned int mask = (IS_DBL_IN_RANGE(cma[i], LOW, HIGH));
      /* sum += (mask << shift); */
      sum += mask * PWR2(shift);
    }

    bitmap[offset] = sum;
  }

  /* Copy small data to tmpbuf[] */

  ALLOC(tmpbuf, len_tmpbuf);

#ifdef VPP
  kdummy = 0;
#endif

  k = 0;
  for (i=0; i<lencma; i++) {
    int offset = i/b32;
    int shift  = i%N32BITS;
    unsigned int bitset = ((bitmap[offset] & PWR2(shift)) / PWR2(shift));

    if (bitset) {
      tmpbuf[k] = cma[i];
      k++;
    }
#ifdef VPP
    else {
      /* A real trick: Prevents flp exception by disabling
	 any attempts to copy too large doubles to the VECTOR REGISTER
	 as unsigned ints */
      kdummy++;
    }
#endif
  }

  for (i=k; i<len_tmpbuf; i++)
    tmpbuf[i] = 0;

  /* Fill in with small data */

  k = 0;
  n = len_tmpbuf/b4;

  for (j=0; j<n; j++) {
    small_data[j] = 
      (((tmpbuf[k]*256U + tmpbuf[k+1])*256U + tmpbuf[k+2])*256U + tmpbuf[k+3]);
    k += 4;
  }

  FREE(tmpbuf);

  rc = lencma;

  return rc;
}


int
pcma_5_driver(        FILE *fp_out,
	      const double  cma[],
                       int  lencma,
	           Packbuf *pbuf)
{
  int rc = 0;
  int count, nw, nwrt, chunk, replen;
  int total_count = 0;
  int lenbitmap, lenactive;
  int numsmall, numsmall_packed;
  unsigned int *packed_data = NULL;
  Packbuf  auxpbuf;
  Packbuf *pauxpbuf = NULL;

  nwrt = 0;

  replen = lencma;
  chunk = replen-1;  /* Report w/o length information */

  count = HDRLEN;  /* 'PCMA' + method & no_of_unpacked_words + no_of_packed_bytes */

  if (replen > 1) {
    double *auxcma;
    int len_auxcma;
    int auxbytes;
    int numdbls;

    ALLOC(auxcma, replen);

    lenbitmap = RNDUP(chunk,b32)/b32; /* Bitmap (roundep up and truncated) */
    numdbls  = pcma_5_dbls(&cma[1], chunk, &auxcma[1]);  /* Genuine doubles */
    numsmall = chunk - numdbls;               /* No. of smallish [1..255] numbers */
    numsmall_packed = RNDUP(numsmall,b4)/b4;

    len_auxcma = 1 + numdbls; /* True length; and +1 comes from "report" length */
    auxcma[0] = len_auxcma;   /* "report" length */

    pauxpbuf = &auxpbuf;
    pauxpbuf->counter = 0;
    pauxpbuf->maxalloc = 0;
    pauxpbuf->len = 0;
    pauxpbuf->p = NULL;
    pauxpbuf->allocatable = 1;

    auxbytes = pcma_2_driver(NULL, auxcma, len_auxcma, pauxpbuf);

    FREE(auxcma);

    if (pauxpbuf->len < 0) {
      /* Error : pcma_2_driver() was unable to deliver a packed buffer */
      rc = -1;
      goto finish;
    }

    /* Active set is:
       small numbers (rounded up) +
       output from pcma_2_driver() excluding the first word ("PCMA") */
       
    lenactive = numsmall_packed + (pauxpbuf->len - 1);

    count += (1 + lenbitmap + lenactive); /* One word for no. of smallish numbers */
  }

  packed_data = pcma_alloc(pbuf, count);

  packed_data[0] = PCMA;
  packed_data[1] = 5 * MAXSHIFT + replen;

  if (replen > 1) {
    unsigned int *bitmap     = &packed_data[HDRLEN + 1];
    unsigned int *small_data = &packed_data[HDRLEN + 1 + lenbitmap];
    unsigned int *pcma2_data = &packed_data[HDRLEN + 1 + lenbitmap + numsmall_packed];

    packed_data[2] = (1 + lenbitmap + lenactive) * sizeof(*packed_data); /* bitmap + packed_data */
    packed_data[HDRLEN] = numsmall;

    {
      /* Handle smallish numbers */
      int len_tmpbuf = numsmall_packed * b4;
      nw = pcma_5(&cma[1], chunk, bitmap, small_data, len_tmpbuf);
    }

    /* Append the already packed stuff */
    pcma_copy_uint(pcma2_data, &pauxpbuf->p[1], pauxpbuf->len - 1);

    FREE(pauxpbuf->p);
  }
  else
    packed_data[2] = 0;

  if (fp_out) nwrt = fwrite(packed_data, sizeof(*packed_data), count, fp_out);

  total_count += count;

  rc = total_count *  sizeof(*packed_data);

 finish:
  if (!pbuf) FREE(packed_data);

  return rc;
}

/* ======================================================================================== */

/* upcma_5: perform the actual packing of a buffer */

static int 
upcma_5(            double  cma[],         /* output : double CMA[] */
                       int  lencma,        /* length of the double CMA[] */
        const unsigned int  bitmap[],      /* bitmap: 0=raw double CMA-data; 1=dbl */
              const double  indbl[],       /* Packed data: double input part; after upcma_2 */
	const unsigned int  small_data[],  /* Packed data: small data input part */
                       int  len_tmpbuf
	)
{
  int rc = 0;
  int i, j, kdbl, k, n;
  unsigned int *tmpbuf = NULL; /* Temporary buffer for expanded small data input */
 
  /* Expand small_data[] into the tmpbuf[] */

  if (len_tmpbuf%b4 != 0) {
    fprintf(stderr,"upcma_5: len_tmpbuf%%b4 != 0 (len_tmpbuf=%d, b4=%d)\n",
	    len_tmpbuf, b4);
    raise(SIGABRT);
    exit(1);
  }

  ALLOC(tmpbuf, len_tmpbuf);

  k = 0;
  n = len_tmpbuf/b4;

  for (j=0; j<n; j++) {
    tmpbuf[k  ] =  small_data[j] / 16777216U;
    tmpbuf[k+1] = (small_data[j] % 16777216U) / 65536U;
    tmpbuf[k+2] = (small_data[j] % 65536U) / 256U;
    tmpbuf[k+3] =  small_data[j] % 256U;
    k += 4;
  }

  /* Expand from indbl[] and tmpbuf[] to output CMA-array cma[]
     with bitmap[] as a driver */

  k = 0;
  for (i=0; i<lencma; i++) {
    int offset = i/b32;
    int shift  = i%N32BITS;
    unsigned int bitset = ((bitmap[offset] & PWR2(shift)) / PWR2(shift));
    if (bitset) {
      cma[i] = tmpbuf[k];
      k++;
    }
  }

  if (k > len_tmpbuf) {
    fprintf(stderr,"upcma_5: lencma=%d, k != len_tmpbuf (k=%d, len_tmpbuf=%d)\n",
	    lencma, k, len_tmpbuf);
    raise(SIGABRT);
    exit(1);
  }

  FREE(tmpbuf);

  kdbl = 0;
  for (i=0; i<lencma; i++) {
    int offset = i/b32;
    int shift  = i%N32BITS;
    unsigned int bitset = ((bitmap[offset] & PWR2(shift)) / PWR2(shift));
    if (!bitset) {
      cma[i] = indbl[kdbl];
      kdbl++;
    }
  }

  if (k + kdbl != lencma) {
    fprintf(stderr,"upcma_5: k + kdbl != lencma (k=%d, kdbl=%d, lencma=%d)\n",
	    k, kdbl, lencma);
    raise(SIGABRT);
    exit(1);
  }

  rc = lencma;

 finish:

  /* Upon successful completion returns no. of uint CMA-words unpacked */

  return rc; 
}

int
upcma_5_driver(const unsigned int packed_data[],
	       int len_packed_data,
	       int msgbytes,
	       FILE *fp_out, 
	       double cma[], int lencma)
{
  int rc = 0;
  int nwrt = 0;
  int replen;

  replen = lencma;
  cma[0] = replen;
  rc = 1;

  if (replen > 1) {
    int chunk  = replen - 1;
    int lenbitmap = RNDUP(chunk,b32)/b32;

    int numsmall = packed_data[0];
    int numsmall_packed = RNDUP(numsmall,b4)/b4;
    int len_tmpbuf = numsmall_packed * b4;

    const unsigned int *bitmap            = &packed_data[1];
    const unsigned int *small_data        = &packed_data[1 + lenbitmap];
    const unsigned int *pcma_auxpack_data = &packed_data[1 + lenbitmap + numsmall_packed];

    /* Handle the second level of packing first */

    double *auxcma = NULL;
    int auxreplen  = pcma_auxpack_data[0]%MAXSHIFT;
    int retcode;

    static unsigned int hdr[HDRLEN] = { PCMA, 0, 0 };

    hdr[1] = pcma_auxpack_data[0];
    hdr[2] = pcma_auxpack_data[1];

    ALLOC(auxcma, auxreplen);

    /* Handle the second level of unpacking first */
    {
      int retcode;

      upcmaTOcma(hdr, &pcma_auxpack_data[2], auxcma, &auxreplen, &retcode);

      if (retcode != auxreplen) {
	/* Error: Unable to unpack data into the auxcma[] */
	rc = retcode;
	return rc;
      }
    }

    /* Handle the first level here */
    
    rc = 1 + upcma_5(&cma[1],
		     chunk,
		     bitmap,
		     &auxcma[1],
		     small_data,
		     len_tmpbuf);
    
    FREE(auxcma);
  }

  if (fp_out) nwrt = fwrite(cma, sizeof(double), lencma, fp_out);

  return rc;
}

