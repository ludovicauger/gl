
/* === CMA-packing method#4 === */

#include "pcma.h"

#ifdef FUJITSU
#pragma global noalias
#endif

#define INT_max   2147483647    /* max value of an "int" */
#define INT_min (-2147483647-1) /* min value of an "int" */


/* #define IS_INT(d) (((d) >= INT_MIN) && ((d) <= INT_MAX) && ((d) == (int)(d))) */
static double one = 1;
#define IS_INT(d) (((d) >= INT_min) && ((d) <= INT_max) && (fmod(d,one) == 0))

#define IS_DBL(d) (!IS_INT(d))

#define DEFMASK(x) unsigned int mask##x = ((IS_DBL(cma[i+(x)])) << (x))

/* pcma_4_count: Count no. of words that are genuine dbl numbers */

static int
pcma_4_count(const double cma[],    /* double CMA[] */
	             int  lencma    /* length of the double CMA[] */
	     )
{
  int rc = 0;
  int i;
  int count = 0;

  for (i=0; i<lencma; i++) 
    if (IS_DBL(cma[i])) count++;

  rc = count; /* No. of genuine double numbers */

 finish:
  return rc;
}

/* pcma_4: perform the actual packing of a buffer */

static int 
pcma_4(const double cma[],     /* double CMA[] */
                int lencma,    /* length of the double CMA[] */
       unsigned int bitmap[],  /* bitmap: 0=int; 1=dbl */
             double outdbl[],  /* double data */
                int outint[]   /* int data */
       )
{
  int rc = 0;
  int i, kdbl, kint;
  int istart, iend;
  int offset;

  istart = 0;
  iend   = lencma - lencma%b32;

  for (i=istart; i<iend; i+=b32) {
    DEFMASK(0) ; DEFMASK(1) ; DEFMASK(2) ; DEFMASK(3) ;
    DEFMASK(4) ; DEFMASK(5) ; DEFMASK(6) ; DEFMASK(7) ;
    DEFMASK(8) ; DEFMASK(9) ; DEFMASK(10); DEFMASK(11);
    DEFMASK(12); DEFMASK(13); DEFMASK(14); DEFMASK(15);
    DEFMASK(16); DEFMASK(17); DEFMASK(18); DEFMASK(19);
    DEFMASK(20); DEFMASK(21); DEFMASK(22); DEFMASK(23);
    DEFMASK(24); DEFMASK(25); DEFMASK(26); DEFMASK(27);
    DEFMASK(28); DEFMASK(29); DEFMASK(30); DEFMASK(31);

    offset = i/b32;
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
    unsigned int sum = 0;

    for (i=iend; i<lencma; i++) {
      int shift = (i - iend);
      unsigned int mask = IS_DBL(cma[i]);
      /* sum += (mask << shift); */
      sum += mask * PWR2(shift);
    }

    offset = lencma/b32;
    bitmap[offset] = sum;
  }

  /* Fill with values */

  kdbl = 0;
  kint = 0;
  
  for (i=0; i<lencma; i++) {
    int offset = i/b32;
    int shift  = i%b32;
    unsigned int bitset = ((bitmap[offset] & PWR2(shift)) / PWR2(shift));

    if (bitset) {
      outdbl[kdbl] = cma[i];
      kdbl++;
    }
    else {
      outint[kint] = (int)cma[i];
      kint++;
    }
  }

  rc = lencma;

 finish:

  /* Upon successful completion returns no. of (double) CMA-words packed */

  return rc; 
}


int
pcma_4_driver(        FILE *fp_out,
	      const double  cma[],
                       int  lencma,
	           Packbuf *pbuf)
{
  int rc = 0;
  int count, nw, nwrt, chunk, replen;
  int total_count = 0;
  int numints, numdbls, dbl_align;
  int lenbitmap, lenactive;
  int offset2dbl, offset2int;
  unsigned int *packed_data = NULL;

  nwrt = 0;

  replen = lencma;
  chunk  = replen - 1; /* Report w/o length information */

  count = HDRLEN; /* 'PCMA' + method & no_of_unpacked_words + no_of_packed_bytes */

  if (replen > 1) {
    count += 1;                             /* Space for no. of doubles information */

    lenbitmap = RNDUP(chunk,b32)/b32;  /* Bitmap (roundep up and truncated) */
    count += lenbitmap;

    /* We have to make that any double data copied to the
       packed array in 8-byte chunks must be aligned to dword boundary */
  
    dbl_align = ( (sizeof(unsigned int)*count)%sizeof(double) == 0 ) ? 0 : 1;
    count += dbl_align;                     /* Zero or one word for 'ALGN' string (general alignment) */
  
    numdbls = pcma_4_count(&cma[1], chunk); /* No. of doubles */

    numints = chunk - numdbls;              /* No. of integers */
    lenactive = 2 * numdbls + numints;      /* No. of active 4-byte words */
    count += lenactive;
  
    offset2dbl = HDRLEN + 1 + dbl_align + lenbitmap;
    offset2int = HDRLEN + 1 + dbl_align + lenbitmap + 2 * numdbls;
  }

  packed_data = pcma_alloc(pbuf, count);

  packed_data[0] = PCMA;
  packed_data[1] = 4 * MAXSHIFT + replen;

  if (replen > 1) {
    unsigned int *bitmap =           &packed_data[HDRLEN + 1 + dbl_align];
    double       *rdata  = (double *)&packed_data[offset2dbl];
    int          *idata  =    (int *)&packed_data[offset2int];

    /* numdbls + possible dbl_align word  + bitmap + packed_data */
    packed_data[2] = (1 + dbl_align + lenbitmap + lenactive) * sizeof(*packed_data); 

    packed_data[HDRLEN] = dbl_align * MAXSHIFT + numdbls;    /* alignment info + no. of doubles */
    if (dbl_align) 
      packed_data[HDRLEN + 1] = ALGN;                        /* Just a filler word 'ALGN' */

    nw = pcma_4(&cma[1], chunk, 
		bitmap, /* bitmap */
		rdata,  /* double data */
		idata); /* int data */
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

/* upcma_4: perform the actual packing of a buffer */

static int 
upcma_4(            double  cma[],    /* output : double CMA[] */
                       int  lencma,   /* length of the double CMA[] */
        const unsigned int  bitmap[], /* bitmap: 0=raw double CMA-data; 1=dbl */
              const double  indbl[],  /* Packed data: double input part */
	         const int  inint[]   /* Packed data: int input part */
	)
{
  int rc = 0;
  int i, kdbl, kint;

  kdbl = 0;
  kint = 0;

  for (i=0; i<lencma; i++) {
    int offset = i/b32;
    int shift  = i%N32BITS;
    unsigned int bitset = ((bitmap[offset] & PWR2(shift)) / PWR2(shift));

    if (bitset) {
      cma[i] = indbl[kdbl];
      kdbl++;
    }
    else {
      cma[i] = inint[kint];
      kint++;
    }
  }

  rc = lencma;

 finish:

  /* Upon successful completion returns no. of uint CMA-words unpacked */

  return rc; 
}

int
upcma_4_driver(const unsigned int packed_data[],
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
    int chunk = replen - 1;
    int lenbitmap = RNDUP(chunk,b32)/b32;

    int dbl_align = packed_data[0]/MAXSHIFT;
    int numdbls   = packed_data[0]%MAXSHIFT;
    int numints   = chunk - numdbls;

    int lenactive = len_packed_data - (1 + dbl_align + lenbitmap);

    const unsigned int *bitmap =                 &packed_data[1 + dbl_align];
    const double *rdata        = (const double *)&packed_data[1 + dbl_align + lenbitmap];
    const int    *idata        =    (const int *)&packed_data[1 + dbl_align + lenbitmap + 2 * numdbls];

    rc = 1 + upcma_4(&cma[1],
		     chunk,
		     bitmap,
		     rdata,
		     idata);
  }

  if (fp_out) nwrt = fwrite(cma, sizeof(double), lencma, fp_out);

  return rc;
}
