
/* === CMA-packing method#8 === */

#include "pcma.h"

#ifdef FUJITSU
#pragma global noalias
#endif

#define IS_ZERO(u) ((u) == ZERO)
#define DEFMASK(x) unsigned int mask##x = ((IS_ZERO(icma[i+(x)])) << (x))

/* pcma_8_count: Count no. of words that are *not* ZEROs */

static int
pcma_8_count(const unsigned int  icma[],    /* uint representation of the double CMA[] */
    	                    int  lenicma    /* 2 x length of the double CMA[] */
	     )
{
  int rc = 0;
  int i;
  int zero_count = 0;

  for (i=0; i<lenicma; i++) {
    if (IS_ZERO(icma[i])) zero_count++;
  }

  rc = lenicma - zero_count;

 finish:
  return rc;
}

/* pcma_8: perform the actual packing of a buffer */

static int 
pcma_8(const unsigned int  icma[],    /* uint representation of the double CMA[] */
                      int  lenicma,   /* 2 x length of the double CMA[] */
             unsigned int  bitmap[],  /* bitmap: 0=raw uint CMA-data; 1=ZERO */
             unsigned int  outbuf[]   /* Effective packed output; w/o bitmap though */
       )
{
  int rc = 0;
  int i, k;
  int istart, iend;

  istart = 0;
  iend   = lenicma - lenicma%b32;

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

  if (iend < lenicma) {
    unsigned int sum = 0;
    int offset = lenicma/b32;

    for (i=iend; i<lenicma; i++) {
      int shift = i - iend;
      unsigned int mask = (IS_ZERO(icma[i]));
      /* sum += (mask << shift); */
      sum += mask * PWR2(shift);
    }

    bitmap[offset] = sum;
  }

  k = 0;
  for (i=0; i<lenicma; i++) {
    if (!IS_ZERO(icma[i])) {
      outbuf[k] = icma[i];
      k++;
    }
  }

  rc = lenicma;

 finish:

  /* Upon successful completion returns no. of uint CMA-words packed */

  return rc; 
}


int
pcma_8_driver(        FILE *fp_out,
	      const double  cma[],
                       int  lencma,
	           Packbuf *pbuf)
{
  int rc = 0;
  int count, nw, nwrt, chunk, replen;
  int total_count = 0;
  int lenbitmap, lenactive;
  unsigned int *packed_data = NULL;

  nwrt = 0;

  replen = lencma;
  chunk = replen-1;  /* Report w/o length information */

  count = HDRLEN;  /* 'PCMA' + method & no_of_unpacked_words + no_of_packed_bytes */

  if (replen > 1) {
    lenbitmap = RNDUP(2*chunk,b32)/b32;  /* Bitmap (roundep up and truncated) */
    lenactive = pcma_8_count((unsigned int *)&cma[1], 2*chunk); /* Active packed uint(s) */
  }
  else {
    lenbitmap = lenactive = 0;
  }
  count += (lenbitmap + lenactive);
    
  packed_data = pcma_alloc(pbuf, count);

  packed_data[0] = PCMA;
  packed_data[1] = 8 * MAXSHIFT + replen;
  packed_data[2] = (lenbitmap + lenactive) * sizeof(*packed_data); /* bitmap + packed_data */

  if (replen > 1) {
    unsigned int *bitmap = &packed_data[HDRLEN];
    unsigned int *data   = &packed_data[HDRLEN + lenbitmap];
    nw = pcma_8((unsigned int *)&cma[1], 2*chunk, 
		bitmap, data);
  }

  if (fp_out) nwrt = fwrite(packed_data, sizeof(*packed_data), count, fp_out);

  total_count += count;

  rc = total_count *  sizeof(*packed_data);

 finish:
  if (!pbuf) FREE(packed_data);

  return rc;
}


/* ======================================================================================== */

/* upcma_8: perform the actual packing of a buffer */

static int 
upcma_8(      unsigned int  icma[],    /* output : uint representation of the double CMA[] */
                       int  lenicma,   /* 2 x length of the double CMA[] */
        const unsigned int  bitmap[],  /* bitmap: 0=raw uint CMA-data; 1=ZERO */
        const unsigned int  inbuf[]    /* Packed input; w/o bitmap though */
	)
{
  int rc = 0;
  int i, k;

  k = 0;
  for (i=0; i<lenicma; i++) {
    int offset = i/b32;
    int shift  = i%N32BITS;
    unsigned int bitset = ((bitmap[offset] & PWR2(shift)) / PWR2(shift));

    if (bitset) {
      icma[i] = ZERO;
    }
    else {
      icma[i] = inbuf[k];
      k++;
    }
  }

  rc = lenicma;

 finish:

  /* Upon successful completion returns no. of uint CMA-words unpacked */

  return rc; 
}

int
upcma_8_driver(const unsigned int packed_data[],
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
    int lenbitmap = RNDUP(2*chunk,b32)/b32;
    int lenactive = len_packed_data - lenbitmap;

    const unsigned int *bitmap = &packed_data[0];
    const unsigned int *data   = &packed_data[lenbitmap];

    rc = 2 + upcma_8((unsigned int *)&cma[1],
		     2*chunk,
		     bitmap,
		     data);
    rc /= 2;
  }

  if (fp_out) nwrt = fwrite(cma, sizeof(double), lencma, fp_out);

  return rc;
}
