
/* === CMA-packing method#1 === */

#include "pcma.h"

#ifdef FUJITSU
#pragma global noalias
#endif

#define IS_RMDI(d) ((d) == RMDI)
#define DEFMASK(x) unsigned int mask##x = (IS_RMDI(cma[i+(x)]) << (x))

/* pcma_1_count: Count no. of words that are not RMDIs */

static int
pcma_1_count(const double  cma[],    /* double CMA[] */
    	              int  lencma    /* length of the double CMA[] */
	     )
{
  int rc = 0;
  int i;
  int rmdi_count = 0;

  for (i=0; i<lencma; i++) {
    if (IS_RMDI(cma[i])) rmdi_count++;
  }

  rc = lencma - rmdi_count; /* No. of non-RMDI(s) */

 finish:
  return rc;
}

/* pcma_1: perform the actual packing of a buffer */

static int 
pcma_1(const double  cma[],     /* double CMA[] */
                int  lencma,    /* length of the double CMA[] */
       unsigned int  bitmap[],  /* bitmap: 0=raw double CMA-data; 1=RMDI */
             double  outbuf[]   /* Effective packed output */
       )
{
  int rc = 0;
  int i, k;
  int istart, iend;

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
    unsigned int sum = 0;
    int offset = lencma/b32;

    for (i=iend; i<lencma; i++) {
      int shift = (i - iend);
      unsigned int mask = IS_RMDI(cma[i]);
      /* sum += (mask << shift); */
      sum += mask * PWR2(shift);
    }

    bitmap[offset] = sum;
  }

  k = 0;
  for (i=0; i<lencma; i++) {
    int offset = i/b32;
    int shift  = i%N32BITS;
    unsigned int bitset = ((bitmap[offset] & PWR2(shift)) / PWR2(shift));

    if (!bitset) {
      outbuf[k] = cma[i];
      k++;
    }
  }

  rc = lencma;

 finish:

  /* Upon successful completion returns no. of (double) CMA-words packed */

  return rc; 
}


int
pcma_1_driver(        FILE *fp_out,
	      const double  cma[],
                       int  lencma,
	           Packbuf *pbuf)
{
  int rc = 0;
  int count, nw, nwrt, chunk, replen;
  int total_count = 0;
  int lenbitmap, lenactive;
  int dbl_align = 0;
  unsigned int *packed_data = NULL;

  nwrt = 0;

  replen = lencma;
  chunk  = replen-1; /* Report w/o length information */

  count = HDRLEN; /* 'PCMA' + method & no_of_unpacked_words + no_of_packed_bytes */

  if (replen > 1) {
    lenbitmap = RNDUP(chunk,b32)/b32;  /* Bitmap (roundep up and truncated) */
    lenactive = 2 * pcma_1_count(&cma[1], chunk); /* Active packed uint(s) */
    dbl_align = 
      (((HDRLEN + lenbitmap)*sizeof(unsigned int))%sizeof(double) == 0) ? 0 : 1;
  }
  else {
    lenbitmap = dbl_align = lenactive = 0;
  }
  count += (dbl_align + lenbitmap + lenactive);

  packed_data = pcma_alloc(pbuf, count);

  packed_data[0] = PCMA;
  packed_data[1] = 1 * MAXSHIFT + replen;
  packed_data[2] = 
    (dbl_align + lenbitmap + lenactive) * sizeof(*packed_data); /* bitmap + packed_data */

  if (replen > 1) {
    unsigned int *bitmap = &packed_data[HDRLEN + dbl_align];
          double *data   = (double *)&packed_data[HDRLEN + dbl_align + lenbitmap];

    if (dbl_align) packed_data[HDRLEN] = ALGN;
    nw = pcma_1(&cma[1], chunk,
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

/* upcma_1: perform the actual packing of a buffer */

static int 
upcma_1(            double  cma[],     /* output :  double CMA[] */
                       int  lencma,    /* length of the double CMA[] */
        const unsigned int  bitmap[],  /* bitmap: 0=raw double CMA-data; 1=RMDI */
              const double  inbuf[]    /* Packed input; w/o bitmap though */
	)
{
  int rc = 0;
  int i, k;

  k = 0;
  for (i=0; i<lencma; i++) {
    int offset = i/b32;
    int shift  = i%N32BITS;
    unsigned int bitset = ((bitmap[offset] & PWR2(shift)) / PWR2(shift));

    if (bitset) {
      cma[i] = RMDI;
    }
    else {
      cma[i] = inbuf[k];
      k++;
    }
  }

  rc = lencma;

 finish:

  /* Upon successful completion returns no. of uint CMA-words unpacked */

  return rc; 
}

int
upcma_1_driver(const unsigned int packed_data[],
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
    int dbl_align = 
      (((HDRLEN + lenbitmap)*sizeof(unsigned int))%sizeof(double) == 0) ? 0 : 1;
    int lenactive = len_packed_data - (lenbitmap + dbl_align);
    
    const unsigned int *bitmap =                 &packed_data[dbl_align];
    const double *data         = (const double *)&packed_data[dbl_align + lenbitmap];

    rc += upcma_1(&cma[1],
		  chunk,
		  bitmap,
		  data);
  }

  if (fp_out) nwrt = fwrite(cma, sizeof(double), lencma, fp_out);

  return rc;
}
