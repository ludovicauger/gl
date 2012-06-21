
/* === CMA-packing method#7 === */

#include "pcma.h"

#ifdef FUJITSU
#pragma global noalias
#endif

#define FREQ_0 -1

#define FREQ_1 1
#define FREQ_2 2
#define FREQ_3 3
#define FREQ_4 4
#define FREQ_5 32
#define FREQ_6 48
#define FREQ_7 119

static const int freq[1+7] = {
  FREQ_0,  FREQ_1,  FREQ_2,  FREQ_3,
  FREQ_4,  FREQ_5,  FREQ_6,  FREQ_7,
};

/* The result of the following test function also gives directly 
   the index to the macro-index table FREQ_<index> and freq[<index>] */

#define IS_FREQUENT(d) (\
    ((d) == FREQ_1) +  2U*((d) == FREQ_2) +  3U*((d) == FREQ_3) + \
 4U*((d) == FREQ_4) +  5U*((d) == FREQ_5) +  6U*((d) == FREQ_6) + \
 7U*((d) == FREQ_7) )

#define DEFMASK(x) unsigned int mask##x = (IS_FREQUENT(cma[i+(x)]) << ((N32BITS/b10)*(x)))


/* pcma_7_dbls: Count no. of words that are *not* considered frequent */

static int
pcma_7_dbls(const double cma[],   /* double CMA[] */
                     int lencma   /* length of the double CMA[] */
	    )
{
  int rc = 0;
  int i;
  int count = 0;

  for (i=0; i<lencma; i++)
    if (!IS_FREQUENT(cma[i])) count++;

  rc = count;

 finish:
  return rc;
}

static int
pcma_7(const double cma[], 
                int lencma,
       unsigned int bitmap[], /* 3-bits: 0=non-freq. data, 1..7 index to the freq. data table */
             double data[]
       )
{
  int rc = 0;
  int i, k;
  int istart, iend;

  /* Fill in with frequent data (embedded into the bitmap) */

  istart = 0;
  iend   = lencma - lencma%b10;

  for (i=istart; i<iend; i+=b10) {
    int offset = i/b10;

    DEFMASK(0) ; DEFMASK(1) ; DEFMASK(2) ; DEFMASK(3) ;
    DEFMASK(4) ; DEFMASK(5) ; DEFMASK(6) ; DEFMASK(7) ;
    DEFMASK(8) ; DEFMASK(9) ;

    bitmap[offset] =   
      mask0  +  mask1 +  mask2 +  mask3 + 
      mask4  +  mask5 +  mask6 +  mask7 +
      mask8  +  mask9;
  }

  if (iend < lencma) {
    int offset = lencma/b10;
    unsigned int sum = 0;

    for (i=iend; i<lencma; i++) {
      int shift = (N32BITS/b10)*(i - iend);
      unsigned int mask = IS_FREQUENT(cma[i]);
      sum += mask * PWR2(shift);
    }

    bitmap[offset] = sum;
  }

  k = 0;
  for (i=0; i<lencma; i++) {
    if (!IS_FREQUENT(cma[i])) {
      data[k] = cma[i];
      k++;
    }
  }

  rc = lencma;

  return rc;
}


int
pcma_7_driver(        FILE *fp_out,
	      const double  cma[],
                       int  lencma,
	           Packbuf *pbuf)
{
  int rc = 0;
  int count, nw, nwrt, chunk, replen;
  int total_count = 0;
  int lenbitmap, lenactive;
  int numdbls = 0;
  unsigned int *packed_data = NULL;

  nwrt = 0;

  replen = lencma;
  chunk = replen-1;  /* Report w/o length information */

  count = HDRLEN;  /* 'PCMA' + method & no_of_unpacked_words + no_of_packed_bytes */

  if (replen > 1) {
    lenbitmap = RNDUP(chunk,b10)/b10; /* Bitmap (roundep up and truncated) */
    numdbls   = pcma_7_dbls(&cma[1], chunk);  /* Genuine doubles */
    lenactive = 2*numdbls; /* Active uints */

    count += (1 + lenbitmap + lenactive); 
  }

  packed_data = pcma_alloc(pbuf, count);

  packed_data[0] = PCMA;
  packed_data[1] = 7 * MAXSHIFT + replen;

  if (replen > 1) {
    unsigned int *bitmap = &packed_data[HDRLEN + 1];
    double *data;

    /* numdbls  + bitmap  */
    packed_data[2] = (1 + lenbitmap + lenactive) * sizeof(*packed_data); 

    packed_data[HDRLEN] = numdbls;

    ALLOC(data, numdbls + 1);

    nw = pcma_7(&cma[1], chunk,
		bitmap, &data[1]);

    data[0] = numdbls + 1;

    if (numdbls > 0) {
      Packbuf  auxpbuf;
      Packbuf *pauxpbuf;
      int databytes;
      int uwords;
      int dbl_align = 
	((sizeof(unsigned int) * (HDRLEN + 1 + lenbitmap)) % sizeof(double) == 0) ? 0 : 1;
	
      pauxpbuf = &auxpbuf;
      pauxpbuf->counter = 0;
      pauxpbuf->maxalloc = 0;
      pauxpbuf->len = 0;
      pauxpbuf->p = NULL;
      pauxpbuf->allocatable = 1;
      
      databytes = pcma_2_driver(NULL, data, numdbls + 1, pauxpbuf);
      uwords = pauxpbuf->len - 1;

      /* If gained additional packing, then append to the already packed stuff */
      
      if (uwords < (lenactive + dbl_align)) {
	pcma_copy_uint(&packed_data[HDRLEN + 1 + lenbitmap], &pauxpbuf->p[1], uwords);

	/* fprintf(stderr,"gained: %d : %d\n",uwords,(lenactive + dbl_align)); */

	lenactive = uwords;
      }
      else {
	/* No improvement ==> copy doubles as such */

	lenactive += dbl_align; /* Accounts the alignment */
	packed_data[HDRLEN] = -numdbls; /* signed ... ! */

	if (dbl_align) packed_data[HDRLEN + 1 + lenbitmap] = ALGN;

	pcma_copy_dbl((double *)&packed_data[HDRLEN + 1 + lenbitmap + dbl_align],
		      &data[1],
		      numdbls);

	/* fprintf(stderr,"NO GAIN: %d : %d\n",uwords,(lenactive + dbl_align)); */
      }

      FREE(pauxpbuf->p);
      
      /* Adjust the "count" */
      count = HDRLEN + 1 + lenbitmap + lenactive;

      if (pbuf) pbuf->len = count; /* True count */

      packed_data[2] = (count - HDRLEN) * sizeof(*packed_data); 
    }

    FREE(data);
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

/* upcma_7: perform the actual unpacking of a buffer */

static int 
upcma_7(            double  cma[],         /* output : double CMA[] */
                       int  lencma,        /* length of the double CMA[] */
        const unsigned int  bitmap[],      /* bitmap: 0=raw double CMA-data; 1..15=freq. table */
              const double  indbl[]        /* Packed data: double input part; after upcma_2 */
	)
{
  int rc = 0;
  int i, k;

  k = 0;
  for (i=0; i<lencma; i++) {
    int offset = i/b10;
    int shift  = ((N32BITS/b10)*i)%((N32BITS/b10)*b10);
    unsigned int bitset = ((bitmap[offset] & (7U * PWR2(shift))) / PWR2(shift));

    if (bitset) {
      cma[i] = freq[bitset];
    }
    else {
      cma[i] = indbl[k];
      k++;
    }
  }

  rc = lencma;

 finish:

  /* Upon successful completion returns no. of uint CMA-words unpacked */

  return rc; 
}

int
upcma_7_driver(const unsigned int packed_data[],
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
    int lenbitmap = RNDUP(chunk,b10)/b10;
    int numdbls = packed_data[0];
    int abs_numdbls = ABS(numdbls);
    double *data;
    
    const unsigned int *bitmap = &packed_data[1];

    ALLOC(data, numdbls + 1);

    if (numdbls > 0) {
      int retcode;
      int datalen = numdbls + 1;

      static unsigned int hdr[HDRLEN] = { PCMA, 0, 0 };

      hdr[1] = packed_data[1 + lenbitmap];
      hdr[2] = packed_data[1 + lenbitmap + 1];

      upcmaTOcma(hdr, &packed_data[1 + lenbitmap + 2], data, &datalen, &retcode);

      if (retcode != datalen) {
	/* Error: Unable to unpack data into the data[] */
	rc = retcode;
	return rc;
      }
     }
    else if (numdbls < 0) {
      int dbl_align = 
	((sizeof(unsigned int) * (HDRLEN + 1 + lenbitmap)) % sizeof(double) == 0) ? 0 : 1;
      
      numdbls = -numdbls;
      pcma_copy_dbl(&data[1], (const double *)&packed_data[1 + lenbitmap], numdbls);
    }

    rc += upcma_7(&cma[1],
		  chunk,
		  bitmap,
		  &data[1]);
		  
    FREE(data);
  }

  if (fp_out) nwrt = fwrite(cma, sizeof(double), lencma, fp_out);

  return rc;
}

