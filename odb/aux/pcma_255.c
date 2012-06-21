
/* === CMA-packing method#255 === */

#include "pcma.h"

#ifdef VPP
#pragma global noalias
#endif

#define IS_MDI(d) ( (d) == RMDI )
#define DEFMASK(x) unsigned int mask##x = (IS_MDI(cma[i+(x)]) << (x))

/* 
   A simple packing which packs values as doubles unless
   they are missing data indicators.
   A one-bit bitmap is available to recognized whether
   a value is missing data (bit=1) i.e. it will *not* be stored,
   or in case of bit=0 and corresponding value will be stored as double

   After introduction of this packing method all data in ODB
   that used to go under method#0 i.e. no packing can now be packed.
   In essence a proper PCMA-header will become available for previously
   unpackable data. This can be accomplished by setting:

   export ODB_PACKING_MAP_0=255 

   (see also ../lib/errtrap.c)

   Sami Saarinen, ECMWF, 12-Jan-2004
*/


/* pcma_255_count: Count no. of words that are *not* RMDI's */

static int
pcma_255_count(const double cma[],  /* CMA[] array */
	       int  lencma   /* of the CMA[] */
	       )
{
  int i;
  int count = 0;
  for (i=0; i<lencma; i++) {
    if (! IS_MDI(cma[i])) count++;
  }
  return count;
}

/* pcma_255: perform the actual packing of a buffer */

static int 
pcma_255(double rmdi,
	 const double cma[],  /* CMA[] array */
	 int  lencma,   /* of the CMA[] */
	 unsigned int  bitmap[],  /* bitmap: 0=raw data value; 1=data is RMDI */
	 double        outbuf[]   /* Effective packed output; w/o bitmap though */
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
      int shift = (i-iend);
      unsigned int mask = IS_MDI(cma[i]);
      /* sum += (mask << shift); */
      sum += mask * PWR2(shift);
    }

    bitmap[offset] = sum;
  }

  k = 0;
  for (i=0; i<lencma; i++) {
    if (! IS_MDI(cma[i]) ) {
      outbuf[k] = cma[i];
      k++;
    }
  }

  rc = lencma;

  /*  finish: */

  /* Upon successful completion returns no. of CMA-words packed */

  return rc; 
}


int
pcma_255_driver(int method, /* ignored */
		FILE *fp_out,
		const double  cma[],
		int  lencma,
		double nmdi,
		double rmdi,
		Packbuf *pbuf)
{
  int rc = 0;
  int count, nw, nwrt, chunk, replen;
  int total_count = 0;
  int lenbitmap, lenactive;
  unsigned int *packed_data = NULL;
  int hdrlen = PCMA_HDRLEN;
  int need_align = 0;

  nwrt = 0;

  replen = lencma;
  chunk = replen-1;  /* Report w/o length information */

  count = hdrlen;    /* 'PCMA' + method & 3 zero bytes + 
			no_of_packed_bytes + no_of_unpacked + 2 x double MDIs */

  if (replen > 1) {
    lenbitmap = RNDUP(chunk,b32)/b32;  /* Bitmap (roundep up and truncated) */
    lenactive = pcma_255_count(&cma[1], chunk); /* Active doubles */
    lenactive *= sizeof(double)/sizeof(*packed_data); /* No. active in terms of packed data type */
  }
  else {
    lenbitmap = lenactive = 0;
  }
  count += (lenbitmap + lenactive);

  if (lenactive == 0) { /* Revert to method#9, all data RMDI */
    rc = pcma_9_driver(9, fp_out, cma, lencma, nmdi, rmdi, pbuf);
    return rc;
  }
    
  if (count%sizeof(double) != 0) need_align = 1; /* one extra 4-byte word needed for double alignment */
  packed_data = pcma_alloc(pbuf, count);

  packed_data[0] = PCMA;
  packed_data[1] = 255 * MAXSHIFT + 0; /* zero no_of_unpacked means that 4th word, packed_data[3] contains
					  report length; ==> no_of_unpacked can now be over 16megawords */
  packed_data[2] = (lenbitmap + lenactive) * sizeof(*packed_data); /* bitmap + packed_data */
  packed_data[3] = replen;
  memcpy(&packed_data[4],&nmdi,sizeof(nmdi));
  memcpy(&packed_data[6],&rmdi,sizeof(rmdi));

  if (replen > 1) {
    unsigned int *bitmap = &packed_data[hdrlen + need_align];
    unsigned int *data   = &packed_data[hdrlen + need_align + lenbitmap];
    if (need_align) packed_data[hdrlen] = ALGN;
    nw = pcma_255(rmdi,
		  &cma[1], chunk, 
		  bitmap, (double *)data);
  }

  if (fp_out) nwrt = fwrite(packed_data, sizeof(*packed_data), count, fp_out);

  total_count += count;

  rc = total_count *  sizeof(*packed_data);

  /*  finish: */
  if (!pbuf) FREE(packed_data);

  return rc;
}


/* ======================================================================================== */

/* upcma_255: perform the actual unpacking of a buffer */

static int 
upcma_255(int swp,
	  double rmdi,
	  double cma[],    /* output CMA[] array */
	  int  lencma,     /* length of the CMA[] */
	  const unsigned int  bitmap[],  /* bitmap: 0=value stored, 1=RMDI i.e. value not stored */
	  int lenbitmap,
	  const double inbuf[], /* Packed input; w/o bitmap though */
	  int leninbuf
	  )
{
  int rc = 0;
  int i, k;
  
  if (swp) {
    swap4bytes_((unsigned int *)bitmap,&lenbitmap);
  }

  k = 0;
  for (i=0; i<lencma; i++) {
    int offset = i/b32;
    int shift  = i%N32BITS;
    unsigned int bitset = ((bitmap[offset] & PWR2(shift)) / PWR2(shift));
    /* Note: endianity is solved in one go after this routine (if permitted by "can_swp_data") */
    if (bitset) {
      cma[i] = rmdi;
    }
    else {
      cma[i] = inbuf[k];
      k++;
    }
  }

  rc = lencma;

  /*  finish: */

  /* Upon successful completion returns no. of uint CMA-words unpacked */

  if (swp && pcma_restore_packed) {
    swap4bytes_((unsigned int *)bitmap,&lenbitmap);
  }

  return rc; 
}

int
upcma_255_driver(int method,
		 int swp, int can_swp_data,
		 int new_version,
		 const unsigned int packed_data[],
		 int len_packed_data,
		 int msgbytes,
		 double nmdi,
		 double rmdi,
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
    int lenactive = len_packed_data - lenbitmap; /* initially in terms of sizeof(*packed_data) */
    int need_align = (lenactive%sizeof(double) != 0) ? 1 : 0;
    const unsigned int *bitmap = &packed_data[need_align];
    const double *data = (const double *)&packed_data[need_align + lenbitmap];

    lenactive -= need_align; /* substract (possibly) one word accounted for 'ALGN' */
    lenactive /= sizeof(double)/sizeof(*packed_data); /* now in terms of active doubles in data[] */

    rc = upcma_255(swp,
		   rmdi,
		   &cma[1],
		   chunk,
		   bitmap, lenbitmap,
		   data, lenactive);

    if (swp && can_swp_data) swap8bytes_(&cma[1], &chunk);
  }

  if (fp_out) nwrt = fwrite(cma, sizeof(double), lencma, fp_out);

  return rc;
}
