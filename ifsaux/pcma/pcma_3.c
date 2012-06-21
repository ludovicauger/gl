
/* === CMA-packing method#3 === */

#include "lzw.h" /* ECMWF-utility */

#include "pcma.h"

int
pcma_3_driver(        FILE *fp_out,
	      const double  cma[],
	               int  lencma,
	           Packbuf *pbuf)
{
  int rc = 0;
  int count, nbytes, nwrt, chunk, replen;
  int total_count = 0;
  int lenactive;
  unsigned int *packed_data = NULL;

  nwrt = 0;

  replen = lencma;
  chunk = replen - 1; /* Report w/o length information */

  lenactive = chunk;         /* Active packed uint(s); a first guess */

  do {
    count  = HDRLEN;             /* 'PCMA' + method & no_of_unpacked_words + no_of_packed_bytes */
    count += lenactive;          /* No. of uint words reserved for packed buffer */
    
    REALLOC(packed_data, count);
      
    packed_data[0] = PCMA;
    packed_data[1] = 3 * MAXSHIFT + replen;

    if (replen > 1) {
      pcma_zero_uint(&packed_data[HDRLEN], lenactive);
      nbytes = lzw_pack((unsigned char *)&cma[1],              chunk * sizeof(double),
			(unsigned char *)&packed_data[HDRLEN], lenactive * sizeof(*packed_data));
    }
    else {
      nbytes = 0;
    }

    /* If didn't fit, then adjust length "lenactive" */
    if (nbytes < 0) {
      int nb = -nbytes;
      lenactive = RNDUP(nb,b4)/b4;
    }

  } while (nbytes < 0);

  count          = HDRLEN + RNDUP(nbytes,b4)/b4;    /* Actual count of uint words */
  packed_data[2] = nbytes; /* True no. of bytes packed */

  if (fp_out) nwrt = fwrite(packed_data, sizeof(*packed_data), count, fp_out);

  if (pbuf) {
    unsigned int *tmp = pcma_alloc(pbuf, count);
    pcma_copy_uint(tmp, packed_data, count);
  }

#ifdef BUG_DEBUG
  {
    static int cnt=0;
    cnt++;
    if (cnt>=1520 && cnt<=1530) {
      fprintf(stderr,"lzw_pack(%d): chunk=%d, replen=%d, nbytes=%d, count=%d\n",
	      cnt, chunk, replen, nbytes, count);
    }
    if (cnt == 1527) {
      FILE *f = fopen("/tmp/mps/report_1527.cma","w");
      fwrite(&cma[1], sizeof(double), chunk, f);
      fclose(f);
    }
  }
#endif

  total_count += count;

  rc = total_count *  sizeof(*packed_data);

 finish:
  FREE(packed_data);

  return rc;
}


/* ======================================================================================== */

int
upcma_3_driver(const unsigned int packed_data[],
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

    rc = lzw_unpack((unsigned char *)packed_data, msgbytes,
		    (unsigned char *)&cma[1], chunk * sizeof(double));

    if (rc != chunk * sizeof(double)) {
      /* Error : Not all data was unpacked */
      return rc;
    }

    rc /= sizeof(double);
    rc++; /* To account the replen itself ... */
  }

  if (fp_out) nwrt = fwrite(cma, sizeof(double), lencma, fp_out);

  return rc;
}


