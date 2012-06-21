
/* === CMA-packing method#9 === */

#include "pcma.h"

#ifdef VPP
#pragma global noalias
#endif

static int
pcma_9_similar(const double  cma[],    /* double CMA[] */
	                int  lencma    /* length of the double CMA[] */
	       )
{
  int rc = 0;
  int i;
  double refval = cma[0];
  int count = 1;

  for (i=1; i<lencma; i++) {
    if (cma[i] == refval) count++;
  }

  rc = (count == lencma);

  return rc;
}
	       

int
pcma_9_driver(        FILE *fp_out,
	      const double  cma[],
                       int  lencma,
	           Packbuf *pbuf)
{
  int rc = 0;
  int count, nw, nwrt, chunk, replen;
  int total_count;
  double refval;
  int lenactive = 2;
  int dbl_align = 1;
  unsigned int *packed_data = NULL;
  int similar = 0;

  nwrt = 0;

  replen = lencma;
  chunk  = replen-1; /* Report w/o length information */

  if (replen >= 1) {
    similar = (replen == 1) ? 1 : pcma_9_similar(&cma[1], chunk);
  }

  if (!similar) {
    /* Switch to a more effective packing */
    return pcma_2_driver(fp_out, cma, lencma, pbuf);
  }

  /* Otherwise replication is okay! */

  refval = (replen == 1) ? 0 : cma[1];

  count = HDRLEN; /* 'PCMA' + method & no_of_unpacked_words + no_of_packed_bytes */
  count += (dbl_align + lenactive);

  packed_data = pcma_alloc(pbuf, count);

  packed_data[0] = PCMA;
  packed_data[1] = 9 * MAXSHIFT + replen;
  packed_data[2] = (dbl_align + lenactive) * sizeof(*packed_data);
  packed_data[HDRLEN] = ALGN;
  memcpy(&packed_data[HDRLEN+1], &refval, sizeof(refval));

  if (fp_out) nwrt = fwrite(packed_data, sizeof(*packed_data), count, fp_out);

  total_count = count;

  rc = total_count *  sizeof(*packed_data);

 finish:
  if (!pbuf) FREE(packed_data);

  return rc;
}

/* ======================================================================================== */

/* upcma_9: perform the actual packing of a buffer */

static int 
upcma_9(double  cma[],     /* output :  double CMA[] */
	   int  lencma,    /* length of the double CMA[] */
	double  refval
	)
{
  int rc = 0;
  int i;

  for (i=0; i<lencma; i++) {
    cma[i] = refval;
  }

  rc = lencma;

 finish:

  /* Upon successful completion returns no. of uint CMA-words unpacked */

  return rc; 
}

int
upcma_9_driver(const unsigned int packed_data[],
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
    int dbl_align = 1;
    int lenactive = len_packed_data - dbl_align;
    const double *data = (const double *)&packed_data[dbl_align];
    double refval = *data;

    rc += upcma_9(&cma[1],
		  chunk,
		  refval);
  }

  if (fp_out) nwrt = fwrite(cma, sizeof(double), lencma, fp_out);

  return rc;
}
