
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
pcma_9_driver(int method, /* ignored */
	      FILE *fp_out,
	      const double  cma[],
                       int  lencma,
	      double nmdi,
	      double rmdi,
	           Packbuf *pbuf)
{
  int rc = 0;
  int count, nw, nwrt, chunk, replen;
  int total_count;
  double refval;
  int lenactive = 2;
  int dbl_align = 0;
  unsigned int *packed_data = NULL;
  int similar = 0;
  int hdrlen = PCMA_HDRLEN;

  nwrt = 0;

  replen = lencma;
  chunk  = replen-1; /* Report w/o length information */

  if (replen >= 1) {
    similar = (replen == 1) ? 1 : pcma_9_similar(&cma[1], chunk);
  }

  if (!similar) {
    /* Switch to a more effective packing */
#ifdef VPP
    rc = pcma_2_driver(2, fp_out, cma, lencma, nmdi, rmdi, pbuf);
#else
    /* Use packing#3 from 28-Feb-2003 onwards on non-VPPs/vector machines. By SS. */
    rc = pcma_3_driver(3, fp_out, cma, lencma, nmdi, rmdi, pbuf);
#endif
    return rc;
  }

  /* Otherwise replication is okay! */

  refval = (replen == 1) ? 0 : cma[1];

  count = hdrlen; /* 'PCMA' + method & 3 zero bytes + no_of_packed_bytes + no_of_unpacked  + 2 x double MDIs */
  count += (dbl_align + lenactive);

  packed_data = pcma_alloc(pbuf, count);

  packed_data[0] = PCMA;
  packed_data[1] = 9 * MAXSHIFT + 0; /* zero no_of_unpacked means that 4th word, packed_data[3] contains
					report length; ==> no_of_unpacked can now be over 16megawords */
  packed_data[2] = (dbl_align + lenactive) * sizeof(*packed_data);
  packed_data[3] = replen;
  memcpy(&packed_data[4],&nmdi,sizeof(nmdi));
  memcpy(&packed_data[6],&rmdi,sizeof(rmdi));

  if (!dbl_align) {
    memcpy(&packed_data[hdrlen], &refval, sizeof(refval));
  }
  else {
    packed_data[hdrlen] = ALGN;
    memcpy(&packed_data[hdrlen+1], &refval, sizeof(refval));
  }

  if (fp_out) nwrt = fwrite(packed_data, sizeof(*packed_data), count, fp_out);

  total_count = count;

  rc = total_count *  sizeof(*packed_data);

 finish:
  if (!pbuf) FREE(packed_data);

  return rc;
}

/* ======================================================================================== */

/* upcma_9: perform the actual unpacking of a buffer */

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
upcma_9_driver(int method,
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
    int dbl_align = new_version ? 0 : 1;
    int lenactive = len_packed_data - dbl_align;
    const double *data = (const double *)&packed_data[dbl_align];
    double refval = *data;
    const int one = 1;

    if (swp && can_swp_data) swap8bytes_(&refval, &one);

    rc += upcma_9(&cma[1],
		  chunk,
		  refval);
  }

  if (fp_out) nwrt = fwrite(cma, sizeof(double), lencma, fp_out);

  return rc;
}
