#include "odb.h"

PUBLIC void 
codb_mask_control_word_(uint vec[],
			const int *inc,
			const int *k1, /* Note : C-indexing */
			const int *k2, /* Note : C-indexing */
			const int *doffset,
			const int poolno[])
{
  int k;
  int Inc = *inc;
  int K1 = *k1;
  int K2 = *k2;
  int Doffset = *doffset;

  K1 *= Inc;
  K2 *= Inc;
  Doffset *= Inc;

  if (Inc == 2) {
    int kk = 0;
    for (k=K1; k<K2; k+=2) {
      if (poolno[kk] < 0) {
	/* System dependent */
#ifdef LITTLE
	vec[Doffset + k + 1] = MASK_31;
	vec[Doffset + k    ] = MASK_32;
#else
	vec[Doffset + k    ] = MASK_31;
	vec[Doffset + k + 1] = MASK_32;
#endif
      }
      kk++;
    }
  }
  else if (Inc == 1) {
    int kk = 0;
    for (k=K1; k<K2; k++) {
      if (poolno[kk] < 0) {
	vec[Doffset + k] = MASK_31;
      }
      kk++;
    }
  }
}


PUBLIC void 
codb_put_control_word_(uint vec[],
		       const int *inc,
		       const int *k1, /* Note : C-indexing */
		       const int *k2, /* Note : C-indexing */
		       const int *doffset,
		       const int *poolno,
		       const int *scalef,
		       const int *noffset)
{
  int k;
  int Inc = *inc;
  int K1 = *k1;
  int K2 = *k2;
  int Doffset = *doffset;
  int Poolno = *poolno;
  int Scalef = *scalef;
  int Noffset = *noffset;

  K1 *= Inc;
  K2 *= Inc;
  Doffset *= Inc;

  if (Inc == 2) {
    int kk = 0;
    for (k=K1; k<K2; k+=2) {
      /* System dependent */
#ifdef LITTLE
      vec[Doffset + k + 1] = Scalef * Poolno + kk + Noffset;
      vec[Doffset + k    ] = 0;
#else
      vec[Doffset + k    ] = Scalef * Poolno + kk + Noffset;
      vec[Doffset + k + 1] = 0;
#endif
      kk++;
    }
  }
  else if (Inc == 1) {
    int kk = 0;
    for (k=K1; k<K2; k++) {
      vec[Doffset + k] = Scalef * Poolno + kk + Noffset;
      kk++;
    }
  }
}


PUBLIC void 
codb_get_control_word_(const uint vec[],
		       const int *inc,
		       const int *k1, /* Note : C-indexing */
		       const int *k2, /* Note : C-indexing */
		       const int *doffset,
		       uint ctrlw[])
{
  int k, kk;
  int Inc = *inc;
  int K1 = *k1;
  int K2 = *k2;
  int Doffset = *doffset;

  K1 *= Inc;
  K2 *= Inc;
  Doffset *= Inc;

  kk = 0;
  if (Inc == 2) {
    for (k=K1; k<K2; k+=2) {
      /* System dependent */
#ifdef LITTLE
      ctrlw[kk++] = vec[Doffset + k + 1];
#else
      ctrlw[kk++] = vec[Doffset + k];
#endif
    }
  }
  else if (Inc == 1) {
    for (k=K1; k<K2; k++) {
      ctrlw[kk++] = vec[Doffset + k];
    }
  }
}


PUBLIC void
codb_get_pool_count_(uint vec[],
		     const int *inc,
		     const int *k1,
		     const int *k2,
		     const int *doffset,
		     const int *npools,
		     const int poolno[],
		     const int *scalef,
		     int *retcode)
{
  int k, jp, count;
  int Inc = *inc;
  int K1 = *k1;
  int K2 = *k2;
  int Doffset = *doffset;
  int Npools = *npools;
  int Scalef = *scalef;

  K1 *= Inc;
  K2 *= Inc;
  Doffset *= *doffset;

  count = 0;
  if (Inc == 2) {
    for (jp=0; jp<Npools; jp++) {
      for (k=K1; k<K2; k+=2) {
	/* System dependent */
#ifdef LITTLE
	int this_poolno = ((int)vec[Doffset + k + 1])/Scalef;
#else
	int this_poolno = ((int)vec[Doffset + k    ])/Scalef;
#endif
	if (this_poolno == poolno[jp]) {
	  /* Count those which belong to this pool */
	  count++;
	}
      } /* for (k=K1; k<K2; k+=2) */
    } /* for (jp=0; jp<Npools; jp++) */
  }
  else if (Inc == 1) {
    for (jp=0; jp<Npools; jp++) {
      for (k=K1; k<K2; k++) {
	int this_poolno = ((int)vec[Doffset + k])/Scalef;
	if (this_poolno == poolno[jp]) {
	  /* Count those which belong to this pool */
	  count++;
	}
      } /* for (k=K1; k<K2; k++) */
    } /* for (jp=0; jp<Npools; jp++) */
  }

  *retcode = count;
}


PUBLIC void
codb_get_poolnos_(uint vec[],
		  const int *inc,
		  const int *k1,
		  const int *k2,
		  const int *doffset,
		  const int *scalef,
		  int poolno_out[])
{
  int k, jp;
  int Inc = *inc;
  int K1 = *k1;
  int K2 = *k2;
  int Doffset = *doffset;
  int Scalef = *scalef;

  K1 *= Inc;
  K2 *= Inc;
  Doffset *= *doffset;

  jp = 0;
  if (Inc == 2) {
    for (k=K1; k<K2; k+=2) {
      /* System dependent */
#ifdef LITTLE
      int this_poolno = ((int)vec[Doffset+k+1])/Scalef;
#else
      int this_poolno = ((int)vec[Doffset+k  ])/Scalef;
#endif
      poolno_out[jp++] = this_poolno;
    }
  }
  else if (Inc == 1) {
    for (k=K1; k<K2; k++) {
      int this_poolno = ((int)vec[Doffset+k])/Scalef;
      poolno_out[jp++] = this_poolno;
    }
  }
}


PUBLIC void
ODB_Update_Hashmaxmin(int n, const uint h[])
{
  extern int ODB_hashmin, ODB_hashmax;
  uint tmin = ODB_hashmin;
  uint tmax = ODB_hashmax;
  int i;
  for (i=0; i<n; i++) {
    if (tmin > h[i]) tmin = h[i];
    if (tmax < h[i]) tmax = h[i];
  }
  ODB_hashmin = tmin;
  ODB_hashmax = tmax;
}

PUBLIC void
codb_vechash_(int *nval,
	      int *nlda,      /* the leading dimension of u ; >= Nval */
	      int *nelem, 
	      const uint u[], /* actual size : Nlda x  Nelem */
	            uint h[])
{ 
  int i, j, k; 
  int Nval = *nval;
  int Nlda = *nlda;
  int Nelem = *nelem;
  uint Hashsize = ODB_Hashsize();

  if (Nelem <= 0) return;

  for (i=0; i<Nelem; i++) h[i] = 0;

  for (j=0; j<Nval; j++) {
    k = j;
    for (i=0; i<Nelem; i++) {
      h[i] = HASHFUNC(h[i], u[k], Hashsize);
      k += Nlda;
    }
  }

  for (i=0; i<Nelem; i++) h[i] %= Hashsize;

  ODB_Update_Hashmaxmin(Nelem, h);
}

PUBLIC boolean
ODB_uint_equal(const uint u1[], const uint u2[], int n)
{
  int j;
#ifdef VPP
  /* Vectorized */
  int cnt=0;
  for (j=0; j<n; j++) if (u1[j] != u2[j]) cnt++;
  return (cnt == 0) ? 1 : 0;
#else
  for (j=0; j<n; j++) if (u1[j] != u2[j]) return 0;
  return 1;
#endif
}


PUBLIC boolean
ODB_str_equal(const uchar u1[], const uchar u2[], int n)
{
  int j;
  /* Will not vectorize; character (1-byte) data type */
  for (j=0; j<n; j++) if (u1[j] != u2[j]) return 0;
  return 1;
}

/* Generic packing stuff */

#include "pcma_extern.h"

#define DECL_Type2DBL(visibility, func, type) \
visibility void func(double to[], const type from[], int n) \
{ int j; for (j=0; j<n; j++) to[j] = from[j]; }

#define DECL_DBL2Type(visibility, func, type) \
visibility void func(type to[], const double from[], int n) \
{ int j; for (j=0; j<n; j++) to[j] = from[j]; }

DECL_Type2DBL(PUBLIC, ODB_dbl2dbl, double)
DECL_Type2DBL(PUBLIC, ODB_uint2dbl, uint)
DECL_Type2DBL(PUBLIC, ODB_float2dbl, float)

DECL_Type2DBL(PRIVATE, dbl2dbl, double)

DECL_Type2DBL(PRIVATE, int2dbl, int)
DECL_DBL2Type(PRIVATE, dbl2int, int)

DECL_Type2DBL(PRIVATE, uint2dbl, uint)
DECL_DBL2Type(PRIVATE, dbl2uint, uint)

void
ODB_get_packing_consts(uint *magic, uint *hdrlen, uint *maxshift)
{
  if (magic)    *magic  = PCMA;
  if (hdrlen)   *hdrlen = HDRLEN;
  if (maxshift) *maxshift = MAXSHIFT;
}


double *
ODB_unpack_DBL(const uint pd[],
               const int  pdlen,
                     int *dlen,
	             int *method_used)
{
  int rc = 0;
  const uint *hdr  = pd;
  double *cma = NULL;
  double *d = NULL;
  int method = 0;
  int lenbytes = 0;
  int lencma = 0;
  int count = 0;
  int totalpkwords = 0;
  const int b4 = sizeof(*hdr);

  *dlen = 0;

  rc = upcma_hdr(NULL, 
		 (unsigned int *)hdr, 0, 
		 &method, &lencma, &lenbytes);

  *method_used = method;

  totalpkwords = HDRLEN + RNDUP(lenbytes,b4)/b4;

  /*
  fprintf(stderr,
	  "ODB_unpack_DBL(HDRLEN=%d; rc=%d): method=%d, lencma=%d, lenbytes=%d, pdlen=%d, totalpkwords=%d\n",
	  HDRLEN, rc, method, lencma, lenbytes, pdlen, totalpkwords);
	  */

  if (rc != HDRLEN) {
    rc = -1; /* Error */
    goto finish;
  }

  if (totalpkwords != pdlen) {
    rc = -2; /* Error */
    goto finish;
  }

  ALLOC(cma, lencma);

  pcma2cma_(pd, &pdlen, cma, &lencma, &count, &rc);
  if (rc != lencma) {
    rc = -3; /* Error */
    goto finish;
  }

  if (count != pdlen) {
    rc = -4; /* Error */
    goto finish;
  }

  *dlen = lencma - 1;
  ALLOC(d, *dlen);
  
  dbl2dbl(d, &cma[1], *dlen);

 finish:
  FREE(cma);
  if (rc < 0) FREE(d);

  *dlen = (rc < 0) ? rc : *dlen;
  return d;
}


uint *
ODB_pack_DBL(const double d[],
               const int  dlen,
                     int *method,
                     int *pdlen)
{
  int rc = 0;
  Packbuf pbuf;
  int bytes_in, bytes_out;
  int Method = *method;
  double *cma = NULL;
  int lencma = dlen + 1;

  if (dlen == 0) { 
    /* Empty column */
    uint *oneword;
    ALLOC(oneword, 1);
    *pdlen = 0;
    return oneword;
  }

  ALLOC(cma, lencma);
  cma[0] = lencma;
  dbl2dbl(&cma[1], d, dlen);

  pbuf.counter = 0;
  pbuf.maxalloc = 0;
  pbuf.len = 0;
  pbuf.p = NULL;
  pbuf.allocatable = 1;

  /*
  fprintf(stderr,
	  "ODB_pack_DBL(method=%d, dlen=%d, lencma=%d, addr=0x%x)\n",
	  Method, dlen, lencma, cma);
	  */

  rc = pcma(NULL, NULL, Method, cma, lencma, &pbuf,
	    &bytes_in, &bytes_out);

  if (rc < 0) FREE(pbuf.p);

  *pdlen = (rc < 0) ? rc : pbuf.len;

  /*
  fprintf(stderr,
	  "ODB_pack_DBL(rc=%d): method=%d, lencma=%d, bytes_in=%d, bytes_out=%d, *pdlen=%d, p=0x%x\n",
	  rc, method, lencma, bytes_in, bytes_out, *pdlen, pbuf.p);
	  */

  FREE(cma);

  if (rc == 0) {
    /* Extract true method from the packed stream */

    const uint *hdr = pbuf.p;
    int lenbytes;

    /*
    fprintf(stderr,"ODB_pack_DBL(rc=%d, lencma=%d): method in = %d ... ",rc,lencma,*method);
    */

    (void) upcma_hdr(NULL, 
		     (unsigned int *)hdr, 0, 
		     method, &lencma, &lenbytes);

    /*
    fprintf(stderr,"out = %d : lencma = %d, lenbytes = %d\n",*method,lencma,lenbytes);
    */
  }

  return pbuf.p;
}


int *
ODB_unpack_INT(const uint pd[],
               const int  pdlen,
                     int *dlen,
	             int *method_used)
{
  double *tmp = ODB_unpack_DBL(pd, pdlen, dlen, method_used);
  int *p = NULL;
  int len = *dlen;

  ALLOC(p, len);
  dbl2int(p, tmp, len);

  FREE(tmp);

  return p;
}


uint *
ODB_pack_INT(const int  d[],
	     const int  dlen,
                   int *method,
                   int *pdlen)
{
  uint *p;

  if (dlen == 0) { 
    /* Empty column */
    ALLOC(p, 1);
    *pdlen = 0;
  }
  else {
    double *tmp = NULL;
    
    ALLOC(tmp, dlen);
    int2dbl(tmp, d, dlen);
    
    p = ODB_pack_DBL(tmp, dlen, method, pdlen);
    
    FREE(tmp);
  }

  return p;
}


uint *
ODB_unpack_UINT(const uint pd[],
                const int  pdlen,
                      int *dlen,
	              int *method_used)
{
  double *tmp = ODB_unpack_DBL(pd, pdlen, dlen, method_used);
  uint *p = NULL;
  int len = *dlen;

  ALLOC(p, len);
  dbl2uint(p, tmp, len);

  FREE(tmp);

  return p;
}


uint *
ODB_pack_UINT(const uint d[],
	      const int  dlen,
                    int *method,
                    int *pdlen)
{
  double *tmp = NULL;
  uint *p;

  ALLOC(tmp, dlen);
  uint2dbl(tmp, d, dlen);

  p = ODB_pack_DBL(tmp, dlen, method, pdlen);

  FREE(tmp);

  return p;
}
