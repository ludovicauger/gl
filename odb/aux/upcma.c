#include "pcma.h"

static 
int (*unpack_func_list[])
     (const unsigned int packed_data[], int len_packed_data,
      int msgbytes,
      FILE *fp_out, 
      double cma[], int lencma) = 
{
  NULL,
  upcma_1_driver, /* Method 1 : RMDI packing */
  upcma_2_driver, /* Method 2 : Integer ZERO, RMDI_1 & RMDI_2 packing */
#ifdef METHOD_3_NOT_DISABLED   
  upcma_3_driver, /* Method 3 : Lempel-Ziv-Welch */
#else
  NULL,           /* Method 3 : Lempel-Ziv-Welch; a bug has been discovered */
#endif
  upcma_4_driver, /* Method 4 : Separate genuine double from integers */
  upcma_5_driver, /* Method 5 : Same as 2, but also compresses small numbers [1..255] */
  upcma_6_driver, /* Method 6 : Same as 2, but also compresses small numbers [1..65535] */
  upcma_7_driver, /* Method 7 : Same as 2, but compresses via 3 most frequent numbers (excl. ZERO & RMDI) */
  upcma_8_driver, /* Method 8 : uint zero off packing */
  upcma_9_driver, /* Method 9 : repeated word */
  NULL            /* End of function list */
};


int
upcma_hdr(FILE *fp_in, 
	  unsigned int *hdr, int read_hdr,
	  int *method, int *replen, int *msgbytes)
{
  int rc = 0;

  rc = (fp_in && read_hdr) ? fread(hdr, sizeof(unsigned int), HDRLEN, fp_in) : HDRLEN;

  if (rc != HDRLEN) {
    if (fp_in && feof(fp_in)) rc = 0;
  }
  else {
    if (hdr[0] == PCMA) {
      *method   = hdr[1]/MAXSHIFT;
      *replen   = hdr[1]%MAXSHIFT;
      *msgbytes = hdr[2];
    }
    else {
      perror("upcma_hdr(unrecognized msg)"); /* Remove this later on ... */
      fprintf(stderr,"hdr[0] = %u : Should be = %u (PCMA)\n",hdr[0],PCMA);
      fprintf(stderr,"hdr[1] = %u : Should be = method & report length\n",hdr[1]);
      fprintf(stderr,"hdr[2] = %u : Should be = No. of packed bytes\n",hdr[2]);
      rc = -2; /* Unrecognized message */
    }
  }

  return rc;
}


int 
upcma_data(FILE *fp_in, const unsigned int *hdr, 
	   unsigned int *packed_data, int count)
{
  int rc = 0;

  if (hdr) {
    memcpy(packed_data, hdr, HDRLEN);
  }

  count -= HDRLEN;
  packed_data += HDRLEN;

  rc = fread(packed_data, sizeof(unsigned int), count, fp_in);

  if (rc != count) {
    perror("upcma_data(rc != count)"); /* Remove this later on ... */
    rc = -4; /* Not all data was read */
    if (feof(fp_in)) rc = 0; /* Unexpected EOF */
  }
  else
    rc += HDRLEN;

  return rc;
}



int
upcma(        FILE *fp_in,
              FILE *fp_out,
            double  cma[],
              int   lencma,
     unsigned int  *hdr_in,
              int  *bytes_in,
              int  *bytes_out
      )
{
  int rc = 0;
  static unsigned int hdr[HDRLEN];
  double *ptrcma = cma;
  double *cmabuf = NULL;
  int maxalloc_cma = 0;
  int maxalloc_pcma = 0;
  unsigned int *packed_data = NULL;

  *bytes_in  = 0;
  *bytes_out = 0;

  if (fp_out || lencma > 0) {
    ALLOC(cmabuf, pcma_blocksize);
    maxalloc_cma = pcma_blocksize;

    ALLOC(packed_data, pcma_blocksize);
    maxalloc_pcma = pcma_blocksize;
  }

  while (fp_out || lencma > 0) {
    int method, replen, msgbytes;
    int count;

    rc = upcma_hdr(fp_in, 
		   hdr_in ? hdr_in : hdr, (hdr_in == NULL),
		   &method, &replen, &msgbytes);
    hdr_in = NULL;

    if (rc == HDRLEN) {
      switch (method) {
      case 1:
      case 2:
      case 4:
      case 5:
      case 6:
      case 7:
      case 8:
      case 9:
	if (sizeof(double)/sizeof(unsigned int) != 2) {
	  /* Error : There ain't exactly two uint words per double word */
	  rc = -2;
	  goto finish;
	}
	break;
#ifdef METHOD_3_NOT_DISABLED   
      case 3:
	break;
#endif
      default:
	/* Unpacking not implemented yet for this method */
	fprintf(stderr,"upcma(): Unpacking of method#%d not implemented\n",method);
	rc = -3;
	goto finish;
      } /* switch (method) */

      if (fp_out) {
	if (replen > maxalloc_cma) {
	  REALLOC(cmabuf, replen);
	  maxalloc_cma = replen;
	}
	ptrcma = cmabuf;
      }
      else {
	if (replen > lencma) {
	  /* Error : Not enough space reserved for (external) CMA-array */
	  rc = -5;
	  goto finish;
	}
      }
      
      count  = HDRLEN + RNDUP(msgbytes,b4)/b4; /* Total no. of packed uint words in msg */

      if (count > maxalloc_pcma) {
	REALLOC(packed_data, count);
	maxalloc_pcma = count;
      } 

      rc = upcma_data(fp_in, NULL, packed_data, count);
      if (rc != count) goto finish;
      
      rc = unpack_func_list[method](&packed_data[HDRLEN],
				    count-HDRLEN,         /* excluding header */
				    msgbytes,
				    fp_out, 
				    ptrcma, replen);

      if (rc != replen) {
	fprintf(stderr,"upcma(): rc=%d, replen=%d\n", rc, replen);
	goto finish;
      }

      if (!fp_out) {
	ptrcma += replen;
	lencma -= replen;
      }

      *bytes_in  += count * b4;
      *bytes_out += replen * sizeof(double);
    }
    else {
      if (feof(fp_in))
	rc = 0;  /* EOF => no error */
      else
	rc = -6; /* Error */
      goto finish;
    }
  } /* while (fp_out || lencma > 0) */

 finish:
  FREE(packed_data);
  FREE(cmabuf);

  return rc;
}


void
upcmaTOcma(const unsigned int  packed_hdr[],
           const unsigned int  packed_stream[],
                       double  cma[],
                    const int *lencma,
                          int *retcode)
{
  int rc = 0;
  
  const unsigned int *hdr  = &packed_hdr[0];
  const unsigned int *data = &packed_stream[0];
  int method, replen, msgbytes;

  rc = upcma_hdr(NULL, (unsigned int *)hdr, 0,
		 &method, &replen, &msgbytes);

  if (rc != HDRLEN) {
    /* Error : Possibly not a packed CMA-report at all */
    rc = -1;
  }
  else if (replen > *lencma) {
    /* Error : Not enough room reserved for unpacked data in cma[] -array */
    rc = -2;
  }
  else {
    int jlen, j;
    int count   = HDRLEN + RNDUP(msgbytes,b4)/b4; /* Total no. of packed uint words in msg */
    int hdrlen  = HDRLEN;
    int datalen = count - hdrlen;

    if (   method == 1
	|| method == 2
#ifdef METHOD_3_NOT_DISABLED  
	|| method == 3
#endif 
	|| method == 4
	|| method == 5
	|| method == 6
	|| method == 7
	|| method == 8
	|| method == 9
	) {
      rc = unpack_func_list[method](data,
				    datalen,
				    msgbytes,
				    NULL,
				    cma, replen);
      if (rc != replen) {
	/* Error: Unable to decode exactly the replen no. of CMA-words */
	rc = -3;
      }
    }
    else {
      /* Error: Invalid packing method; or at least no unpacking available */
      rc = -4;
    }
  }

  *retcode = rc;
}


/*============= Intended for Fortran-access, but rather general ===============*/

void 
upcma_info_(const unsigned int  packed_hdr[],
	                   int  info[],
	             const int *infolen,
	                   int *retcode)
     /* Intended for Fortran-access, but rather general 
	NOTE: Data assumed to be in packed_stream and thus
	      no I/O is performed to get it there */
{
#define INFOLEN 5
  int rc = 0;
  const unsigned int *hdr  = &packed_hdr[0];
  int method, replen, msgbytes;

  rc = upcma_hdr(NULL, (unsigned int *)hdr, 0,
		 &method, &replen, &msgbytes);

  if (rc != HDRLEN) {
    /* Error : Possibly not a packed CMA at all */
    rc = -1;
  }
  else {
    int jlen, j;
    int Info[INFOLEN];
    int count   = HDRLEN + RNDUP(msgbytes,b4)/b4; /* Total no. of packed uint words in msg */
    int hdrlen  = HDRLEN;
    int datalen = count - hdrlen;
    
    Info[1-1] = replen;   /* CMA report length (when unpacked) */
    Info[2-1] = method;   /* Packing method */
    Info[3-1] = hdrlen;   /* Length of packed header, in unsigned ints */
    Info[4-1] = datalen;  /* Length of packed data (after hdr), in unsigned ints */
    Info[5-1] = msgbytes; /* Exact no. of bytes packed in data part (i.e. msgbytes <= 4*datalen) */
    
    jlen = MIN(*infolen, INFOLEN);
    jlen = MAX(0, jlen);
    for (j=0; j<jlen; j++) {
      info[j] = Info[j];
    }

    rc = jlen;
  }

  *retcode = rc;
#undef INFOLEN
}


void
pcma2cma_(const unsigned int  packed_data[],
	           const int *packed_len,
                      double  cma[],
                   const int *lencma,
                         int *packed_count,
                         int *retcode)
{
  int rc = 0;
  int pklen = *packed_len;
  int cmalen = *lencma;
  const unsigned int *pdata = packed_data;
  double *ptr_cma = cma;

  *packed_count = 0;
  *retcode = 0;

  while (rc >= 0 && pklen > HDRLEN && cmalen > 0) {
    const unsigned int *hdr  = pdata;
    const unsigned int *data = pdata + HDRLEN;
    int method, replen, msgbytes;

    rc = upcma_hdr(NULL, (unsigned int *)hdr, 0,
		   &method, &replen, &msgbytes);

    /* printf("method=%d, replen=%d, msgbytes=%d\n",method, replen, msgbytes); */

    if (rc != HDRLEN) {
      /* Error : Possibly not a packed CMA-report at all */
      rc = -1;
    }
    else if (replen > cmalen) {
      /* NOT an error: Not enough room left for unpacked data in cma[] -array */
      break;
    }
    else {
      int jlen, j;
      int count   = HDRLEN + RNDUP(msgbytes,b4)/b4; /* Total no. of packed uint words in msg */
      int hdrlen  = HDRLEN;
      int datalen = count - hdrlen;
      
      if (   method == 1
	  || method == 2
#ifdef METHOD_3_NOT_DISABLED  
	  || method == 3
#endif 
	  || method == 4
	  || method == 5
	  || method == 6
	  || method == 7
	  || method == 8
	  || method == 9
	  ) {
	rc = unpack_func_list[method](data,
				      datalen,
				      msgbytes,
				      NULL,
				      ptr_cma, replen);

	/* printf("rc=%d, count=%d, datalen=%d\n",rc, count, datalen); */

	if (rc != replen) {
	  /* Error: Unable to decode exactly the replen no. of CMA-words */
	  rc = -3;
	}
      }
      else {
	/* Error: Invalid packing method; or at least no unpacking available */
	rc = -4;
      }

      pklen  -= count;
      cmalen -= replen;
      *packed_count += count;
      *retcode += replen;
      pdata  += count;
      ptr_cma += replen;
    } /* else */

  } /* while (pklen >= HDRLEN && cmalen >= 1) */


  if (rc < 0) *retcode = rc;
}

