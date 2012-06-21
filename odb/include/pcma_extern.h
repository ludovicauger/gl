#ifndef _PCMA_EXTERN_H_
#define _PCMA_EXTERN_H_

/* pcma_extern.h */

#define MAXSHIFT 16777216U
#define HDRLEN 3

#define PCMA   1346587969U   /* 'PCMA' */
#define ALGN   1095518030U   /* 'ALGN' */

#define AMCP   1095582544U   /* 'AMCP' alias 'PCMA' in little vs. big-endian detection */
#define NGLA   1313295425U   /* 'NGLA' alias 'ALGN' */

extern int pcma_blocksize;
extern int pcma_verbose;

typedef struct {
  int counter;
  int maxalloc;
  int len;
  unsigned int *p;
  unsigned char allocatable;
} Packbuf;

/* Error exit */

extern int
pcma_error(const char *where,
           int how_much,
           const char *what,
           const char *srcfile,
           int srcline,
           int perform_abort);

/* CMA-packing */

extern int
pcma(        FILE *fp_in,
             FILE *fp_out,
              int  method,
     const double  cma[],
              int  lencma,
          Packbuf *pbuf,
              int *bytes_in,
              int *bytes_out);


/* CMA-unpacking */

extern int
upcma(        FILE *fp_in,
              FILE *fp_out,
            double  cma[],
               int  lencma,
      unsigned int *hdr_in,
               int *bytes_in,
               int *bytes_out);

extern int
upcma_hdr(FILE *fp_in, 
          unsigned int *hdr_in, int read_hdr,
          int *method, int *replen, int *msgbytes);

extern int 
upcma_data(FILE *fp_in, const unsigned int *hdr,
           unsigned int *packed_data, int count);

void
upcmaTOcma(const unsigned int  packed_hdr[],
           const unsigned int  packed_stream[],
                       double  cma[],
                    const int *lencma,
                          int *retcode);

/* Fortran callable routines */

#ifndef FORTRAN_CALL
#define FORTRAN_CALL
#endif

FORTRAN_CALL void 
upcma_info_(const unsigned int  packed_hdr[],
                           int  info[],
                     const int *infolen,
                           int *retcode);

FORTRAN_CALL void
pcma2cma_(const unsigned int  packed_data[],
                   const int *packed_len,
                      double  cma[],
                   const int *lencma,
                         int *packed_count,
                         int *retcode);

FORTRAN_CALL void
cma2pcma_(         int *method,
          const double  cma[],
	           int *lencma,
	  unsigned int  packed_stream[],
	           int *lenpacked_stream,
                   int *bytes_in,
                   int *bytes_out,
	           int *retcode);

#endif
