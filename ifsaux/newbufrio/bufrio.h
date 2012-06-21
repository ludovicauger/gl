#ifndef _BUFRIO_H_
#define _BUFRIO_H_

/* Note: Internally all BUFR-data is treated as "unsigned char" or byte data.
         As a consequence, all length etc. information is
	 expressed in no. of bytes rather than no. of words 

   However, the Fortran-interface plays with INTEGER-words both when 
   dealing with data itself or lengths (rounded up) */

#include "iostuff.h"

#ifndef FORTRAN_CALL
#define FORTRAN_CALL
#endif

#define MAXBUFRIO   100

typedef struct iobufr_extra_t {
  int       nummsg;
  int       numsubsets;
  int       numints;
  int       maxmsglen;  /* In bytes */
  int       maxmsglen_ints;
  int       largest_subset;
} IObufr_extra;

typedef struct iobufr_t {
  IOstuff   io;
  /* The following is for read-only file(s) */
  int       jinfolen;
  int      *jinfo;
  IObufr_extra global;
  int       nextmsg;
  int      *msglen;     /* In bytes */
  int      *msgoffset;  /* In bytes */
  int      *msgsubsets;
  IObuf     bufrdata;
  IObufr_extra *per_bin;
} IObufr;

extern IObufr bufrio[]; 

FORTRAN_CALL void 
bufr_open_(integer4       *unit, 
	   const char     *filename,
	   const char     *mode,
	   integer4       *retcode,	 
	   /* Hidden arguments to Fortran-program */
	   int             len_filename,
	   int             len_mode);

FORTRAN_CALL void 
bufr_attach_(integer4       *unit, 
	     const char     *filename,
	     const char     *mode,
	     integer4       *retcode,
	     /* Hidden arguments to Fortran-program */
	     int             len_filename,
	     int             len_mode);

FORTRAN_CALL void 
bufr_detach_(const integer4 *unit, integer4 *retcode);

FORTRAN_CALL void
bufr_read_(const integer4 *unit,
	         integer4  pbuf[],
	   const integer4 *kbufsize,
	   integer4       *nummsg_read,
	   integer4       *retcode);

FORTRAN_CALL void 
bufr_write_(const integer4 *unit,
	    const integer4  pbuf[],
	    const integer4 *kbufsize,
	    integer4       *retcode);

FORTRAN_CALL void 
bufr_info_(const integer4 *unit, 
	   integer4        info[],
	   const integer4 *infolen,
	   integer4       *retcode);

FORTRAN_CALL void 
bufr_msg_info_(const integer4 *unit, 
	       integer4        msglen[],
	       integer4        msgsubsets[],
	       const integer4 *nummsg,
	       integer4       *retcode);

FORTRAN_CALL void 
bufr_close_(const integer4 *unit, integer4 *retcode);

FORTRAN_CALL void 
bufr_debug_(const integer4 *toggle,
	    integer4 *old_value);

FORTRAN_CALL void 
bufr_stat_(const integer4 *ftn_unit,
	   const integer4 *toggle, 
	   integer4 *old_value);

FORTRAN_CALL void
bufr_get_msg_(const integer4 *unit,
	            integer4  pbuf[],
	      const integer4 *kbufsize,
	      integer4       *nummsg_read,
	      integer4       *retcode);

FORTRAN_CALL void
bufr_wrapup_(integer4       *retcode);

extern FORTRAN_CALL void 
bufr_prt_stat_(const integer4 *ftn_unit, const integer4 *bufr_unit, 
	       const integer4 *binno,   const integer4 *numbins,
	       const integer4 *fileno,
	       const char     *str_open_time, const char *str_close_time,
	       const char     *logical_name,  const char *true_name,
	       const char     *pipecmd,       const char *cmd,
	       const integer4 *read_only,
	       const integer4  nummsg[],   const integer4 maxmsglen[], const integer4 bufrlen[],
	       const integer4  numints[], const integer4 numsubsets[], const integer4 maxmsglen_ints[], 
	       const integer4  largest_subset[],
	       const integer4 *filesize, const integer4 *filepos, const integer4 *blksize,
	       const integer4 *bytes,    const integer4 *num_trans,
	       const integer4 *readbuf_len,  const integer4 *readbuf_is_alloc,
	       const integer4 *writebuf_len, const integer4 *writebuf_is_alloc,
	       const integer4 *prealloc, const integer4 *extent,
	       const integer4 *mrfs_flag,
	       const real8    *walltime, const real8 *xfer_speed,
	       const real8    *usercpu,  const real8 *syscpu,
	       /* Hidden arguments to Fortran-program */
	       int len_str_open_time, int len_str_close_time,
	       int len_logical_name,  int len_true_name,
	       int len_pipecmd,       int len_cmd
	       );

FORTRAN_CALL void 
bufr_rewind_(integer4 *unit,
	     integer4 *retcode);

FORTRAN_CALL void 
bufr_bin_file_(const integer4 *unit,
	       char *filename,
	       integer4 *retcode,
	       /* Hidden argument to Fortran-program */
	       int len_filename);

FORTRAN_CALL void
bufr_bin_info_(const integer4 *unit,
	       integer4       *numbins,
	       integer4       *binfactor);

FORTRAN_CALL void 
bufr_on_mrfs_(const integer4 *unit,
	      integer4 *retcode);

extern void 
Bufr_msg_scan_1(IObuf *bufrdata, 
		int   *nummsg, 
		int   *maxmsglen);

extern void
Bufr_msg_scan_2(IObuf    *bufrdata,
		int       nummsg,
		int       msglen[],
		int       msgoffset[],
		int       msgsubsets[]);


extern int 
Bufr_memread(const integer4 *unit, 
	     IObufr         *pbufrio, 
	     integer4        pbuf[], 
	     int             bufsize,
	     integer4       *nummsg_read);

extern int 
Bufr_memread(const integer4 *unit, 
	     IObufr         *pbufrio, 
	     integer4        pbuf[], 
	     int             bufsize,
	     integer4       *nummsg_read);

extern int
Bufr_gather_info(const integer4 *unit, IObufr *pbufrio);

#endif
