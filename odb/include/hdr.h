#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <sys/types.h>
#include <sys/stat.h>

#define MR2D 1297232452U /* 'MR2D' */

#define MEGABYTE 1048576
static int MBOX_DIV = 4;

static int lock_id  = 0;
static int lock_vb  = 1;
static int lock_err = 2;

#ifdef MAINPROG
int nproc  = 1;
int myproc = 1;
int mailbox_size = (4 * MEGABYTE)/4;
int readsize = 4 * MEGABYTE;
int writesize = 4 * MEGABYTE;
int prealloc = 8 * MEGABYTE;
int vnproc = 1;
int extent = 0;
int lockstep = 0;
int verbose = 0;
int nrrpes = 1;
int *myrrpe = NULL;
#else
extern int nproc;
extern int myproc;
extern int mailbox_size;
extern int readsize;
extern int writesize;
extern int prealloc;
extern int extent;
extern int vnproc;
extern int lockstep;
extern int verbose;
extern int nrrpes;
extern int *myrrpe;
#endif

#define PHYSPROC(pe)   (((pe)-1)%nproc + 1)

#define ALLOC(x,size)   x = valloc(sizeof(*x) * MAX(1,(size)))
#define FREE(x)         if (x) { free(x);  x = NULL; }
#define STRDUP(s)       strdup(s)

#define RNDUP(i,n) (( ( (i) + (n) - 1 ) / (n) ) * (n))

#define FREEIOBUF(x) if ((x)->p) { free((x)->p); (x)->p = NULL; } (x)->len = 0

#define MIN(a,b) ( ((a) < (b)) ? (a) : (b) )
#define MAX(a,b) ( ((a) > (b)) ? (a) : (b) )

#define SETBUF(fp, x) \
        ALLOC((x)->p, (x)->len); \
        if ((x)->p) setvbuf(fp, (char *)(x)->p, _IOFBF, (x)->len); \
        else (x)->len = 0



typedef struct iobuf_t {
  int            len;
  unsigned char *p;
} IObuf;

#define MPEI_ABORT    cmpl_abort_
#define MPE_INIT      cmpl_init_
#define MPE_NPROC     cmpl_nproc_
#define MPE_MYRANK    cmpl_myrank_
#define MPE_BARRIER   cmpl_barrier_
#define MPE_SEND      cmpl_send_
#define MPE_RECV      cmpl_recv_
#define MPE_BROADCAST cmpl_broadcast_
#define MPE_LOCK       mpe_lock_
#define MPE_UNLOCK     mpe_unlock_
#define MPE_END       cmpl_end_


#define SEND(msg, msglen, msgtype, to) \
{ \
    MPE_SEND(msg, &msglen, &msgtype, &to, &tag, \
	     &comm, &sync, &block, \
	     &rc); \
}

#define RECV(msg, msglen, msgtype, from)  \
{ \
    MPE_RECV(msg, &msglen, &msgtype, &from, &tag, \
	     &comm, &sync, &block, \
	     &recv_len, &recv_from, &recv_tag, \
	     &rc); \
}

#define BCAST(msg, msglen, msgtype, root) \
{ \
    MPE_BROADCAST(msg, &msglen, &msgtype, &root, &tag, \
                &comm, &sync, &block, \
                &rc); \
}


#define ABEND(f) \
 { MPE_LOCK(&lock_err, &retlock); \
   perror(f); \
   MPE_UNLOCK(&lock_err, &retlock); \
   MPEI_ABORT(f, strlen(f)); }\

#define CHECK_ERROR(f,n) if (rc != (n)) { ABEND(f); }

#define FORTRAN_CALL

extern FORTRAN_CALL void MPEI_ABORT(const char *s, int slen);

extern FORTRAN_CALL void MPE_INIT(const int *debug, int *rc);

extern FORTRAN_CALL int MPE_NPROC(void);

extern FORTRAN_CALL int MPE_MYRANK(void);

extern FORTRAN_CALL void MPE_BARRIER(int *rc);

extern FORTRAN_CALL void MPE_SEND(const void *kbuf,
                                  const int *kcount,
                                  const int *ktype,
                                  const int *kdest,
                                  const int *ktag,
                                  const int *kcomm,
                                  const int *ksync,
                                  const int *kblock,
                                        int *rc);

extern FORTRAN_CALL void MPE_RECV(void *kbuf,
                                  const int *kcount,
                                  const int *ktype,
                                  const int *ksource,
                                  const int *ktag,
                                  const int *kcomm,
                                  const int *ksync,
                                  const int *kblock,
                                        int *krcount,
                                        int *krfrom,
                                        int *krtag,
                                        int *rc);

extern FORTRAN_CALL void MPE_BROADCAST(void *kbuf,
				       const int *kcount,
				       const int *ktype,
				       const int *kroot,
				       const int *ktag,
				       const int *kcomm,
				       const int *ksync,
				       const int *kblock,
                                             int *rc);

extern FORTRAN_CALL void MPE_END(int *rc);

extern FORTRAN_CALL void MPE_LOCK(const int *lockid, int *rc);

extern FORTRAN_CALL void MPE_UNLOCK(const int *lockid, int *rc);


extern int mrfs2disk(const char *input,
		     const char *output);

extern int disk2mrfs(const char *input,
		     const char *output);

extern int filesize(const char *path);

extern int filesize_by_fp(FILE *fp, const char *path);

extern FILE *fopen_prealloc(const char *filename,
			    const char *mode,
			    int         prealloc,
			    int         extent);

extern char *mrfsio_convname(const char *name,
			     int mype);

extern FILE *mrfsio_fopen(const char *name,
			  char mode,
			  IObuf *piobuf,
			  int mype,
			  int bufsize,
			  int prealloc, 
			  int extent,
			  int lockstep);

int mrfsio_fclose(FILE *fp,
		  IObuf *piobuf,
		  int lockstep);

int mrfsio_fwrite(FILE *fp,
		  const unsigned char *data,
		  int datalen,
		  const char *where,
		  int lockstep);

int mrfsio_fread(FILE *fp,
		 unsigned char *data,
		 int datalen,
		 const char *where,
		 int lockstep);

