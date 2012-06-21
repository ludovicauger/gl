/*

   UTIL_ALLOC_IOBUF: Activates full, partial or no I/O-buffering for opened file
   UTIL_FREE_IOBUF : Frees allocated I/O-buffer space

   Sami Saarinen, ECMWF, 13/3/96

*/



#include <stdio.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <stdlib.h>
#include <unistd.h>

#ifdef RS6K
#define util_alloc_iobuf_  util_alloc_iobuf
#define util_free_iobuf_   util_free_iobuf
#endif

#ifdef CRAY
#define util_alloc_iobuf_  UTIL_ALLOC_IOBUF
#define util_free_iobuf_   UTIL_FREE_IOBUF
#define valloc malloc
#endif

typedef struct _Iobuf {
  char *buffer;
  int   length;
} Iobuf;

static Iobuf *iobuf_data = NULL;
static int maxfdsize      = 0;

static void allocate_iobuf_data()
{
  if (!iobuf_data) {
    maxfdsize = getdtablesize();
#ifdef DEBUG
    fprintf(stderr,"allocate_iobuf_data: maxfdsize = %d\n",maxfdsize);
#endif
    iobuf_data = calloc(maxfdsize , sizeof(*iobuf_data));
  }
}

void util_alloc_iobuf_(
		       FILE **kunit, /* Already opened file pointer  */
		 long *ibufsize,     /* 0      : "no" buffering => use system defaults & return
					n  < 0 : device specific optimal buffer size is allocated 
					n  > 0 : full buffering up to n bytes
					n != 0 : User provides the buffer space for setvbuf() */
		 long *kret)         /* Return value: 0 = successful */
{
  struct stat buf;

  *kret = 0;

  if (fstat(fileno(*kunit),&buf) != 0) {    
    perror("UTIL_ALLOC_IOBUF");
    *kret = -1;
  }
  else if (*ibufsize != 0) {
    int fildes = fileno(*kunit);
    int length = 0;
    int bufsize = abs(*ibufsize);
    int optimal_size = (buf.st_blksize > 0) ? buf.st_blksize : BUFSIZ;
    
    if (!iobuf_data) allocate_iobuf_data();
    length = iobuf_data[fildes].length;

    if (length == 0) {
      int n = (*ibufsize > 0) ? 
	((bufsize + 2*optimal_size - 1)/optimal_size) * optimal_size : 
	  optimal_size;
      char *buffer = valloc(n * sizeof(*buffer)); /* This is freed upon UTIL_FREE_IOBUF() */

      if (!buffer) {
	perror("UTIL_ALLOC_IOBUF");
	*kret = -1;
      }

      if (setvbuf(*kunit, buffer, _IOFBF, n) != 0) {
	perror("UTIL_ALLOC_IOBUF");
	*kret = -1;
      }

      iobuf_data[fildes].buffer = buffer;
      iobuf_data[fildes].length = n;
#ifdef DEBUG
      fprintf(stderr,
	      "UTIL_ALLOC_IOBUF: Allocated I/O-buffer space %d bytes for fileno %d\n",
	      n, fildes);
#endif
    }
    else {
      fprintf(stderr,
	      "UTIL_ALLOC_IOBUF: I/O-buffer space at fileno %d was already in use\n",
	      fildes);
      *kret = -1;
    }
  } /* else if (*ibufsize != 0) */
}


void util_free_iobuf_(FILE **kunit,   /* Already opened file pointer  */
		      long *kret)     /* Return value: 0 = successful */
{
  int fildes = fileno(*kunit);
  *kret = 0;

  if (!iobuf_data) return;

  {
    int  *length  = &iobuf_data[fildes].length;
    char **buffer = &iobuf_data[fildes].buffer;

    if (*length > 0 && *buffer) {
#ifdef DEBUG
      int n = *length;
      fprintf(stderr,
	      "UTIL_FREE_IOBUF: Released I/O-buffer space %d bytes for fileno %d\n",
	      n, fildes);
#endif
      *length = 0;
      free(*buffer);
      *buffer = NULL;
    }
  }
}


