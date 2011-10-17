#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <errno.h>

static char *samio_fsync = NULL;
static char *samio_inflate = NULL;

#ifndef USE_STDIO
#include <sys/types.h>
#include <sys/stat.h>
#include <fcntl.h>

static ssize_t /* Write "n" bytes to a descriptor. */
writen(int fd, const void *vptr, size_t n)
{
  size_t          nleft;
  ssize_t         nwritten;
  const char      *ptr;

  ptr = vptr;
  nleft = n;
  while (nleft > 0) {
    if ( (nwritten = write(fd, ptr, nleft)) <= 0) {
      if (nwritten < 0 && errno == EINTR)
        nwritten = 0;           /* and call write() again */
      else
        return(-1);                     /* error */
    }
    
    nleft -= nwritten;
    ptr   += nwritten;
  }
  return(n);
}
#endif

void csamio_(const char *File,
	     const void *x,
	     const size_t *N,
	     int *RC
	     /* hidden arguments */
	     , int File_len)
{
  static int first_time = 1;
  static int do_fsync = 0; /* If =1, perform fsync() to (try to) enforce data to disk before close : default = 0 i.e don't enforce */
  static int inflate = 1;  /* Indicates how many times to inflate (multiply) the output : default = 1 i.e. write once only */
  int j;
  size_t n = *N;
  int rc = 0;
  char *file = malloc((File_len+1)*sizeof(*file));
  strncpy(file,File,File_len);
  file[File_len] = '\0';
  
  if (first_time) {
    /* First time processing only */
    if (!samio_fsync) {
      char *env = getenv("SAMIO_FSYNC");
      samio_fsync = env ? strdup(env) : "0";
      (void) sscanf(samio_fsync, "%d", &do_fsync);
      do_fsync = do_fsync ? 1 : 0;
    }
    if (!samio_inflate) {
      char *env = getenv("SAMIO_INFLATE");
      samio_inflate = env ? strdup(env) : "0";
      (void) sscanf(samio_inflate, "%d", &inflate);
      if (inflate < 1) inflate = 1;
    }
    first_time = 0;
  } /* if (first_time) */
  
#ifdef USE_STDIO
  {
    FILE *fp = fopen(file,"w");
    if (fp) {
      for (j=1; j<=inflate; j++) {
	if (fwrite(x, 1, n, fp) == n) {
	  if (j == inflate) {
	    if (do_fsync) {
	      int fd = fileno(fp);
	      if (fsync(fd) != 0) goto error_processing;
	    }
	    if (fclose(fp) != 0) goto error_processing;
	  } /* if (j == inflate) */
	}
	else
	  goto error_processing;
      } /* for (j=1; j<=inflate; j++) */
    }
    else
      goto error_processing;
  }
#else
  {
    int fd =  open(file, 
		   O_WRONLY | O_CREAT | O_TRUNC
#if defined(O_LARGEFILE)
		   | O_LARGEFILE
#endif
		   , S_IRUSR | S_IWUSR | S_IRGRP);
    if (fd != -1) {
      for (j=1; j<=inflate; j++) {
	if (writen(fd, x, n) == n) {
	  if (j == inflate) {
	    if (do_fsync) {
	      if (fsync(fd) != 0) goto error_processing;
	    }
	    if (close(fd) == -1) goto error_processing;
	  } /* if (j == inflate) */
	}
	else
	  goto error_processing;
      } /* for (j=1; j<=inflate; j++) */
    }
    else
      goto error_processing;
  }
#endif
  
 finish:
  free(file);
  *RC = rc;
  
  return;
  
 error_processing:
  rc = errno;
  perror(file);
  goto finish;
}
}
