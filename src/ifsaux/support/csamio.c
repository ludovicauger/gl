#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <errno.h>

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

void csamio_(const int *samio_fsync,
	     const char *File,
	     const void *x,
	     const size_t *N,
	     int *RC
	     /* hidden arguments */
	     , int File_len)
{
  int do_fsync = (samio_fsync && *samio_fsync == 1) ? 1 : 0;
  size_t n = *N;
  int rc = 0;

#ifdef USE_STDIO
  {
    FILE *fp = fopen(File,"w");
    if (fp) {
      if (fwrite(x, 1, n, fp) == n) {
	if (do_fsync) {
	  int fd = fileno(fp);
	  if (fsync(fd) != 0) goto error_processing;
	}
	if (fclose(fp) != 0) goto error_processing;
      }
      else
	goto error_processing;
    }
    else
      goto error_processing;
  }
#else
  {
    int fd =  open(File, 
		   O_WRONLY | O_CREAT | O_TRUNC
#if defined(O_LARGEFILE)
		   | O_LARGEFILE
#endif
		   , S_IRUSR | S_IWUSR | S_IRGRP);
    if (fd != -1) {
      if (writen(fd, x, n) == n) {
	if (do_fsync && fsync(fd) != 0) goto error_processing;
	if (close(fd) != 0) goto error_processing;
      }
      else
	goto error_processing;
    }
    else
      goto error_processing;
  }
#endif

 finish:
  *RC = rc;

  return;

 error_processing:
  rc = errno;
  perror(File);
  goto finish;
}
