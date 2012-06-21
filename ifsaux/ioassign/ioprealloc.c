#include "iostuff.h"

#ifdef FUJITSU
#include <sys/fs/vfl.h>
#endif

#include <sys/statvfs.h>

static int
IOget_path_blocksize(const char *filename)
{
  int blk_size = 0;
  struct statvfs buf;
  char *path = STRDUP(filename);
  char *s = strrchr(path,'/');

  if (s) {
    *s = '\0';
  }
  else {
    FREE(path);
    path = STRDUP(".");
  }
  
  if (statvfs(path, &buf) != -1) {
    blk_size = buf.f_bsize;
  }

  FREE(path);

  return blk_size;
}


FILE *
IOprealloc(const char *filename,
	   int         prealloc,
	   int         extent,
	   int        *blksize,
	   int        *retcode)
{
  int fd = -1;
  int blk_size = 0;
  FILE *fp = NULL;
  const char *write_mode = "w";
  const int vfl_mode = 0664;
  Boolean allocated = false;

  if (prealloc > 0) {
    blk_size = IOget_path_blocksize(filename);

#ifdef FUJITSU
    if (blk_size > 0) {
      prealloc = RNDUP(prealloc,blk_size)/blk_size;
      if (extent <= 0) extent = blk_size;
      extent = RNDUP(extent,blk_size)/blk_size;

      (void) remove(filename);

      fd = vfl_create(filename, prealloc, extent,
		      VFL_ZERO, vfl_mode,
		      VFL_REPLACE);

      if (fd == -1) {
	perror(filename);
      }
      else{
	allocated = true;
      }
    }
#endif
  }

  if (!allocated) {
    fp = fopen(filename, write_mode);
    if (fp) fd = fileno(fp);
  }
  else {
    fp = fdopen(fd, write_mode);
  }

  if (retcode)                 *retcode  = fd;
  if (blksize && blk_size > 0) *blksize = blk_size;

  return fp;
}
