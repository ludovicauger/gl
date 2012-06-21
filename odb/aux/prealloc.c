#include "hdr.h"

#ifdef __uxppx__
#include <sys/fs/vfl.h>
#endif

#include <sys/statvfs.h>

static int
get_path_blocksize(const char *filename)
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
fopen_prealloc(const char *filename,
	       const char *mode,
	       int         prealloc,
	       int         extent)
{
  int fd = -1;
  int blk_size = 0;
  FILE *fp = NULL;
  const char *write_mode = mode;
  const int vfl_mode = 0664;
  unsigned char allocated = 0;

  if (prealloc > 0 && strcmp(write_mode,"w") == 0) {
    blk_size = get_path_blocksize(filename);

#ifdef __uxppx__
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
	allocated = 1;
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

  return fp;
}
