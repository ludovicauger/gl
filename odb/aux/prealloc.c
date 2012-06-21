#include "hdr.h"

#ifdef __uxppx__
#include <sys/fs/vfl.h>
#endif

#ifdef CRAYXT

#include <sys/stat.h>
#define STATVFS stat
#define STAT_FS(p,pb) stat(p,pb)
#define STAT_BSIZE st_blksize

#elif defined(CRAY) || defined(NECSX)

#include <sys/statfs.h>
#define STATVFS statfs
#define STAT_FS(p,pb) statfs(p,pb,sizeof(struct statfs),0)
#define STAT_BSIZE f_bsize

#else

#include <sys/statvfs.h>
#define STATVFS statvfs
#define STAT_FS(p,pb) statvfs(p,pb)
#define STAT_BSIZE f_bsize

#endif

static int
get_path_blocksize(const char *filename)
{
  int blk_size = 0;
  struct STATVFS buf;
  char *path = STRDUP(filename);
  char *s = strrchr(path,'/');

  if (s) {
    *s = '\0';
  }
  else {
    FREE(path);
    path = STRDUP(".");
  }
  
  if (STAT_FS(path, &buf) != -1) {
    blk_size = buf.STAT_BSIZE;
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
  FILE *fp = NULL;
  const char *write_mode = mode;
  unsigned char allocated = 0;

  if (prealloc > 0 && strcmp(write_mode,"w") == 0) {
#ifdef __uxppx__
    int blk_size = get_path_blocksize(filename);

    if (blk_size > 0) {
      const int vfl_mode = 0664;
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
