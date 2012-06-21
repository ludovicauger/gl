#include "iostuff.h"

#include <stdio.h>
#include <sys/types.h>
#include <sys/stat.h>

int
IOgetsize(const char *path, 
	  int *filesize,
	  int *blksize)
{
  int rc = 0;
  struct stat buf;
  int file_size = 0;
  int blk_size = 0;

  rc = stat(path,&buf);
  if (rc != 0) {
    file_size = -1;
    blk_size  = -1;
  }
  else {
    file_size = buf.st_size;
    blk_size  = buf.st_blksize;
  }

  if (filesize) *filesize = file_size;
  if (blksize)  *blksize  = blk_size;

  return rc;
}

