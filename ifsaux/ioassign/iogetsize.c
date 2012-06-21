#include "iostuff.h"

#include <stdio.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <errno.h>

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


int
IOmkdir(const char *pathname)
{
  int created = 0;

  if (strchr(pathname,'/')) {
    int rc;
    extern int errno;
    struct stat buf;
    char *dir = STRDUP(pathname);
    char *last = strrchr(dir,'/');
    if (last) *last = '\0';

    rc = stat(dir, &buf);
    if (rc != 0 && errno == ENOENT) {
      char *cmd;
      int len = strlen(BIN_MKDIR) + strlen(dir) + 2;
      ALLOC(cmd,len);
      sprintf(cmd,"%s %s",BIN_MKDIR,dir);
      system(cmd);
      FREE(cmd);
      rc = stat(dir, &buf);
    }
    if (rc == 0) created = S_ISDIR(buf.st_mode);

    FREE(dir);
  }

  return created;
}

