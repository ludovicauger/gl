#include "hdr.h"
#include <sys/types.h>
#include <sys/stat.h>

int 
filesize(const char *path)
{
  int rc;
  struct stat buf;
  int file_size = 0;

  rc = stat(path,&buf);
  if (rc != 0) {
    /*
    file_size = -1;
    perror(path);
    */
    file_size = 0; /* To enable empty file handling in mrfs2disk */
  }
  else {
    file_size = buf.st_size;
  }

  return file_size;
}

int 
filesize_by_fp(FILE *fp, const char *path)
{
  int rc;
  struct stat buf;
  int file_size = 0;

  rc = fstat(fileno(fp),&buf);
  if (rc != 0) {
    file_size = -1;
    perror(path);
  }
  else {
    file_size = buf.st_size;
  }

  return file_size;
}
