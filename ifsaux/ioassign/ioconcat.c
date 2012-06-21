#include "iostuff.h"

int
IOconcat_byname(const char *filename,
		int len_filename)
{
  int rc = 0;
  IOstuff io;
  char *tmp_filename;

  ALLOC(tmp_filename, len_filename+1);
  strncpy(tmp_filename, filename, len_filename);
  tmp_filename[len_filename] = '\0';
  io.logical_name = IOstrdup(tmp_filename);
  FREE(tmp_filename);

  rc = IOgetattr(&io);

  if (rc >= 0) {
    rc = io.concat;
  }
  else {
    rc = 0;
  }

  FREE(io.logical_name);

  return rc;
}
