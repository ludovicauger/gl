#include "odb.h"

XPRIVATE int fprtio = -1;

PUBLIC FILE *
ODB_getprt_FP()
{
  return (fprtio >= 0) ? CMA_get_fp(&fprtio) : NULL;
}

PUBLIC void
codb_closeprt_(int *retcode)
{
  *retcode = 0;
  if (fprtio >= 0) {
    cma_close_(&fprtio, retcode);
    fprtio = -1;
  }
}


PUBLIC void
codb_openprt_(const char *filename,
	      int *retcode,
	      /* Hidden arguments */
	      int filename_len)
{
  int rc = 0;
  codb_closeprt_(&rc);
  cma_open_(&fprtio, filename, "w", &rc, filename_len, 1);
  *retcode = rc;
}


PUBLIC void
codb_lineprt_(const unsigned char *line,
	      int *retcode,
	      /* Hidden arguments */
	      int line_len)
{
  int rc = -1;
  if (fprtio >= 0) {
    int len = sizeof(*line) * line_len;
    cma_writeb_(&fprtio, line, &len, &rc);
  }
  *retcode = rc;
}
