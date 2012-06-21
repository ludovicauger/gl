#include "bufrio.h"

FORTRAN_CALL void 
bufr_attach_(integer4       *unit, 
	     const char     *filename,
	     const char     *mode,
	     integer4       *retcode,
	     /* Hidden arguments to Fortran-program */
	     int             len_filename,
	     int             len_mode)
{
  int rc = 0;
  Boolean found = false;
  Boolean re_open = false;
  Boolean read_only = false;
  int i, index = -1;
  char *tmp_filename, *s;    
  char Mode;

  ALLOC(tmp_filename, len_filename+1);
  strncpy(tmp_filename, filename, len_filename);
  tmp_filename[len_filename] = '\0';
  s = IOstrdup(tmp_filename);
  FREE(tmp_filename);
  tmp_filename = s; /* Now refers to the mallocated (strdup'ped) area */

  if (iostuff_debug) {
    fprintf(stderr,"bufr_attach('%s') :\n",tmp_filename);
  }

  if (!mode) {
    /* Error : Invalid open mode */
    rc = -3;
    goto finish;
  }

  Mode = isupper(*mode) ? tolower(*mode) : *mode;

  if (Mode != 'r' && Mode != 'w') {
    /* Error : Invalid open mode */
    rc = -3;
    goto finish;
  }

  read_only = (Mode == 'r') ? true : false;

  for (i=0; i<MAXBUFRIO; i++) {
    IObufr *pbufrio = &bufrio[i];
    if (pbufrio->io.is_inuse && 
	pbufrio->io.is_detached && 
	/* The following test prevents from (accidental) attaching to 
	   a file with conflicting open mode */
	(pbufrio->io.read_only == read_only)) {
      if (strequ(pbufrio->io.logical_name, tmp_filename)) {
	found = true;
	index = i;
	break;
      }
    }
  }

  FREE(tmp_filename);

  if (!found) {
    re_open = true;
  }
  else {
    IObufr *pbufrio = &bufrio[index];

    pbufrio->io.is_detached = false;

    if (iostuff_debug) {
      fprintf(stderr," : unit=%d; file(s)=('%s' => '%s%s') : numbins=%d",
	      index, 
	      pbufrio->io.logical_name, 
	      pbufrio->io.leading_part,
	      (pbufrio->io.numbins == 1) ? "\0" : ",*",
	      pbufrio->io.numbins);
    }
    
    *unit = index;
    rc = pbufrio->io.numbins;
  }

  if (re_open) {
    bufr_open_(unit, filename, mode, retcode, len_filename, len_mode);
    index = *unit;
    rc = *retcode;
  }

 finish:

  if (iostuff_debug) fprintf(stderr," : rc=%d\n",rc);

  *retcode = rc;
}
