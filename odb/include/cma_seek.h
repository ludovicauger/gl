FORTRAN_CALL void 
FUNC_NAME(const integer4 *unit,
	  const integer4 *koffset, /* 1 unit == sizeof(DATA_TYPE) */
	  const integer4 *kwhence, /* 0=SEEK_SET, 1=SEEK_CUR, 2=SEEK_END */
	  integer4       *retcode)
{
  int rc = 0;
  int index = IOINDEX(*unit);
  int bin = IOBIN(*unit);

  if (iostuff_debug) 
    fprintf(stderr,"%s(%d,off=%d,wh=%d) ", FUNC_STR, *unit, *koffset, *kwhence);

  if (index >= 0 && index < MAXCMAIO) {
    IOcma *pcmaio = &cmaio[index];

    if (pcmaio->io.is_inuse) {
      if (!pcmaio->io.scheme == external) {
	/* Error : File was opened via pipe */
	rc = -1;
	goto finish;
      }

      if (bin >= 0 && bin < pcmaio->io.numbins) {
	IObin *pbin = &pcmaio->io.bin[bin];
	FILE *fp = pbin->fp;
	int offset = (*koffset) * sizeof(DATA_TYPE);
	int whence = *kwhence;

	/* fseek() */
	if (iostuff_stat) IOtimes(NULL);
	rc = fseek(fp, offset, whence);
	if (iostuff_stat) IOtimes(&pbin->stat.t);
	
	if (iostuff_debug) fprintf(stderr," : fseek(%d:%s)",rc,DATA_STR);

	if (rc < 0 || ferror(fp)) {
	  /* Error while seeking */
	  rc = -6;
	  goto finish;
	}

	pbin->filepos = ftell(fp);
	
	if (iostuff_stat) {
	  pbin->stat.num_trans++;
	}
      }
      else {
	/* Error : Attempt to use an invalid bin */
	rc = -5;
      }
    }
    else {
      /* Error : File was not in use */
      rc = -4;
    }
  }
  else {
    /* Error : Invalid internal file unit  */
    rc = -2;
  }

 finish:

  if (iostuff_debug) fprintf(stderr," : rc=%d\n",rc);

  *retcode = rc;
}
