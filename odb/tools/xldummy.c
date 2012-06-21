/* Some dummies needed at the main program level */

void
xl__trbk_() 
{ 
  return;
}

void
cma_prt_stat_(const int *ftn_unit, const int *cma_unit,
              const int *binno, const int *numbins,
              const int *fileno,
              const char *str_open_time,  const char *str_close_time,
              const char *logical_name,   const char *true_name,
              const char *pipecmd,        const char *cmd,
              const int *read_only, const int *packmethod, const int *blocksize,
              const int *numddrs,   const int *lenddrs,
              const int *numobs,    const int *maxreplen,  const int *cmalen,
              const int *filesize,  const int *filepos, const int *blksize,
              const int *bytes,     const int *num_trans,
              const int *readbuf_len, const int *readbuf_is_alloc,
              const int *writebuf_len, const int *writebuf_is_alloc,
              const int *prealloc, const int *extent,
              const int *mrfs_flag,
              const double *walltime,  const double *xfer_speed,
              const double *usercpu,   const double *syscpu,
              /* Hidden arguments */
              int str_open_time_len,  int str_close_time_len,
              int logical_name_len,   int true_name_len,
              int pipecmd_len,        int cmd_len
              )
{
  /* A dummy replacement routine to avoid the need to
     have Fortran I/O library linked into the C-code.
     This routine might be called from cma_close_(),
     called by ODB_fclose() */
  return;
}

void
c_drhook_memcounter_(const int *thread_id,
		     const long long int *size) 
{ 
  return;
}

int get_thread_id_(void)
{
  return 1;
}

int get_max_threads_()
{
  return 1;
}
