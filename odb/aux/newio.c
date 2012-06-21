
/* New I/O library for ODB (15-Oct-2002) */

#include "newio.h"
#include <sys/types.h>
#include <sys/stat.h>

extern char *IOtruename(const char *name);
#ifdef RS6K
extern void xl__trbk_();
#else
#define xl__trbk_() 
#endif

#define PERMS 0644 /* R/W for owner, R for group & others */

#define WORDLEN sizeof(ll_t)
#define DIMLEN  (3*WORDLEN)

PRIVATE int first_time = 1;
PRIVATE int io_write_empty_files = 0;
PRIVATE int io_profile = 0;
PRIVATE int io_lock = 0;
/* io_method:
   1 = use cma_readb/cma_writeb as usual (the default)
   2 = use read/write directly
   3 = use QTAR-facility (via pipe i.e. popen()/pclose())
 */
PRIVATE int io_method = 1;
#if !defined(IO_BUFSIZE_DEFAULT)
#define IO_BUFSIZE_DEFAULT 1048576
#endif
PRIVATE int io_bufsize = IO_BUFSIZE_DEFAULT;
PRIVATE int io_verbose = 0;
PRIVATE int io_keep_incore = 1;
PRIVATE int newio_myproc = 0;

PRIVATE int db_io_size = 0; /* How many handles allowed */
PRIVATE IO_db_t *db_io = NULL;

#define DB_IO_DEF(handle, poolno) \
  IO_db_t *pdb = &db_io[handle-1]; \
  int jpool = pdb->poolaccess[poolno]; \
  IO_pool_t *ppool = &pdb->pool[jpool]

#define Free_INCORE(ptbl, keep_incore) \
{ if (!keep_incore) { \
    if (!ptbl->incore) FREE(ptbl->incore); \
    ptbl->n_incore = -1; ptbl->n_alloc = 0; \
    ptbl->incore_ptr = 0; ptbl->in_use = 0; \
  } \
  ptbl->updated = 0; \
}

#define Alloc_INCORE(ptbl, nbytes, roundup) \
{ \
    Free_INCORE(ptbl, 0); \
    ptbl->n_incore = nbytes; \
    ptbl->n_alloc  = DIMLEN + RNDUP(ptbl->n_incore, roundup); \
    ALLOC(ptbl->incore, ptbl->n_alloc); \
    ptbl->incore_ptr = DIMLEN; \
    ptbl->in_use = 1; \
}

#define	Take_INCORE(ptbl) \
   (ptbl->tblname && ptbl->in_use && ptbl->updated &&  \
 ((ptbl->tblname && ptbl->incore && ptbl->n_incore > 0) || \
  (ptbl->tblname && ptbl->n_incore == 0 && io_write_empty_files)))

#define NEWIO_OPEN_UNDEF  0
#define NEWIO_OPEN_READ   1
#define NEWIO_OPEN_WRITE  2
#define NEWIO_OPEN_DELETE 4

PRIVATE void
init_IOs()
{
  if (first_time) {
    char *env = NULL;
    /* Get myproc */
    codb_procdata_(&newio_myproc, NULL, NULL);
    /* Write "empty" file i.e. table files w/o any rows */
    env = getenv("ODB_WRITE_EMPTY_FILES");
    if (env) io_write_empty_files = atoi(env);
    /* I/O locking to be used ? */
    env = getenv("ODB_IO_LOCK");
    if (env) io_lock = atoi(env);
    /* Perform I/O profiling of newio's */
    env = getenv("ODB_IO_PROFILE");
    if (env) io_profile = atoi(env);
    /* Change I/O method */
    env = getenv("ODB_IO_METHOD");
    if (env) io_method = atoi(env);
    /* I/O buffer size */
    env = getenv("ODB_IO_BUFSIZE");
    if (env) io_bufsize = atoi(env);
    if (io_bufsize <= 0) io_bufsize = IO_BUFSIZE_DEFAULT;
    /* Little more verbose on ODB_IO_VERBOSE processor ? */
    env = getenv("ODB_IO_VERBOSE");
    if (env) io_verbose = atoi(env);
    if (io_verbose < 0) io_verbose = -1;
    if (io_verbose == -1) io_verbose = newio_myproc;
    /* Keep I/O data incore as long as possible (up to end_IO_struct) */
    env = getenv("ODB_IO_KEEP_INCORE");
    if (env) io_keep_incore = atoi(env);
    if (io_profile) Profile_newio32_init(newio_myproc); 
    first_time = 0;
    if (newio_myproc == 1) {
      fprintf(stderr,"*** %s:init_IOs() ***\n",__FILE__);
      fprintf(stderr,"\tODB_WRITE_EMPTY_FILES=%d\n",io_write_empty_files);
      fprintf(stderr,"\t   ODB_IO_KEEP_INCORE=%d\n",io_keep_incore);
      fprintf(stderr,"\t       ODB_IO_BUFSIZE=%d\n",io_bufsize);
      fprintf(stderr,"\t       ODB_IO_PROFILE=%d\n",io_profile);
      fprintf(stderr,"\t       ODB_IO_VERBOSE=%d\n",io_verbose);
      fprintf(stderr,"\t        ODB_IO_METHOD=%d\n",io_method);
      fprintf(stderr,"\t          ODB_IO_LOCK=%d\n",io_lock);
      fprintf(stderr,"*********************\n");
    }
  }
}

PRIVATE void
lock_IO(int onoff)
{
  if (io_lock) {
    if (io_profile) {
      if (onoff) Profile_newio32_start(ioprof_iolock, 0);
    }
    ODB_iolock(onoff);
    if (io_profile) {
      if (!onoff) Profile_newio32_end(ioprof_iolock, 0);
    }
  }
}

PRIVATE void
TableDump(FILE *fp, const IO_pool_t *ppool)
{
  if (fp) {
    int poolno = ppool->poolno;
    int ntables = ppool->ntables;
    int maxtables = ppool->maxtables;
    int jtbl;
    fprintf(fp,
	    "***Pool#%d, active table count %d of %d; file=%s, exist=%d,\n\tlast_write_cmd=%s\n",
	    poolno, ntables, maxtables, 
	    ppool->file ? ppool->file : NIL,
	    ppool->file_exist,
	    ppool->last_write_cmd ? ppool->last_write_cmd : NIL);
    for (jtbl=0; jtbl<ntables; jtbl++) {
      IO_tbl_t *ptbl = &ppool->tbl[jtbl];
      if (ptbl->tblname) {
	fprintf(fp,
"[%d]: '%s', ksiz=%d, upd=%d, mode=%d, f=%s, incore=0x%x, n=%d, alloc=%d, ptr=%d, used=%d,\n\tread=%s,\n\tdel=%s\n",
		jtbl, ptbl->tblname, ptbl->known_size, ptbl->updated, ptbl->open_mode, 
		ptbl->file ? ptbl->file : NIL, 
		ptbl->incore, ptbl->n_incore, ptbl->n_alloc, ptbl->incore_ptr, ptbl->in_use,
		ptbl->read_cmd ? ptbl->read_cmd : NIL,
		ptbl->delete_cmd ? ptbl->delete_cmd : NIL
		);
      }
    } /* for (jtbl=0; jtbl<ntables; jtbl++) */
  } /* if (fp) */
}

PRIVATE int
LocateTable(const char *table, IO_pool_t *ppool, int create_new_entry)
{
  int found = 0;
  int rc = -1;
  int maxtables = ppool->maxtables;
  int ntables = ppool->ntables;
  int jtbl;
  for (jtbl=0; jtbl<ntables; jtbl++) {
    IO_tbl_t *ptbl = &ppool->tbl[jtbl];
    if (ptbl->tblname && strequ(ptbl->tblname,table)) {
      rc = jtbl;
      found = 1;
      break;
    }
  } /* for (jtbl=0; jtbl<ntables; jtbl++) */

  if (!found && create_new_entry) {
    for (jtbl=0; jtbl<maxtables; jtbl++) {
      IO_tbl_t *ptbl = &ppool->tbl[jtbl];
      if (!ptbl->tblname) {
	IO_db_t *pdb = ppool->mydb;
	ptbl->tblname = STRDUP(table);
	if (pdb->is_new) ptbl->known_size = 0;
	ppool->ntables++;
	rc = jtbl;
	found = 1;
	break;
      }
    } /* for (jtbl=0; jtbl<maxtables; jtbl++) */
  } /* if (!found) */

  /* if (!found) --> error [when create_new_entry]; should be impossible, though */
  return rc;
}

PRIVATE int
FileExist(const char *filename)
{
  int exist = 0;
  struct stat buf;
  if (stat(filename,&buf) == 0) exist = 1;
  return exist;
}

PRIVATE char *
GetQTARFILE(int handle, int poolno, IO_pool_t *ppool, int *exist)
{
  char *qtarfile = ppool->file;
  if (!qtarfile) {
    IO_db_t *pdb = ppool->mydb;
    char *file = NULL;
    MakeFileName(file, pdb->dbname, "QTARFILE", poolno);
    ppool->file = qtarfile = IOtruename(file);
    FREE(file);
    ppool->file_exist = pdb->is_new ? 0 : FileExist(qtarfile);
  }
  if (exist) *exist = ppool->file_exist;
  /* if (exist) *exist = FileExist(qtarfile); */
  return qtarfile;
}


/* Version for 32-bit (4 byte) integer lengths i.e. one slurp "limited" to 2GB */


PRIVATE void 
newio_Error32(const char *what, 
	      const char *filename,
	      const char *desc,
	      const char *entry,
	      int handle,
	      int poolno,
	      int bytes, 
	      int rc,
	      int io_method_used,
	      const char *format,
	      ...) 
{
  if (io_profile) Profile_newio32_flush();
  perror(filename);
  fprintf(stderr,
  "***Error: Unable to %s file=%s, desc=%s, entry=%s, handle=%d, poolno=%d: %d bytes, I/O-method=%d : rc=%d\n",
  what, filename, desc, entry, handle, poolno, bytes, io_method_used, rc); 
  if (format) {
    int len = strlen(format);
    va_list args;
    va_start(args, format);
    vfprintf(stderr, format, args);
    if (format[len-1] != '\n') fprintf(stderr,"\n");
    va_end(args);
  }
  if (handle > 0 && poolno > 0) {
    DB_IO_DEF(handle, poolno);
    TableDump(stderr, ppool);
  }
  xl__trbk_();
  raise(SIGABRT); 
  exit(1);
}


int
newio_Size32(const char *filename,
	     const char *dbname,
	     const char *table,
	     int handle,
	     int poolno)
{
  DB_IO_DEF(handle, poolno);
  int size = 0;
  int this_io_method = pdb->io_method;

  if (this_io_method == 3) { /* QTAR */
    int jtbl = LocateTable(table, ppool, 0);
    if (jtbl >= 0) {
      IO_tbl_t *ptbl = &ppool->tbl[jtbl];
      size = ptbl->known_size;
    }
  }
  else {
    codb_filesize_(filename, &size, strlen(filename));
  }
  return size;
}


PRIVATE int
ReadData32(int fd, void *data, int bytes)
{
  int len, n;
  char *c = data;
  int rem = bytes;
  int rc = 0;
  for (;;) {
    len = MIN(io_bufsize, rem);
    if (len <= 0) break;
    n = read(fd, c, len);
    if (n > 0) {
      c += n;
      rem -= n;
      rc += n;
    }
    else /* Error (the stmt "rc != bytes" below will catch it) */
      break;
  }
  return rc;
} 


int
newio_Read32(int *fp_idx, 
	     const char *filename, 
	     const char *desc, 
	     const char *entry,
	     int handle,
	     int poolno,
	     void *data, 
	     int sizeof_data, 
	     int n)
{
  DB_IO_DEF(handle, poolno);
  int bytes = sizeof_data * n;

  if ( bytes > 0 ) {
    int rc = 0;
    int this_io_method = pdb->io_method;
    if (io_profile) Profile_newio32_start(ioprof_read, bytes);
    if (this_io_method == 3) { /* QTAR */
      int jtbl = *fp_idx;
      IO_tbl_t *ptbl = &ppool->tbl[jtbl];
      if (ptbl->open_mode == NEWIO_OPEN_READ) {
	/* "read" data from incore-array */
	rc = bytes;
	if (!ptbl->incore) {
	  rc = 0;
	}
	else if (ptbl->n_alloc - ptbl->incore_ptr < bytes) {
	  rc = -ABS(ptbl->n_alloc - ptbl->incore_ptr);
	}
	else { /* All okay */
	  memcpy(data, &ptbl->incore[ptbl->incore_ptr], bytes);
	  ptbl->incore_ptr += bytes;
	  /* Note: Do NOT update n_incore nor known_size, since they've been handled okay elsewhere */
	}
      }
    }      
    else if (this_io_method == 2) {
      rc = ReadData32(*fp_idx, data, bytes);
    }
    else {
      cma_readb_(fp_idx, data, &bytes, &rc);
    }
    if (io_profile) Profile_newio32_end(ioprof_read, rc);
    if (rc != bytes) { 
      newio_Error32("newio_Read32", 
		    filename, desc, entry, handle, poolno, bytes, rc, this_io_method, NULL); 
    }
  }
  return bytes;
}


PRIVATE int
WriteData32(int fd, const void *data, int bytes)
{
  int len, n;
  const char *c = data;
  int rem = bytes;
  int rc = 0;
  for (;;) {
    len = MIN(io_bufsize, rem);
    if (len <= 0) break;
    n = write(fd, c, len);
    if (n > 0) {
      c += n;
      rem -= n;
      rc += n;
    }
    else /* Error (the stmt "rc != bytes" below will catch it) */
      break;
  }
  return rc;
} 


int
newio_Write32(int *fp_idx, 
	      const char *filename, 
	      const char *desc, 
	      const char *entry,
	      int handle,
	      int poolno,
	      const void *data, 
	      int sizeof_data, 
	      int n)
{
  DB_IO_DEF(handle, poolno);
  int bytes = sizeof_data * n;

  if (bytes > 0 && !pdb->is_readonly) {
    int rc = 0;
    int this_io_method = pdb->io_method;
    if (io_profile) Profile_newio32_start(ioprof_write, bytes);
    if (this_io_method == 3) { /* QTAR */
      int jtbl = *fp_idx;
      IO_tbl_t *ptbl = &ppool->tbl[jtbl];
      if (ptbl->open_mode == NEWIO_OPEN_WRITE) {
	/* cache data to incore-array */
	rc = bytes;
	if (!ptbl->incore) {
	  Alloc_INCORE(ptbl, bytes, io_bufsize);
	}
	else if (ptbl->n_alloc - ptbl->incore_ptr < bytes) { /* allocate more */
	  ptbl->n_alloc = ptbl->n_alloc + RNDUP(bytes, io_bufsize);
	  REALLOC(ptbl->incore, ptbl->n_alloc);
	}
	memcpy(&ptbl->incore[ptbl->incore_ptr], data, bytes);
	ptbl->incore_ptr += bytes;
	ptbl->known_size = ptbl->n_incore = ptbl->incore_ptr - DIMLEN;
	ptbl->updated = 1;
      }
    }      
    else if (this_io_method == 2) {
      rc = WriteData32(*fp_idx, data, bytes);
    }
    else {
      cma_writeb_(fp_idx, data, &bytes, &rc);
    }
    if (io_profile) Profile_newio32_end(ioprof_write, rc);
    if (rc != bytes) { 
      newio_Error32("newio_Write32", 
		    filename, desc, entry, handle, poolno, bytes, rc, this_io_method, NULL); 
    }
  }
  return bytes;
}

int
newio_Close32(int *fp_idx, 
	      const char *filename, 
	      const char *dbname,
	      const char *table,
	      const char *desc,
	      const char *entry,
	      int handle,
	      int poolno
	      )
{
  DB_IO_DEF(handle, poolno);
  int rc = 0;
  int this_io_method = pdb->io_method;

  if (io_profile) Profile_newio32_start(ioprof_close, 0);
  if (this_io_method == 3) { /* QTAR */
    int jtbl = *fp_idx;
    IO_tbl_t *ptbl = &ppool->tbl[jtbl];
    if (io_verbose == newio_myproc) {
      fprintf(stderr,
	      "newio_Close32(%s=%d,%s='%s',%s='%s',%s='%s',\n\t%s='%s',%s='%s',%s=%d,%s=%d)\n",
	      "*fp_idx", *fp_idx,
	      "filename", filename,
	      "dbname", dbname,
	      "table", table,
	      "desc", desc,
	      "entry", entry,
	      "handle", handle,
	      "poolno", poolno);
    }
    if (ptbl->incore) ptbl->incore_ptr = DIMLEN;
    ptbl->open_mode = NEWIO_OPEN_UNDEF;
    *fp_idx = -1;
  }
  else if (this_io_method == 2) {
    int fd = *fp_idx;
    close(fd);
  }
  else {
    cma_close_(fp_idx, &rc);
  }
  if (io_profile) Profile_newio32_end(ioprof_close, rc);
  if (io_profile) Profile_newio32_flush();
  if (io_lock) lock_IO(0);  /* Release I/O-lock */
  if (rc != 0) { 
    newio_Error32("newio_Close32", 
		  filename, desc, entry, handle, poolno, 0, rc, this_io_method, NULL); 
  }
  return rc;
}

int
newio_Open32(int *fp_idx, 
	     const char *filename, 
	     const char *dbname,
	     const char *table,
	     const char *desc,
	     const char *entry,
	     int handle,
	     int poolno,
	     const char *mode,
	     int close_too,
	     int lookup_only,
	     unsigned int info[],
	     int infolen)
{
  DB_IO_DEF(handle, poolno);
  int rc = 0;
  int Nbytes = 0;
  int nrows = 0;
  int reading = (*mode == 'r') ? 1 : 0;
  int writing = (reading == 0);
  int this_io_method = pdb->io_method;

  if (!pdb->in_use && !pdb->is_new && this_io_method == 3) {
    /* Get information of member files in QTAR via table of contents */
    int exist = 0;
    char *qtarfile = GetQTARFILE(handle, poolno, ppool, &exist);

    if (exist) { /* Retrieve table of contents from QTAR */
      FILE *fp;
      char *toc_cmd = NULL;
      int len = strlen(qtarfile) + 20;
      ALLOC(toc_cmd, len);
      sprintf(toc_cmd, "qtar -s -t -M -f %s", qtarfile);
      
      if (io_verbose == newio_myproc) {
	fprintf(stderr,"Executing: popen(%s, r)\n",toc_cmd);
	xl__trbk_();
      }

      fp = popen(toc_cmd, "r");
      if (fp) {
	char memfile[8192];
	int j, nmem = 0;
	int nitems = 0;
	nitems = fscanf(fp, "%d\n", &nmem);
	if (nitems == 1) {
	  for (j=0; j<nmem; j++) {
	    ll_t nbytes, offset;
	    int nrows, ncols;
	    nitems = fscanf(fp,"%s %lld %lld %d %d\n",memfile,&nbytes,&offset,&nrows,&ncols);
	    if (nitems == 5) {
	      int jtbl = LocateTable(memfile, ppool, 1);
	      IO_tbl_t *ptbl = &ppool->tbl[jtbl];
	      ptbl->known_size = (int)nbytes;
	      ptbl->offset = offset;
	      ptbl->nrows = nrows;
	      ptbl->ncols = ncols;
	      ptbl->updated = 0; /* for security */
	      ptbl->in_use = 0; /* for security */
	    }
	    else {
	      newio_Error32("newio_Open32: Cannot retrieve member file information from QTAR's TOC-output",
			    filename, desc, entry, handle, poolno, j+1, nmem,
			    this_io_method,
			    "newio_Open32: QTAR-cmd='%s'",toc_cmd);
	    }
	  } /* for (j=0; j<nmem; j++) */
	}
	else {
	  newio_Error32("newio_Open32: Cannot retrieve no. of members from QTAR's TOC-output",
			filename, desc, entry, handle, poolno, 1, nitems,
			this_io_method,
			"newio_Open32: QTAR-cmd='%s'",toc_cmd);
	}
	pclose(fp);
      }
      else {
	newio_Error32("newio_Open32: Cannot retrieve TOC-information. QTAR corrupted ?",
		      filename, desc, entry, handle, poolno, 0, 0,
		      this_io_method,
		      "newio_Open32: QTAR-cmd='%s'",toc_cmd);
      }
      FREE(toc_cmd);
    }
    else {
      fprintf(stderr,
	      "***Warning: Could not locate QTAR='%s' for dbname='%s', handle=%d, poolno=%d\n",
	      qtarfile, dbname, handle, poolno);
    }
  }
  pdb->in_use = 1;

  if (writing) {
    /* Get data amount indicator ; triggers whether to open/write file at all */
    if (infolen >= 2) nrows = info[1];
  }

  if (reading || (writing && (nrows > 0 || io_write_empty_files))) {
    void (*old_perror)(const char *s) = NULL;
    if (reading) { old_perror = cma_perror; cma_perror = NULL; } /* disable perror() message */
    if (io_lock) lock_IO(1); /* Acquire I/O-lock */
    if (io_profile) Profile_newio32_start(ioprof_open, 0);
    if (this_io_method == 3) { /* QTAR */
      int exist = 0;
      int is_incore_already = 0;
      char *qtarfile = GetQTARFILE(handle, poolno, ppool, &exist);
      int jtbl = LocateTable(table, ppool, 1);
      IO_tbl_t *ptbl = &ppool->tbl[jtbl];
      *fp_idx = jtbl;

      if (io_verbose == newio_myproc) {
	fprintf(stderr,
"newio_Open32(%s=%d,%s='%s',%s='%s',%s='%s',\n\t%s='%s',%s='%s',\n\t%s=%d,%s=%d,%s='%s',%s=%d,%s=0x%x,%s=%d)\n",
		"*fp_idx", *fp_idx,
		"filename", filename,
		"dbname", dbname,
		"table", table,
		"desc", desc,
		"entry", entry,
		"handle", handle,
		"poolno", poolno,
		"mode", mode,
		"close_too", close_too,
		"info[]-addr", info,
		"infolen", infolen);
      }

      if (reading && !ptbl->read_cmd) {
	int len = strlen(table) + strlen(qtarfile) + 50;
	ALLOC(ptbl->read_cmd, len);
	sprintf(ptbl->read_cmd,"qtar -s -x -M -b %d -f %s -m %s", io_bufsize, qtarfile, table);
      }

      /* check whether incore already and potentially save from re-reading */
      if (reading) {
	if (ptbl->n_incore >= 0 || ptbl->known_size == 0) is_incore_already = 1;
	if (is_incore_already && !ptbl->incore) Alloc_INCORE(ptbl, 0, WORDLEN);
      }

      if (reading) {
	FILE *fp = NULL;
	if (!is_incore_already) Free_INCORE(ptbl, 0);
	if (exist && !is_incore_already) {
	  if (io_verbose == newio_myproc) {
	    fprintf(stderr,"Executing: popen(%s, r)\n",ptbl->read_cmd);
	    xl__trbk_();
	  }
	  fp = popen(ptbl->read_cmd, "r");
	}
	if (fp) {
	  ll_t dim[DIMLEN/WORDLEN];
	  int fd = fileno(fp);
	  int nread = ReadData32(fd, dim, DIMLEN);
	  if (nread == DIMLEN) {
	    int bytes;
	    ll_t nbytes;
	    int nrows, ncols;
	    nbytes = dim[0];
	    nrows = dim[1];
	    ncols = dim[2];
	    bytes = (int)nbytes;
	    if (bytes > 0) {
	      Alloc_INCORE(ptbl, bytes, io_bufsize);
	      nread = ReadData32(fd, ptbl->incore + DIMLEN, ptbl->n_incore);
	      if (nread != ptbl->n_incore) {
		newio_Error32("newio_Open32: Unable to ReadData32()", 
			      filename, desc, entry, handle, poolno, ptbl->n_incore, nread, 
			      this_io_method,
			      "newio_Open32: QTAR-cmd='%s'",ptbl->read_cmd);
	      }
	      ptbl->incore_ptr = DIMLEN;
	      ptbl->known_size = ptbl->n_incore;
	      ptbl->nrows = nrows;
	      ptbl->ncols = ncols;
	      rc = 1;
	    }
	    else {
	      rc = -1; /* File-member not found or length info indicates that its size is zero */
	      Alloc_INCORE(ptbl, 0, WORDLEN);
	    } /* if (nbytes > 0) */
	    ptbl->open_mode = NEWIO_OPEN_READ;
	    pclose(fp);
	  }
	  else {
	    newio_Error32("newio_Open32: Invalid length info from ReadData32()",
			  filename, desc, entry, handle, poolno, DIMLEN, nread,
			  this_io_method,
			  "newio_Open32: QTAR-cmd='%s'",ptbl->read_cmd);
	  } /* if (nread == DIMLEN) */
	}
	else if (is_incore_already) {
	  if (ptbl->n_incore > 0) {
	    rc = 1; /* Data is already in ptbl->incore[] */
	  }
	  else { /* i.e. ptbl->n_incore == 0 */
	    rc = -1; /* Data file wasn't there when first time retrieved */
	  }
	  ptbl->open_mode = NEWIO_OPEN_READ;
	}
	else { /* i.e. NOT exist */
	  rc = -1; /* QTARFILE not present ==> File-member not found either */
	  Alloc_INCORE(ptbl, 0, WORDLEN);
	  ptbl->open_mode = NEWIO_OPEN_READ;
	} /* if (fp) */
      }
      else if (writing) {
	/* We do almost nothing ; just record the *fp_idx; 
	   the newio_flush32_() will do the I/O, when called */
	if (!pdb->is_readonly) {
	  ptbl->open_mode = NEWIO_OPEN_WRITE;
	}
	else {
	  ptbl->open_mode = NEWIO_OPEN_UNDEF;
	}
      }
      if (ptbl->incore) ptbl->incore_ptr = DIMLEN;
    }
    else if (this_io_method == 2) {
      char *truename = IOtruename(filename);
      int fd = -1;
      if (reading) {
	fd = open(truename, O_RDONLY, 0); 
	/* We don't care about open()-errors in reading ==> we assume empty file situation */
	if (fd < 0) rc = -1;
      }
      else if (writing) {
	(void) IOmkdir(truename); /* Makes sure the underlaying directory really exists */
	fd = open(truename, O_WRONLY | O_CREAT | O_TRUNC, PERMS);
	/* Abort immediately */
	if (fd < 0) {
	  newio_Error32("newio_Open32: open() for writing failed", 
			filename, desc, entry, handle, poolno, 0, rc, 
			this_io_method,
			NULL);
	}
      }
      *fp_idx = fd;
      FREE(truename);
    }
    else {
      cma_open_(fp_idx, filename, mode, &rc, strlen(filename), strlen(mode));
    }

    if (io_profile) Profile_newio32_end(ioprof_open, rc);
    if (old_perror) cma_perror = old_perror;
  }
  else if (writing && nrows == 0) {
    if (io_lock) lock_IO(1); /* Acquire I/O-lock */
    if (io_profile) Profile_newio32_start(ioprof_rmfile, 0);
    if (this_io_method == 3) { /* QTAR */
      int exist = 0;
      char *qtarfile = GetQTARFILE(handle, poolno, ppool, &exist);
      int jtbl = LocateTable(table, ppool, 0);
      if (jtbl >= 0) {
	IO_tbl_t *ptbl = &ppool->tbl[jtbl];
	if (!pdb->is_readonly && ptbl->known_size > 0) {
	  if (exist) {
	    int status;
	    if (!ptbl->delete_cmd) {
	      int len = strlen(table) + strlen(qtarfile) + 50;
	      ALLOC(ptbl->delete_cmd, len);
	      sprintf(ptbl->delete_cmd,"qtar -s -d -M -b %d -f %s -m %s", io_bufsize, qtarfile, table);
	    }
	    if (io_verbose == newio_myproc) {
	      fprintf(stderr,"Executing: system(%s)\n",ptbl->delete_cmd);
	      xl__trbk_();
	    }
	    status = system(ptbl->delete_cmd);
	    if (status != 0) {
	      newio_Error32("newio_Open32: Error in deleting member-file via system()",
			    filename, desc, entry, handle, poolno, 0, 0,
			    this_io_method,
			    "newio_Open32: system() QTAR-cmd='%s'",ptbl->delete_cmd);
	    }
	    ppool->file_exist = 1;
	    ptbl->known_size = -1;
	  } /* if (exist) */
	} /* if (!pdb->is_readonly && ptbl->known_size > 0) */
	ptbl->open_mode = NEWIO_OPEN_DELETE;
      } /* if (jtbl >= 0) */
    }
    else {
      remove_file_(filename); /* Make sure the existing file is removed */
    }
    if (io_profile) Profile_newio32_end(ioprof_rmfile, 0);
    if (io_lock) lock_IO(0);  /* Release I/O-lock */
  }

  if (reading && rc == -1) { /* File not found for reading */
    int date_now = 0, time_now = 0;
    /* #1: Magic number */                    if (infolen >= 1) info[0] = ODB_;
    /* #2: Number of rows */                  if (infolen >= 2) info[1] = 0;
    /* #3: Number of cols */                  if (infolen >= 3) info[2] = 0; /* undefined ==> fill it later */
    if (infolen >= 5) codb_datetime_(&date_now, &time_now);
    /* #4: Creation date (YYYYMMDD) */        if (infolen >= 4) info[3] = date_now;
    /* #5: Creation time (HHMMSS) */          if (infolen >= 5) info[4] = time_now;
    /* #6: Modification date (YYYYMMDD) */    if (infolen >= 6) info[5] = date_now;
    /* #7: Modification time (HHMMSS) */      if (infolen >= 7) info[6] = time_now;
    close_too = 0;
  }
  else if (reading) {
    Nbytes += newio_Read32(fp_idx, filename, desc, entry, handle, poolno, info, sizeof(*info), infolen);
  }
  else if (writing && (nrows > 0 || io_write_empty_files)) {
    /* write to a non-empty file */
    Nbytes += newio_Write32(fp_idx, filename, desc, entry, handle, poolno, info, sizeof(*info), infolen);
  }
  else {
    close_too = 0;
  }

  if (close_too) { newio_Close32(fp_idx, filename, dbname, table, desc, entry, handle, poolno); }

  return Nbytes;
}

/* --- New internal I/O structures --- */

PRIVATE int
init_IO_struct(int maxhandle)
{
  if (!db_io) {
    int jdb;
    db_io_size = MAX(1,maxhandle);
    ALLOC(db_io, db_io_size);
    for (jdb=0; jdb<db_io_size; jdb++) {
      IO_db_t *pdb = &db_io[jdb];
      pdb->dbname = NULL;
      pdb->in_use =  0;
      pdb->handle = -1;
      pdb->is_new = -1;
      pdb->is_readonly = -1;
      pdb->io_method = io_method; /* i.e. via ODB_IO_METHOD */
      pdb->npools = 0;
      pdb->pool = NULL;
      pdb->maxpools = 0;
      pdb->poolaccess = NULL;
    }
  }
  return db_io_size;
}


PRIVATE int
end_IO_struct(int handle)
{
  int jdb, jpool; 
  IO_db_t *pdb = NULL;
  int npools;
  
  (void) init_IO_struct(handle);

  /* later: check validity/range-check of the handle & possible existence of the same handle here */

  jdb = handle-1;
  pdb = &db_io[jdb];
  FREE(pdb->dbname);
  pdb->in_use =  0;
  pdb->handle = -1;
  pdb->is_readonly = -1;
  pdb->is_new = -1;
  pdb->io_method = io_method;
  npools = pdb->npools;

  for (jpool=0; jpool<npools; jpool++) {
    int jtbl;
    IO_pool_t *ppool = &pdb->pool[jpool];
    int maxtables = ppool->maxtables;
    for (jtbl=0; jtbl<maxtables; jtbl++) {
      IO_tbl_t *ptbl = &ppool->tbl[jtbl];
      FREE(ptbl->tblname);
      ptbl->known_size = -1;
      /* incore items */
      ptbl->open_mode = NEWIO_OPEN_UNDEF;
      FREE(ptbl->file);
      Free_INCORE(ptbl, 0);
      FREE(ptbl->read_cmd);
      FREE(ptbl->delete_cmd);
      ptbl->mypool = NULL;
    } /* for (jtbl=0; jtbl<maxtables; jtbl++) */
    FREE(ppool->tbl);
    ppool->maxtables = 0;
    ppool->ntables = 0;
    ppool->poolno = 0;
    FREE(ppool->file);
    ppool->file_exist = 0;
    FREE(ppool->last_write_cmd);
    ppool->mydb = NULL;
  } /* for (jpool=0; jpool<npools; jpool++) */

  pdb->npools = 0;
  FREE(pdb->pool);

  pdb->maxpools = 0;
  FREE(pdb->poolaccess);

  return handle;
}

PRIVATE IO_db_t *
start_IO_struct(const char *dbname, 
		int handle, int maxhandle, int io_method_input,
		int maxtables, int is_new, int is_readonly,
		int maxpools, int npools, const int poolnos[])
{
  int jdb, jpool; 
  IO_db_t *pdb = NULL;

  (void) init_IO_struct(maxhandle);

  /* later: check validity/range-check of the handle & possible existence of the same handle here */

  jdb = handle-1;
  pdb = &db_io[jdb];

  if (pdb->in_use == 0) { /* Re-initialization *is* allowed */
    (void) end_IO_struct(handle);
  }
  else { 
    newio_Error32("start_IO_struct: Re-initialization not allowed, since I/O-reqs have already started",
		  dbname, "(re-init)", "(n/a)", handle, -1, 0, 0,
		  io_method_input, NULL);
  }

  pdb->dbname = STRDUP(dbname);
  pdb->in_use = 0;
  pdb->handle = handle;
  pdb->is_readonly = is_readonly;
  pdb->is_new = is_new;
  pdb->io_method = (is_new) ? io_method : io_method_input;
  pdb->npools = npools;
  ALLOC(pdb->pool, npools);
  pdb->maxpools = maxpools;
  CALLOC(pdb->poolaccess, maxpools+1);

  for (jpool=0; jpool<npools; jpool++) {
    int jtbl, poolno;
    IO_pool_t *ppool = &pdb->pool[jpool];
    ppool->mydb = pdb;
    poolno = ppool->poolno = poolnos[jpool];
    if (poolno >= 1 && poolno <= maxpools) {
      pdb->poolaccess[poolno] = jpool;
    }
    else {
      /* basically will trigger an error */
      pdb->poolaccess[poolno] = 2147483647;
    }
    ppool->ntables = 0;
    ppool->maxtables = maxtables;
    ALLOC(ppool->tbl, maxtables);
    for (jtbl=0; jtbl<maxtables; jtbl++) {
      IO_tbl_t *ptbl = &ppool->tbl[jtbl];
      ptbl->mypool = ppool;
      ptbl->tblname = NULL; /* initially */
      ptbl->known_size = -1;
      ptbl->updated = 0;
      /* incore items */
      ptbl->open_mode = NEWIO_OPEN_UNDEF; /* initially */
      ptbl->file = NULL; /* initially */
      Free_INCORE(ptbl, 0);
      ptbl->read_cmd = NULL; /* initially */
      ptbl->delete_cmd = NULL; /* initially */
    } /* for (jtbl=0; jtbl<maxtables; jtbl++) */
    ppool->file = NULL; /* initially */
    ppool->file_exist = 0; /* initially */
    ppool->last_write_cmd = NULL; /* initially */
  } /* for (jpool=0; jpool<npools; jpool++) */

  return pdb;
}

/*=== Fortran callables ===*/

PUBLIC void
newio_start32_(const char *dbname,
	       const int *handle, const int *maxhandle, const int *io_method_input,
               const int *maxtables, const int *is_new, const int *is_readonly,
               const int *glbNpools, const int *locNpools, const int poolidx[],
               int *rc
	       /* Hidden argument */
	       , int dbname_len)
{
  DECL_FTN_CHAR(dbname);

  ALLOC_FTN_CHAR(dbname);

  init_IOs();

  (void) start_IO_struct(p_dbname, 
			 *handle, *maxhandle, *io_method_input,
			 *maxtables, *is_new, *is_readonly,
			 *glbNpools, *locNpools, poolidx);

  FREE_FTN_CHAR(dbname);

  /* for now */
  *rc = 0;
}

#define SKIP_RUBBISH(p) \
  { while (*p    && (*p == '/' || *p == '@' || *p == ' ')) p++; }
#define NEXT_RUBBISH(p) \
  { while (*p) { if (*p == '/' || *p == '@' || *p == ' ') { *p = '\0'; break; } else p++; } }

PRIVATE char **
TableList(const char table[], int Ntables_in, int *Ntables)
{
  char **t = NULL;
  int m = Ntables_in;
  int n = 0;

  if (table && m > 0) {
    char *p = STRDUP(table);
    CALLOC(t, m);
    while (*p && n < m) {
      char *s, *saved;
      SKIP_RUBBISH(p);
      saved = s = STRDUP(p);
      NEXT_RUBBISH(s);
      SKIP_RUBBISH(s);
      t[n++] = STRDUP(saved);
      p = STRDUP(s+1);
      FREE(saved);
    }
    FREE(p);
  }

  if (Ntables) *Ntables = n;
  return t;
}


PUBLIC void
newio_flush32_(const int *handle,
	       const int *poolno,
	       const int *enforce_to_disk,
	       const int *ntbl,
	       /* Tables in format "/@table1/@tables2/.../"
		  For all tables (currently in memory), use "*" or put *ntables to -1 */
	       const char table[],
	       int *rc
	       /* Hidden argument */
	       , int table_len)
{
  int retcode = 0;
  int Handle = *handle;
  IO_db_t *pdb = &db_io[Handle-1];
  int this_io_method = pdb->io_method;
  int ef2d = *enforce_to_disk;

  /* Use of this "enforcement" not implemented yet */
  if (*enforce_to_disk) {
    ef2d = 1;
  }
  else {
    if (io_keep_incore > 1) ef2d = 0;
  }

  if (pdb->in_use && this_io_method == 3) { /* QTAR-only ... for now */
    int Poolno = *poolno;

    if (Poolno > 0) { 
      /* A specific pool */
      int jpool = pdb->poolaccess[Poolno];
      IO_pool_t *ppool = &pdb->pool[jpool];
      int Ntables = *ntbl;
      int all_tables = (Ntables < 0 || (table_len > 0 && table && *table == '*'));

      if (all_tables) {
	int len = 0;
	int jtbl, ntables = ppool->ntables;
	int nt = 0;

	for (jtbl=0; jtbl<ntables; jtbl++) {
	  IO_tbl_t *ptbl = &ppool->tbl[jtbl];
	  if (!pdb->is_readonly && Take_INCORE(ptbl)) {
	    len += strlen(ptbl->tblname) + 1;
	    nt++;
	  }
	  else {
	    Free_INCORE(ptbl, io_keep_incore);
	  }
	}

	if (len > 0) { /* There is indeed something to write */
	  char *pt = NULL;
	  len += 2;
	  ALLOC(pt, len);
	  strcpy(pt,"/");
	  for (jtbl=0; jtbl<ntables; jtbl++) {
	    IO_tbl_t *ptbl = &ppool->tbl[jtbl];
	    if (Take_INCORE(ptbl)) {
	      strcat(pt,ptbl->tblname);
	      strcat(pt,"/");
	    }
	  }
	  /* Call recursively */
	  newio_flush32_(handle, &Poolno, enforce_to_disk, &nt, pt, &retcode, len);
	  FREE(pt);
	}
      }
      else { /* List of tables only */
	DECL_FTN_CHAR(table);
	int len = 0;
	int n, Ntables = *ntbl;
	int j, m = Ntables;
	char **t = NULL;
	int *jlist = NULL;

	ALLOC_FTN_CHAR(table);
	t = TableList(p_table, m, &Ntables);

	if (io_verbose == newio_myproc) {
	  fprintf(stderr,
	  "newio_flush32_(*handle=%d, *poolno=%d, *ef2d=%d, *ntbl=%d, table[]='%s', *rc=N/A, table_len=%d)\n",
		  *handle, *poolno, ef2d, *ntbl, p_table, table_len);
	  xl__trbk_();
	  fprintf(stderr,"newio_flush32_(): p_table='%s', m=%d, Ntables=%d\n",p_table,m,Ntables);
	  for (j=0; j<Ntables; j++) {
	    fprintf(stderr,"<t[%d]='%s'\n", j, t[j] ? t[j] : NIL);
	  }
	}

	ALLOC(jlist, Ntables);
	n = Ntables;
	for (j=0; j<Ntables; j++) {
	  int jtbl = LocateTable(t[j], ppool, 0);
	  if (jtbl >= 0) jlist[j] = jtbl;
	  else n--;
	} /* for (j=0; j<Ntables; j++) */
	Ntables = n;

	if (io_verbose == newio_myproc) {
	  fprintf(stderr,"newio_flush32_(): p_table='%s', m=%d, Ntables=%d\n",p_table,m,Ntables);
	  for (j=0; j<Ntables; j++) {
	    int jtbl = jlist[j];
	    IO_tbl_t *ptbl = &ppool->tbl[jtbl];
	    fprintf(stderr,">t[%d]='%s', data bytes=%d\n", j, ptbl->tblname, ptbl->n_incore);
	  }
	  TableDump(stderr, ppool);
	}

	for (j=0; j<Ntables; j++) {
	  int jtbl = jlist[j];
	  IO_tbl_t *ptbl = &ppool->tbl[jtbl];
	  if (!pdb->is_readonly && Take_INCORE(ptbl)) {
	    len += strlen(ptbl->tblname) + 5;
	  }
	  else {
	    Free_INCORE(ptbl, io_keep_incore);
	  }
	} /* for (j=0; j<Ntables; j++) */

	if (len > 0) { /* There is indeed something to write */
	  char *qtarfile = GetQTARFILE(Handle, Poolno, ppool, NULL);
	  FILE *fp = NULL;
	  char *cmd = NULL;
	  len += strlen(qtarfile) + 50;
	  /* Make command */
	  ALLOC(cmd, len);
	  sprintf(cmd, "qtar -s -u -M -b %d -f %s", io_bufsize, qtarfile); 
	  for (j=0; j<Ntables; j++) {
	    int jtbl = jlist[j];
	    IO_tbl_t *ptbl = &ppool->tbl[jtbl];
	    if (Take_INCORE(ptbl)) {
	      strcat(cmd, " -m ");
	      strcat(cmd, ptbl->tblname);
	    }
	  } /* for (j=0; j<Ntables; j++) */

	  /* Do write */

	  FREE(ppool->last_write_cmd);
	  ppool->last_write_cmd = STRDUP(cmd);

	  if (io_verbose == newio_myproc) {
	    fprintf(stderr,"Executing: popen(%s, w)\n",cmd);
	    xl__trbk_();
	  }

	  fp = popen(cmd, "w");
	  if (fp) {
	    int fd = fileno(fp);
	    for (j=0; j<Ntables; j++) {
	      int jtbl = jlist[j];
	      IO_tbl_t *ptbl = &ppool->tbl[jtbl];
	      if (Take_INCORE(ptbl)) {
		ll_t dim[DIMLEN/WORDLEN];
		int nwrite;
		if (!ptbl->incore && ptbl->n_incore == 0) { /* write_empty_files -situation */
		  Alloc_INCORE(ptbl, 0, WORDLEN); /* Guarantees one WORDLEN-bytes allocation for "nbytes" */
		}
		dim[0] = ptbl->n_incore; /* no. of DATA bytes */
		dim[1] = ptbl->nrows; /* not up to date yet; to be done */
		dim[2] = ptbl->ncols; /* not up to date yet; to be done */
		memcpy(ptbl->incore, dim, DIMLEN);
		nwrite = WriteData32(fd, ptbl->incore, DIMLEN + ptbl->n_incore); /* All in one go */
		if (nwrite != DIMLEN + ptbl->n_incore) {
		  newio_Error32("newio_flush32_: Unable to write data",
				ptbl->tblname, "(length+data)", "(all)", 
				Handle, Poolno, DIMLEN + ptbl->n_incore, nwrite,
				this_io_method,
				"newio_flush32_: QTAR-cmd='%s'", cmd);
		}
		else {
		  ptbl->known_size = ptbl->n_incore;
		  Free_INCORE(ptbl, io_keep_incore);
		} /* if (nwrite != DIMLEN + ptbl->n_incore) */
	      } /* if (Take_INCORE(ptbl)) */
	    } /* for (j=0; j<Ntables; j++) */
	    pclose(fp);
	    ppool->file_exist = 1;
	  }
	  else {
	    newio_Error32("newio_flush32_: Unable open write-pipe",
			  qtarfile, "(QTAR)", "(write-pipe)", Handle, Poolno, 0, errno,
			  this_io_method,
			  "newio_flush32_: QTAR-cmd='%s'", cmd);
	  }
	  FREE(cmd);
	} /* if (len > 0) */

	FREE(jlist);
	for (j=0; j<m; j++) FREE(t[j]);
	FREE(t);
	FREE_FTN_CHAR(table);
      }
    }
    else {
      /* All pools (that contain something to flush) */
      int jpool, npools = pdb->npools;
      for (jpool=0; jpool<npools; jpool++) {
	IO_pool_t *ppool = &pdb->pool[jpool];
	Poolno = ppool->poolno;
	/* Call recursively (one pool at a time) to simplify coding */
	newio_flush32_(handle, &Poolno, enforce_to_disk, ntbl, table, &retcode, table_len);
      } /* for (jpool=0; jpool<npools; jpool++) */
    }
  }

  *rc = retcode;
}

PUBLIC void
newio_end32_(const int *handle, int *rc)
{
  const char *all = "*";
  const int all_len = 1;
  const int Poolno = -1;
  const int Ntables = -1;
  const int Enforce_to_disk = 1; /* A must */
  int Retcode = 0;
  /* Finish all outstanding I/O */
  newio_flush32_(handle, &Poolno, &Enforce_to_disk, &Ntables, all, &Retcode, all_len);
  (void) end_IO_struct(*handle);
  /* for now */
  *rc = 0;
}
