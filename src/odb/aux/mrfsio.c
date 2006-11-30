#include "hdr.h"

char *
mrfsio_convname(const char *name, 
		int mype)
{
  char *p;

  if (strchr(name,'%')) {
    ALLOC(p, strlen(name) + 20);
    sprintf(p, name, mype);
  }
  else {
    p = STRDUP(name);
  }

  return p;
}


FILE *
mrfsio_fopen(const char *name, 
	     char mode,
	     IObuf *piobuf,
	     int mype,
	     int bufsize,
	     int prealloc, 
	     int extent,
	     int lockstep)
{
  int retlock;
  FILE *fp;
  char *pname = mrfsio_convname(name, mype);

  if (lockstep) MPE_LOCK(&lock_id, &retlock);
  if (mode == 'r') {
    fp = fopen(pname, "r");
  }
  else {
    fp = fopen_prealloc(pname, "w", prealloc, extent);
  }
  if (lockstep) MPE_UNLOCK(&lock_id, &retlock);

  if (!fp) ABEND(pname);

  if (piobuf) {
    FREEIOBUF(piobuf);

    if (mode == 'r') {
      int fs = filesize_by_fp(fp, pname);
  
      if (bufsize == -1) 
	piobuf->len = fs;
      else if (bufsize > 0) {
	piobuf->len = MIN(bufsize, fs);
      }
    }
    else {
      piobuf->len = bufsize;
      /* ??? if (writesize == -1) out.len = myfs; */
    }
    
    if (piobuf->len > 0) {
      SETBUF(fp, piobuf);
    }
  }

  FREE(pname);

  return fp;
}


int
mrfsio_fclose(FILE *fp,
	      IObuf *piobuf,
	      int lockstep)
{
  int retlock;
  int rc;

  if (lockstep) MPE_LOCK(&lock_id, &retlock);
  rc = fclose(fp);
  if (lockstep) MPE_UNLOCK(&lock_id, &retlock);

  if (piobuf) FREEIOBUF(piobuf);

  return rc;
}


int 
mrfsio_fwrite(FILE *fp,
	      const unsigned char *data,
	      int datalen,
	      const char *where,
	      int lockstep)
{
  int retlock;
  int rc;

  if (lockstep) MPE_LOCK(&lock_id, &retlock);
  rc = fwrite(data, sizeof(*data), datalen, fp);
  CHECK_ERROR(where,datalen);
  if (lockstep) MPE_UNLOCK(&lock_id, &retlock);

  return rc;
}


int 
mrfsio_fread(FILE *fp,
	     unsigned char *data,
	     int datalen,
	     const char *where,
	     int lockstep)
{
  int retlock;
  int rc;

  if (lockstep) MPE_LOCK(&lock_id, &retlock);
  rc = fread(data, sizeof(*data), datalen, fp);
  CHECK_ERROR(where,datalen);
  if (lockstep) MPE_UNLOCK(&lock_id, &retlock);

  return rc;
}

