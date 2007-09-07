
/* memmap.c */

/* mmap()'ed I/O : Activate by compiling with -DHAS_MMAP (unless LINUX or RS6K) */

#include "memmap.h"
#include "alloc.h"

memmap_t *
memmap_open_read(int fd, const off_t *Offset, const size_t *Len)
{
  memmap_t *m = NULL;
#ifdef HAS_MMAP
  if (fd >= 0) { /* ok */
    struct stat st;
    if (fstat(fd, &st) == 0) { /* ok */
      caddr_t buf;
      off_t offset = (Offset && *Offset >= 0) ? *Offset : 0;
      size_t len = st.st_size - offset;
      if (Len && *Len >= 0) len = MIN(len, *Len);
      buf = mmap(NULL, len, 
		 PROT_READ, MAP_SHARED,
		 fd, offset);
      if (buf) { /* ok */
	ALLOC(m, 1);
	m->buf = buf;
	m->len = len;
	m->offset = offset;
      }
    }
  }
#endif
  return m;
}

int
memmap_close(memmap_t *m)
{
  int rc = 0;
#ifdef HAS_MMAP
  if (m && m->buf) {
    rc = munmap(m->buf, m->len);
    FREE(m);
  }
#endif
  return rc;
}
