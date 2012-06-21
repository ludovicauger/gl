
/* util_ccode.c */

#include <stdio.h>
#include <string.h>
#include <stdlib.h>

#define FORTRAN_CALL

#ifdef CRAY
#include <fortran.h>
#else
#define _fcd         char *
#define _fcdtocp(x)  x
#endif

#undef MAX
#define MAX(a,b) ( (a) > (b) ? (a) :  (b) )

#define valloc malloc

#define  ALLOC(x,size)    \
 { int bytes = sizeof(*x) * (size); \
   bytes = MAX(bytes, 1); \
   x = valloc(bytes); \
   if (!x) { ODB_error("valloc()", bytes, #x, __FILE__, __LINE__, 1); } }

#define CALLOC(x,size)  { ALLOC(x,size); memset(x,0,sizeof(*(x))*(size)); }

#define FREE(x) { if ((x)) {free((x)); (x) = NULL;} }

#define COPY_TO(to,from_ftn,len) \
{ strncpy((to),_fcdtocp((from_ftn)),(len)); (to)[(len)] = '\0'; }

#define COPY_FROM(to_ftn,from,len) \
{ strncpy(_fcdtocp(to_ftn),(from),(len)); }

#define STRLEN(x) strlen(_fcdtocp(x))

/* Not needed; We use -qextname while linking with Fortran (SS/23.07.2001)
#ifdef RS6K
#define util_cgetenv_  util_cgetenv
#define util_igetenv_  util_igetenv
#define util_abort_    util_abort
#define util_cputime_  util_cputime
#define util_walltime_ util_walltime
#define util_ihpstat_  util_ihpstat
#define util_remove_file_ util_remove_file
#endif
*/

#ifdef CRAY
#define util_cgetenv_  UTIL_CGETENV
#define util_igetenv_  UTIL_IGETENV
#define util_abort_    UTIL_ABORT
#define util_cputime_  UTIL_CPUTIME
#define util_walltime_ UTIL_WALLTIME
#define util_remove_file_ UTIL_REMOVE_FILE
#endif

FORTRAN_CALL
void util_cgetenv_(_fcd envname, _fcd def, _fcd output, 
		  int *actual_len
#ifndef CRAY
		 , int envname_len, int def_len, int output_len
#endif
) 
{
#ifdef CRAY
  int envname_len = _fcdlen(envname);
  int def_len     = _fcdlen(def);
  int output_len  = _fcdlen(output);
#endif
  char *p_envname = NULL;
  char *p;
  char *p_def = NULL;

  ALLOC(p_envname, envname_len+1);

  COPY_TO(p_envname, envname, envname_len);
  p = getenv(p_envname);
  FREE(p_envname);

  if (!p) {
    ALLOC(p_def, def_len+1);
    p = p_def;
    COPY_TO(p_def, def, def_len);
  }

  COPY_FROM(output, p, output_len);

  *actual_len = (strlen(p) < output_len) ? STRLEN(output) : output_len;
  if (*actual_len < output_len) {
    memset(&_fcdtocp(output)[*actual_len],' ',output_len - *actual_len);
  }

  if (p_def) FREE(p_def);
}


FORTRAN_CALL
void util_igetenv_(_fcd envname, int *def, int *output
#ifndef CRAY
		  , int envname_len
#endif
) 
{
#ifdef CRAY
  int envname_len = _fcdlen(envname);
#endif
  char *p_envname = NULL;
  char *p;

  ALLOC(p_envname, envname_len+1);

  COPY_TO(p_envname, envname, envname_len);
  p = getenv(p_envname);

  *output = p ? atoi(p) : *def;
  
  FREE(p_envname);
}


FORTRAN_CALL
void util_remove_file_(_fcd file, int *rc
#ifndef CRAY
		  , int file_len
#endif
) 
{
#ifdef CRAY
  int file_len = _fcdlen(file);
#endif
  char *p_file = NULL;

  ALLOC(p_file,file_len+1);

  COPY_TO(p_file, file, file_len);

  *rc = remove(p_file);
  
  FREE(p_file);
}

FORTRAN_CALL
void util_abort_()
{
  abort();
  /* exit(35); */
}

/* Portable CPU-timer (User + Sys) ; also WALL CLOCK-timer */

#include <unistd.h>
#include <sys/types.h>
#include <sys/times.h>
#include <sys/param.h>

#include <time.h>

extern clock_t times (struct tms *buffer);
#define clock_ticks ( (double) sysconf(_SC_CLK_TCK) )

FORTRAN_CALL
double util_cputime_()
{
  struct tms tbuf;
  (void) times(&tbuf);

  return (tbuf.tms_utime + tbuf.tms_stime +
          tbuf.tms_cutime + tbuf.tms_cstime) / clock_ticks; 
}

#include <sys/time.h>

#ifndef VPP
FORTRAN_CALL
double util_walltime_()
{
  static double time_init = 0;
  double time_in_secs;
  struct timeval tbuf;
  if (gettimeofday(&tbuf,NULL) == -1) perror("UTIL_WALLTIME");

  if (time_init == 0) time_init = 
    (double) tbuf.tv_sec + (tbuf.tv_usec / 1000000.0);

  time_in_secs = 
  (double) tbuf.tv_sec + (tbuf.tv_usec / 1000000.0) - time_init;

  return time_in_secs;
}
#else 
/* VPP */
FORTRAN_CALL
double util_walltime_() 
{
  double w, time_in_secs;
  static double wallref = 0;
  extern FORTRAN_CALL gettod_(double *);
  if (wallref == 0) gettod_(&wallref);
  gettod_(&w);
  time_in_secs = (w - wallref) * 0.000001;
  return time_in_secs;
}
#endif


#ifndef CRAY

#include <sys/time.h>
#include <sys/resource.h>

#ifdef VPP

#include <sys/types.h>
#include <sys/param.h>
#include <sys/signal.h>
#include <sys/fault.h>
#include <sys/syscall.h>
#include <sys/procfs.h>
#include <sys/proc.h>
#include <fcntl.h>

static int fujitsu_getrusage(int who, struct rusage *rusage)
{
  int rc = -1;

  if (rusage) rusage->ru_maxrss = 0;

  if (who == RUSAGE_SELF && rusage) {
    static int maxrss =  0;
    static int oldpid = -1;
    static char procfile[20] = "";
    static char *pf = NULL;
    /* static prpsinfo_t ps; */
    static proc_t proc;
    int pid = getpid();
    static int fildes = -1;
    unsigned int size;

    if (oldpid != pid) {
      oldpid = pid;
      maxrss = 0;
      pf = NULL;
    }

    if (!pf) {
      sprintf(procfile,"/proc/%d",pid);
      pf = procfile;
      fildes = open(procfile, O_RDONLY);
    }

    if (fildes == -1) return rc;

    /*
    if (ioctl(fildes, PIOCPSINFO, &ps) == -1) {
      perror("ioctl@fujitsu_getrusage(PIOCPSINFO)");
      return rc;
    }
    */

    if (ioctl(fildes, PIOCGETPR, &proc) == -1) {
      perror("ioctl@fujitsu_getrusage(PIOCGETPR)");
      return rc;
    }

    size  = /* ps.pr_usevpmem + */ proc.p_brksize + proc.p_stksize;
    if (size > maxrss) maxrss = size;
    rusage->ru_maxrss = maxrss;

    /* close(fildes); */
    rc = 0;
  }
  return rc;
}
#endif /* VPP */

FORTRAN_CALL
int util_ihpstat_(int *option)
{
  int ret_value = 0;

#if defined(SGI) || defined(VPP)
  if (*option == 1) {
    struct rusage rusage;
#ifdef SGI
    int pagesize = 1024;
    getrusage(0, &rusage);
#endif
#ifdef VPP
    int pagesize = 1; /* getpagesize() */
    fujitsu_getrusage(0, &rusage);
#endif
    ret_value = (rusage.ru_maxrss * pagesize + 7) / 8; /* In 8 byte words */
  }
#endif /* SGI or VPP */

  return ret_value;
}

#endif /* not def CRAY */

