#include "odb.h"

/* Run-time tracing stuff */

PRIVATE FILE *fp_trace = NULL;
PRIVATE boolean trace_atexit_done = 0;
PRIVATE int trace_flush_freq = 0;
PRIVATE int trace_proc = -1;


/* from libifsaux.a */
extern double util_walltime_();        /* Wall clock time in seconds */
extern double util_cputime_();         /* CPU-times (user+system+child(s)) in seconds */
extern int util_ihpstat_(int *option); /* Peak memory usage in 8 byte words */

#define KILO 1024U
#define MEGA 1048576U

PRIVATE char *
trace_stat(boolean final_call)
{
  static unsigned int called = 0;
  static char buf[1024];
#ifdef VPP
  extern int gethwm_();
  extern int getstackusage_();
#elif defined(SGI)
  PRIVATE int gethwm();
  PRIVATE void pr_infos(double *size, double *rssize);
#else
  int option = 1;
#endif
  static double prevhwm = -1, prevstack = -1;
  double hwm, stack;
  double wall, cpu;

#ifdef VPP
  hwm = gethwm_();
  stack = getstackusage_();
  wall = util_walltime_();
  cpu = util_cputime_();
#elif defined(SGI)
  /*
     hwm = gethwm(); 
     stack = 0;
  */
  pr_infos(&hwm, &stack);
  wall = util_walltime_();
  cpu = util_cputime_();
#else
  hwm = 8.0 * util_ihpstat_(&option);
  stack = 0;
  wall = util_walltime_();
  cpu = util_cputime_();
#endif

  called++;

  if (final_call || 
      called%100 == 0 ||
      hwm != prevhwm || stack != prevstack) {
    if (hwm > MEGA || stack > MEGA) {
      sprintf(buf,"%6.1fM %6.1fM %9.2f %9.2f",
	      hwm/MEGA, 
	      stack/MEGA,
	      wall,
	      cpu);
    }
    else {
      sprintf(buf,"%6.1fK %6.1fK %9.2f %9.2f",
	      hwm/KILO, 
	      stack/KILO,
	      wall,
	      cpu);
    }
    prevhwm = hwm;
    prevstack = stack;
  }
  else {
    sprintf(buf,"%7s %7s %9.2f %9.2f",
	    "=  ",
	    "=  ",
	    wall,
	    cpu);
  }

  return buf;
}

PUBLIC void
codb_trace_begin_()
{
  if (fp_trace) {
    int myproc, tid, pid;
    tid = get_thread_id_();
    pid = getpid();
    codb_procdata_(&myproc, NULL, NULL);
    fprintf(fp_trace,"%s: ",codb_datetime_(NULL, NULL));
    fprintf(fp_trace, "%s : Tracing started on PE#%d, pid=%d [thread#%d].\n", 
	    trace_stat(0), myproc, pid, tid);
  }
}

PUBLIC void
codb_trace_end_()
{
  if (fp_trace) {
    int myproc, tid, pid;
    codb_procdata_(&myproc, NULL, NULL);
    tid = get_thread_id_();
    pid = getpid();
    fprintf(fp_trace,"%s: ",codb_datetime_(NULL, NULL));
    fprintf(fp_trace, "%s : Tracing finished on PE#%d, pid=%d [thread#%d].\n",
	    trace_stat(1), myproc, pid, tid);
    fclose(fp_trace);
    fp_trace = NULL;
  }
}


PUBLIC void
codb_trace_(const int  *handle,
	    const int  *mode,
	    const char *msg,
	    const int   args[],
	    const int  *numargs,
	    /* Hidden arguments */
	    int msg_len)
{
  if (fp_trace) {
    int tid = get_thread_id_();
    static int numtabs = 0;
    int Handle = *handle;
    int Mode = *mode;
    int j, Numargs = MIN(*numargs, MAXTRACEARGS);
    unsigned char ch;
    DECL_FTN_CHAR(msg);

    if (Mode == 1) numtabs++;
    fprintf(fp_trace,"%s: [#%d] ",codb_datetime_(NULL, NULL), tid);
    /* for (j=0; j<numtabs; j++) fprintf(fp_trace,"  "); */

    ch = ':';
    if (Mode == 1) ch = '>';
    else if (Mode == 0) ch = '<';

    ALLOC_FTN_CHAR(msg);
    if (Handle >= 0) {
      fprintf(fp_trace,
	      "%s %c %d %s", 
	      trace_stat(0), 
	      ch, Handle, p_msg);
    }
    else {
      fprintf(fp_trace,
	      "%s %c %s", 
	      trace_stat(0), 
	      ch, p_msg);
    }
    FREE_FTN_CHAR(msg);

    for (j=0; j<Numargs; j++) fprintf(fp_trace," %d",args[j]);
	
    fprintf(fp_trace,"\n");

    if (trace_flush_freq > 0) {
      static uint callno = 0;
      callno++;
      if (callno%trace_flush_freq == 0) fflush(fp_trace);
    }

    if (Mode == 0) numtabs--;
  }
}


PUBLIC void
codb_trace_init_(int *trace_on)
{
  char *pfile = getenv("ODB_TRACE_FILE");

  *trace_on = 0;

  if (pfile) {
    char *proc = getenv("ODB_TRACE_PROC");
    int myproc;
    boolean proceed = 1;

    codb_trace_end_();

    codb_procdata_(&myproc, NULL, NULL);

    if (proc) {
      trace_proc = atoi(proc);
      proceed = (trace_proc == -1 || trace_proc == myproc);
    }

    if (proceed) {
      char *p;
      int rc, unit;

      if (strchr(pfile,'%')) {
	ALLOC(p,strlen(pfile) + 20);
	sprintf(p,pfile,myproc);
      }
      else {
	p = STRDUP(pfile);
      }
      cma_open_(&unit, p, "w", &rc, strlen(p), 1);
      if (rc < 1) {
	perror(p);
	return;
      }
      FREE(p);
      
      fp_trace = CMA_get_fp(&unit);
      
      if (fp_trace) {
	codb_trace_begin_();
	if (!trace_atexit_done) {
	  atexit(codb_trace_end_);
	  trace_atexit_done = 1;
	}
	*trace_on = 1;
	
	{
	  char *x = getenv("ODB_TRACE_FLUSH_FREQ");
	  if (x) trace_flush_freq = atoi(x);
	}
      } /* if (fp_trace) */
    } /* if (proceed) */
  }
}

PUBLIC FILE *
ODB_trace_fp()
{
  return fp_trace;
}


#ifdef SGI
  /* A few hacks for SGI, since getrusage() does not work ... sigh !! */

PRIVATE int
gethwm_()
{
  extern void *sbrk(int);
  extern int _etext[];
  int *p = sbrk(0);
  int rc = (p - _etext)*sizeof(int);
  return rc;
}

#include <stdio.h>
#include <unistd.h>
#include <sys/types.h>
#include <sys/signal.h>
#include <sys/fault.h>
#include <sys/syscall.h>
#include <sys/procfs.h>
#include <fcntl.h>

PRIVATE void
pr_infos(double *size, double *rssize)
{
  static int pid = -1;
  static int fildes = -1;
  static int pagesize = 1;
  static prpsinfo_t psinfo;

  if (size)   *size = 0;
  if (rssize) *rssize = 0;

  if (pid == -1) {
    char procfile[40];
    pid = getpid();
    sprintf(procfile,"/proc/%10.10d",pid);
    fildes = open(procfile, O_RDONLY);
    pagesize = getpagesize();
  }

  if (fildes == -1) return;

  if (ioctl(fildes, PIOCPSINFO, &psinfo) == -1) return;
  
  if (size  ) *size   = psinfo.pr_size * pagesize;
  if (rssize) *rssize = psinfo.pr_rssize * pagesize;
}

#endif
