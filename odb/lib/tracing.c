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

#ifdef VPP
PRIVATE long long
getstackusage_odb()
{
  extern long long getstackusage_();
  long long stack_now;
  static long long init_stack = 0;
  static int first_time = 1;
  if (first_time) {
    init_stack = getstackusage_();
    first_time = 0;
  }
  stack_now = getstackusage_() - init_stack;
  return stack_now;
}
#endif

PRIVATE char *
trace_stat(boolean final_call)
{
  static char buf[1024];
#ifdef VPP
  extern long long int gethwm_();
#elif defined(SGI)
  PRIVATE long long int gethwm();
  PRIVATE void pr_infos(double *size, double *rssize);
#elif defined(RS6K)
  extern long long int getstk_();
  extern long long int gethwm_();
  extern long long int getrss_();
  extern long long int getcurheap_();
  extern long long int getpag_();
#elif defined(LINUX)
  extern long long int gethwm_();
  extern long long int getrss_();
#else
  int option = 1;
#endif
  double hwm, maxrss, rssnow, stack, paging;
  double wall, cpu;

#ifdef VPP
  hwm = gethwm_();
  maxrss = hwm;
  rssnow = maxrss;
  stack = getstackusage_odb();
  paging = 0;
#elif defined(SGI)
  pr_infos(&hwm, &stack); /* stack is misleading; is actually maxrss for SGI */
  maxrss = stack;
  rssnow = maxrss;
  paging = 0;
#elif defined(RS6K)
  hwm = gethwm_(); 
  maxrss = getrss_();
  rssnow = getcurheap_();
  stack = getstk_();
  paging = getpag_();
#elif defined(LINUX)
  hwm = gethwm_(); 
  maxrss = getrss_();
  rssnow = getrss_();
#else
  hwm = 8.0 * util_ihpstat_(&option);
  maxrss = hwm;
  rssnow = maxrss;
  stack = 0;
  paging = 0;
#endif
  wall = util_walltime_();
  cpu = util_cputime_();

  if (hwm > MEGA || maxrss > MEGA || rssnow > MEGA || stack > MEGA) {
    sprintf(buf,"%.1fM\t%.1fM\t%.1fM\t%.1fM\t%.0f\t%.2f\t%.2f",
	    hwm/MEGA, 
	    maxrss/MEGA, 
	    rssnow/MEGA, 
	    stack/MEGA,
	    paging,
	    wall,
	    cpu);
  }
  else {
    sprintf(buf,"%.1fK\t%.1fK\t%.1fK\t%.1fK\t%.0f\t%.2f\t%.2f",
	    hwm/KILO, 
	    maxrss/KILO, 
	    rssnow/KILO, 
	    stack/KILO,
	    paging,
	    wall,
	    cpu);
  }

  return buf;
}

PUBLIC void
codb_trace_begin_()
{
  if (fp_trace) {
    const char *dtbuf = odb_datetime_(NULL, NULL); /* ptr to a static variable; do NOT free */
    int myproc, tid, pid;
    codb_procdata_(&myproc, NULL, &pid, &tid, NULL);
    fprintf(fp_trace,"%s: ",dtbuf);
    fprintf(fp_trace, "%s : Tracing started on PE#%d, pid=%d [thread#%d].\n", 
	    trace_stat(0), myproc, pid, tid);
  }
}

PUBLIC void
codb_trace_end_()
{
  if (fp_trace) {
    const char *dtbuf = odb_datetime_(NULL, NULL); /* ptr to a static variable; do NOT free */
    int myproc, tid, pid;
    codb_procdata_(&myproc, NULL, &pid, &tid, NULL);
    fprintf(fp_trace,"%s: ",dtbuf);
    fprintf(fp_trace, "%s : Tracing finished on PE#%d, pid=%d [thread#%d].\n",
	    trace_stat(1), myproc, pid, tid);
    fflush(fp_trace);
    if (fp_trace != stderr && fp_trace != stdout) fclose(fp_trace);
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
    const char *dtbuf = odb_datetime_(NULL, NULL); /* ptr to a static variable; do NOT free */
    int tid = get_thread_id_();
    static int numtabs = 0;
    int Handle = *handle;
    int Mode = *mode;
    int j, Numargs = MIN(*numargs, MAXTRACEARGS);
    unsigned char ch;
    DECL_FTN_CHAR(msg);

    ALLOC_FTN_CHAR(msg);

    if (Mode == 1) numtabs++;
    fprintf(fp_trace,"%s: [#%d] ",dtbuf, tid);
    /* for (j=0; j<numtabs; j++) fprintf(fp_trace,"  "); */

    ch = ':';
    if (Mode == 1) ch = '>';
    else if (Mode == 0) ch = '<';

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

    for (j=0; j<Numargs; j++) fprintf(fp_trace," %d",args[j]);
	
    fprintf(fp_trace,"\n");

    FREE_FTN_CHAR(msg);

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
  boolean proceed = 0;
  int myproc;
  char *proc = getenv("ODB_TRACE_PROC");

  codb_trace_end_();
  if (trace_on) *trace_on = 0;

  codb_procdata_(&myproc, NULL, NULL, NULL, NULL);

  if (proc) {
    trace_proc = atoi(proc);
    proceed = (trace_proc == -1 || trace_proc == myproc);
  }

  if (proceed) {
    char *p;
    int rc, unit;
    char *pfile = getenv("ODB_TRACE_FILE");
    if (!pfile) pfile = "stdout"; /* std-output, not std-error to get line buffering */

    if (strequ(pfile,"stderr") || strequ(pfile,"stdout")) {
      fp_trace = strequ(pfile,"stderr") ? stderr : stdout;
    }
    else {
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
	FREE(p);
	return;
      }
      FREE(p);
      
      fp_trace = CMA_get_fp(&unit);
    }
    
    if (fp_trace) {
      codb_trace_begin_();
      if (!trace_atexit_done) {
	atexit(codb_trace_end_);
	trace_atexit_done = 1;
      }
      if (trace_on) *trace_on = 1;
      
      {
	char *x = getenv("ODB_TRACE_FLUSH_FREQ");
	if (x) trace_flush_freq = atoi(x);
      }
    } /* if (fp_trace) */
  } /* if (proceed) */
}

PUBLIC FILE *
ODB_trace_fp()
{
  return fp_trace;
}

PUBLIC int
ODB_debug_print_index()
{
  static int rc = 0;
  static int first_time = 1;
  if (first_time) {
    char *p = getenv("ODB_DEBUG_PRINT_INDEX");
    if (p) rc = atoi(p);
    first_time = 0;
  }
  return rc;
}

PUBLIC void
codb_progress_bar_(const int *iounit,
		   const char *dtname,
		   const int *curpool,
		   const int *maxpool,
		   const int *currows,
		   const int *totalrows,
		   const double *wtime,
		   const int *newline
		   /* Hidden arguments */
		   , int dtname_len)
{
  FILE *fp = stderr;
  double pc = (*curpool > 0 && *maxpool > 0) ? (double)(*curpool)/(*maxpool) : 0;
  int j, ipc;
  DECL_FTN_CHAR(dtname);

  ALLOC_FTN_CHAR(dtname);

  if (*iounit == 6) fp = stdout;
  pc *= 100;
  pc = MAX(0,pc);
  ipc = pc/10;
  if (*newline) { ipc = 10; pc = 100; }
  ipc = MIN(ipc,10);
  pc = MIN(pc,100);
  fprintf(fp,"%8d/%8d rows, %4d/%4d pools in %7.3f secs : +",
	  *currows, *totalrows, *curpool, *maxpool, *wtime);
  for (j=0; j<ipc; j++) fprintf(fp,"=");
  for (j=ipc; j<10; j++) fprintf(fp," ");
  fprintf(fp,"+ : %5.1f%%%c",pc,(*newline) ? '\n' : '\r');
  fflush(fp);
  
  FREE_FTN_CHAR(dtname);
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
