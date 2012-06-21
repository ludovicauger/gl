#include "odb.h"

#ifdef VPP
#include <ucontext.h>
#endif

/* Error trapping */

static char *abfunc_name = NULL;

PRIVATE int Myproc = 0;
PRIVATE int Nproc = 0;
PRIVATE int Pid = 0;

PUBLIC void
ODB_packing_setup(int *Prtmsg, int *Threshold, double *Factor)
{
  static int prtmsg = 0;
  static int threshold = 8192;
  static double factor = 2.0;
  static boolean first_time = 0;
  if (!first_time) {
    char *p;
    p = getenv("ODB_PACK_PRTMSG");
    if (p) {
      prtmsg = atoi(p);
      prtmsg = MAX(0,prtmsg);
    }
    p = getenv("ODB_PACK_THRESHOLD");
    if (p) {
      threshold = atoi(p);
      threshold = MAX(0,threshold);
    }
    p = getenv("ODB_PACK_FACTOR");
    if (p) {
      factor = atof(p);
      factor = MAX(0,factor);
    }
    first_time = 1;
  }
  if (Prtmsg) *Prtmsg = prtmsg;
  if (Threshold) *Threshold = threshold;
  if (Factor)    *Factor = factor;
}

PUBLIC void
codb_procdata_(int *myproc,
	       int *nproc,
	       int *pid)
{
  if (myproc) *myproc = Myproc;
  if (nproc)  *nproc  = Nproc;
  if (pid)    *pid    = Pid;
}

PUBLIC void
codb_init_(const int *myproc, 
	   const int *nproc)
{
  Myproc = *myproc;
  Nproc  = *nproc;
  Pid = getpid();
  if (Nproc > 1) {
    /* Line-bufferize stderr when Nproc > 1 to avoid less messy outputs */
    static char buf[BUFSIZ+8];
    int rc = setvbuf(stderr, buf, _IOLBF, BUFSIZ);
    if (rc != 0) {
      /* Report problem; do not abort for this */
      perror("codb_init_(): setvbuf(stderr) failed");
    }
  }
}


PUBLIC void 
codb_register_abort_func_(const char *name,
                          /* Hidden arguments */
                          int name_len)
{
  DECL_FTN_CHAR(name);
  ALLOC_FTN_CHAR(name);
  if (abfunc_name) FREE(abfunc_name);
  ALLOC(abfunc_name,strlen(p_name)+1);
  strcpy(abfunc_name,p_name);
  FREE_FTN_CHAR(name);
}


#if defined(SGI) || defined(RS6K)
PUBLIC void 
errtra_()
{
  char *p = getenv("ODB_ERRTRA");
  int value = p ? atoi(p) : 0;
  if (value > 0) {
    char cmd[1024];
#ifdef SGI
    static char def[] = "/usr/bin/echo where | /usr/bin/dbx -c /dev/null -p";
#endif
#ifdef RS6K
    static char def[] = "/usr/bin/echo where | /usr/bin/dbx -c /dev/null -F -x -a";
#endif
    char *x = getenv("ODB_ERRTRA_CMD");
    boolean x_given = 0;
    if (!x) x = def;
    else x_given = 1;
    sprintf(cmd,"%s %d",x,getpid());
    if (x_given) fprintf(stderr,"\nerrtra_(): Executing '%s' ...\n",cmd);
    fflush(stderr);
    fflush(stdout);
    system(cmd);
    fflush(stderr);
    fflush(stdout);
  }
}
#endif


PUBLIC void
codb_abort_func_(const char *msg,
		 /* Hidden arguments */
		 int msg_len)
{
  char *messy_output = getenv("ODB_MESSY_OUTPUT");
  int enforce = 1;
  static boolean trace_done = 0;
  ODB_iolock(-1); /* To avoid messy tracebacks */
  if (messy_output) {
    int imessy = atoi(messy_output);
    if (imessy > 0) {
      print_forfunc_(&enforce, msg, msg_len);
      ctxdebug_(&enforce, msg, msg_len);
      cmdb_debug_(&enforce, msg, msg_len);
      codb_print_vars_(&enforce, msg, msg_len);
    }
  }
  
  if (!trace_done) {
#if defined(SGI) || defined(RS6K)
    errtra_();
#endif
#ifdef VPP
    _TraceCalls(NULL);
#endif
    trace_done = 1;
  }

  ODB_iolock(-1);
  if (abfunc_name && strequ(abfunc_name,"cmpl_abort")) {
    extern void cmpl_abort_(const char s[], 
			    /* Hidden arguments */
			    int slen);
    fprintf(stderr,
	    "%s: Calling abort function '%s' on PE#%d (pid=%d)\n",
	    "codb_abort_func_()", abfunc_name, Myproc, Pid);
#ifdef VPP
    sleep(5);
#endif
    cmpl_abort_(msg, msg_len);
  }
  abort(); /* No bail outs ! */
}


PRIVATE void 
signal_abort(int sig
#ifdef VPP
	     , siginfo_t *si, ucontext_t *uctext
#endif
	     )
{
  char msg[128];
  if (sig != SIGBUS  && 
      sig != SIGSEGV &&
      sig != SIGILL  && 
#if !defined(LINUX)
      sig != SIGEMT  && 
#endif
      sig != SIGFPE) {
    signal(sig, SIG_IGN);
  }
#ifdef VPP
  _TraceCalls(uctext);
#endif
  sprintf(msg,"signal_abort(): Received signal#%d (PE#%d). Aborting ... ",sig,Myproc);
  fprintf(stderr,"%s\n",msg);
  {
    FILE *fp = ODB_trace_fp();
    if (fp) {
      ODB_Trace TracE;
      TracE.handle = -1;
      TracE.mode = -1;
      TracE.msg = msg;
      TracE.msglen = strlen(msg);
      TracE.args[0] = sig;
      TracE.numargs = 1;
      codb_trace_(&TracE.handle, &TracE.mode,
		  TracE.msg, TracE.args, &TracE.numargs, TracE.msglen);
      fflush(fp);
    }
  }
  codb_abort_func_(msg, strlen(msg));
}


PUBLIC void
codb_set_signals_()
{
  static boolean done = 0;
  if (!done) {
#ifdef VPP
    int catch_signals = 0; /* By default on VPP do NOT catch signals */
#else
    int catch_signals = 1;
#endif
    char *env = getenv("ODB_CATCH_SIGNALS");
    if (env) {
      catch_signals = atoi(env);
      catch_signals = MAX(0,catch_signals);
    }
    if (catch_signals) {
      signal(SIGBUS, signal_abort);
      signal(SIGSEGV, signal_abort);
      signal(SIGILL, signal_abort);
#if !defined(LINUX)
      signal(SIGEMT, signal_abort);
#endif
      /* signal(SIGFPE, signal_abort); */
      signal(SIGTRAP, signal_abort);
      signal(SIGINT, signal_abort);
      signal(SIGQUIT, signal_abort);
      signal(SIGTERM, signal_abort);
      signal(SIGIO, signal_abort);
      signal(SIGABRT, signal_abort);
      signal(SIGXCPU, signal_abort);
      signal(SIGCHLD, SIG_IGN);
    }
    done = 1;
    {
      FILE *fp = ODB_trace_fp();
      if (fp) {
	fprintf(fp,">> Library compiled on %s  %s\n",__DATE__,__TIME__);
	if (catch_signals) fprintf(fp,">> Signals will be caught\n");
      }
    }
  }
}

/* Make certain ($#*@?!) dynamic linkers happy ! */

void
exec_dummy(int dummy, ...) { }

void 
cdummy_load_()
{
  int dummy = 0;
  exec_dummy(dummy, ODB_iolock);
  exec_dummy(dummy, ODB_unpack_UINT);
  exec_dummy(dummy, ODB_pack_DBL);
  exec_dummy(dummy, ODB_packing_on);
  exec_dummy(dummy, ODB_add_funcs);
  exec_dummy(dummy, ODB_get_packing_consts);
  exec_dummy(dummy, ODB_pack_INT);
  exec_dummy(dummy, ODB_error);
  exec_dummy(dummy, ODB_packing_setup);
  exec_dummy(dummy, ODB_pack_UINT);
  exec_dummy(dummy, ODB_min_alloc);
  exec_dummy(dummy, ODB_unpack_INT);
  exec_dummy(dummy, ODB_trace_fp);
  exec_dummy(dummy, ODB_unpack_DBL);
  exec_dummy(dummy, ODB_getval_var);
  exec_dummy(dummy, ODB_WildCard);
}


/* Some dirty hacks to get the F90-level working */

#if defined(VPP) || defined(SUN4) || defined(HPPA) || defined(ALPHA) || defined(RS6K) 
void 
putenv_(const char *s, 
	int slen) 
{
  char *p = NULL;
  ALLOC(p, slen+1);
  strncpy(p,s,slen); 
  p[slen]='\0';
  putenv(p); 
  /* FREE(p); */
}
#endif

#if defined(SUN4) || defined(HPPA) || defined(RS6K)
int pause_() { return pause(); }
#endif

#if defined(HPPA) || defined(RS6K)
int kill_(int *pid, int *sig) { return kill(*pid,*sig); }
#endif

#if defined(HPPA)
int getpid_() { return getpid(); }
#endif

#if defined(HPPA)
int signal_(int *sig, void (*func)(int), int *mode)
{ 
  return (func != NULL) ? 
    signal(*sig, func) : 
      signal(*sig, (void (*)(int))(*mode));
}
#endif

#if defined(VPP_SYSTEM_call)
int 
system(const char *string)  
{
  extern int system_(const char *, int);
  return system_(string, strlen(string)); /* Use Fortran system_ */
}
#endif
