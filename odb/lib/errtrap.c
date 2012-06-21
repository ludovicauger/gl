#include "odb.h"
#include "pcma_extern.h"

#ifdef VPP
#include <ucontext.h>
#endif

#ifdef RS6K
#include <ucontext.h>
extern void xl__trbk_();
extern void xl__trce_(int sig, siginfo_t *si, ucontext_t *uctext); /* A good guess ? */
#endif

/* Error trapping */

XPRIVATE char *abfunc_name = NULL;

XPRIVATE int Myproc = 0;
XPRIVATE int Nproc = 0;
XPRIVATE int Pid = 0;
XPRIVATE int Ppid = 0;

PUBLIC void
ODB_packing_trace(int mode,
		  const char *type, const char *name, const char *table,
		  int pmethod, int pmethod_from_datatype,
		  int dlen, int sizeof_dlen, int pdlen)
{
  FILE *fp = ODB_trace_fp();
  if (fp) {
    int packed = pdlen;
    int unpacked = dlen * sizeof_dlen;
    double ratio;
    ODB_Trace TracE;

    TracE.handle = -1; /* Irrelevant and/or unknown */
    TracE.mode = mode;
    TracE.msg = NULL;
    TracE.msglen = 64;
    TracE.numargs = 6;

    TracE.args[0] = pmethod;
    TracE.args[1] = pmethod_from_datatype;
    TracE.args[2] = dlen;
    TracE.args[3] = sizeof_dlen;
    TracE.args[4] = packed;
    TracE.args[5] = unpacked;
    
    ratio = PKRATIO(unpacked, packed);
    
    if (TracE.mode == 0) {
      TracE.msglen += strlen(type) + strlen(name) + strlen(table);
      ALLOC(TracE.msg, TracE.msglen);
      sprintf(TracE.msg, "Unpacking(%s:%s@%s,%.2f%%)", type, name, table, ratio);
    }
    else if (TracE.mode == 1) {
      TracE.msglen += strlen(type) + strlen(name) + strlen(table);
      ALLOC(TracE.msg, TracE.msglen);
      sprintf(TracE.msg, "Packing(%s:%s@%s,%.2f%%)", type, name, table, ratio);
    }
    else if (TracE.mode == 2) {
      TracE.msglen += strlen(type) + strlen(name) + strlen(table);
      ALLOC(TracE.msg, TracE.msglen);
      sprintf(TracE.msg, "Enforced packing(%s:%s@%s,%.2f%%)", type, name, table, ratio);
    }
    else {
      return;
    }

    codb_trace_(&TracE.handle, &TracE.mode,
		TracE.msg, TracE.args, &TracE.numargs, TracE.msglen);
    
    FREE(TracE.msg);
  }
}

PUBLIC int
ODB_packing(const int *packing_method)
{
  static boolean first_time = 1;
  static int packing = 1;
  static int done[1+MAXPACKINGMETHOD];
  static int mapped2[1+MAXPACKINGMETHOD];
  int rc;

  if (first_time) {
    int j;
    char *p = getenv("ODB_PACKING");
    int value = p ? atoi(p) : packing;
    packing = (value == 0) ? 0 : packing;
    for (j=0; j<=MAXPACKINGMETHOD; j++) {
      done[j] = 0;
      /* By default method given in *packing_method maps to the same number ;
	 Can be altered via environment setting "ODB_PACKING_MAP_<method>=<alternate_method>",
	 where the <method> is the default method >=0 mapped to use <alternate_method>, >=0;
	 Note that also the no-packing (method=0) can be altered to get mapped into 
	 method=3, say.
       */
      mapped2[j] = j; 
    }
    first_time = 0;
  }

  rc = packing;

  if (packing_method) {
    int pmethod = *packing_method;
    rc = pmethod;
    if (pmethod >= 0 && pmethod <= MAXPACKINGMETHOD) {
      if (!done[pmethod]) {
	char env[64];
	char *p;
	int alternate_method = pmethod;
	sprintf(env,"ODB_PACKING_MAP_%d",pmethod);
	p = getenv(env);
	if (p) alternate_method = atoi(p);
	alternate_method = MAX(0,alternate_method);
	alternate_method = MIN(alternate_method,MAXPACKINGMETHOD);
	rc = mapped2[pmethod] = alternate_method;
	done[pmethod] = 1;
	if (Myproc == 1) {
	  if (p) {
	    fprintf(stderr,
		    "***Warning: Packing method#%d maps to method#%d, since environment variable %s=%s\n",
		    pmethod, alternate_method, env, p);
	  }
	} /* if (Myproc == 1) */
      }
      else {
	rc = mapped2[pmethod];
      } /* if (!done[pmethod]) else ... */
    } /* if (pmethod >= 0 && pmethod <= MAXPACKINGMETHOD) */
  } /* if (packing_method) */

  return rc;
}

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
  Ppid = getppid();
  if (Nproc > 1) {
    /* Line-bufferize stderr when Nproc > 1 to avoid messy outputs */
    int rc = 0;
    char *buf = NULL;
    ALLOC(buf, BUFSIZ+8);
    rc = setvbuf(stderr, buf, _IOLBF, BUFSIZ);
    if (rc != 0) {
      /* Report problem; do not abort for this */
      perror("codb_init_(): setvbuf(stderr) failed");
    }
  }
  setup_sort_(NULL, NULL);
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


#if defined(SGI) || defined(RS6K_OLD)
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
#ifdef RS6K_OLD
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

#ifdef RS6K
PUBLIC void 
errtra_()
{
  xl__trbk_();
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

#ifdef RS6K
PRIVATE void
trce_alarm(int sig)
{
  if (sig == SIGALRM) {
    fflush(stdout);
    fflush(stderr);
    raise(SIGKILL);
  }
}

PUBLIC void 
my_xl__trce_(int sig, siginfo_t *si, ucontext_t *uctext)
{
  extern long long int gethwm_();
  long long int maxmem = gethwm_();
  int tid = get_thread_id_();

  maxmem /= 1048576U;
  fprintf(stderr,
	  "my_xl__trce_(): Received signal#%d (PE#%d, tid#%d). Maxmem: %d MB. Aborting ...\n",
	  sig,Myproc,tid,(int)maxmem);
  signal(SIGALRM, trce_alarm);
  alarm(5);
  xl__trce_(sig, si, uctext);
  raise(SIGKILL); /* you are not supposed to get here */
}

PUBLIC void 
my_xl__trce(int sig, siginfo_t *si, ucontext_t *uctext)
{
  my_xl__trce_(sig, si, uctext); /* for non -qextname cases in Fortran */
}
#endif

PRIVATE void 
signal_abort(int sig
#ifdef VPP
	     , siginfo_t *si, ucontext_t *uctext
#endif
#ifdef RS6K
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
#ifdef RS6K
  my_xl__trce_(sig, si, uctext);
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

#define SIGNAL_ABORT signal_abort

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
      signal(SIGBUS, SIGNAL_ABORT);
      signal(SIGSEGV, SIGNAL_ABORT);
      signal(SIGILL, SIGNAL_ABORT);
#if !defined(LINUX)
      signal(SIGEMT, SIGNAL_ABORT);
#endif
      /* signal(SIGFPE, SIGNAL_ABORT); */
#if !defined(RS6K)
      signal(SIGTRAP, SIGNAL_ABORT);
#endif
      signal(SIGINT, SIGNAL_ABORT);
      signal(SIGQUIT, SIGNAL_ABORT);
      signal(SIGTERM, SIGNAL_ABORT);
      signal(SIGIO, SIGNAL_ABORT);
      signal(SIGABRT, SIGNAL_ABORT);
      signal(SIGXCPU, SIGNAL_ABORT);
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

PUBLIC void
codb_ignore_alarm_()
{
  signal(SIGALRM, SIG_IGN);
}

PRIVATE void
catch_alarm(int sig)
{
  if (sig == SIGALRM) codb_ignore_alarm_();
}

PUBLIC void
codb_catch_alarm_(int *sig)
{
  catch_alarm(*sig);
}

PUBLIC void
codb_set_alarm_()
{
  signal(SIGALRM, catch_alarm);
}

PUBLIC void
codb_send_alarm_(int *pid)
{
  kill(*pid, SIGALRM);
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
  exec_dummy(dummy, ODB_packing);
  exec_dummy(dummy, ODB_add_funcs);
  exec_dummy(dummy, ODB_get_packing_consts);
  exec_dummy(dummy, ODB_pack_INT);
  exec_dummy(dummy, ODB_error);
  exec_dummy(dummy, ODB_packing_setup);
  exec_dummy(dummy, ODB_packing_trace);
  exec_dummy(dummy, ODB_pack_UINT);
  exec_dummy(dummy, ODB_min_alloc);
  exec_dummy(dummy, ODB_inc_alloc);
  exec_dummy(dummy, ODB_unpack_INT);
  exec_dummy(dummy, ODB_trace_fp);
  exec_dummy(dummy, ODB_unpack_DBL);
  exec_dummy(dummy, ODB_getval_var);
  exec_dummy(dummy, ODB_WildCard);
}

/* Some dirty hacks to get the F90-level working (needed at MF!!)*/

#if defined(VPP5000) || defined(HPPA)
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

