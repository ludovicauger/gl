
/* odbcs_signal.c */

#include "odbcs.h"

#ifdef ODBCS

static const char *Cmd = "";
static int Verbose = 0;
static int Timeout = -1;

extern const char *odb_resource_stamp_(const char *label); /* from ../lib.codb.c */

void
setup_sig(const char *cmd, int timeout, int verbose)
{
  Cmd = STRDUP(cmd);
  Timeout = timeout;
  Verbose = verbose;
}

void
sig_chld(int signo)
{
  pid_t   pid;
  int     status;
  while ( (pid = waitpid(-1, &status, WNOHANG)) > 0) {
    if (status != 0) {
      fprintf(stdout,
	      "%s: child process %d terminated abnormally : status code = %d\n", 
	      odb_resource_stamp_(Cmd), pid, status);
      fflush(stdout);
      if (Verbose) fprintf(stderr,
			   "%s: child process %d terminated (status=%d)\n", 
			   odb_resource_stamp_(Cmd), pid, status);
    }
  }
  return;
}

void
sig_term(int signo)
{
  fprintf(stderr,"%s: received SIGTERM\n", odb_resource_stamp_(Cmd));
  exit(signo);
}

void
sig_int(int signo)
{
  fprintf(stderr,"%s: received SIGINT\n", odb_resource_stamp_(Cmd));
  exit(signo);
}

void
sig_alrm(int signo)
{
  alarm(0);
  fprintf(stderr,
	  "%s: received SIGALRM (reached timeout after %d seconds)\n", 
	  odb_resource_stamp_(Cmd), Timeout);
  exit(signo);
}

#else

void dummy_odbcs_signal() { }

#endif
