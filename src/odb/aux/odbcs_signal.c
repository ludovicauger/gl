
/* odbcs_signal.c */

#include "odbcs.h"

#ifdef ODBCS

static const char *Cmd = "";
static int Verbose = 0;
static int Timeout = -1;
static pid_t Pid = -1;

void
setup_sig(const char *cmd, int timeout, int verbose)
{
  if (cmd) Cmd = STRDUP(cmd);
  Timeout = timeout;
  Verbose = verbose;
  Pid = getpid();
}

void
sig_chld(int signo)
{
  pid_t   pid;
  int     status;
  while ( (pid = waitpid(-1, &status, WNOHANG)) > 0) {
    if (status != 0) {
      fprintf(stdout,
	      "%s[%d]: child process %d terminated abnormally : status code = %d\n", 
	      Cmd, Pid, pid, status);
      fflush(stdout);
      if (Verbose) fprintf(stderr,
			   "%s[%d]: child process %d terminated (status=%d)\n", 
			   Cmd, Pid, pid, status);
    }
  }
  return;
}

void
sig_term(int signo)
{
  fprintf(stderr,"%s[%d]: received SIGTERM\n", Cmd, Pid);
  exit(signo);
}

void
sig_int(int signo)
{
  fprintf(stderr,"%s[%d]: received SIGINT\n", Cmd, Pid);
  exit(signo);
}

void
sig_alrm(int signo)
{
  alarm(0);
  fprintf(stderr,"%s[%d]: received SIGALRM (reached timeout %d secs)\n", Cmd, Pid, Timeout);
  exit(signo);
}

#else

void dummy_odbcs_signal() { }

#endif
