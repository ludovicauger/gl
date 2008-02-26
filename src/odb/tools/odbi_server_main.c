
/* odbi_server_main.c */

/* Usage: odbi_server.x -p port_number (default=11998 and must be between MIN_PORT & MAX_PORT)
                        -n listening_queue_length (the default backlog is 64)
			-i       (ignore SIGCHLD)
			-t timeout_in_seconds (for idling/waiting input from the client; def=600 secs)
			-v       (verbose)
*/

#include "odbcs.h"

#ifdef ODBCS

#define SERVER_FLAGS "in:p:t:v"

#define MIN_PORT 10000
#define MAX_PORT 20000

extern const char *odb_resource_stamp_(const char *label); /* from ../lib.codb.c */

int 
main(int argc, char *argv[])
{
  char                *cmd = argv[0];
  int                  serv_port = 11998;
  int                  ignore_sig_chld = 0;
  int                  listenq = 64;
  int                  listenfd, connfd;
  int                  timeout = 600;
  int                  verbose = 0;
  pid_t                childpid, pid = getpid();
  socklen_t            clilen;
  struct sockaddr_in   cliaddr, servaddr;
  char hashspid[80];
  int c, errflg = 0;

  snprintf(hashspid,sizeof(hashspid),"#s[%d]",pid);
  
  while ((c = getopt(argc, argv, SERVER_FLAGS)) != -1) {
    switch (c) {
    case 'i': /* ignore SIGCHLD */
      ignore_sig_chld = 0;
      break;
    case 'n': /* listening queue length (i.e. backlog) */
      listenq = atoi(optarg);
      break;
    case 'p': /* port number (validity check delayed) */
      serv_port = atoi(optarg);
      break;
    case 't': /* timeout */
      timeout = atoi(optarg);
      break;
    case 'v': /* turn verbose on */
      verbose = 1;
      break;
    default:
      errflg++;
      break;
    }
  }

  if (serv_port < MIN_PORT || serv_port > MAX_PORT) {
    fprintf(stderr,"%s: ***Error: Port number (%d) must be between %d and %d, inclusive\n",
	    hashspid, serv_port, MIN_PORT, MAX_PORT);
    errflg++;
  }

  if (errflg) {
    fprintf(stderr,"%s: ***Error: Unable to start ODBI-server '%s'\n",hashspid,cmd);
    fprintf(stderr,"%s: Usage: %s [-i] [-n backlog] [-p port] [-t timeout] [-v]\n",hashspid,cmd);
    return errflg;
  }

  fprintf(stdout, "%s: %s %s-n %d -p %d -t %d%s\n",
	  odb_resource_stamp_(hashspid),
	  cmd, 
	  ignore_sig_chld ? "-i " : "", 
	  listenq, 
	  serv_port, 
	  timeout,
	  verbose ? " -v" : "");

  {
    char *env = getenv("ODB_BINPATH");
    if (env) {
      fprintf(stdout,"%s: $ODB_BINPATH is '%s'\n",odb_resource_stamp_(hashspid),env);
    }
    else {
      fprintf(stdout,"%s: Unable to resolve $ODB_BINPATH\n",odb_resource_stamp_(hashspid));
      exit(1);
    }
  }
  fflush(stdout);

  listenfd = Socket(AF_INET, SOCK_STREAM, 0);

  bzero(&servaddr, sizeof(servaddr));
  servaddr.sin_family      = AF_INET;
  servaddr.sin_addr.s_addr = htonl(INADDR_ANY);
  servaddr.sin_port        = htons(serv_port);

  Bind(listenfd, (SA *) &servaddr, sizeof(servaddr));

  Listen(listenfd, listenq);

  setup_sig(hashspid, timeout, verbose); /* For use by signal handlers */

  Signal(SIGTERM, sig_term);      /* Catch SIGTERM and perform a graceful exit */
  Signal(SIGINT , sig_int);       /* Catch SIGINT and perform a graceful exit */

  if (ignore_sig_chld) {
    Signal(SIGCHLD, SIG_IGN);      /* ignore SIGCHLD => zombies on some systems */
  }
  else {
    Signal(SIGCHLD, sig_chld);     /* must call waitpid() */
  }

  for ( ; ; ) {
    clilen = sizeof(cliaddr);
    if ( (connfd = accept(listenfd, (SA *) &cliaddr, &clilen)) < 0) {
      if (errno == EINTR)
        continue;               /* back to for ( ; ; ) */
      else
        err_sys("accept error");
    }

    if ( (childpid = Fork()) == 0) {  /* child process */
      Close(listenfd);       /* close listening socket */
      return odbi_server(connfd, timeout, verbose);   /* invoke the real server */
    }

    if (verbose) fprintf(stderr,"%s: child process %d has started\n",
			 odb_resource_stamp_(hashspid),childpid);

    Close(connfd);           /* parent closes connected socket */
  } /* for ( ; ; ) */

  return 0; /* Never reached */
}

#else

#include <stdio.h>

int 
main(int argc, char *argv[])
{
  fprintf(stderr,
	  "***Error: odbi_server has not been compiled for this machine. Check your #define ODBCS in source code.\n");
  return 1;
}

#endif
