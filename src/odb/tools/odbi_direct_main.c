
/* odbi_direct_main.c */

/* Note: This is a common code with odbi_client_main.c 
         with only a few exceptions via #ifdef's */

#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <unistd.h>
#include <math.h>

/* Choose between true direct-mode or client[/server]-mode */

#if !defined(ODBI_DIRECT)
#define ODBI_DIRECT 1
#endif

#include "odbi.h"
#include "privpub.h"

#include "cdrhook.h"

#if ODBI_DIRECT == 1

#define FLAGS "bB:DFl:L:mn:Nq:Sv:V:"

int fast_odbsql = 1; /* global */
int odb_version = 0; /* global */

#define USAGE \
  "Usage: %s\n" \
  "       [-b]               (output data in binary format; default:non-binary)\n" \
  "       [-B bufsize]       (working buffer size; default: at least no. of columns)\n" \
  "       [-D]               (return data only i.e. from ODBI_fetch_row_array())\n" \
  "       [-l database_name] (default: ECMA)\n" \
  "       [-L start_row,maxrows] (default: 1,-1 i.e. all via SQL)\n" \
  "       [-m]               (obtain metadata only)\n" \
  "       [-N]               (no NULLs, but the value of missing data [in text-mode]; default: print NULL)\n" \
  "       [-S]               (show row numbers -- in text-mode output only)\n" \
  "       [-v viewname]      (default:myview)\n" \
  "       [-V var=value]     (supply changes to the default $-variables; may appear multiple times)\n" \
  "       [-F]               (do *NOT* use Fast odbsql-approach [by default it is used])\n" \
  "       [-n numeric_odb_version] (as produced by command odb_version -numeric)\n" \
  "       [-q sql_data_query]\n" \
  "\n"

#else /* ODBI_DIRECT == 0 */

#define FLAGS "bB:DH:i:l:L:mNO:p:P:q:T:Sv:V:"

static int fast_odbsql = 1; /* local; dummy */
static int odb_version = 0; /* local; dummy */

#define USAGE \
  "Usage: %s\n" \
  "       [-b]               (output data in binary format; default:non-binary)\n" \
  "       [-B bufsize]       (working buffer size; default: at least no. of columns)\n" \
  "       [-D]               (return data only i.e. from ODBI_fetch_row_array())\n" \
  "       [-l database_name] (default: ECMA)\n" \
  "       [-L start_row,maxrows] (default: 1,-1 i.e. all via SQL)\n" \
  "       [-m]               (obtain metadata only)\n" \
  "       [-N]               (no NULLs, but the value of missing data [in text-mode]; default: print NULL)\n" \
  "       [-S]               (show row numbers -- in text-mode output only)\n" \
  "       [-v viewname]      (default:myview)\n" \
  "       [-V var=value]     (supply changes to the default $-variables; may appear multiple times)\n" \
  "== Specific to client/server-version only:\n" \
  "       [-l [host:][/datapath/]database_name]\n" \
  "       [-H {hostname|ip-address}]      (default: {localhost|127.0.0.1})\n" \
  "       [-P server_port_number]         (default: 11998)\n" \
  "       [-T timeout_in_secs]            (default: 600)\n" \
  "       [-i [host:]/datapath]           (default: /tmp)\n" \
  "       [-q sql_data_query]\n" \
  "       [-p poolmask]\n" \
  "       [-O options_to_be_propagated_to_ODBI_connect]\n" \
  "\n"

#endif

#define DB_DEFAULT   "ECMA"
#define HOST_DEFAULT "127.0.0.1"
#define PORT_DEFAULT 11998
#define DATAPATH_DEFAULT "/tmp"

typedef struct _varvalue_t {
  char *var;
  double value;
  struct _varvalue_t *next;
} varvalue_t;

static varvalue_t *varlist_start = NULL;
static varvalue_t *varlist = NULL;

int
main(int argc, char *argv[])
{
  int c, len, errflg = 0;
  char *p;
  int is_binary = 0;
  const char *output_format = "text";
  int bufsize = 0; /* will be set to at least "ncols" */
  int data_only = 0;
  char *dbname = NULL;
  int print_nulls = 1;
  char *viewname = NULL;
  int ntot = 0;
  int start_row = 1;
  int maxrows = 2147483647;
  int showrows = 0;
  int obtain_metadata_only = 0;
  char *server_host = NULL;
  int server_port = 0;
  int server_timeout = 600;
  char *server_datapath = NULL;
  char *data_query = NULL;
  char *options = /* compulsory parameters for C/S */
    strdup("fp=%F;host=%s;port=%d;timeout=%d;datapath=%s;poolmask=%s"); 
  char *poolmask = strdup("");
  FILE *fp = stdout;
  FILE *fp_data = fp;
  double time_start = ODBI_timer(NULL);
  void *db = NULL;
  DRHOOK_START(main);

  while ((c = getopt(argc, argv, FLAGS)) != -1) {
    switch (c) {
    case 'b': /* binary mode */
      is_binary = 1;
      output_format = "binary";
      break;
    case 'B': /* buffer size */
      p = optarg;
      bufsize = atoi(p);
      break;
    case 'D': /* return data only */
      data_only = 1;
      break;
    case 'F': /* switch off fast odbsql */
      fast_odbsql = 0;
      break;
    case 'H': /* server host */
      p = optarg;
      if (server_host) free(server_host);
      server_host = strdup(p);
      break;
    case 'i': /* server datapath */
      p = optarg;
      if (server_datapath) free(server_datapath);
      server_datapath = strdup(p);
      break;
    case 'l': /* database name */
      p = optarg;
      if (dbname) free(dbname);
      dbname = strdup(p);
      break;
    case 'L': /* start_row,nrows */
      p = optarg;
      {
	int num = sscanf(p,"%d,%d",&start_row,&maxrows);
	if (num != 2) {
	  start_row = 1;
	  maxrows = 2147483647;
	}
      }
      break;
    case 'm': /* database metadata only (implies also that no data rows are returned) */
      obtain_metadata_only = 1;
      break;
    case 'n': /* odb_version -numeric */
      p = optarg;
      odb_version = atoi(p);
      break;
    case 'N': /* switch off NULLs in text-mode */
      print_nulls = 0;
      break;
    case 'O': /* Other options (accumulative) */
      p = optarg;
      len = strlen(options) + strlen(p) + 2;
      options = realloc(options, len);
      strcat(options,";");
      strcat(options,p);
      break;
    case 'p': /* poolmask */
      p = optarg;
      len = strlen(poolmask) + strlen(p) + 2;
      poolmask = realloc(poolmask, len);
      strcat(poolmask,",");
      strcat(poolmask,p);
      break;
    case 'P': /* server port */
      p = optarg;
      server_port = atoi(p);
      break;
    case 'q': /* data query */
      p = optarg;
      if (data_query) free(data_query);
      data_query = strdup(p);
      break;
    case 'S': /* show row numbers */
      showrows = 1;
      break;
    case 'T': /* server timeout */
      p = optarg;
      server_timeout = atoi(p);
      break;
    case 'v': /* viewname */
      p = optarg;
      if (viewname) free(viewname);
      viewname = strdup(p);
      if (strcmp(viewname,"@") == 0) { /* a NULL query */
	free(viewname);
	viewname = NULL;
      }
      break;
    case 'V': /* var=value */
      p = optarg;
      if (!varlist_start) {
	varlist = varlist_start = malloc(sizeof(varvalue_t));
      }
      else {
	varlist->next = malloc(sizeof(varvalue_t));
	varlist = varlist->next;
      }
      varlist->var = strdup(p);
      p = strchr(varlist->var,'=');
      if (p && p[1] != '\0') {
	*p++ = '\0';
	varlist->value = atof(p);
      }
      else {
	varlist->value = 0;
      }
      varlist->next = NULL;
      break;
    default:
      fprintf(stderr,"***Error: Unrecognized switch '-%c'\n",c);
      errflg++;
      break;
    } /* switch (c) */
  } /* while ((c = getopt(argc, argv, FLAGS)) != -1) */

  if (errflg) {
    fprintf(stderr,USAGE,argv[0]);
    goto finish;
  }

  if (!dbname)   dbname   = strdup(DB_DEFAULT);

  if (data_only) {
    fp_data = stdout;
    fp = fopen("/dev/null","w");
  }

#if ODBI_DIRECT == 0
  if (!server_datapath) {
    server_datapath = strdup(DATAPATH_DEFAULT);
  }
  if (!server_host) {
    /* check dbname first */
    p = strchr(dbname,':');
    if (!p) {
      /* then check server_datapath */
      p = strchr(server_datapath,':');
      if (p) server_host = strdup(server_datapath);
    }
    else {
      server_host = strdup(dbname);
    }
    if (server_host) {
      p = strchr(server_host, ':');
      if (p) *p = '\0';
    }
    else {
      server_host = strdup(HOST_DEFAULT);
    }
  }
  if (server_datapath) {
    p = strchr(server_datapath,':');
    if (p) {
      char *tmp = strdup(p+1);
      free(server_datapath);
      server_datapath = strdup(tmp);
      free(tmp);
    }
  }
  if (server_port <= 10000) {
    server_port = PORT_DEFAULT;
  }

#if 0
  if (strlen(poolmask) > 0) {
    char *p = poolmask;
    len = strlen(options) + strlen("poolmask=") + strlen(p) + 2;
    options = realloc(options, len);
    strcat(options,";poolmask=");
    strcat(options,p);
  }
#endif

#endif

  if (is_binary) showrows = 0;
  if (obtain_metadata_only) maxrows = 0;

#if ODBI_DIRECT == 1
  /* fprintf(stderr,"odbi_direct_main: fp=0x%x, fileno=%d\n",fp,fileno(fp)); */
  db = ODBI_connect(dbname,"fp=%F",fp);
#else
  db = ODBI_connect(dbname,
		    options
		    , fp
		    , server_host
		    , server_port
		    , server_timeout
		    , server_datapath
		    , poolmask
		    );
#endif

  if (db) {
    ODBI_print_db_metadata(fp,db,obtain_metadata_only);
    /* Additional metadata */
    fprintf(fp,"output_format=%s\n",output_format);
    fprintf(fp,"obtain_metadata=%d\n",obtain_metadata_only);
    fprintf(fp,"show_row_numbers=%d\n",showrows);
    fprintf(fp,"print_nulls=%d\n",print_nulls);
    if (strlen(poolmask) > 0) fprintf(fp,"permanent_poolmask=%s\n",poolmask);
  }
  else {
    errflg = -2;
    fprintf(fp,"error_code=%d\n",errflg);
    fprintf(fp,"reason=cannot_open_database:%s\n",dbname);
    goto finish;
  } /* if (db) ... else ... */

  if (db && viewname) {
    void *q = ODBI_prepare(db,viewname,data_query);
    if (q) {
      int rc_exec;
      ODBI_print_query_metadata(fp,q);

      ODBI_limits(q, &start_row, &maxrows, &bufsize);

      if (varlist_start) {  /* SET $var = value */
	varvalue_t *vl = varlist_start;
	while (vl) {
	  varvalue_t *this = vl;
	  (void) ODBI_bind_param(q, this->var, this->value);
	  free(this->var);
	  vl = this->next;
	  free(this);
	} 
	varlist_start = varlist = NULL; /* since already free'd them above */
      } /* varlist_start */

      if (obtain_metadata_only) {
	double time_delta = ODBI_timer(&time_start);
	fprintf(fp,"elapsed_time=%.6f\n", time_delta);
	fprintf(fp,"error_code=0\n");
	goto finish;
      }

      if ((rc_exec = ODBI_execute(q)) >= 0) {
	int total_rows = 0;
	double *data = NULL;
	int rc;
	int jcnt = start_row;
	int jrow, jcol;
	int nrows, ncols = ODBI_ncols(q);
	
	data = malloc(bufsize * sizeof(*data));
	if (!data) {
	  fprintf(fp,"buffer_size=%d\n",-bufsize);
	  fprintf(stderr,
		  "***Error: Unable to allocate bufsize of %d x %d = %lld bytes\n",
		  bufsize, sizeof(*data),
		  (long long int)bufsize * sizeof(*data));
	  errflg = -3;
	  goto finish;
	}
	
	while ((rc = ODBI_fetchrow_array(q, &nrows, &ncols, 
					 &data[is_binary], bufsize)) > 0) {
	  total_rows += nrows;
	  if (is_binary) {
	    data[0] = rc; /* Note: the actual data length information at the beginning */
	    fwrite(data, sizeof(*data), 1+rc, fp_data);
	  }
	  else {
	    double *d = &data[is_binary];
	    fprintf(fp,"number_of_rows=%d\n",nrows);
	    for (jrow=0; jrow<nrows; jrow++) {
	      char *delim = " ";
	      if (showrows) {
		fprintf(fp_data,"#%d",jcnt++);
		delim=",";
	      }
	      for (jcol=0; jcol<ncols; jcol++) {
		ODBI_printcol(fp_data,q,jcol+1,*d,delim,print_nulls);
		d++;
		delim = ",";
	      } /* for (jcol=0; jcol<ncols; jcol++) */
	      fprintf(fp_data,"\n");
	    } /* for (jrow=0; jrow<nrows; jrow++) */
	  } /* if (is_binary) ... else ... */
	  fflush(fp_data);
	} /*  while ((rc = ODBI_fetchrow_array(...))) */

	ntot = total_rows;
	if (is_binary) {
	  data[0] = rc;
	  fwrite(data, sizeof(*data), 1, fp_data);
	  data[0] = total_rows;
	  fwrite(data, sizeof(*data), 1, fp);
	}
	free(data);

	if (rc < 0) {
	  fprintf(stderr,
		  "***Error: Unable to fetchrow_array: rc=%d, bufsize=%d, nrows=%d, ncols=%d, total_rows=%d\n",
		  rc, bufsize, nrows, ncols, total_rows);
	  errflg = -4;
	  goto finish;
	}
	if (!is_binary) fprintf(fp,"total_number_of_rows=%d\n", total_rows);
	(void) ODBI_finish(q);
      } /* if ((rc_exec = ODBI_execute(q)) >= 0) */
      if (rc_exec < 0) {
	errflg = -3;
	fprintf(fp,"error_code=%d\n",errflg);
	fprintf(fp,"reason=failing_to_execute_query:%s\n",viewname);
      }
    }
    else {
      errflg = -1;
      fprintf(fp,"error_code=%d\n",errflg);
      fprintf(fp,"reason=cannot_process_query:%s\n",viewname);
    }  /* if (q) ... else ... */

    if (errflg == 0) {
      double time_delta = ODBI_timer(&time_start);
      if (is_binary) {
	fwrite(&time_delta, sizeof(time_delta), 1, fp);
      }
      else {
	fprintf(fp,"elapsed_time=%.6f\n", time_delta);
	fprintf(fp,"error_code=0\n");
      }
    } /* if (errflg == 0) */
  } /* if (db && viewname) */
  else {
    double time_delta = ODBI_timer(&time_start);
    fprintf(fp,"elapsed_time=%.6f\n", time_delta);
    fprintf(fp,"error_code=0\n"); /* a NULL query */
  }

 finish:
  (void) ODBI_disconnect(db);

  fflush(fp);
  if (fp_data != fp) fflush(fp_data);
  DRHOOK_END(ntot);
  return errflg;
}
