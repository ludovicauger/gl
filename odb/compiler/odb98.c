#include "defs.h"

#ifdef SGI
#define SYSTEM_NAME "(Silicon Graphics)"
#endif

#ifdef VCCPX
#if defined(VPP5000)
#define SYSTEM_NAME "(Fujitsu VPP5000 [cross compiler])"
#else
#define SYSTEM_NAME "(Fujitsu VPP [cross compiler])"
#endif
#elif VPP5000
#define SYSTEM_NAME "(Fujitsu VPP5000) [native]"
#elif VPP
#define SYSTEM_NAME "(Fujitsu VPP) [native]"
#endif

#ifdef SUN4
#define SYSTEM_NAME "(Sun/Solaris)"
#endif

#ifdef HPPA
#define SYSTEM_NAME "(HP PA-Risc)"
#endif

#ifdef LINUX
#define SYSTEM_NAME "(LINUX)"
#endif

#ifdef ALPHA
#define SYSTEM_NAME "(ALPHA)"
#endif

#ifndef SYSTEM_NAME
#define SYSTEM_NAME "(Unknown system)"
#endif

static char system_name[] = SYSTEM_NAME; 

static char vers[] = "v1.26Jan2001";
static char date_str[] = __DATE__;
static char time_str[] = __TIME__;

int pcma_blocksize = 256;

#if defined(VPP) || defined(VPPCX)
int gettod_() { return 1; }
#endif

#define DEVNULL "/dev/null"
FILE *fpdevnull = NULL;

static char *original_name = NULL;
static Boolean print_help = 0;
static Boolean views_only = 0;
static Boolean debug = 0;
static Boolean create_so = 1;
Boolean verbose = 0;
static Boolean print_version = 0;
int optlevel = 2;
int genstatic = 0;
int incremental = 0;
int merge_table_indices = 0;
int reorder_tables = 1;
int Ccompile_Sstatic_stubb = 1;
char *one_tables = NULL;

char ARGH[65536];

FILE *fpsrc = NULL;
int include_nesting = 0;
char *odb_source = NULL;

char *odb_syspath = NULL;
char *odb_outpath = NULL;
char *odb_cc = NULL;
char *odb_ld = NULL;
char *odb_libs = NULL;
char *odb_label = NULL;

#ifndef ODB_SYSPATH
#define ODB_SYSPATH "."
#endif

PUBLIC Boolean 
file_exist(const char *s)
{
  extern char *IOresolve_env(const char *str); /* from libioassign.a */
  struct stat buf;
  Boolean exist = 1;
  char *file = IOresolve_env(s);
  if (stat(file, &buf) == -1) exist = 0;
  FREE(file);
  return exist;
}

PUBLIC int
rename_file(const char *in, const char *out)
{
  int rc = 0;
  extern char *IOresolve_env(const char *str); /* from libioassign.a */
  Boolean exist_infile = file_exist(in);
  if (exist_infile) {
    Boolean exist_outfile = file_exist(out);
    char *in_resolved = IOresolve_env(in);
    char *out_resolved = IOresolve_env(out);
    if (exist_outfile) {
      if (remove(out_resolved) != 0) {
	perror(out_resolved);
	rc = 2;
      }
    } /* if (exist_outfile) */
    if (rc == 0 && rename(in_resolved, out_resolved) != 0) {
      perror("rename_file: rename()");
      fprintf(stderr,"***Warning: Unable to rename '%s' to '%s'\n",
	      in_resolved, out_resolved);
      rc = 3;
    } /* if (rename(in_resolved, out_resolved) != 0) */
    FREE(in_resolved);
    FREE(out_resolved);
  }
  else {
    fprintf(stderr,"***Warning: Unable to locate (in)file '%s'\n",in);
    rc = 1;
  } /* if (exist_infile) */
  return rc;
}

PRIVATE void
set_signals()
{
  static Boolean done = 0;
  if (!done) {
    signal(SIGBUS, ODB_exit);
    signal(SIGSEGV, ODB_exit);
    signal(SIGILL, ODB_exit);
    signal(SIGEMT, ODB_exit);
    signal(SIGFPE, ODB_exit);
    signal(SIGTRAP, ODB_exit);
    signal(SIGINT, ODB_exit);
    signal(SIGQUIT, ODB_exit);
    signal(SIGTERM, ODB_exit);
    signal(SIGIO, ODB_exit);
    done = 1;
  }
}

PRIVATE void
fixenv(const char *name, const char *value)
{
  char *env;
  int len = strlen(name) + strlen(value) + 2;
  ALLOC(env, len);
  sprintf(env,"%s=%s",name,value);
  /* fprintf(stderr,"fixenv: %s\n",env); */
  putenv(env);
}


PRIVATE int   *unit4fp     = NULL;
PRIVATE char **unit4fp_str = NULL;
PRIVATE int  unit4fp_len   = 0;

PRIVATE void
mapfp2unit(FILE *fp, int unit, const char *file)
{
  if (fp) {
    int fno = fileno(fp);
    if (!unit4fp) {
      int j;
      unit4fp_len = getdtablesize();
      ALLOC(unit4fp, unit4fp_len);
      ALLOC(unit4fp_str, unit4fp_len);
      for (j=0; j<unit4fp_len; j++) {
	unit4fp[j] = -1; /* Means: Not in use */
	unit4fp_str[j] = NULL;
      }
    }
    if (fno >= 0 && fno < unit4fp_len) {
      unit4fp[fno] = unit;
      unit4fp_str[fno] = STRDUP(file);
    }
  }
}


PUBLIC void
cma_prt_stat_(void *p, ...)
{
  /* A dummy replacement routine to avoid the need to
     have Fortran I/O library linked into the C-code.
     This routine might be called from cma_close_(),
     called by ODB_fclose() */
  return;
}


PUBLIC int
ODB_fclose(FILE *fp)
{
  int rc = 0;
  if (fp) {
    extern void cma_close_(const int *unit, 
			   int *retcode);
    char *str = NULL;
    int unit = -1;
    int fno = fileno(fp);

    if (fno >= 0 && fno < unit4fp_len) {
      unit = unit4fp[fno];
      if (unit == -1) {
	/* Presumably not opened via ODB_fopen */
	rc = fclose(fp);
	goto finish;
      }
      str = STRDUP(unit4fp_str[fno]);
    }

    cma_close_(&unit, &rc);

    if (rc != 0) {
      fprintf(stderr,
	      "***Error in ODB_fclose: Unable to close '%s' (fno=%d, unit=%d) : rc=%d\n",
	      str?str:"<UNDEFINED>", fno, unit, rc);
      ODB_exit(1);
    }

    FREE(str);
    if (fno >= 0 && fno < unit4fp_len) {
      unit4fp[fno] = -1;
      FREE(unit4fp_str[fno]);
    }
  }

 finish:
  return rc;
}

PUBLIC FILE *
ODB_fopen(const char *file, const char *mode)
{
  /* Benefit implicitly from ioassign */

  extern void cma_open_(int *unit,
			const char *filename,
			const char *mode,
			int *retcode,
			/* Hidden arguments to Fortran-program */
			int len_filename,
			int len_mode);
  extern FILE *CMA_get_fp(const int *unit);

  int unit;
  int rc;
  FILE *fp = NULL;

  cma_open_(&unit, file, mode, &rc, strlen(file), strlen(mode));
  if (rc == 1) fp = CMA_get_fp(&unit);

  if (!fp) {
    fprintf(stderr,
	    "***Error in ODB_fopen: Unable to open '%s', mode='%s' : rc=%d\n",
	    file, mode, rc);
    ODB_exit(1);
  }

  mapfp2unit(fp, unit, file);

  return fp;
}

PRIVATE void
write_symbol_map()
{
  FILE *fpmap;
  char *map;
  ALLOC(map, strlen(odb_outpath) + strlen(original_name) + 20);
  sprintf(map,"%s/%s.lst",odb_outpath,original_name);
  if (verbose) fprintf(stderr,"Symbol output goes to file '%s'\n",map);
  fpmap = FOPEN(map, "w");
  ODB_print_symbols(fpmap);
  FCLOSE(fpmap);
  FREE(map);
}

PRIVATE void
Print_ODB_env()
{
  if (verbose) {
    fprintf(stderr,"ODB_SYSPATH ==> '%s'\n",odb_syspath);
    fprintf(stderr,"ODB_OUTPATH ==> '%s'\n",odb_outpath ? odb_outpath : "<undefined>");
    fprintf(stderr,"ODB_CC ==> '%s'\n",odb_cc);
    fprintf(stderr,"ODB_LD ==> '%s'\n",odb_ld);
    fprintf(stderr,"ODB_LIBS ==> '%s'\n",odb_libs);
  }
}

PRIVATE char *
transform_label(const char *s)
{
  char *new_s = s ? STRDUP(s) : NULL;
  char *sp = new_s;
  if (sp) {
    char *p = STRDUP(sp);
    char *new_p = p;
    /* Must start with [a-zA-Z] */
    if (!((*sp >= 'a' && *sp <= 'z')||
	  (*sp >= 'A' && *sp <= 'Z'))) 
      sp++;
    while (*sp) {
      /* accepted chars [a-zA-Z0-9] ==> uppercase where applicable */
      if ((*sp >= 'a' && *sp <= 'z') ||
	  (*sp >= 'A' && *sp <= 'Z') ||
	  (*sp >= '0' && *sp <= '9')) {
	if (islower(*sp)) {
	  *p++ = toupper(*sp);
	}
	else {
	  *p++ = *sp;
	}
      }
      sp++;
    }
    *p = '\0';
    FREE(new_s);
    new_s = new_p;
  }
  return new_s;
}

char *
ODB_uppercase(const char *s)
{
  char *new_s = s ? STRDUP(s) : NULL;
  char *sp = new_s;
  if (sp) {
    do {
      if (islower(*sp)) *sp = toupper(*sp);
    } while(*++sp);
  }
  return new_s;
}

char *
ODB_lowercase(const char *s)
{
  char *new_s = s ? STRDUP(s) : NULL;
  char *sp = new_s;
  if (sp) {
    do {
      if (isupper(*sp)) *sp = tolower(*sp);
    } while(*++sp);
  }
  return new_s;
}

char *
ODB_capitalize(const char *s)
{
  char *new_s = s ? ODB_lowercase(s) : NULL;

  if (new_s) {
    if (islower(new_s[0])) new_s[0] = toupper(new_s[0]);
  }

  /* fprintf(stderr,"ODB_capitalize(%s) ==> %s\n",s,new_s); */

  return new_s;
}


PRIVATE void
ODB_getenv()
{
  char *p;

  p = getenv("ODB_SYSPATH");
  if (p) {
    odb_syspath = STRDUP(p);
  }
  else {
    odb_syspath = STRDUP(ODB_SYSPATH);
    fixenv("ODB_SYSPATH", odb_syspath);
  }

  p = getenv("ODB_OUTPATH");
  odb_outpath = p ? STRDUP(p) : STRDUP(".");
  fixenv("ODB_OUTPATH", odb_outpath);

  p = getenv("ODB_CC");
#ifdef VPP
  odb_cc = p ? STRDUP(p) : STRDUP("vcc -g -DVPP");
#else
  odb_cc = p ? STRDUP(p) : STRDUP("cc -g");
#endif

  p = getenv("ODB_LD");
#ifdef VPP
  /* odb_ld = p ? STRDUP(p) : STRDUP("frt -X9 -Wl,-dy,-G,-Bdynamic"); */
  odb_ld = p ? STRDUP(p) : STRDUP("ld -dy -G -Bdynamic");
#else
  /* odb_ld = p ? STRDUP(p) : STRDUP("f90 -shared"); */
  odb_ld = p ? STRDUP(p) : STRDUP("ld -shared");
#endif

  p = getenv("ODB_LIBS");
  odb_libs = p ? STRDUP(p) : STRDUP("");

  p = getenv("ODB_LABEL");
  odb_label = p ? transform_label(p) : NULL;
}


void 
yyerror(char *errormsg) 
{ 
  int rc = 1;
  extern int ODB_ncmds;
  extern char yytext[];

  if (ODB_ncmds > 0 || strlen(yytext) > 0) {
    extern int ODB_lineno;
    fprintf(stderr,"*** Error in \"%s\":%d near '%s'\n",odb_source,ODB_lineno,yytext);
    if (errormsg) {
      fprintf(stderr,"%s\n",errormsg);
    }
    if (odb_source) {
      char cmd[256];
      sprintf(cmd,"head -%d %s | tail -1",ODB_lineno,odb_source);
      system(cmd);
      fflush(stdout);
    }

    /*
    LEX_print_state(stderr);
    
    {
      extern int include_nesting;
      fprintf(stderr,"\tinclude_nesting = %d\n",include_nesting);
    }
    */
    
    write_symbol_map();
  }
  else
    fprintf(stderr,"Input file '%s' contains no statements\n",odb_source);

  /* sleep(5); */

  exit(rc);
}

#define FLAGS "1:A:cdD:hl:mO:o:swiI:vVRS"
#define USAGE \
  "Usage: %s\n" ## \
  "       [-c (compile_only)]\n" ## \
  "       [-d(ebug)] [-h(elp)]\n" ## \
  "       [-w (vieWs_only)] [-l odb_label]\n" ## \
  "       [-o output_source_path]\n" ## \
  "       [-I system_data_path]\n" ## \
  "       [-v(erbose)]\n" ## \
  "       [-V(ersion)]\n" ## \
  "       [-O[0|1|2|3]]\n" ## \
  "       [-s] [-i]\n" ## \
  "       [-R] [-S]\n" ## \
  "       [-D define_string]\n" ## \
  "       [-1 master_table=slave_table]\n" ## \
  "       [-A master_table=slave_table]\n" ## \
  "       [-m(erge_table_indices)]\n" ## \
  "       DDL-file\n"

/* Supported flags:

   -c               ! Compile only i.e. do not create shared objects (.so)
   -d               ! Debug mode
   -h               ! Help me! Prints usage and exits
   -l odb_label     ! Change the default label otherwise determined from 
                    !   the DDL-file name or ODB_LABEL. Must contain letters [A-Z]
   -o source_path   ! Where to place the output files (.h, .c, .o, .so, .ddl_)
   -w               ! Handle vieWs only
   -I system_path   ! Location of the ODB system files, like "odb.h" etc.
   -v               ! More verbose output
   -V               ! Print version number of the compiler
   -O [0|1|2|3]     ! Generate optimized C-code
   -s               ! Generate static stubb (xxx_Sstatic.c)
   -i               ! Enable incremental update of static stubb (if applicable via -s)
   -D def_string    ! Define, say -DMETEO_FRANCE in layout
   -1 master=slave  ! The master table (say 'index') that refers to the given slave table
                    ! (say 'hdr') with constant length of one (in level -O3 only)
   -A master=slave  ! Define align tables, that go in sync-step when selecting data
   -m               ! To merge table indices in views, if ALIGN or -A was specified
   -R               ! Do *NOT* perform reordering of TABLEs in FROM-statement
   -S               ! Suppress C-compilation of static stubb (xxx_Sstatic.c)

  Typically for tables :  odb98.x dbase.ddl
            for view(s):  odb98.x -w -l dbase myview.ddl
	    no .so-file:  odb98.x -c -w -l dbase myview.ddl

  In addition defaults may be read from $ODB_COMPILER_FLAGS (if present)

 */

PRIVATE char **
get_default_args(int *numargs)
{
  /* Use purposely fopen & fclose (rather than FOPEN & FCLOSE)
     to prevent from using CMAIO & IOASSIGN routines,
     since environment variables they may access are not
     defined at this early stage */

  char **args = NULL;
  int nargs = 0;
  char *env = getenv("ODB_COMPILER_FLAGS");

  if (env) {
    FILE *fp = fopen(env,"r");
    if (fp) {
      char *p;
      char line[MAXLINE];

      while ( (p = fgets(line, MAXLINE, fp)) != NULL ) {
	while (isspace(*p)) p++;
	if (*p == '-') nargs++;
      }

      /* fprintf(stderr,"get_default_args: no. of args = %d\n",nargs); */

      if (nargs > 0) {
	int j = 0;
	CALLOC(args, nargs);
	rewind(fp);
	while ( (p = fgets(line, MAXLINE, fp)) != NULL ) {
	  while (isspace(*p)) p++;
	  if (*p == '-') {
	    char *nl = strchr(p,'\n');
	    if (nl) *nl = '\0';
	    args[j++] = STRDUP(p);
	  }
	}
      } /* if (nargs > 0) */

      fclose(fp);

      /*
      {
	int j;
	for (j=0; j<nargs; j++) {
	  fprintf(stderr,"get_default_args: args[%d] = '%s'\n",j,args[j]);
	}
      }
      */
    } /* if (fp) */
  }

  if (numargs) *numargs = nargs;
  return args;
}


PRIVATE Boolean
scan_include(FILE *fp, const char *target)
{
  Boolean has_include = 0;
  char *p;
  char line[MAXLINE];
  while ( (p = fgets(line, MAXLINE, fp)) != NULL ) {
    while ( *p == ' ' || *p == '\t' ) p++;
    if (strnequ(p,"INCLUDE ",8) || 
	strnequ(p,"INCLUDE\t",8) ||
	strnequ(p,"#include ",9) ||
	strnequ(p,"#include\t",9)) {
      char *s;
      int slen = strlen(target) + 5;
      ALLOC(s,slen);
      sprintf(s,"%s.ddl",target);
      has_include = (strstr(s,p+8) != NULL);
      FREE(s);
      if (has_include) break;
    }
    else if (strnequ(p,"CREATE",6) || strnequ(p,"VIEW",4)) {
      has_include = 0;
      break;
    }
  }
  FREWIND(fp);
  return has_include;
}


PRIVATE int
addrel(const char *p, char separ)
{
  int rc = 0;
  char *start = STRDUP(p);
  char *s_in = start;
  char *buf = STRDUP(s_in);
  char *s_out = buf;
  char *master = NULL;
  char **slaves = NULL;
  int j, nslaves = 0;
  char *s;

  while (*s_in) {
    if (*s_in != ' ' && *s_in != '\t' &&
	*s_in != '(' && *s_in != ')') {
      *s_out++ = *s_in++;
    }
    else
      s_in++;
  }
  *s_out = '\0';

  s = strchr(buf,separ);
  if (s) {
    char *token;
    char *saved = NULL;
    master = STRDUP(buf);
    s = strchr(master,separ);
    *s = '\0';
    saved = STRDUP(s+1);
    token = strtok(s+1,",");
    while (token) { /* Count no. slaves */
      char *t = STRDUP(token);
      token = strtok(NULL,",");
      nslaves++;
      FREE(t);
    }
    if (nslaves > 0) {
      CALLOC(slaves, nslaves);
      token = strtok(saved,",");
      j = 0;
      while (token) { /* Count no. slaves */
	slaves[j++] = STRDUP(token);
	token = strtok(NULL,",");
      }
      rc = 0;
      for (j=-1; j<nslaves-1; j++) {
	int k;
	if (j >= 0) master = STRDUP(slaves[j]);
	for (k=j+1; k<nslaves; k++) {
	  char *x;
	  int xlen = strlen(master) + 1 + strlen(slaves[k]) + 1;
	  ALLOC(x,xlen);
	  sprintf(x,"%s%c%s",master,separ,slaves[k]);
	  add_list(x);
	  FREE(x);
	  rc++;
	} /* for (k=j+1; k<nslaves; k++) */
	FREE(master);
      } /* for (j=-1; j<nslaves; j++) */
    } /* if (nslaves > 0) */
    FREE(saved);
  }
    
  FREE(start);
  FREE(buf);
  FREE(master);
  for (j=0; j<nslaves; j++) {
    FREE(slaves[j]);
  }
  FREE(slaves);
  
  /* rc = ((nslaves + 1) * nslaves)/2; */ /* This many pairs formed */
  return rc;
}


PRIVATE void Compile(const char *cmd, int retry)
{
  if (retry) {
    fprintf(stderr,"## Compilation [retry]: %s\n",cmd);
  }
  else if (verbose) {
    fprintf(stderr,"## Compilation: %s\n",cmd);
  }
  system(cmd);
}


void
main(int cmdline_argc, char *cmdline_argv[])
{
  char *p;
  extern FILE *yyin;
  int c;
  int errflg = 0;
  int one_count = 0;
  extern char *optarg;
  extern int optind;
  char *Pwd = "";
  char *fpsrc_file = NULL;
  int argc = 0;
  char **argv = NULL;
  int def_argc = 0;
  char **def_argv = NULL;
  int k,j;

  ARGH[0] = '\0';

  set_signals();

  ODB_getenv();

  def_argv = get_default_args(&def_argc);
  argc = def_argc + cmdline_argc;

/*
  fprintf(stderr,"main: def_argc=%d, cmdline_argc=%d, argc=%d\n",
	  def_argc, cmdline_argc, argc);
*/

  CALLOC(argv,argc+1);

  k = 0;
  if (cmdline_argc > 0) argv[k++] = cmdline_argv[0];

  if (def_argc > 0) {
    for (j=0; j<def_argc; j++) {
      argv[k++] = def_argv[j];
    }
  }

  if (cmdline_argc > 1) {
    for (j=1; j<cmdline_argc; j++) {
      argv[k++] = cmdline_argv[j];
    }
  }

  argv[k] = NULL;

/*
  {
    int j;
    fprintf(stderr,"main: argc = %d\n",argc);
    for (j=0; j<argc; j++) {
      fprintf(stderr,"main: argv[%d] = '%s'\n",j,argv[j] ? argv[j] : NIL);
    }
  }
*/

  init_list(NULL);

  while ((c = getopt(argc, argv, FLAGS)) != -1) {
    switch (c) {
    case '1':
      p = optarg;
      if (!strchr(p,'=')) {
	fprintf(stderr,
		"*** Error: Invalid master-to-slave table relation in flag '-1%s'\n",
		p);
	errflg++;
      }
      else {
	one_count += addrel(p,'=');
      }
      strcat(ARGH,"\n\t -1");
      strcat(ARGH,p);
      break;
    case 'A':
      p = optarg;
      if (!strchr(p,'=')) {
	fprintf(stderr,
		"*** Error: Invalid master-to-slave table relation in flag '-A%s'\n",
		p);
	errflg++;
      }
      else {
	char *s  = STRDUP(p);
	char *ps = strchr(s,'=');
	if (ps) *ps = '@';
	one_count += addrel(s,'@');
	FREE(s);
      }
      strcat(ARGH,"\n\t -A");
      strcat(ARGH,p);
      break;
    case 'c':
      create_so = 0;
      strcat(ARGH,"\n\t -c");
      break;
    case 'd':
      debug = 1;
      strcat(ARGH,"\n\t -d");
      break;
    case 'D':
      ODB_put_define(optarg);
      strcat(ARGH,"\n\t -D");
      strcat(ARGH,optarg);
      break;
    case '?':
    case 'h':
      print_help = 1;
      break;
    case 'i':
      incremental = 1;
      strcat(ARGH,"\n\t -i");
      break;
    case 'I':
      FREE(odb_syspath);
      odb_syspath = STRDUP(optarg);
      fixenv("ODB_SYSPATH", odb_syspath);
      strcat(ARGH,"\n\t -I");
      strcat(ARGH,odb_syspath);
      break;
    case 'l':
      FREE(odb_label);
      odb_label = transform_label(optarg);
      strcat(ARGH,"\n\t -l");
      strcat(ARGH,odb_label);
      break;
    case 'm':
      merge_table_indices = 1;
      break;
    case 'O':
      optlevel = atoi(optarg);
      if (optlevel >= 0) {
	strcat(ARGH,"\n\t -O");
	strcat(ARGH,optarg);
      }
      optlevel = MAX(0,optlevel);
      break;
    case 'o':
      FREE(odb_outpath);
      odb_outpath = STRDUP(optarg);
      fixenv("ODB_OUTPATH", odb_outpath);
      strcat(ARGH,"\n\t -o");
      strcat(ARGH,odb_outpath);
      break;
    case 'R':
      reorder_tables = 0;
      strcat(ARGH,"\n\t -R");
      break;
    case 's':
      genstatic = 1;
      strcat(ARGH,"\n\t -s");
      break;
    case 'S':
      Ccompile_Sstatic_stubb = 0;
      strcat(ARGH,"\n\t -S");
      break;
    case 'v':
      verbose = 1;
      strcat(ARGH,"\n\t -v");
      break;
    case 'V':
      print_version = 1;
      strcat(ARGH,"\n\t -V");
      break;
    case 'w':
      views_only = 1;
      strcat(ARGH,"\n\t -w");
      break;
    default:
      errflg++;
      break;
    }
  }

  if (one_count > 0) {
    char *plist = add_list(NULL);
    if (plist && optlevel >= 3) one_tables = STRDUP(plist);
  }

  destroy_list();

  if (one_count == 0 || optlevel < 3) merge_table_indices = 0;
  if (merge_table_indices) strcat(ARGH,"\n\t -m");

  if (verbose) {
    Pwd = "pwd;";
  }

  if (print_version) {
    fprintf(stderr,"ECMWF ODB/SQL Compiler, Revision %s, %s, %s   %s\n",
	    vers, date_str, time_str,
	    system_name);
    fprintf(stderr,"Copyright (c) 1998-2000 ECMWF. All Rights Reserved. ");
    fprintf(stderr,"Author: Sami Saarinen.\n");
  }

  if (print_help) {
    fprintf(stderr,USAGE,argv[0]);
    exit(errflg);
  }

  if (argc - 1 == optind) {
    odb_source = argv[argc-1];
  }
  else if (argc > optind) {
    errflg++;
  }

  if (odb_source) {
    p = strrchr(odb_source,'/');
    if (!odb_label) {
      char *xp = p ? ODB_uppercase(p+1) : ODB_uppercase(odb_source);
      char *c  = strchr(xp,'.');
      if (c) *c = '\0';
      odb_label = transform_label(xp);
      FREE(xp);
    }
    if (!odb_outpath) {
      char *a = p ? STRDUP(odb_source) : NULL;
      char *b = a ? strrchr(a,'/') : NULL;
      if (b) *b = '\0'; 
      odb_outpath = p ? STRDUP(a) : STRDUP(".");
      FREE(a);
    }
    original_name = p ? STRDUP(p+1) : STRDUP(odb_source);
    {
      char *c = strchr(original_name,'.');
      if (c) *c = '\0';
    }
  }
  else {
    errflg++;
  }

  {
    /* check for "ddl_" suffix ; do not allow such a file for input */
    int len = strlen(odb_source);
    if (len >= 5) {
      if (strequ(&odb_source[len-5], ".ddl_")) {
	fprintf(stderr, 
		"***Error: Direct compilation of 'ddl_' file '%s' is forbidden\n",
		odb_source);
	errflg++;
      }
    }
  }

  if (errflg) {
    fprintf(stderr,USAGE,argv[0]);
    exit(errflg);
  }

  Print_ODB_env();

  p = strchr(odb_label,'.');
  if (p) *p = '\0';
  ALLOC(p, strlen(odb_label) + 3);
  sprintf(p, "%s.c", odb_label);

  fpdevnull = FOPEN(DEVNULL, "w");

  if (verbose) fprintf(stderr,"*** Output source path = '%s'\n",odb_outpath);

  ALLOC(fpsrc_file, strlen(odb_outpath) + strlen(odb_label) + 7);
  sprintf(fpsrc_file, "%s/%s.ddl_", odb_outpath, odb_label);

  yyin = FOPEN(odb_source,"r");

  if (views_only) {
    fpsrc = NULL; /* Since we are not writing out anything */
    if (!scan_include(yyin, odb_label)) {
      extern FILE *LEX_open_include(const char *filename);

      if (!file_exist(fpsrc_file)) {
	FREE(fpsrc_file);
	ALLOC(fpsrc_file, strlen(odb_syspath) + strlen(odb_label) + 7);
	sprintf(fpsrc_file, "%s/%s.ddl_", odb_syspath, odb_label);
      }

      (void) LEX_open_include(fpsrc_file);
    }
  }
  else {
    fpsrc = FOPEN(fpsrc_file, "w");
  }

  if (yyin) { 
    while(!feof(yyin)) {
      int success = yyparse();
      Boolean done = (success != 0);
      if (done) break;
    } /* while(!feof(yyin)) */

    FCLOSE(yyin);
  }
  else {
    perror(odb_source);
    errflg++;
  }

  FREE(fpsrc_file);

  if (!errflg) {
    if (fpsrc) {
      fprintf(fpsrc,";\n");
      FCLOSE(fpsrc);
      fpsrc = NULL;
    }

    ODB_link_massage();
  }

  /* Change directory to ODB_OUTPATH for output files */

  if (!errflg) {
    int len = 1024;
    char *pold = getcwd(NULL, len);
    if (chdir(odb_outpath) == -1) {
      perror(odb_outpath);
      errflg++;
    }
    else {
      char *pnew = getcwd(NULL, len);
      if (verbose) fprintf(stderr,"==> Working directory: '%s' --> '%s'\n",pold,pnew);
      FREE(pnew);
    }
    FREE(pold);
  }

  if (debug) {
    write_symbol_map();
  }

  /* Generate C-file(s) and compile */

  if (!errflg) {
    ODB_Filelist *flist = genc(views_only);
    ODB_Filelist *x = flist;
    int count = 0;
    char *dbase_object = NULL;
    char *table_obj_stack = NULL;

    if (!x) {
      fprintf(stderr,"*** No files to compile ***\n");
      errflg++;
    }
    else {
      while (x) {
	count++;
	/*
	   fprintf(stderr,"Count#%d: filename=%s, create_so=%d\n",
	   count, x->filename, (int)x->create_so);
	   */
	x = x->next;
      }
    }

    if (views_only) {
      char *dso_file = NULL;
      Boolean found = 0;
      ALLOC(dbase_object, strlen(odb_label) + 4);
      sprintf(dbase_object,"%s.so",odb_label);
      found = file_exist(dbase_object);
      if (!found) {
	char *rldpath = getenv("ODB_RLDPATH");
	if (verbose && create_so) {
	  fprintf(stderr,
		  "*** Warning: Not located '%s'\n",
		  dbase_object);
	}
	if (rldpath) {
	  char *token = strtok(rldpath,":");
	  while (!found && token) {
	    char *t = STRDUP(token);
	    char *tcolon = strchr(t,':');
	    if (tcolon) *tcolon = '\0';
	    ALLOC(dso_file, strlen(t) + strlen(odb_label) + 5);
	    sprintf(dso_file,"%s/%s.so",t,odb_label);
	    FREE(t);
	    found = file_exist(dso_file);
	    if (!found) {
	      if (verbose && create_so) {
		fprintf(stderr,
			"*** Warning: Not located '%s'\n",
			dso_file);
	      }
	    } /* if (!found) */
	    if (!found) FREE(dso_file);
	    token = strtok(NULL,":");
	  }
	} /* if (rldpath) */
	if (found) {
	  FREE(dbase_object);
	  dbase_object = STRDUP(dso_file);
	}
      } /* if (!found) */
      if (create_so) {
	if (!found) {
	  fprintf(stderr,
		  "***Error: Database shareable object '%s' not located\n",
		  dbase_object);
	  errflg++;
	}
	else {
	  fprintf(stderr,
		  "Using database shareable object from '%s'\n",
		  dbase_object);
	}
      } /* if (create_so) */
    }
    else {
      dbase_object = STRDUP("");
    }

    while (flist) {
      char *cmd;
      char *file = flist->filename;
      char *c_file, *o_file, *so_file;

      ALLOC(c_file, strlen(file) + 3);
      sprintf(c_file, "%s.c", file);

      ALLOC(o_file, strlen(file) + 3);
      sprintf(o_file, "%s.o", file);

      ALLOC(so_file, strlen(file) + 4);
      sprintf(so_file, "%s.so", file);

      /* if (verbose) */ fprintf(stderr,"Compiling '%s' ...\n",c_file);

      /*
      ALLOC(cmd, 
	    strlen(o_file) + 
	    strlen(odb_cc) + strlen(odb_syspath) + strlen(c_file) + 
	    50);
      sprintf(cmd,"\n\t%s\n\t/bin/rm -f %s;\n\t%s -c -I%s %s",
	      Pwd, o_file, 
	      odb_cc, odb_syspath, c_file);
	      */

      ALLOC(cmd, 
	    strlen(o_file) + 
	    strlen(odb_cc) + strlen(c_file) + 
	    500);
      sprintf(cmd,"\n\t%s\n\t/bin/rm -f %s;\n\t%s -c %s",
	      Pwd, o_file, 
	      odb_cc, c_file);

      Compile(cmd,0);

      if (!file_exist(o_file)) {
	Boolean problem = 1;
	/* Re-try once */
	/* Try to recover from unknown problems (especially with VPP cross compilation) */
	sprintf(cmd,"\n\t%s\n\t/bin/rm -f %s;export TMPDIR=.;\n\t%s -c -DK0_lo_var %s",
		Pwd, o_file, 
		odb_cc, c_file);
	Compile(cmd,1);
	if (file_exist(o_file)) problem = 0; /* Now exists ?! ha, ha!!! */
	if (problem) { /* A genuine problem ... sigh !! */
	  fprintf(stderr,"***Error: Compilation failed for '%s'\n",c_file);
	  perror(o_file);
	  errflg++;
	}
      }

      FREE(cmd);

      if (!errflg && create_so && flist->create_so) {
	char *dobj = NULL;

	if (strlen(dbase_object) == 0) {
	  FREE(dbase_object);
	  ALLOC(dbase_object, strlen(odb_label) + 4);
	  sprintf(dbase_object,"%s.so",odb_label);
	}

	if (strequ(so_file,dbase_object)) {
	  dobj = table_obj_stack ? STRDUP(table_obj_stack) : STRDUP("");
	}
	else {
	  dobj = STRDUP(dbase_object);
	}

	ALLOC(cmd, 
	      strlen(so_file) + 
	      strlen(odb_ld) + strlen(o_file) + 
	      strlen(so_file) + strlen(odb_libs) +
	      strlen(dobj) +
	      50);

	sprintf(cmd,"\n\t%s\n\t/bin/rm -f %s;\n\t%s %s %s -o %s %s",
		Pwd, so_file, 
		odb_ld, o_file, dobj, so_file, odb_libs);

	FREE(dobj);

	if (verbose) fprintf(stderr,"## DSO creation: %s\n",cmd);
	system(cmd);
	FREE(cmd);
	
	if (!file_exist(so_file)) {
	  fprintf(stderr,
		  "***Error: Unable to create shareable object from '%s'\n",
		  o_file);
	  perror(so_file);
	  errflg++;
	}
      } /* if (create_so && flist->create_so) */

      if (!errflg && create_so && !flist->create_so && o_file) {
	char *s = NULL;
	int slen = strlen(o_file) + 1;
	if (table_obj_stack) slen += strlen(table_obj_stack) + 1;
	ALLOC(s,slen);
	if (table_obj_stack) {
	  sprintf(s,"%s %s",table_obj_stack,o_file);
	  FREE(table_obj_stack);
	} else {
	  strcpy(s,o_file);
	}
	table_obj_stack = s;
	if (verbose) fprintf(stderr,"Table object stack : '%s'\n",table_obj_stack);
      }

      FREE(c_file);
      FREE(o_file);
      FREE(so_file);

      flist = flist->next;
    } /* while (flist) */

    FREE(dbase_object);
    FREE(table_obj_stack);
  } /* if (!errflg) */


  FCLOSE(fpdevnull);

  if (!debug && errflg) {
    write_symbol_map();
  }

  FREE(original_name);

  exit(errflg);
}

/* Error trapping */

#undef exit

#if defined(SGI) || defined(VCCPX)
PRIVATE void 
errtra_()
{
  char cmd[80];
  fflush(stderr);
  fflush(stdout);
  sprintf(cmd,"/usr/bin/echo where | /usr/bin/dbx -c /dev/null -p %d",getpid());
  system(cmd);
  fflush(stderr);
  fflush(stdout);
}
#endif

PUBLIC void
ODB_exit(int status)
{
#if defined(SGI) || defined(VPP)
  if (status != 0) errtra_();
#endif
  exit(status);
}

