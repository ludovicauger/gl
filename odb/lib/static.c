#include "odb.h"

/* Note: Static linking is now on by default (12/2/2003 by SS) */

#ifdef DYNAMIC_LINKING
PUBLIC int static_mode = 0;
#else
PUBLIC int static_mode = 1;
#endif

#define BIGNUM 999999

/* Statically supported databases and their initiators */

typedef struct {
  char *dbname;
  void (*initfunc)();
  void (*flagsfilefunc)();
} Static_func_t;

#define KNOWN_DBS 5

extern void CCMA_static_init();
extern void ECMA_static_init();
extern void ECMASCR_static_init();
extern void PREODB_static_init();
extern void POSTODB_static_init();

extern void CCMA_print_flags_file();
extern void ECMA_print_flags_file();
extern void ECMASCR_print_flags_file();
extern void PREODB_print_flags_file();
extern void POSTODB_print_flags_file();

PRIVATE
Static_func_t f[KNOWN_DBS] = {
  "CCMA",    CCMA_static_init,    CCMA_print_flags_file,
  "ECMA",    ECMA_static_init,    ECMA_print_flags_file,
  "ECMASCR", ECMASCR_static_init, ECMASCR_print_flags_file,
  "PREODB",  PREODB_static_init,  PREODB_print_flags_file,
  "POSTODB", POSTODB_static_init, POSTODB_print_flags_file,
};

PRIVATE void
ODB_static_init(const char *dbname,
		int *retcode,
		/* Hidden arguments */
		int dbname_len)
{
  int rc = 0;
  int j;
  DECL_FTN_CHAR(dbname);

  ALLOC_FTN_CHAR(dbname);

  rc = -1;
  for (j=0; j<KNOWN_DBS; j++) {
    if (strequ(p_dbname,f[j].dbname)) {
      f[j].initfunc();
      rc = j;
      break;
    }
  }

  FREE_FTN_CHAR(dbname);

  *retcode = rc;
}

PUBLIC void
codb_static_init_(const char *dbname,
		  const int *myproc,
		  int *retcode,
		  /* Hidden arguments */
		  int dbname_len)
{
  char *env = getenv("ODB_STATIC_LINKING");
  boolean is_static = env ? atoi(env) : static_mode;
  static boolean first_time = 1;

  *retcode = BIGNUM;
  if (is_static) { /* static mode */
    if (first_time && *myproc == 1) {
      fprintf(stderr,">>> Assuming static linking mode\n");
    }
    ODB_static_init(dbname, retcode, dbname_len);
  }
  else { /* dynamic mode */
    if (first_time && *myproc == 1) {
      fprintf(stderr,">>> Assuming dynamic linking mode\n");
    }
  }
  first_time = 0;

  static_mode = is_static;
}

PRIVATE void
ODB_print_flags_file(const char *dbname,
		     int *retcode,
		     /* Hidden arguments */
		     int dbname_len)
{
  int rc = 0;
  int j;
  DECL_FTN_CHAR(dbname);

  ALLOC_FTN_CHAR(dbname);

  rc = -1;
  for (j=0; j<KNOWN_DBS; j++) {
    if (strequ(p_dbname,f[j].dbname)) {
      f[j].flagsfilefunc();
      rc = j;
      break;
    }
  }

  FREE_FTN_CHAR(dbname);

  *retcode = rc;
}

PUBLIC void
codb_print_flags_file_(const char *dbname,
		       const int *myproc,
		       int *retcode,
		       /* Hidden arguments */
		       int dbname_len)
{
  *retcode = BIGNUM;
  if (*myproc == 1) {
    ODB_print_flags_file(dbname, retcode, dbname_len);
  }
}
