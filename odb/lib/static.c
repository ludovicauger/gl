#include "odb.h"

/* Statically supported databases and their initiators */

typedef struct {
  char *dbname;
  void (*initfunc)();
} Initfunc_t;

#ifdef VPP
extern void CCMA_static_init();
extern void ECMA_static_init();
extern void ECMASCR_static_init();

#define KNOWN_DBS 3
Initfunc_t f[KNOWN_DBS] = {
  "CCMA", CCMA_static_init,
  "ECMA", ECMA_static_init,
  "ECMASCR", ECMASCR_static_init,
};
#else
extern void CCMA_static_init();
extern void ECMA_static_init();
extern void ECMASCR_static_init();
extern void PREODB_static_init();
extern void POSTODB_static_init();

#define KNOWN_DBS 5
Initfunc_t f[KNOWN_DBS] = {
  "CCMA", CCMA_static_init,
  "ECMA", ECMA_static_init,
  "ECMASCR", ECMASCR_static_init,
  "PREODB", PREODB_static_init,
  "POSTODB", POSTODB_static_init,
};
#endif

PRIVATE void
ODB_static_init(const char *dbname,
		int *retcode,
		/* Hidden arguments */
		int dbname_len)
{
  int rc = 0;
  int j;
  static boolean first_time = 0;
  /* static boolean done[KNOWN_DBS]; */
  DECL_FTN_CHAR(dbname);

  if (first_time) {
    /*
    for (j=0; j<KNOWN_DBS; j++) {
      done[j] = 0;
    }
    */
    first_time = 1;
  }

  ALLOC_FTN_CHAR(dbname);

  rc = -1;
  for (j=0; j<KNOWN_DBS; j++) {
    /* if (!done[j] && strequ(p_dbname,f[j].dbname)) { */
    if (strequ(p_dbname,f[j].dbname)) {
      f[j].initfunc();
      rc = j;
      break;
    }
  }

  FREE_FTN_CHAR(dbname);

  /* if (rc >= 0) done[rc] = 1; */

  *retcode = rc;
}


#ifdef STATIC_LINKING
PUBLIC int static_mode = 1;
#else
PUBLIC int static_mode = 0;
#endif

PUBLIC void
codb_static_init_(const char *dbname,
		  const int *myproc,
		  int *retcode,
		  /* Hidden arguments */
		  int dbname_len)
{
  char *env = getenv("ODB_STATIC_LINKING");
  boolean is_static = env ? atoi(env) : static_mode;

  if (is_static) {
    static boolean first_time = 1;
    if (first_time) {
      if (*myproc == 1) fprintf(stderr,"***Warning: Assuming static linking mode\n");
      first_time = 0;
    }
    ODB_static_init(dbname, retcode, dbname_len);
  }

  static_mode = is_static;
}
