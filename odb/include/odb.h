#ifndef _ODB_H_
#define _ODB_H_

#include <stdio.h>
#include <ctype.h>
#include <string.h>
#ifdef USE_MALLOC_H
#include <malloc.h>
#endif
#include <stdlib.h>
#include <unistd.h>
#include <math.h>
#include <limits.h>
#include <errno.h>
#include <time.h>
#include <signal.h>
#include <stdarg.h>

#include "alloc.h"
#include "swapbytes.h"
#include "magicwords.h"
#include "dca.h"

#ifdef VPP
#pragma global noalias
#pragma global novrec

#ifndef VPP_HAS_TRUNC
/* VPP doesn't have the trunc() function in math.h ... sigh ... so "invent" one  */
#define trunc(x) ((x) - fmod((x),1))
#endif

#endif

#define ODB_COMPILER_DEFAULT "'ODB_COMPILER undefined : '"

#define MAXBITS 32

#define MAXVARLEN 128

#define MAXTRACEARGS 16

#define PKRATIO(in,out) (((in) != 0) ? ((1 - ((double)(out)/(double)(in))) * 100.0) : 0)

#define NIL "(nil)"
#define UNUSED "Unused"

#define INFOLEN 7

#define SPACE(fp,n) { int l; for (l=0; l<(n); l++) fprintf(fp," "); }
#define TAB(fp) fprintf(fp,"  ")
#define NL(fp)  fprintf(fp,"\n")

#define FORPOOL for (p = first_pool; p != NULL; p = p->next)
#define FORFUNC for (pf = p->funcs; pf != NULL; pf = pf->next)

#define HASHFUNC(h,u,hashsize) ((u)%(hashsize) + 31U * (h))

#define R2D(x) (57.295779513082323e0 * (x))
#define D2R(x) (0.01745329251994329512e0 * (x))

#define Func_strequal(x,y) \
  (ODB_uint_equal((const uint *)&(x),(const uint *)&(y),sizeof(x)/sizeof(uint)))

#define Func_uintequal(x,y) \
  (ODB_uint_equal((const uint *)&(x),(const uint *)&(y),sizeof(x)/sizeof(uint)))

#define Func_twindow(tgdate, tgtime, andate, antime, lmargin, rmargin) \
  ODB_twindow(tgdate, tgtime, andate, antime, lmargin, rmargin)
#define Func_tdiff(tgdate, tgtime, andate, antime) \
  ODB_tdiff(tgdate, tgtime, andate, antime)

#define Func_int(x) ((int)x)
#define Func_nint(x) ((int)ceil(x))
#define Func_uint(x) ((uint)(x))
#define Func_float(x) ((float)(x))
#define Func_dble(x) ((double)(x))
#define Func_floor(x) floor(x)
#define Func_trunc(x) trunc(x)
#define Func_ceil(x) ceil(x)
#define Func_ldexp(x,n) ldexp(x,n)
#define Func_touch(x) (1)
#define Func_maxcount(x) ((Count + tmpcount)<(x))
#define Func_maxrows(x) (Count + tmpcount)
#define Func_abs(x)   ABS(x)
#define Func_max(x,y) MAX(x,y)
#define Func_min(x,y) MIN(x,y)
#define Func_mod(x,y) fmod(x,y)
#define Func_pow(x,y) ((y) == 2 ? (x)*(x) : pow(x,y))
#define Func_cos(x) cos(D2R(x))
#define Func_sin(x) sin(D2R(x))
#define Func_tan(x) tan(D2R(x))
#define Func_acos(x) R2D(acos(x))
#define Func_asin(x) R2D(asin(x))
#define Func_atan(x) R2D(atan(x))
#define Func_atan2(x,y) R2D(atan2(x,y))
#define Func_exp(x) exp(x)
#define Func_cosh(x) cosh(x)
#define Func_sinh(x) sinh(x)
#define Func_tanh(x) tanh(x)
#define Func_sqrt(x) sqrt(x)
#define Func_log(x) log(x)
#define Func_ln(x)  log(x)
#define Func_log10(x) log10(x)
#define Func_lg(x)    log10(x)
#define Func_ibits(x,pos,len) GET_BITS(x, pos, len) 
#define Func_deg2rad(x) D2R(x)
#define Func_rad2deg(x) R2D(x)
#define Func_circle(x,x0,y,y0,r) (Func_pow(x-x0,2) + Func_pow(y-y0,2) <= Func_pow(r,2))
/* (((x)-(x0))*((x)-(x0)) + ((y)-(y0))*((y)-(y0)) <= (r)*(r)) */
/* NPEs-variable below defined inside the generated C-code and denotes no. of pools */
#define Func_paral(PEvar, targetPE) \
( ( (PEvar) <= 0 ) || \
  ( (targetPE) >= 1 && (targetPE) <= NPEs && (((int)(targetPE)-1)%NPEs + 1) == (PEvar) ) \
)

/* Special for the observation handling */

#define Func_rad(reflat, reflon, refdeg, obslat, obslon) \
(acos( \
      Func_cos(reflat) * Func_cos(obslat) * Func_cos(obslon-reflon) + \
      Func_sin(reflat) * Func_sin(obslat) ) <= D2R(refdeg))

#define R_Earth    6371000e0

#define Func_distance(obslat, obslon, reflat, reflon) \
(R_Earth * acos( \
      Func_cos(reflat) * Func_cos(obslat) * Func_cos(obslon-reflon) + \
      Func_sin(reflat) * Func_sin(obslat) ))

#define R_Earth_km 6371e0

#define Func_dist(reflat, reflon, refdist_km, obslat, obslon) \
(R_Earth_km * acos( \
      Func_cos(reflat) * Func_cos(obslat) * Func_cos(obslon-reflon) + \
      Func_sin(reflat) * Func_sin(obslat) ) <= (refdist_km))

/* Add following function to make thing "Baudouin Rauolt"-compatible ;-) */

#define Func_km(reflat, reflon, obslat, obslon) \
(R_Earth_km * acos( \
      Func_cos(reflat) * Func_cos(obslat) * Func_cos(obslon-reflon) + \
      Func_sin(reflat) * Func_sin(obslat) ))

#define Func_degrees(x) R2D(x)
#define Func_radians(x) D2R(x)

/* End */

#define Func_Unique    ODB_Unique
#define Func_InList    odb_inlist_
#define Func_NotInList odb_notinlist_
#define Func_InFile    odb_infile_
#define Func_NotInFile odb_notinfile_
#define Func_debug_print odb_debug_print_
#define Func_WildCard(x,y)  ODB_WildCard((const double *)&(x), (const char *)&(y))

extern boolean odb_inlist_(const double target, int n, ...);
extern boolean odb_notinlist_(const double target, int n, ...);
extern boolean odb_infile_(const char *filename, const double arg);
extern boolean odb_notinfile_(const char *filename, const double arg);
extern boolean odb_debug_print_(const double arg);

/* User functions (inhibits vectorization when used in WHERE-statements) */

extern double odb_user_func0_();
extern double odb_user_func1_(const double *);
extern double odb_user_func2_(const double *, const double *);
extern double odb_user_func3_(const double *, const double *, const double *);
extern double odb_user_func4_(const double *, const double *, const double *, const double *);
extern double odb_user_func5_(const double *, const double *, const double *, const double *, const double *);

#define Func_user0()               odb_user_func0_()
#define Func_user1(x1)             odb_user_func1_(&x1)
#define Func_user2(x1,x2)          odb_user_func2_(&x1, &x2)
#define Func_user3(x1,x2,x3)       odb_user_func3_(&x1, &x2, &x3)
#define Func_user4(x1,x2,x3,x4)    odb_user_func4_(&x1, &x2, &x3, &x4)
#define Func_user5(x1,x2,x3,x4,x5) odb_user_func5_(&x1, &x2, &x3, &x4, &x5)

extern void
exec_dummy(int dummy, ...);

extern void 
cdummy_load_();

extern FILE *
CMA_get_fp(const int *unit);

extern void 
cma_open_(int            *unit, 
	  const char     *filename,
	  const char     *mode,
	  int            *retcode,	 
	  /* Hidden arguments to Fortran-program */
	  int             len_filename,
	  int             len_mode);

extern void 
cma_close_(const int *unit, int *retcode);

extern int
ODB_error(const char *where,
	  int how_much,
	  const char *what,
	  const char *srcfile,
	  int srcline,
	  int perform_abort);

/* The next 3 are meant to be Fortran-callable */

extern void
newio_start32_(const char *dbname,
	       const int *handle, const int *maxhandle, const int *io_method_input,
               const int *ntables, const int *is_new, const int *is_readonly,
	       const int *glbNpools, const int *locNpools, const int poolidx[],
               int *rc
	       /* Hidden argument */
	       , int dbname_len);

extern void
newio_flush32_(const int *handle,
	       const int *poolno,
	       const int *enforce_to_disk,
	       const int *ntables,
	       /* Tables in format "/@table1/@tables2/.../"
		  For all tables (currently in memory), use "*" or put *ntables to -1 */
	       const char table[],
	       int *rc
	       /* Hidden argument */
	       , int table_len);

extern void
newio_end32_(const int *handle, int *rc);

extern void
newio_get_incore32_(const int *handle,
		    const int *poolno, /* must be a specific pool ; -1 doesn't do */
		    char data[],       /* data area where incore data will be memcpy'ed to */
		    const int *nbytes, /* size of supplied data bytes array */
		    const int *reset_updated_flag, /* if == 1 --> reset updated-flag to 0 */
		    const char *table, /* particular table name (both "@table" or "table" do) */
		    int *rc
		    /* Hidden argument */
		    , int table_len);

extern void
newio_put_incore32_(const int *handle,
		    const int *poolno, /* must be a specific pool ; -1 doesn't do */
		    const char data[], /* data area from which data is copied into the incore */
		    const int *nbytes, /* amount of data */
		    const int *nrows,  /* no. of rows in data-matrix */
		    const int *ncols,  /* no. of cols in data-matrix */
		    const char *table, /* particular table name (both "@table" or "table" do) */
		    int *rc
		    /* Hidden argument */
		    , int table_len);

extern void /* Just in case we need to know this from Fortran */
newio_dimlen32_(int *rc);

extern void
newio_status_incore32_(const int *handle,
		       const int *poolno,  /* must be a specific pool ; -1 doesn't do */
		             int status[], /* status[]-array */
		       const int *nstatus, /* no. of words in status[]-array */
		       const char *table, /* particular table name (both "@table" or "table" do) */
		             int *rc       /* no. of words filled/returned */
		       /* Hidden argument */
		       , int table_len);


extern void
newio_release_pool32_(const int *handle,
		      const int *poolno,  /* must be a specific pool ; -1 doesn't do */
		      int *rc);

extern int
newio_Read32(int *fp_idx, 
	     const char *filename, 
	     const char *desc, 
	     const char *entry,
	     int handle,
	     int poolno,
	     void *data, 
	     int sizeof_data, 
	     int nelem);

extern int
newio_Write32(int *fp_idx, 
	      const char *filename, 
	      const char *desc, 
	      const char *entry,
	      int handle,
	      int poolno,
	      const void *data, 
	      int sizeof_data, 
	      int nelem);

extern int
newio_Open32(int *fp_idx, 
	     const char *filename, 
	     const char *dbname,
	     const char *table,
	     const char *desc,
	     const char *entry,
	     int handle,
	     int poolno,
	     const char *mode,
	     int close_too,
	     int lookup_only,
	     unsigned int info[],
	     int infolen);

extern int
newio_Close32(int *fp_idx, 
	      const char *filename, 
	      const char *dbname,
	      const char *table,
	      const char *desc,
	      const char *entry,
	      int handle,
	      int poolno,
	      unsigned int info[],
	      int infolen
	      );

extern int
newio_Size32(const char *filename,
	     const char *dbname,
	     const char *table,
	     int handle,
	     int poolno);

extern int
newio_GetByteswap(int *fp_idx, int handle, int poolno);

extern int
newio_SetByteswap(int *fp_idx, int toggle, int handle, int poolno);


extern void 
dd2ddl_(const char *dd_in,
	const char *ddl_out
	/* Hidden arguments */
	,int dd_in_len
	,int ddl_out_len
	);

#define ALLOCMORE(type,name,table,x,xlen,size) REALLOC(x,size)

#define FREEINDEX(name) { if (P->Allocated_##name) { FREE(P->Index_##name); } }

#ifndef MIN_ALLOC
#define MIN_ALLOC 1
#endif

#ifndef INC_ALLOC
#define INC_ALLOC 1
#endif

#define FREE_data(Var)     { FREE((Var).d); (Var).dlen = 0; (Var).nalloc = 0; }
#define FREE_pkdata(Var)   { FREE((Var).pd); (Var).pdlen = 0; (Var).is_packed = 0; }
#define FREE_savelist(Var) { FREE((Var).saved_data); (Var).saved_data_nbytes = 0; (Var).savelist = -1; }
#define FREE_alldata(Var)  { FREE_data(Var); FREE_pkdata(Var); FREE_savelist(Var); }

#define DEBUG_PRINT_INDEX(fp, myproc, it, poolno, Table, View, n) \
if (fp && n > 0) { \
  int j, jnext, newline; \
  fprintf(fp,\
  "\nDEBUG_PRINT :: myproc,it,poolno=<%d;%d;%d> ; View=%s ; Index_%s[0:n=%d) at 0x%x ; Nrows(table %s at 0x%x)=%d\n", \
          myproc, it, poolno, #View, #Table, n, P->Index_##Table, #Table, P->T_##Table, P->T_##Table->Nrows); \
  fflush(fp); \
  for (j=0; j<n; j++) { \
    if (j%10 == 0) fprintf(fp,"<%d;%d;%d>", myproc, it, poolno); \
    jnext = j + 1; \
    newline = (jnext%10 == 0 || jnext == n) ? 1 : 0; \
    fprintf(fp,"%12d%s", P->Index_##Table[j], newline ? "\n" : ""); \
    if (newline) fflush(fp); \
  } \
  fflush(fp); \
}

#define LINKOFFSET(s) Link2##s##_offset
#define LINKLEN(s)    Link2##s##_length

#define GET_BITS(x, pos, len)      IAND(ISHFTR((int)(x), pos), MASK(len))

#define PUT_BITS(to, x, pos, len) \
  to = IOR(IAND(to, ~(ISHFTL(MASK(len), pos))), \
           IAND((int)(x), ISHFTL(MASK(len), pos)))

#define IS_TABLE(s) (s && s[0] == '@')

#define CHECK_PDS_ERROR(x) \
  if (!PDS->on_error) Nbytes += BYTESIZE(PDS->pd); else { RAISE(SIGABRT); return -(x); }

#define BW(bs, x) ((bs && Is_bitmap) ? MAXBITS : (x))

#define FLAG_UPDATE(x) ((x) & 1U)
#define FLAG_FETCH(x)  ((x) & 1U)
#define FLAG_PACK(x)   ((x) & 2U)

#define PRINT_BITMAP(x)   ((x) & 1U)
#define PRINT_BITFIELD(x) ((x) & 2U)
#define PRINT_COLWISE(x)  ((x) & 4U)

typedef struct _ODB_Setvar {
  char *symbol;
  double value;
} ODB_Setvar;

typedef struct _ODB_PE_Info {
  double *addr;
  char   *varname;
  int     varname_len;
  int     npes;
  int    *nrowvec;
  int     replicate_PE;
} ODB_PE_Info;

typedef struct _ODB_Tags {
  char  *name;
  int    nmem;
  char **memb;
} ODB_Tags;

typedef enum { 
  preptag_name    = 0x1,
  preptag_type    = 0x2,
  preptag_extname = 0x4,
  preptag_exttype = 0x8
} _ODB_PrepTag_Types;

typedef struct _ODB_PrepTags { 
  /* Prepared tags; for use by codb_getnames_() */
  int    tagtype;      /* OR'red _ODB_PrepTag_Types */
  int    longname_len; /* strlen() of longname */
  char  *longname;     /* the "/xxx/yyy/zzz/" */
} ODB_PrepTags;

typedef struct _ODB_Trace {
  int handle;
  int mode;
  char *msg;
  int msglen;
  int numargs;
  int args[MAXTRACEARGS];
} ODB_Trace;

typedef struct _ODB_Funcs {
  int   it; /* virtual thread id: 0 for TABLEs, 1..N for VIEWs */
  char *name;
  void *data;
  struct _ODB_Pool *pool;
  int is_table;
  int is_considered; /* From ODB_CONSIDER_TABLES; by default considered i.e. == 1 */
  int ncols;
  int tableno;  /* Table's order number as it appears in the data layout file ("how many'th table") */
  int rank;  /* Rank in TABLE hierarchy */
  double wt; /* Hierarchy weight */
  const ODB_Tags *tags;
  const ODB_PrepTags *preptags;
  int ntag;
  int npreptag;
  int nmem;
  int has_select_distinct;
  void *(*init)(void *p, struct _ODB_Pool *pool, int is_new, int io_method, int it);
  void  (*swapout)(void *p, int free_str);
  void  (*dim)(void *p, int *nrows, int *ncols, int *nrowoffset, int procid);
  int  *(*sortkeys)(void *p, int *nsortkeys);
  int   (*update_info)(void *p, const int *ncols, int can_UPDATE[]);
  int   (*select)(void *p, ODB_PE_Info *PEinfo, int phase, void *feedback);
  void  (*peinfo)(void *p, ODB_PE_Info *PEinfo);
  void  (*cancel)(void *p);
  /* 64-bit floating point values */
  int   (*dget)(void *p,       double d[], 
	        int ldimd, int nrows, int ncols, int procid, const int flag[]);
  int   (*dput)(void *p, const double d[], 
	        int ldimd, int nrows, int ncols, int procid, const int flag[]);
  int   (*remove)(void *p);
  int   (*load)(void *p);
  int   (*store)(void *p);
  int   (*pack)(void *p);
  int   (*unpack)(void *p);
  int   *(*getindex)(void *p, const char *table, int *lenidx);
  int   (*putindex)(void *p, const char *table, int lenidx, int idx[], int by_address);
  int   (*sql)(FILE *fp, int mode, const char *prefix, const char *postfix, char **sqlout);
  struct _ODB_Funcs *next;
} ODB_Funcs;

typedef struct _ODB_PoolMask {
  int handle;
  int npools;     /* No. of pools (fixed per handle) */
  int inumt;      /* No. of threads (the N below) */
  int **poolmask; /* For each thread it (1..N):
                     Entry [it-1][0] ==> poolmask set (=1), not set (=0; the default)
	 	     Entries [it-1][1..npools] : =1 if particular pool is to be INCLUDED
		                                 =0 if particular pool is to be EXCLUDED
		  */
  char *dbname;
  struct _ODB_PoolMask *next;
} ODB_PoolMask;

typedef struct _ODB_Pool {
  int               handle;
  int               inuse;
  char             *dbname;
  char             *srcpath;
  int               poolno;
  ODB_PoolMask     *pm;
  void             (*add_var)(const char *dbname, 
			      const char *symbol, 
			      const char *viewname,
			      int it,
			      double addr);
  int              (*load)(struct _ODB_Pool *pool);
  int              (*store)(const struct _ODB_Pool *pool);
  int               nfuncs;
  ODB_Funcs        *funcs;
  struct _ODB_Pool *next;
} ODB_Pool;

#define MAX_ODB_GLOBAL_LOCKS_OPENMP 4

#if defined(ODB_POOLS)
ODB_Pool *first_pool = NULL;
ODB_Pool *last_pool = NULL;
o_lock_t ODB_global_mylock[MAX_ODB_GLOBAL_LOCKS_OPENMP] = { 0 }; /* Specific OMP-locks; GLOBAL-variable; initialized only once in
							     odb/lib/codb.c, routine codb_init_omp_locks_() */
#else
extern ODB_Pool *first_pool;
extern ODB_Pool *last_pool;
extern o_lock_t ODB_global_mylock[MAX_ODB_GLOBAL_LOCKS_OPENMP];  /* Specific OMP-locks; GLOBAL-variable; initialized only once in
							     odb/lib/codb.c, routine codb_init_omp_locks_() */
#endif

extern int
ODB_savelist(const char *dbname, /* NULL or f.ex. "ECMA" */
	     const char *name);  /* Like "colname@tablename" */

typedef struct _ODB_Anchor_Funcs {
  int  (*create_funcs)(ODB_Pool *pool, int is_new, int io_method, int it);
  int  (*load)(ODB_Pool *pool);
  int  (*store)(const ODB_Pool *pool);
} ODB_Anchor_Funcs;

extern void
codb_set_entrypoint_(const char *dbname,
		     /* Hidden arguments */
		     int dbname_len);

extern void
ODB_add2funclist(const char *dbname, 
		 void (*func)(),
		 int funcno);

#define ODB_ANCHOR(db) \
  { \
    extern void db##_print_flags_file(); \
    extern ODB_Funcs *Anchor2##db(void *, ODB_Pool *, int *, int it); \
    ODB_addstatfunc(#db, NULL, Anchor2##db); \
    ODB_add2funclist(#db, db##_print_flags_file, 1); \
  }

#define ODB_ANCHOR_VIEW(db, view) \
  { \
    extern ODB_Funcs *Anchor2##db##_##view(void *, ODB_Pool *, int *, int it); \
    ODB_addstatfunc(#db, #view, Anchor2##db##_##view); \
  }

extern void 
codb_save_peinfo_(const int *vhandle,
		  const int *replicate_PE, 
		  const int *npes);

extern void 
codb_restore_peinfo_(const int *vhandle,
		     int *replicate_PE, 
		     int *npes);

extern ODB_Funcs *
get_forfunc(int handle, 
	    int poolno, 
	    int it, 
	    const char *dataname,
	    int do_abort);

extern int 
put_forfunc(ODB_Funcs *thisfunc, 
	    int handle, 
	    int poolno, 
	    int it, 
	    const char *dataname);

extern void
nullify_forfunc(int handle, 
		int poolno, 
		int it, 
		const char *dataname);

extern void
print_forfunc_(const int *enforce,
	       const char *msg,
	       /* Hidden arguments */
	       int msg_len);

extern void
ctxreg_(const char *dbname,
	const char *retr,
	const int  *version,
	const int  *ctxid,
	int *retcode,
	/* Hidden arguments */
	int dbname_len,
	int retr_len);

extern void
ctxid_(const char *dbname,
       const char *retr,
       const int  *version,
       int *ctxid,
       const int *ifailmsg,
       int *retcode,
       /* Hidden arguments */
       int dbname_len,
       int retr_len);

extern void
ctxdebug_(const int *enforce,
	  const char *msg,
	  /* Hidden arguments */
	  int msg_len);

extern void 
cmdb_name_(const char *colname,
	   char mdbname[],
	   int *retcode,
	   /* Hidden arguments */
	         int colname_len,
	   const int mdbname_len);

extern void
cmdb_reg_(const char *colname,
	  const char *mdbname,
	  int *mdbkey,
	  const int *it,
	  int *retcode,
	  /* Hidden arguments */
	  int colname_len,
	  int mdbname_len);

extern void
cmdb_vecreg_(const char *colname,
	     const char *mdbname,
	     int vecmdbkey[],
	     const int *low,
	     const int *high,
	     const int *it,
	     int *retcode,
	     /* Hidden arguments */
	     int colname_len,
	     int mdbname_len);

extern void
cmdb_vecset_(const double zaddr[],
	     const int *n_zaddr,
	     int *retcode);

extern void
cmdb_set_(const char *colname,
	  const int *actual_column_index,
	  const int *it,
	  int *retcode,
	  /* Hidden arguments */
	  int colname_len);

extern void
cmdb_reset_(const char *colname,
	    int *reset_value,
	    const int *it,
	    int *retcode,
	    /* Hidden arguments */
	    int colname_len);

extern void
cmdb_get_(const char *colname,
	  int *get_value,
	  const int *it,
	  int *retcode,
	  /* Hidden arguments */
	  int colname_len);

extern void
cmdb_addr_(const char *colname,
	   double *zaddr,
	   const int *it,
	   int *retcode,
	   /* Hidden arguments */
	   int colname_len);

extern void
cmdb_debug_(const int *enforce,
	    const char *msg,
	    /* Hidden arguments */
	    int msg_len);

extern void
cmdb_print_(const int *unit,
	    const char *msg,
	    const int *only_active,
	    const int *it,
	    int *retcode
	    /* Hidden arguments */
	    ,int msg_len);

extern ODB_Pool *
ODB_create_pool(int handle, const char *dbname, int poolno, int is_new, int io_method);

extern int
ODB_load_pool(ODB_Pool *P);

extern int
ODB_store_pool(const ODB_Pool *P);

extern void
ODB_del_vars(const char *dbname, 
	     const char *viewname, 
	     int it);

extern int
ODB_get_vars(const char *dbname,
	     const char *viewname,
	     int it,
	     int nsetvar,
	     ODB_Setvar setvar[]);

extern void
ODB_add_var(const char *dbname, 
	    const char *symbol, 
	    const char *viewname,
	    int it,
	    double addr);

extern double *
ODB_alter_var(const char   *dbname, 
	      const char   *symbol,
	      const char   *viewname,
	      int it,
	      const double *newvalue,
	      double       *oldvalue,
	      int           recur);

extern double *
ODB_getaddr_var(const char   *dbname, 
		const char   *symbol,
		const char   *viewname,
		int it);

extern double
ODB_getval_var(const char   *dbname, 
	       const char   *symbol,
	       const char   *viewname,
	       int it);

extern int
ODB_add_funcs(ODB_Pool *pool, ODB_Funcs *funcs, int it);

extern ODB_PoolMask *
ODB_get_poolmask_by_handle(int handle);

extern void
codb_reset_poolmask_(const int *handle,
		     const int *ithread);

extern void
codb_print_poolmask_(const int *handle,
		     const int *ithread);

extern void 
apply_poolmasking_(const int *khandle, const int *kversion, 
		   const char *cdlabel, const int *kvlabel,
		   const int *ktslot, const int *kobstype, const int *kcodetype, const int *ksensor,
		   const int *ksubtype, const int *kbufrtype, const int *ksatinst
		   /* Hidden arguments */
		   , int cdlabel_len);

extern void
codb_poolmasking_status_(const int *handle,
			 int *retcode);

extern void
codb_toggle_poolmask_(const int *handle, 
		      const int *onoff, 
		      int *oldvalue);

extern void
codb_alloc_poolmask_(const int *maxhandle);

extern void
codb_end_poolmask_(const int *handle);

extern void
codb_init_poolmask_(const int *handle,
		    const char *dbname,
		    const int *poolnos_in
		    /* Hidden arguments */
		    ,int dbname_len);

extern void
codb_get_permanent_poolmask_(const int *handle,
			     const int *num_poolnos_in,
			     int  poolnos[],
			     int *num_poolnos_out);

extern void
codb_get_poolmask_(const int *handle,
		   const int *poolnos_in,
		         int  poolnos[],
		         int *poolmask_set,
		         int *poolnos_out);

extern void
codb_set_poolmask_(const int *handle,
		   const int *poolnos_in,
		   const int  poolnos[],
		   const int *onoff);

extern void
odb_flpcheck_(const double d[],
	      const   int *nd,
	              int  flag[],
	      const   int *nf,
	              int *rinf,
	              int *rtiny,
	              int *rnan);

extern void
odb_intcheck_(const double d[],
	      const   int *nd,
	      const   int *test_unsigned_only,
	              int  flag[],
	      const   int *nf,
	              int *nlo,
	              int *nhi);

extern FILE *
ODB_getprt_FP();

extern void
ODB_check_considereness(int is_considered,
			const char *tblname);
extern void
codb_consider_table_(const int *handle,
		     const char *tblname, /* Must begin with '@' in front of */
		     int *option_code, /* -1 = get info; 1/0 = set consider/not_consider'ness */
		     int *retcode,     /* previous value of consider'ness */
		     /* Hidden arguments */
		     int tblname_len);

extern void
codb_print_flags_file_(const char *dbname,
		       const int *myproc,
		       int *retcode,
		       /* Hidden arguments */
		       int dbname_len);

extern void
codb_static_init_(const char *a_out,
		  const char *dbname,
		  const int *myproc,
		  int *retcode,
		  /* Hidden arguments */
		  int a_out_len,
		  int dbname_len);

extern void
codb_sqlprint_(const int *handle,
	       const char *dataname, 
	       int *retcode,
	       /* Hidden arguments */
	       int dataname_len);

extern void
codb_getindex_(const int *handle,
	       const int  *poolno,
	       const char *viewname,
	       const char *tablename,
	       const int *idxlen,
	       int idx[],
	       int *retcode,
	       /* Hidden arguments */
	       int viewname_len,
	       int tablename_len);

extern void
codb_putindex_(const int *handle,
	       const int  *poolno,
	       const char *viewname,
	       const char *tablename,
	       const int *idxlen,
	       const int idx[],
	       int *retcode,
	       /* Hidden arguments */
	       int viewname_len,
	       int tablename_len);

extern void 
codb_gethandle_(const int *handle,
		const char *dataname,
		int *retcode,
		/* Hidden arguments */
		int dataname_len);

extern void 
codb_get_view_info_(const int *handle,
		    const char *dataname,
		    int  view_info[],
		    const int *nview_info,
		    int *retcode,
		    /* Hidden arguments */
		    int dataname_len);

extern void 
codb_sortkeys_(const int *handle,
	       const char *dataname,
	       int *nkeys,
	       int  mkeys[],
	       int *retcode,
	       /* Hidden arguments */
	       int dataname_len);

extern void 
codb_update_info_(const int *handle,
		  const char *dataname,
		  const int *ncols,
		  int  can_UPDATE[],
		  int *retcode,
		  /* Hidden arguments */
		  int dataname_len);

extern void
codb_twindow_(const int *target_date,
	      const int *target_time,
	      const int *anal_date,
	      const int *anal_time,
	      const int *left_margin,
	      const int *right_margin,
	      int *retcode);

extern void
codb_tdiff_(const int *target_date,
	    const int *target_time,
	    const int *anal_date,
	    const int *anal_time,
	    int *diff);

extern void
codb_envtransf_(const char *in,
		      char *out,
		       int *retcode,
		/* Hidden arguments */
		      int  in_len,
		const int  out_len);

extern void 
codb_truename_(const char *in,
	             char *out,
	              int *retcode,
	       /* Hidden arguments */
	             int  in_len,
	       const int  out_len);

extern void
codb_pc_filter_(const char *in,
		char *out,
		const int *procid,
		int *retcode,
		/* Hidden arguments */
		int in_len,
		const int out_len);

extern void
codb_trace_init_(int *trace_on);

extern void
codb_trace_(const int  *handle,
	    const int  *mode,
	    const char *msg,
	    const int   args[],
	    const int  *numargs,
	    /* Hidden arguments */
	    int msg_len);

extern FILE *
ODB_trace_fp();

extern void 
codb_trace_begin_();

extern void 
codb_trace_end_();

extern int
ODB_debug_print_index();

extern void
codb_progress_bar_(const int *iounit,
		   const char *dtname,
		   const int *curpool,
		   const int *maxpool,
		   const int *currows,
		   const int *totalrows,
		   const double *wtime,
		   const int *newline
		   /* Hidden arguments */
		   , int dtname_len);

extern void
ODB_packing_setup(int *prtmsg, int *threshold, double *factor);

extern int
ODB_packing(const int *pmethod);

extern void
ODB_packing_trace(int mode,
		  const char *type, const char *name, const char *table,
		  int pmethod, int pmethod_from_datatype,
		  int dlen, int sizeof_dlen, int pdlen, uint datatype);

extern double *
ODB_unpack_DBL(const uint pd[],
               const int  pdlen,
                     int *dlen,
                     int *method_used,
	            uint  datatype);

extern uint *
ODB_pack_DBL(const double d[],
               const int  dlen,
                     int *method,
                     int *pdlen);

extern int *
ODB_unpack_INT(const uint pd[],
               const int  pdlen,
                     int *dlen,
                     int *method_used,
	            uint  datatype);

extern uint *
ODB_pack_INT(const int  d[],
             const int  dlen,
                   int *method,
                   int *pdlen);

extern uint *
ODB_unpack_UINT(const uint pd[],
                const int  pdlen,
                      int *dlen,
                      int *method_used,
	             uint  datatype);

extern uint *
ODB_pack_UINT(const uint d[],
              const int  dlen,
                    int *method,
                    int *pdlen);

extern void
codb_print_vars_(const int *enforce,
		 const char *msg,
		 /* Hidden arguments */
		 int msg_len);

extern void
codb_procdata_(int *myproc,
	       int *nproc,
	       int *pid,
	       int *it,
	       int *inumt);

extern void
codb_init_(const int *myproc, 
	   const int *nproc);

extern void
setup_sort_(const int *func_no,
	    int *prev_func_no);

extern void 
init_region_(int array[], 
	     const int *nbytes, 
	     const int *the_magic_4bytes);

extern void
codb_abort_func_(const char *msg,
		 /* Hidden arguments */
		 int msg_len);

extern void 
codb_register_abort_func_(const char *name,
                          /* Hidden arguments */
                          int name_len);

extern const char *
odb_datetime_(int *date_out, int *time_out);

extern const char *
odb_resource_stamp_(const char *label);

extern void
codb_datetime_(int *date_out, int *time_out);

extern void
codb_analysis_datetime_(int *date_out, int *time_out);

extern const char *
codb_versions_(double *major, double *minor);

extern void
codb_npools_(const char *dbname,
	     int *npools,
	     int *retcode,
	     /* Hidden arguments */
	     int dbname_len);

extern void 
codb_create_pool_(const int  *handle,
		  const char *dbname,
		  const int  *poolno,
		  const int  *is_new,
		  const int  *io_method,
		  int *retcode,
		  /* Hidden arguments */
		  int dbname_len);

extern void
codb_close_(const int *handle,
	    const int *save,
	          int *retcode);

extern void
codb_load_(const int *handle,
	   const int *poolno,
	   int *retcode);

extern void
codb_store_(const int *handle,
	    const int *poolno,
	    int *retcode);

extern void
codb_select_(const int *handle,
	     const int  *poolno,
	     const char *dataname,
	     int *nrows,
	     int *ncols,
	     int *retcode,
	     /* Hidden arguments */
	     int dataname_len);

extern void
codb_mp_select_(const int *handle,
		const int *poolno,
		const char *dataname,
		int nrows[],
		int *ncols,
		int *retcode,
		const char *pevar,
		const int *npes,
		const int *replicate_PE,
		/* Hidden arguments */
		int dataname_len,
		int pevar_len);

extern void
codb_get_npes_(const int *handle,
	       const int *poolno,
	       const char *dataname,
	       int *replicate_PE,
	       int *retcode,
	       /* Hidden arguments */
	       int dataname_len);

extern void
codb_get_rowvec_(const int *handle,
		 const int *poolno,
		 const char *dataname,
		 int  nrows[],
		 const int *npes,
		 int *retcode,
		 /* Hidden arguments */
		 int dataname_len);

extern void
codb_cancel_(const int *handle,
	     const int  *poolno,
	     const char *dataname,
	     int *retcode,
	     /* Hidden arguments */
	     int dataname_len);

extern void
codb_swapout_(const int  *handle,
	      const int  *poolno,
	      const char *dataname,
	      const int  *save,
	      const int  *free_str,
	      int  *retcode,
	      /* Hidden arguments */
	      int dataname_len);

extern void
codb_packer_(const int  *handle,
	     const int  *poolno,
	     const char *dataname,
	     const int  *pack_it,
	     int *retcode,
	     /* Hidden arguments */
	     int dataname_len);

extern void
codb_getval_(const char   *dbname,
	     const char   *varname,
	     const char   *viewname,
	     double *value,
	     /* Hidden arguments */
	     int dbname_len,
	     int varname_len,
	     int viewname_len);

extern void
codb_setval_(const char   *dbname,
	     const char   *varname,
	     const char   *viewname,
	     const double *newvalue,
	           double *oldvalue,
	     /* Hidden arguments */
	     int dbname_len,
	     int varname_len,
	     int viewname_len);


extern void
codb_remove_(const int *handle,
	     const int  *poolno,
	     const char *dataname,
	     int *retcode,
	     /* Hidden arguments */
	     int dataname_len);


extern void
codb_dget_(const int *handle,
	   const int  *poolno,
	   const char *dataname,
	   double d[],
	   const int *doffset,
	   const int *ldimd,
	   const int *nrows,
	   const int *ncols,
	   const int  flag[],
	   const int *procid,
	   int *retcode,
	   /* Hidden arguments */
	   int dataname_len);

extern void
codb_dput_(const int *handle,
	   const int  *poolno,
	   const char *dataname,
	   const double d[],
	   const int *doffset,
	   const int *ldimd,
	   const int *nrows,
	   const int *ncols,
	   const int  flag[],
	   const int *procid,
	   int *retcode,
	   /* Hidden arguments */
	   int dataname_len);

extern void
codb_getsize_(const int *handle,
	      const int  *poolno,
	      const char *dataname,
	      int *nrows,
	      int *ncols,
	      const int *recur,
	      int *retcode,
	      /* Hidden arguments */
	      int dataname_len);

extern void
write_ddl_(const int  *handle,
	   const int  *iounit,
	   int *retcode);

extern void
codb_write_metadata_(const int  *handle,
		     const int  *iounit,
		     const int  *npools,
		     const int   CreationDT[],
		     const int   AnalysisDT[],
		     const double  *major,
		     const double  *minor,
		     const int  *io_method,
		     int *retcode);

extern void
codb_write_metadata2_(const int  *handle,
		      const int  *iounit,
		      const int  *npools,
		      const int  *ntables,
		      /* const int   fsize[], *//* Npools x Ntables */
		      int *retcode);

extern void
codb_write_metadata3_(const int  *handle,
		      const int  *iounit,
		      int *retcode);

extern void
codb_read_metadata_(const int  *handle,
		    const int  *iounit,
		    int  *npools,
		    int   CreationDT[],
		    int   AnalysisDT[],
		    double  *major,
		    double  *minor,
		    int  *io_method,
		    int *retcode);

extern void
codb_read_metadata2_(const int  *handle,
		     const int  *iounit,
		     const int  *npools,
		     const int  *ntables,
		     /*      int   fsize[], */ /* Npools x Ntables */
		     int *retcode);

extern void 
codb_getnames_(const int *handle,
	       const char *dataname,
	       const int *what, /* 1  = datatype, 
				   2  = varname, 
				   3  = tablename, 
				   4  = viewname,
				   11 = ftntype,
				  101 = exttype,    (same as datatype, but adds bit<#> for bitfield members)
				  102 = extname,    (same as varname, but gets bitfield members)
				  111 = extftntype, (same as ftntype, but handles bitfield members)
				*/
	       char *output,    /* Output string: "/xxx/yyy/zzz/" */
	       int *actual_output_len, /* # of bytes written into *output, excluding '\0' */
	       int *retcode,    /* # of cols resolved */
	       /* Hidden arguments */
	       int dataname_len,
	       const int output_len);

extern void 
codb_getprecision_(const int *handle,
		   const char *dataname,
		   int *maxbits,
		   int *anyflp,
		   int *retcode,
		   /* Hidden arguments */
		   int dataname_len);

extern void
codb_makeview_(const int  *handle,
               const char *dataname,
               const char *viewfile,
               const char *select,
               const char *uniqueby,
               const char *from,
               const char *where,
               const char *orderby,
	       const char *set,
	       const char *query,
               int *retcode,
	       /* Hidden arguments */
               int dataname_len,
               int viewfile_len,
	       int select_len,
	       int uniqueby_len,
	       int from_len,
	       int where_len,
	       int orderby_len,
	       int set_len,
	       int query_len);

extern void
codb_linkdb_(const char *dbname,
	     int *retcode,
	     /* Hidden arguments */
	     int dbname_len);

extern void
codb_linkview_(const int *handle, 
	       const char *dataname,
	       int *retcode,
	       /* Hidden arguments */
	       int dataname_len);

extern void
codb_filesize_(const char *filename,
	       int *retcode,
	       /* Hidden arguments */
	       int filename_len);

extern void
codb_remove_file_(const char *filename,
		  int *retcode,
                  /* Hidden arguments */
                  int filename_len);

extern void
codb_rename_file_(const char *oldfile,
		  const char *newfile,
		  int *retcode,
                  /* Hidden arguments */
		  int newfile_len,
                  int oldfile_len);

extern void
codb_tablesize_(const char *dbname,
		const char *table,
		const int  *poolno,
		int *retcode,
		/* Hidden arguments */
		int dbname_len,
		int table_len);

extern void
ODB_addstatfunc(const char *dbname,
		const char *viewname,
		ODB_Funcs *(*anchor)(void *V, ODB_Pool *pool, int *ntables, int it));

extern int
ODB_undo_dynlink(const char *dbname, 
		 boolean views_only);

extern void
codb_test_index_range_(const int vec[],
		       const int *veclen,
		       const int *low,
		       const int *high,
		       int *retcode);

extern void 
codb_mask_control_word_(double vec[],
			const int *k1, /* Note : C-indexing */
			const int *k2, /* Note : C-indexing */
			const int *doffset,
			const int poolno[]);

extern void 
codb_put_control_word_(double vec[],
		       const int *k1,
		       const int *k2,
		       const int *doffset,
		       const int *poolno,
		       const int *noffset);

extern void 
codb_get_control_word_(const double vec[],
		       const int *k1,
		       const int *k2,
		       const int *doffset,
		       ll_t ctrlw[]);

extern void
codb_get_pool_count_(const double vec[],
		     const int *k1,
		     const int *k2,
		     const int *doffset,
		     const int *npools,
		     const int poolno[],
		     int *retcode);

extern void
codb_get_poolnos_(const double vec[],
		  const int *k1,
		  const int *k2,
		  const int *doffset,
		  int poolno_out[]);

extern void
codb_get_rownum_(const double vec[],
		 const int *k1,
		 const int *k2,
		 const int *doffset,
		 const int *noffset,
		 int rownum[]);

extern void 
cmask32bits_(uint u[], const int *n, const int *nbits);

extern void 
cmask64bits_(u_ll_t u[], const int *n, const int *nbits);

extern void
codb_init_ae_dump_(int *retcode);

void
codb_ae_dump_(const int *handle,
	      const int *is_get,
	      const int *poolno,
	      const char *dtname,
	      const int *datatype,
	      const int *nra,
	      const int *nrows,
	      const int *ncols,
	      const void *data
	      /* Hidden arguments */
	      , int dtname_len);

extern void
codb_vechash_(const int *nval,
	      const int *nlda,      /* the leading dimension of u ; >= Nval */
	      const int *nelem, 
	      const uint u[], /* actual size : Nlda x  Nelem */
	            uint h[]);

extern uint 
ODB_Hashsize();

extern void 
ODB_Hash_print(FILE *fp);

extern int
ODB_Unique(const int n, ...);

extern void
ODB_Update_Hashmaxmin(int n, const uint h[]);

extern void
codb_hash_set_lock_();

extern void
codb_hash_unset_lock_();

extern void
codb_hash_init_();

extern void
codb_hash_reset_();

extern void
codb_d_unique_(const int *n, 
	       const double d[],
	       const uint *hash,
	       int *is_unique,
	       int *tag,
	       uint *hash_out);

extern void
codb_r_unique_(const int *n,
	       const float r[],
	       const uint *hash,
	       int *is_unique,
	       int *tag,
	       uint *hash_out);

extern void
codb_ui_unique_(const int *n,
		const uint ui[],
		const uint *hash,
		int *is_unique,
		int *tag,
		uint *hash_out);

extern void
ODB_dbl2dbl(double to[], 
	    const double from[],
	    int n);

extern void
ODB_float2dbl(double to[], 
	      const float from[],
	      int n);

extern void
ODB_uint2dbl(double to[],
	     const uint from[],
	     int n);

extern boolean
ODB_twindow(int target_date,  /* Date to be checked */   
	    int target_time,  /* Time to be checked */
	    int anal_date,    /* Analysis date in format YYYYMMDD */
	    int anal_time,    /* Analysis time in format   HHMMSS */
	    int left_margin,  /* Left bdry; offset from analysis tstamp in +/-HHMMSS, HH can be > 23 */
	    int right_margin  /* Right bdry; offset from analysis tstamp in +/-HHMMSS, HH can be > 23 */
	    );

extern int
ODB_tdiff(int target_date,  /* Date to be checked */   
	  int target_time,  /* Time to be checked */
	  int anal_date,    /* Analysis date in format YYYYMMDD */
	  int anal_time     /* Analysis time in format   HHMMSS */
	  );

extern boolean
ODB_uint_equal(const uint u1[], const uint u2[], int n);

extern boolean
ODB_uchar_equal(const uchar u1[], const uchar u2[], int n);

extern void
ODB_get_packing_consts(uint *magic, uint *hdrlen, uint *maxshift,
		       double *nmdi, double *rmdi, int *new_version);

extern void
codb_d2u_(const double *d, uint *u);

extern int
ODB_min_alloc();

extern int
ODB_inc_alloc(int n, int min_alloc);

extern void
codb_set_signals_();

extern void 
codb_ignore_alarm_();

extern void 
codb_catch_alarm_(int *sig);

extern void 
codb_set_alarm_();

extern void 
codb_send_alarm_(int *pid);

extern void
codb_closeprt_(int *retcode);

extern void
codb_openprt_(const char *filename,
	      const int *append_mode,
	      int *retcode,
	      /* Hidden arguments */
	      int filename_len);

extern void
codb_lineprt_(const unsigned char *line,
	      int *retcode,
	      /* Hidden arguments */
	      int line_len);

extern void
ODB_iolock(int onoff);

extern int
get_thread_id_(); /* From "ifsaux/utilities/get_thread_id.F90" */

extern int
get_max_threads_(); /* From "ifsaux/utilities/get_max_threads.F90" */

/* The following 6 OpenMP init/lock/unlock routines can be found
   from "ifsaux/support/coml_binding.F90" */

extern int
ODB_WildCard(const double *d, const char *s2);

extern void    destroy_alist();
extern char   *init_alist(const char *p);
extern boolean in_alist(const char *p);
extern char   *add_alist(const char *p);

/* Consistent logical filenames for TABLEs */

/* Since ALLOCX may use alloca(), don't encapsulate the MakeFileName around {}'s 
   Please note that you have to use FREEX, not FREE-macro to deallocate "filename" */
#define MakeFileName(filename, dbname, table, poolno) \
 ALLOCX(filename, strlen(dbname) + strlen(table) + 20); \
 sprintf(filename, "%s.%s.%d", dbname, table, poolno); \

/* Generic data structure (DS) manipulation macros */

typedef struct {
  uint *pd;
  int   pdlen;
  void *opaque;
  int   nbytes;
  int   on_error;
} Packed_DS;

#define DefineDS(Type) \
  typedef struct { \
    char *type; \
    char *name; \
    char *xname; \
    char *table; \
    Type *d; \
    uint *pd; \
    uint  datatype; \
    int   elemsize; \
    int   dlen; \
    int   nalloc; \
    int   pdlen; \
    int   pmethod; \
    int   pmethod_from_datatype; \
    int   is_packed; \
    int   savelist; \
    void *saved_data; \
    int   saved_data_nbytes; \
    int   saved_data_N[2]; \
  } DS_##Type

#define DeclareDS(Type, Var) DS_##Type Var

#ifdef ODB_GENCODE
/* For generated codes only */

#define OFFSET_Macro(macro,i,offset) \
(((i+offset)>=i##_lo && (i+offset)<i##_hi) ? macro((int)(i+offset)) : 0)

#define FreeDS(P, Var, Nbytes, Count) { \
  if (P->Var.is_packed) { Nbytes += P->Var.pdlen * sizeof(*P->Var.pd); } \
                   else { Nbytes += P->Var.dlen * P->Var.elemsize; } \
  if (P->Var.savelist == 0) Nbytes += P->Var.saved_data_nbytes; \
  Count++; FREE_alldata(P->Var); \
}

/* Copy for Get/Put Table */

#define DefineCopyGet_TABLE(Key, ExtType, Table, Type) \
PRIVATE void Copy##Key##Get_##Type##_T_##Table \
(int Flag, int Count, ExtType D[], const Type Var[]) \
{ if (FLAG_FETCH(Flag)) { int K; for (K=0; K<Count; K++) D[K] = Var[K]; } }

#define DefineCopyPut_TABLE(Key, ExtType, Table, Type) \
PRIVATE void Copy##Key##Put_##Type##_T_##Table \
(int Flag, int Count, Type Var[], const ExtType D[]) \
{ if (FLAG_UPDATE(Flag)) { int K; for (K=0; K<Count; K++) Var[K] = D[K]; } }

#define Call_CopyGet_TABLE(Dbase, Key, Num, Table, Type, D, Var, Count) \
{ \
  Type *Ptr = UseDS(P, Dbase, Type, Var); \
  if (P->Var.d != Ptr || !Ptr || P->Var.dlen < Count) { \
    fprintf(stderr,\
    "***Error in CopyGet_TABLE(%s, col#%d, @%s, d=0x%x, LdimD=%d, var=%s, Ptr=0x%x, Var.d=0x%x, dlen=%d, Count=%d\n", \
    #Dbase, Num, #Table, D, LdimD, P->Var.name, Ptr, P->Var.d, P->Var.dlen, Count); \
    RAISE(SIGABRT); \
  } \
  Copy##Key##Get_##Type##_T_##Table \
    (Flag[(Num-1)], Count, &D[(Num-1)*LdimD], Ptr); \
  if (FLAG_PACK(Flag[(Num-1)])) { Packed_DS *Packed = PackDS(P, Dbase, Type, Var); FREE(Packed); } \
}

#define Call_CopyPut_TABLE(Dbase, Key, Num, Table, Type, Var, D, Count) \
{ \
  Type *Ptr = UseDSalloc(P, Dbase, Type, Var, Offset, \
                         (DoAlloc || P->Var.nalloc < P->Nalloc) ? P->Nalloc : 0); \
  int Dlen = P->Var.dlen; \
  if (P->Var.d + Offset != Ptr || !Ptr || P->Var.nalloc < Count) { \
    fprintf(stderr,\
    "***Error in CopyPut_TABLE(%s, col#%d, @%s, d=0x%x, LdimD=%d, var=%s, Ptr=0x%x, Var.d+%d=0x%x, nalloc=%d, Count=%d\n", \
    #Dbase, Num, #Table, D, LdimD, P->Var.name, Ptr, Offset, P->Var.d + Offset, P->Var.nalloc, Count); \
    RAISE(SIGABRT); \
  } \
  Copy##Key##Put_##Type##_T_##Table \
    (Flag[(Num-1)], Count, Ptr, &D[(Num-1)*LdimD]); \
  P->Var.dlen = Dlen + Count; \
  if (FLAG_PACK(Flag[(Num-1)])) { Packed_DS *Packed = PackDS(P, Dbase, Type, Var); FREE(Packed); } \
}

/* Gather/Scatter for Get/Put View */

#define DefineGatherGet_VIEW(Key, ExtType, View, Type, Macro, Var) \
PRIVATE void Gather##Key##Get_##Type##_V_##View##_##Macro \
(int K1, int K2, const int Index[], ExtType D[], const Type Var[]) \
{ int K; for (K=K1; K<K2; K++) Macro(D[K-K1], Index[K]); } \
\
PRIVATE void noidxGather##Key##Get_##Type##_V_##View##_##Macro \
(int K1, int K2, ExtType D[], const Type Var[]) \
{ int K; for (K=K1; K<K2; K++) Macro(D[K-K1], K-K1); }

#define USE_INDEX(P,Var) (P && P->IO_method == 5 && !Var.d && !Var.pd) ? 1 : 0

#define Call_GatherGet_VIEW(Dbase, Key, Num, View, Type, Macro, K1, K2, Table, D, Var) { \
 if (Num <= Ncols && FLAG_FETCH(Flag[(Num-1)])) { \
    boolean use_index = USE_INDEX(P->T_##Table,P->T_##Table->Var); \
    /* boolean use_index = 0; activate this line if the line above is shocking! */ \
    int *idxaddr = &P->Index_##Table[K1]; \
    int ncount = K2 - K1; \
    Type *Ptr = UseDSindex(P->T_##Table, Dbase, Type, Var, \
                           use_index ? idxaddr : NULL, ncount); \
    int low = 0; \
    int high = P->T_##Table->Var.dlen - 1; \
    int out_of_range = 0; \
    if (!use_index) codb_test_index_range_ \
    (idxaddr, &ncount, &low, &high, &out_of_range); \
    if (do_trace) { \
      ODB_Trace TracE; \
      TracE.handle = P->Handle; \
      TracE.msg = "Fetching '" #Var "@" #Table "' in view '" #View "'"; \
      TracE.msglen = strlen(TracE.msg); \
      TracE.args[0] = P->Funcs->pool->poolno; \
      TracE.args[1] = Num; \
      TracE.args[2] = K1; \
      TracE.args[3] = K2; \
      TracE.args[4] = LdimD; \
      TracE.args[5] = ncount; \
      TracE.args[6] = out_of_range; \
      TracE.args[7] = use_index; \
      TracE.numargs = 8; \
      TracE.mode = -1; \
      codb_trace_(&TracE.handle, &TracE.mode, \
                  TracE.msg, TracE.args, &TracE.numargs, TracE.msglen); \
    } \
    if (P->T_##Table->Var.d != Ptr || !Ptr || out_of_range > 0) { \
      fprintf(stderr,\
      "***Error in GatherGet_VIEW(%s, col#%d, %s, d=0x%x, LdimD=%d, var=%s@%s, Ptr=0x%x, " \
      "Var.d=0x%x, Var.dlen=%d, ncount=%d, low=%d, high=%d, out_of_range=%d, use_index=%d\n", \
      #Dbase, Num, #View, D, LdimD, #Var, #Table, Ptr, \
      P->T_##Table->Var.d, P->T_##Table->Var.dlen, ncount, \
      low, high, out_of_range, use_index); \
      RAISE(SIGABRT); \
    } \
    if (!use_index) { \
      Gather##Key##Get_##Type##_V_##View##_##Macro \
      (K1, K2, P->Index_##Table, &D[(Num-1)*LdimD], Ptr); \
    } \
    else { \
      int Dummy = 0; \
      noidxGather##Key##Get_##Type##_V_##View##_##Macro \
      (K1, K2, &D[(Num-1)*LdimD], Ptr); \
      FreeDS(P->T_##Table, Var, Dummy, Dummy); \
    } \
 } \
 if (FLAG_PACK(Flag[(Num-1)])) { Packed_DS *Packed = PackDS(P->T_##Table, Dbase, Type, Var); \
                                 FREE(Packed); } \
}

#define DefineScatterPut_VIEW(Key, ExtType, View, Type, Macro, Var) \
PRIVATE void Scatter##Key##Put_##Type##_V_##View##_##Macro \
(int K1, int K2, const int Index[], Type Var[], const ExtType D[]) \
{ int K; for (K=K1; K<K2; K++) Macro(Index[K], D[K-K1]); }

#define Call_ScatterPut_VIEW(Dbase, Key, Num, View, Type, Macro, K1, K2, Table, Var, D) { \
 if (Num <= Ncols && P->can_UPDATE[(Num-1)] && FLAG_UPDATE(Flag[(Num-1)])) { \
    Type *Ptr = UseDSlong(P->T_##Table, Dbase, Type, P->T_##Table->Var); \
    int *idxaddr = &P->Index_##Table[K1]; \
    int ncount = K2 - K1; \
    int low = 0; \
    int high = P->T_##Table->Var.dlen - 1; \
    int out_of_range = 0; \
    codb_test_index_range_ \
    (idxaddr, &ncount, &low, &high, &out_of_range); \
    if (do_trace) { \
      ODB_Trace TracE; \
      TracE.handle = P->Handle; \
      TracE.msg = "Updating '" #Var "@" #Table "' in view '" #View "'"; \
      TracE.msglen = strlen(TracE.msg); \
      TracE.args[0] = P->Funcs->pool->poolno; \
      TracE.args[1] = Num; \
      TracE.args[2] = K1; \
      TracE.args[3] = K2; \
      TracE.args[4] = LdimD; \
      TracE.args[5] = ncount; \
      TracE.args[6] = out_of_range; \
      TracE.numargs = 7; \
      TracE.mode = -1; \
      codb_trace_(&TracE.handle, &TracE.mode, \
                  TracE.msg, TracE.args, &TracE.numargs, TracE.msglen); \
    } \
    if (P->T_##Table->Var.d != Ptr || !Ptr || out_of_range > 0) { \
      fprintf(stderr,\
      "***Error in ScatterPut_VIEW(%s, col#%d, %s, d=0x%x, LdimD=%d, var=%s@%s, Ptr=0x%x, " \
      "Var.d=0x%x, Var.dlen=%d, ncount=%d, low=%d, high=%d, out_of_range=%d\n", \
      #Dbase, Num, #View, D, LdimD, #Var, #Table, Ptr, \
      P->T_##Table->Var.d, P->T_##Table->Var.dlen, ncount, \
      low, high, out_of_range); \
      RAISE(SIGABRT); \
    } \
    Scatter##Key##Put_##Type##_V_##View##_##Macro \
    (K1, K2, P->Index_##Table, Ptr, &D[(Num-1)*LdimD]); \
 } \
 if (FLAG_PACK(Flag[(Num-1)])) { Packed_DS *Packed = PackDS(P->T_##Table, Dbase, Type, Var); \
                                 FREE(Packed); } \
}

/* Macros for Load/Store tables */

#define Call_TABLE_Load(Table, Data, LoadFunc, Is_considered) \
{ \
   int bytes = Is_considered ? LoadFunc(Data) : 0; \
   if (bytes < 0) { \
     fprintf(stderr,"***Error: Unable to load table '%s' : bytes=%d\n", #Table, bytes); \
     RAISE(SIGABRT); return bytes; \
   } \
   Nbytes += bytes; \
}

#define Call_TABLE_Store(Table, Data, StoreFunc, Is_considered) \
{ \
   int bytes = Is_considered ? StoreFunc(Data) : 0; \
   if (bytes < 0) { \
     fprintf(stderr,"***Error: Unable to store table '%s' : bytes=%d\n", #Table, bytes); \
     RAISE(SIGABRT); return bytes; \
   } \
   Nbytes += bytes; \
}

/* DS I/O */

extern int
Read_DS(void *Pvar,
	int Handle, int PoolNo, int Nrows, int Byteswap, int IO_method,
	const char *Dbase, int fp_idx, const char *filename,
	uint datatype);

extern int
Write_DS(void *Pvar,
	 int Handle, int PoolNo, int Nrows, int Byteswap, int IO_method,
	 const char *Dbase, int fp_idx, const char *filename,
	 uint datatype,
	 Packed_DS *(*DoPackDS)(void *));

#define Call_Read_DS(Dbase, fp_idx, filename, Nbytes, Type, DataType, Var)  \
{ \
  Nbytes += Read_DS(&P->Var, \
		    P->Handle, P->PoolNo, P->Nrows, P->Byteswap, P->IO_method, \
		    #Dbase, fp_idx, filename, \
	            DataType); \
}

#define Call_Write_DS(Dbase, fp_idx, filename, Nbytes, Type, DataType, Var)  \
{ \
  Nbytes += Write_DS(&P->Var, \
		     P->Handle, P->PoolNo, P->Nrows, P->Byteswap, P->IO_method, \
		     #Dbase, fp_idx, filename, \
	             DataType, \
                     (Packed_DS *(*)(void *))Dbase##_DoPackDS_##Type); /* a nice type-castink! */ \
}

#ifndef ODB_MAINCODE
#define DS_DummyPacks(Dbase, FType, Type) \
extern Type *Dbase##_unpack_##FType(const uint pd[], \
				    const int pdlen, int *dlen, int *method_used, uint datatype); \
extern uint *Dbase##_pack_##FType(const Type d[], \
				  const int dlen, int *method, int *pdlen);
#else
#define DS_DummyPacks(Dbase, FType, Type) \
PUBLIC Type \
*Dbase##_unpack_##FType(const uint pd[], \
   		        const int pdlen, int *dlen, int *method_used, uint datatype) \
{ \
  *dlen = -1; \
  fprintf(stderr,\
          "***Error: Shouldn't be calling this unpacking-function %s_unpack_%s() : method=%d\n", \
          #Dbase, #FType, *method_used); \
  RAISE(SIGABRT); \
  return NULL; \
} \
PUBLIC uint \
*Dbase##_pack_##FType(const Type d[], \
		      const int dlen, int *method, int *pdlen) \
{ \
  *pdlen = -1; \
  fprintf(stderr,\
          "***Error: Shouldn't be calling this packing-function for %s_pack_%s() : method=%d\n", \
          #Dbase, #FType, *method); \
  RAISE(SIGABRT); \
  return NULL; \
}
#endif

#ifndef ODB_MAINCODE
#define DS_Unpacking(Dbase, FType, Type) \
extern Type *Dbase##_DoUnpackDS_##Type(DeclareDS(Type, *Pvar), int Offset, int AllocMore);\
extern Type Dbase##_DoUnpackValueDS_##Type(DeclareDS(Type, *Pvar), int Offset, int Nalloc);
#else
#define DS_Unpacking(Dbase, FType, Type) \
PUBLIC Type *Dbase##_DoUnpackDS_##Type(DeclareDS(Type, *Pvar), int Offset, int AllocMore) \
{ \
 Type *Ptr = NULL; \
 coml_set_lockid_(&ODB_global_mylock[0]); \
 if (Pvar->is_packed || (AllocMore > Pvar->nalloc) || (!Pvar->d && Pvar->dlen == 0)) { \
  if (Pvar->is_packed) { \
    Pvar->d = Dbase##_unpack_##FType(Pvar->pd, Pvar->pdlen, \
                                     &Pvar->dlen, &Pvar->pmethod, Pvar->datatype); \
    ODB_packing_trace(0, \
		      Pvar->type, Pvar->name, Pvar->table, \
		      Pvar->pmethod, Pvar->pmethod_from_datatype, \
		      Pvar->dlen, Pvar->elemsize, Pvar->pdlen, Pvar->datatype); \
    if (!Pvar->d || Pvar->dlen < 0) { \
      fprintf(stderr,\
              "Unable to unpack '%s:%s@%s' : d=0x%x dlen=%d x %d, pdlen=%d, method=%d, orig_method=%d\n", \
              Pvar->type, Pvar->name, Pvar->table, Pvar->d, \
	      Pvar->dlen, Pvar->elemsize, Pvar->pdlen, \
	      Pvar->pmethod, Pvar->pmethod_from_datatype); \
      RAISE(SIGABRT); \
      return NULL; /* Error */ \
    } \
    FREE_pkdata(*Pvar); \
    Pvar->nalloc = Pvar->dlen; /* Guaranteed allocation */ \
  } \
  if (AllocMore > Pvar->nalloc) { \
    ALLOCMORE(Pvar->type, Pvar->name, Pvar->table, Pvar->d, Pvar->nalloc, AllocMore); \
    Pvar->nalloc = AllocMore; \
  } \
  /* Allocate at least one element (but keep dlen == 0) */ \
  if (!Pvar->d && Pvar->dlen == 0) { \
    Pvar->nalloc = 1; CALLOC(Pvar->d,Pvar->nalloc); \
  } \
 } \
 if (Pvar->d && (Offset == 0 || (Offset > 0 && Offset < Pvar->nalloc))) { \
   Type *base_addr = Pvar->d; \
   Ptr = &base_addr[Offset]; \
 } \
 else { \
   fprintf(stderr, \
   "***Error: Cannot deliver pointer to '%s:%s@%s' at Offset=%d : Conflicting d=0x%x and/or dlen=%d, nalloc=%d, allocmore=%d\n", \
           Pvar->type, Pvar->name, Pvar->table, Offset, Pvar->d, Pvar->dlen, Pvar->nalloc, AllocMore); \
   RAISE(SIGABRT); \
 } \
 coml_unset_lockid_(&ODB_global_mylock[0]); \
 return Ptr; \
} \
PUBLIC Type Dbase##_DoUnpackValueDS_##Type(DeclareDS(Type, *Pvar), int Offset, int Nalloc) \
{ \
  Type *P = Dbase##_DoUnpackDS_##Type(Pvar, Offset, Nalloc); \
  if (!P) { \
    fprintf(stderr, \
    "***Error: Unable to get data pointer in %s_DoUnpackValueDS_%s ; Offset=%d, Nalloc=%d\n", \
            #Dbase, #Type, Offset, Nalloc); \
            RAISE(SIGABRT); \
  } \
  return *P; \
}
#endif

#ifndef ODB_MAINCODE
#define DS_Packing(Dbase, FType, Type) \
extern Packed_DS *Dbase##_DoPackDS_##Type(DeclareDS(Type, *Pvar));
#else
#define DS_Packing(Dbase, FType, Type) \
PUBLIC Packed_DS *Dbase##_DoPackDS_##Type(DeclareDS(Type, *Pvar)) \
{ \
 Packed_DS *PDS; \
 ALLOC(PDS,1); \
 coml_set_lockid_(&ODB_global_mylock[1]); { \
  int pmethod_from_datatype_override = ODB_packing(&Pvar->pmethod_from_datatype); \
  uint *pd = NULL; \
  int pdlen = 0; \
  double bytes_in = 0, bytes_out = 0; \
  double CMAbytes_in = Pvar->dlen * sizeof(double); \
  PDS->on_error = 0; \
  if (Pvar->pmethod != pmethod_from_datatype_override) { \
    int enforce_packing = (ODB_packing(NULL) == -1) ? 1 : 0; \
    if (enforce_packing > 0) { \
      /* Enforce packing with the original packing method */ \
      /* May even require unpacking of a column to achieve desired effect */ \
      /* Warning: The following may break the IO_method == 5 (DCA-fetched) */ \
      Type *d = UseDS_no_hassle(Dbase, Type, *Pvar); /* Now unpacked */ \
      int packing_method_was = Pvar->pmethod; /* Record the packing method used */ \
      /* Set packing method back to the original, derived from datatype (unless overridden) */ \
      Pvar->pmethod = pmethod_from_datatype_override; \
      Pvar->pd = pd = Dbase##_pack_##FType(d, Pvar->dlen, &Pvar->pmethod, &pdlen); /* Re-pack */ \
      ODB_packing_trace(2, \
			Pvar->type, Pvar->name, Pvar->table, \
			packing_method_was, pmethod_from_datatype_override, \
			Pvar->dlen, Pvar->elemsize, pdlen, Pvar->datatype); \
      if (!pd || pdlen < 0) { PDS->on_error = 1; \
        fprintf(stderr,"***Error in enforcing packing\n"); RAISE(SIGABRT); return PDS; /* Error */ } \
      Pvar->pdlen = pdlen; \
      Pvar->is_packed = 1; \
      FREE_data(*Pvar); \
    } \
  } \
  Here_##Type: \
  if (Pvar->pmethod > 0) { \
    if (!Pvar->is_packed) { \
      if (Pvar->dlen > 0) { \
        int prtmsg, threshold; \
        double factor; \
        ODB_packing_setup(&prtmsg, &threshold, &factor); \
        Pvar->pd = pd = Dbase##_pack_##FType(Pvar->d, Pvar->dlen, &Pvar->pmethod, &pdlen); \
        ODB_packing_trace(1, \
	  		  Pvar->type, Pvar->name, Pvar->table, \
		  	  Pvar->pmethod, Pvar->pmethod_from_datatype, \
			  Pvar->dlen, Pvar->elemsize, pdlen, Pvar->datatype); \
        if (!pd || pdlen < 0) { PDS->on_error = 1; \
          fprintf(stderr,"***Error in packing\n"); RAISE(SIGABRT); return PDS; /* Error */ } \
        /* Turn packing off on the fly */ \
        bytes_in = BYTESIZE(Pvar->d); \
        bytes_out = BYTESIZE(pd); \
        if ( \
            ((bytes_in > threshold && bytes_out > bytes_in) || (bytes_out > factor*bytes_in))) { \
          if (prtmsg) { \
	    fprintf(stderr, \
	    "***Warning: Packed object (%.0f bytes) LARGER than unpacked (%.0f) : var='%s@%s'\n", \
	    bytes_out, bytes_in, Pvar->name, Pvar->table); \
	    fprintf(stderr, \
	    "            Due to exceeded thresholds (%d, %f) packing is now switched off\n", \
	    threshold, factor); \
	  } \
	  FREE_pkdata(*Pvar); \
	  Pvar->pmethod = 0; \
	  goto Here_##Type; \
        } \
      } \
      else { /* Pvar->dlen == 0 */ \
        FREE_pkdata(*Pvar); \
        Pvar->pmethod = 0; \
	goto Here_##Type; \
      } \
      FREE_data(*Pvar); \
      Pvar->is_packed = 1; \
    } \
    else { \
      pd = Pvar->pd; \
      pdlen = Pvar->pdlen; \
    } \
    PDS->pd = Pvar->pd = pd; \
    PDS->pdlen = Pvar->pdlen = pdlen; \
    PDS->opaque = NULL; \
    PDS->nbytes = 0; \
    bytes_in = BYTESIZE(Pvar->d); \
    bytes_out = BYTESIZE(Pvar->pd); \
  } \
  else { /* (Pvar->pmethod == 0) */ \
    PDS->pd = NULL; \
    PDS->pdlen = 0; \
    PDS->opaque = Pvar->d; \
    PDS->nbytes = BYTESIZE(Pvar->d); \
    bytes_out = PDS->nbytes; \
  } \
 } coml_unset_lockid_(&ODB_global_mylock[1]); \
 return PDS; \
}
#endif

#define PackDS(P, Dbase, Type, Var) \
( (P && P->IO_method == 5 && !P->Var.d && !P->Var.pd) ? \
     P->Var.d = DCA_fetch(P->Handle, #Dbase, P->Var.table, P->Var.name, P->PoolNo, 1, \
                       NULL, 0, &P->Var.dlen, NULL) : 0, \
  Dbase##_DoPackDS_##Type(&P->Var) )

#define UseDS_no_hassle(Dbase, Type, Var)               Dbase##_DoUnpackDS_##Type(&Var, 0, 0) 
#define UseDS(P, Dbase, Type, Var)                      \
( (P && P->IO_method == 5 && !P->Var.d && !P->Var.pd) ? \
    (P->Var.d = DCA_fetch(P->Handle, #Dbase, P->Var.table, P->Var.name, P->PoolNo, 1, \
                       NULL, 0, &P->Var.dlen, NULL), \
     P->Var.nalloc = P->Var.dlen, P->Var.pd ? \
     (free(P->Var.pd), P->Var.d = NULL) : NULL, P->Var.pdlen = 0, P->Var.is_packed = 0) : 0, \
  Dbase##_DoUnpackDS_##Type(&P->Var, 0, 0) )
#define UseDSlong(P, Dbase, Type, Var)                      \
( (P && P->IO_method == 5 && !Var.d && !Var.pd) ? \
    (Var.d = DCA_fetch(P->Handle, #Dbase, Var.table, Var.name, P->PoolNo, 1, \
                       NULL, 0, &Var.dlen, NULL), \
     Var.nalloc = Var.dlen, Var.pd ? \
     (free(Var.pd), Var.d = NULL) : NULL, Var.pdlen = 0, Var.is_packed = 0) : 0, \
  Dbase##_DoUnpackDS_##Type(&Var, 0, 0) )
#define UseDSindex(P, Dbase, Type, Var, Index, lenIndex)          \
( (P && P->IO_method == 5 && !P->Var.d && !P->Var.pd) ? \
    (P->Var.d = DCA_fetch(P->Handle, #Dbase, P->Var.table, P->Var.name, P->PoolNo, 1, \
                       Index, lenIndex, &P->Var.dlen, NULL), \
     P->Var.nalloc = P->Var.dlen, P->Var.pd ? \
     (free(P->Var.pd), P->Var.d = NULL) : NULL, P->Var.pdlen = 0, P->Var.is_packed = 0) : 0, \
  Dbase##_DoUnpackDS_##Type(&P->Var, 0, 0) )
#define UseDSo(P, Dbase, Type, Var, Offset)             \
( (P && P->IO_method == 5 && !P->Var.d && !P->Var.pd) ? \
    (P->Var.d = DCA_fetch(P->Handle, #Dbase, P->Var.table, P->Var.name, P->PoolNo, 1, \
                       NULL, 0, &P->Var.dlen, NULL), \
     P->Var.nalloc = P->Var.dlen, P->Var.pd ? \
     (free(P->Var.pd), P->Var.d = NULL) : NULL, P->Var.pdlen = 0, P->Var.is_packed = 0) : 0, \
  Dbase##_DoUnpackDS_##Type(&P->Var, Offset, 0) )
#define UseDSoVal(P, Dbase, Type, Var, Offset)          \
( (P && P->IO_method == 5 && !P->Var.d && !P->Var.pd) ? \
    (P->Var.d = DCA_fetch(P->Handle, #Dbase, P->Var.table, P->Var.name, P->PoolNo, 1, \
                       NULL, 0, &P->Var.dlen, NULL), \
     P->Var.nalloc = P->Var.dlen, P->Var.pd ? \
     (free(P->Var.pd), P->Var.d = NULL) : NULL, P->Var.pdlen = 0, P->Var.is_packed = 0) : 0, \
  Dbase##_DoUnpackValueDS_##Type(&P->Var, Offset, 0) )
#define UseDSalloc(P, Dbase, Type, Var, Offset, Nalloc) \
( (P && P->IO_method == 5 && !P->Var.d && !P->Var.pd) ? \
    (P->Var.d = DCA_fetch(P->Handle, #Dbase, P->Var.table, P->Var.name, P->PoolNo, 1, \
                       NULL, 0, &P->Var.dlen, NULL), \
     P->Var.nalloc = P->Var.dlen, P->Var.pd ? \
     (free(P->Var.pd), P->Var.d = NULL) : NULL, P->Var.pdlen = 0, P->Var.is_packed = 0) : 0, \
  Dbase##_DoUnpackDS_##Type(&P->Var, Offset, Nalloc) )

/* #define UseDSoDirect(Var, Offset)                    (Var[Offset]) */

#if !defined(ODB_MAINCODE) && !defined(IS_a_VIEW)
#define InitDS(Type, DataType, Var, Table, PMethod) { \
  const int packing_method = PMethod; \
  { static char s[] = #Type; P->Var.type = s; } \
  { static char s[] = #Var; P->Var.name = s; } \
  { static char s[] = "/" #Var "/"; P->Var.xname = s; } \
  { static char s[] = #Table; P->Var.table = s; } \
  P->Var.datatype = DataType; /* Overwritten when unpacking/reading in a column */ \
  P->Var.elemsize = sizeof(Type); \
  P->Var.d = NULL; \
  P->Var.pd = NULL; \
  P->Var.dlen = 0; \
  P->Var.nalloc = 0; \
  P->Var.pdlen = 0; \
  P->Var.pmethod = (ODB_packing(NULL) == 0) ? 0 : ODB_packing(&packing_method); \
  P->Var.pmethod_from_datatype = packing_method; \
  P->Var.is_packed = 0; \
  P->Var.savelist = ODB_savelist(ODB_LABEL,#Var "@" #Table); \
  P->Var.saved_data = NULL; \
  P->Var.saved_data_nbytes = 0; \
  P->Var.saved_data_N[0] = 0; \
  P->Var.saved_data_N[1] = 0; \
}

#define FreeStrDS(P, Var) { \
  /* FREE(P->Var.type); */ \
  /* FREE(P->Var.name); */ \
  /* FREE(P->Var.xname); */ \
  /* FREE(P->Var.table); */ \
}

#define PreInitTable(P, nc) { \
  P->Handle = -1; \
  P->PoolNo = PoolNo; \
  P->Funcs = NULL; \
  P->Is_loaded = 0; \
  P->Is_new = Is_new; \
  P->Swapped_out = 0; \
  P->Byteswap = 0; \
  P->IO_method = IO_method; \
  P->Created[0] = 0; \
  P->Created[1] = 0; \
  P->LastUpdated[0] = 0; \
  P->LastUpdated[1] = 0; \
  P->Ncols = nc; \
  P->Nrows = 0; \
  P->Nalloc = 0; \
  P->Numreqs = 0; \
}

#define Call_LookupTable(Table, T, Nrows, Ncols) \
  (void) Lookup_T_##Table(T, Nrows, Ncols)

#define DefineLookupTable(Table) \
PRIVATE int \
Lookup_T_##Table(void *T, int *Nrows, int *Ncols) \
{ \
  TABLE_##Table *P = T; \
  int PoolNo = P->PoolNo; \
  int Handle = P->Handle; \
  if (Nrows) *Nrows = 0; \
  if (Ncols) *Ncols = 0; \
  if (!P->Is_loaded && P->IO_method == 5) { \
    if (!DCA_getsize(Handle, ODB_LABEL, #Table, PoolNo, &P->Nrows, &P->Ncols)) { \
      int iret; \
      (void) DCA_alloc(Handle, ODB_LABEL, #Table, &iret); \
      (void) DCA_getsize(Handle, ODB_LABEL, #Table, PoolNo, &P->Nrows, &P->Ncols); \
    } \
    if (Nrows) *Nrows = P->Nrows; \
    P->Is_loaded = 1; \
  } \
  else if (Nrows && !P->Is_new && !P->Is_loaded && P->IO_method != 5) { \
    /* Can lookup only saved data */ \
    int rc, Nbytes = 0; \
    int close_too = 1; \
    int lookup_only = 1; \
    int fp_idx; \
    int swp; \
    uint Magic, Ninfo[2]; \
    const int two = 2; \
    char *filename = NULL; \
    /* ODB_Pool *Pool = P->Funcs->pool; */ \
    ODB_check_considereness(P->Funcs->is_considered, #Table); \
    MakeFileName(filename, ODB_LABEL, #Table, PoolNo); \
    /* fprintf(stderr,"Looking up TABLE %s from file %s ...\n",#Table, filename); */ \
    Nbytes = newio_Open32(&fp_idx, filename, ODB_LABEL, #Table, "lookup:open/read", \
                          "(lookup:open)", Handle, PoolNo, \
			  "r", close_too, lookup_only, Ninfo, 2); \
    swp = (Ninfo[0] == _BDO); \
    if (swp) { \
      swap4bytes_(Ninfo, &two); \
      newio_SetByteswap(&fp_idx, 1, Handle, PoolNo); \
    } \
    P->Byteswap = swp; \
    Magic = Ninfo[0]; \
    if (Magic != ODB_) { \
      fprintf(stderr,\
              "***Error: Invalid MAGIC-word: Database file '%s' is not ODB's\n",filename); \
      return -2; /* Error */ \
    } \
    if (Nrows) *Nrows = Ninfo[1]; \
    FREEX(filename); \
  } \
  else { \
    if (Nrows) *Nrows = P->Nrows; \
  } \
  if (Ncols) *Ncols = P->Ncols; \
  return 0; \
}

#define PreLoadTable(Dbase, Table) \
PUBLIC int \
Dbase##_Load_T_##Table(void *T) \
{ \
 int Nbytes = 0; \
 TABLE_##Table *P = T; \
 int PoolNo = P->PoolNo; \
 int Handle = P->Handle; \
 coml_set_lockid_(&ODB_global_mylock[2]); \
 if (!P->Is_loaded && P->IO_method == 5) { \
   if (!DCA_getsize(Handle, ODB_LABEL, #Table, PoolNo, &P->Nrows, &P->Ncols)) { \
     int iret; \
     (void) DCA_alloc(Handle, ODB_LABEL, #Table, &iret); \
     (void) DCA_getsize(Handle, ODB_LABEL, #Table, PoolNo, &P->Nrows, &P->Ncols); \
   } \
   P->Is_loaded = 1; \
 } \
 else if (!P->Is_loaded) { \
  int rc; \
  int fp_idx; \
  char *filename = NULL; \
  int Nrows=0, Ncols=0; \
  uint Magic, Ninfo[INFOLEN]; \
  int swp; \
  const int infolen = INFOLEN; \
  if (!P->Is_new && !P->Is_loaded) { /* Can only read saved data */ \
    int close_too = 0; \
    int lookup_only = 0; \
    FILE *do_trace = ODB_trace_fp(); \
    ODB_Pool *Pool = P->Funcs->pool; \
    ODB_check_considereness(P->Funcs->is_considered, #Table); \
    MakeFileName(filename, ODB_LABEL, #Table, PoolNo); \
    if (do_trace) { \
      ODB_Trace TracE; \
      TracE.handle = Handle; \
      TracE.msg = "Loading TABLE " #Table; \
      TracE.msglen = strlen(TracE.msg); \
      TracE.args[0] = PoolNo; \
      TracE.numargs = 1; \
      TracE.mode = 1; \
      codb_trace_(&TracE.handle, &TracE.mode, \
                  TracE.msg, TracE.args, &TracE.numargs, TracE.msglen); \
    } \
    if (P->Swapped_out) { \
      (void) P->Funcs->init(P, Pool, P->Is_new, P->IO_method, 0); \
      P->Swapped_out = 0; \
      P->Byteswap = 0; \
    } \
    Nbytes = newio_Open32(&fp_idx, filename, ODB_LABEL, #Table, "load:open/read", \
                          "(load:open)", Handle, PoolNo, \
			  "r", close_too, lookup_only, Ninfo, infolen); \
    swp = (Ninfo[0] == _BDO); \
    if (swp) { \
      swap4bytes_(Ninfo, &infolen); \
      newio_SetByteswap(&fp_idx, 1, Handle, PoolNo); \
    } \
    P->Byteswap = swp; \
    Magic = Ninfo[0]; \
    if (Magic != ODB_) \
      { fprintf(stderr,\
        "***Error: Magic != ODB_; Magic=%u, ODB_=%u\n",Magic,ODB_); \
        RAISE(SIGABRT); return -2; /* Error */ } \
    Nrows = Ninfo[1]; \
    if (Ninfo[2] == 0) Ninfo[2] = P->Ncols; \
    Ncols = Ninfo[2]; \
    if (Ncols > 0 && Ncols != P->Ncols) \
      { fprintf(stderr,\
                "***Error: Ncols != P->Ncols; Ncols=%d, P->Ncols=%d\n",Ncols,P->Ncols); \
        RAISE(SIGABRT); return -3; /* Error */ } \
    P->Created[0] = Ninfo[3]; \
    P->Created[1] = Ninfo[4]; \
    P->LastUpdated[0] = Ninfo[5]; \
    P->LastUpdated[1] = Ninfo[6]; \
    if (P->Nalloc < Nrows || Nrows == 0) { \
      int min_alloc = ODB_min_alloc(); \
      int inc_alloc; \
      P->Nalloc = RNDUP(Nrows, min_alloc); \
      inc_alloc = ODB_inc_alloc(P->Nalloc, min_alloc); \
      P->Nalloc = P->Nalloc + inc_alloc; \
    } \
    P->Nrows = Nrows

#define PostLoadTable(Table) \
    if (Nbytes > 0) { rc = newio_Close32(&fp_idx, filename, ODB_LABEL, #Table, "load:close", \
					 "(load:close)", P->Handle, P->PoolNo, Ninfo, INFOLEN \
					 ); \
		    } \
    FREEX(filename); \
    P->Is_loaded = 1; \
    if (do_trace) { \
      ODB_Trace TracE; \
      TracE.handle = P->Handle; \
      TracE.msg = "TABLE " #Table " loaded"; \
      TracE.msglen = strlen(TracE.msg); \
      TracE.args[0] = PoolNo; \
      TracE.args[1] = Nrows; \
      TracE.args[2] = Ncols; \
      TracE.args[3] = P->Nalloc; \
      TracE.args[4] = Nbytes; \
      TracE.numargs = 5; \
      TracE.mode = 0; \
      codb_trace_(&TracE.handle, &TracE.mode, \
                  TracE.msg, TracE.args, &TracE.numargs, TracE.msglen); \
    } \
  } /* if (!P->Is_new && !P->Is_loaded) */ \
 } /* if (!P->Is_loaded) */ \
 coml_unset_lockid_(&ODB_global_mylock[2]); \
 return Nbytes; \
}

#define PreStoreTable(Dbase, Table) \
PUBLIC int \
Dbase##_Store_T_##Table(void *T) \
{ \
 int Nbytes = 0; \
 TABLE_##Table *P = T; \
 coml_set_lockid_(&ODB_global_mylock[3]); \
 if (P->Is_loaded && P->IO_method != 5) { \
  int rc; \
  int PoolNo = P->PoolNo; \
  int Handle = P->Handle; \
  int fp_idx; \
  char *filename = NULL; \
  char *table = #Table; \
  int Nrows=0, Ncols=0; \
  uint Ninfo[INFOLEN]; \
  int close_too = 0; \
  int lookup_only = 0; \
  FILE *do_trace = ODB_trace_fp(); \
  if (P->Swapped_out) goto return_Nbytes; \
  MakeFileName(filename, ODB_LABEL, table, PoolNo); \
  if (!P->Is_new && !P->Is_loaded) { \
    int size = P->Funcs->is_considered ? \
        newio_Size32(filename, ODB_LABEL, table, Handle, PoolNo) : 0; \
    if (size >= 0) { FREEX(filename); goto return_Nbytes; /* Is indeed created => return */ } \
  } \
  if (do_trace) { \
    ODB_Trace TracE; \
    TracE.handle = Handle; \
    TracE.msg = "Storing TABLE " #Table; \
    TracE.msglen = strlen(TracE.msg); \
    TracE.args[0] = PoolNo; \
    TracE.numargs = 1; \
    TracE.mode = 1; \
    codb_trace_(&TracE.handle, &TracE.mode, \
                TracE.msg, TracE.args, &TracE.numargs, TracE.msglen); \
  } \
  if (P->Created[0] == 0 && P->Created[1] == 0) { \
    codb_datetime_(&P->Created[0], &P->Created[1]); \
    P->LastUpdated[0] = P->Created[0]; \
    P->LastUpdated[1] = P->Created[1]; \
  } \
  else { \
    codb_datetime_(&P->LastUpdated[0], &P->LastUpdated[1]); \
  } \
  Ninfo[0] = ODB_; \
  Ninfo[1] = Nrows = P->Nrows; \
  Ninfo[2] = Ncols = P->Ncols; \
  Ninfo[3] = P->Created[0]; \
  Ninfo[4] = P->Created[1]; \
  Ninfo[5] = P->LastUpdated[0]; \
  Ninfo[6] = P->LastUpdated[1]; \
  Nbytes = newio_Open32(&fp_idx, filename, ODB_LABEL, table, "store:open/write", \
		        "(store:open)", Handle, PoolNo, \
			"w", close_too, lookup_only, Ninfo, INFOLEN);

#define PostStoreTable(Table) \
  if (Nbytes > 0) { rc = newio_Close32(&fp_idx, filename, ODB_LABEL, table, "store:close", \
				       "(store:close)", Handle, PoolNo, Ninfo, INFOLEN \
				       ); \
		  } \
  FREEX(filename); \
  P->Is_new = 0; \
  if (do_trace) { \
    ODB_Trace TracE; \
    TracE.handle = Handle; \
    TracE.msg = "TABLE " #Table " stored"; \
    TracE.msglen = strlen(TracE.msg); \
    TracE.args[0] = PoolNo; \
    TracE.args[1] = Nrows; \
    TracE.args[2] = Ncols; \
    TracE.args[3] = Nbytes; \
    TracE.numargs = 4; \
    TracE.mode = 0; \
    codb_trace_(&TracE.handle, &TracE.mode, \
                TracE.msg, TracE.args, &TracE.numargs, TracE.msglen); \
  } \
 } /* if (P->Is_loaded && P->IO_method != 5) */ \
return_Nbytes: \
 coml_unset_lockid_(&ODB_global_mylock[3]); \
 return Nbytes; \
}

#define DefineRemoveTable(Dbase, Table) \
PUBLIC int \
Dbase##_Remove_T_##Table(void *T) \
{ \
  TABLE_##Table *P = T; \
  int rc = 0; \
  int Nbytes = 0; \
  int PoolNo = P->PoolNo; \
  FILE *do_trace = ODB_trace_fp(); \
  if (do_trace) { \
    ODB_Trace TracE; \
    TracE.handle = P->Handle; \
    TracE.msg = "Removing TABLE " #Table; \
    TracE.msglen = strlen(TracE.msg); \
    TracE.args[0] = PoolNo; \
    TracE.numargs = 1; \
    TracE.mode = 0; \
    codb_trace_(&TracE.handle, &TracE.mode, \
                TracE.msg, TracE.args, &TracE.numargs, TracE.msglen); \
  } \
  ODB_check_considereness(P->Funcs->is_considered, #Table); \
  Dbase##_Swapout_T_##Table(P,0); \
  P->Is_loaded = 1; \
  P->Swapped_out = 0; \
  P->Byteswap = 0; \
  P->Nrows = 0; \
  P->Nalloc = 0; \
  Nbytes = Dbase##_Store_T_##Table(P); \
  return Nbytes; \
}


#define PreGetTable(Dbase, Key, ExtType, Table) \
PUBLIC int \
Dbase##_##Key##Get_T_##Table(void *T, ExtType D[], \
			 int LdimD, int Nrows, int Ncols, \
                         int ProcID, const int Flag[]) \
{ \
  TABLE_##Table *P = T; \
  int Count; \
  if (!P->Is_loaded) { /* Delayed load of saved data */ \
    int Nbytes = 0; \
    Call_TABLE_Load(Table, P->Funcs->data, P->Funcs->load, P->Funcs->is_considered); \
  } \
  Count = MIN(Nrows, P->Nrows);

#define PostGetTable(Key, ExtType, Table) \
  return Count; \
}

#define PrePutTable(Dbase, Key, ExtType, Table) \
PUBLIC int \
Dbase##_##Key##Put_T_##Table(void *T, const ExtType D[], \
			 int LdimD, int Nrows, int Ncols, \
                         int ProcID, const int Flag[]) \
{ \
  TABLE_##Table *P = T; \
  int Count = Nrows; \
  int Offset = P->Nrows; \
  boolean DoAlloc = 0; \
  boolean JustLoaded = 0; \
  if (P->Nrows == 0 && (P->Swapped_out || !P->Is_loaded)) { \
    int Nbytes = 0; \
    Call_TABLE_Load(Table, P->Funcs->data, P->Funcs->load, P->Funcs->is_considered); \
    Offset = P->Nrows; \
    JustLoaded = P->Funcs->is_considered; \
  } \
  if (JustLoaded || P->Nalloc < (Offset + Count) || (Offset + Count) == 0) { \
    int min_alloc = ODB_min_alloc(); \
    int inc_alloc; \
    P->Nalloc = RNDUP(Offset + Count, min_alloc); \
    inc_alloc = ODB_inc_alloc(P->Nalloc, min_alloc); \
    P->Nalloc = P->Nalloc + inc_alloc; \
    DoAlloc = 1; \
  }

#define PostPutTable(Key, ExtType, Table) \
  P->Is_loaded = P->Funcs->is_considered; \
  P->Swapped_out = 0; \
  P->Byteswap = 0; \
  P->Nrows += Count; \
  return P->Nrows; \
}

#endif /*  !defined(ODB_MAINCODE) && !defined(IS_a_VIEW) */


#ifdef ODB_MAINCODE
#define PreGetTable(Dbase, Key, ExtType, Table) \
extern int Dbase##_##Key##Get_T_##Table(void *T, ExtType D[], \
			 int LdimD, int Nrows, int Ncols, \
                         int ProcID, const int Flag[]);

#define PrePutTable(Dbase, Key, ExtType, Table) \
extern int Dbase##_##Key##Put_T_##Table(void *T, const ExtType D[], \
			 int LdimD, int Nrows, int Ncols, \
                         int ProcID, const int Flag[]);

#define PreLoadTable(Dbase, Table) \
extern int Dbase##_Load_T_##Table(void *T)

#define PreStoreTable(Dbase, Table) \
extern int Dbase##_Store_T_##Table(void *T)
#endif /*  ODB_MAINCODE */

#endif /* ODB_GENCODE */

#endif /* _ODB_H_ */
