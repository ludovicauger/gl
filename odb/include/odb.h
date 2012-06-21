#include <stdio.h>
#include <ctype.h>
#include <string.h>
#include <stdlib.h>
#include <unistd.h>
#include <math.h>
#include <limits.h>
#include <errno.h>
#include <time.h>
#include <signal.h>
#include <stdarg.h>

#ifdef VPP
#pragma global noalias
#pragma global novrec
#endif

/* if defined(VPP) || defined(SUN4) || defined(HPPA) || defined(SGI) || defined(LINUX) */
#define ushort uFshort
#define uint   uFint
#define ulong  uFlong
/* endif */

/* #define ODB_ 1329873503U */ /* Magic number = "ODB_" (before 11-Nov-98) */
#define ODB_ 1329873457U       /* Magic number = "ODB1" (version#1, from 11-Nov-98) */

#define _BDO  826426447U       /* '1BDO' alias 'ODB1' in little vs. big-endian detection */

#define ODB_COMPILER_DEFAULT "'ODB_COMPILER undefined : '"

#define VERSION_MAJOR 24
#define VERSION_MINOR  4

#define MAXBITS 32

#define MAXVARLEN 128

#define MAXTRACEARGS 16

/* Supported data types */

/* char : Normally occupies 1 byte */

typedef char integer1;
typedef unsigned char byte;
#if !defined(RS6K)
typedef unsigned char uchar;
#endif
typedef unsigned char boolean;
/* typedef enum { False = 0, True = 1 } boolean; */

/* short : Normally occupies 2 bytes */

typedef short integer2;
typedef unsigned short ushort;

/* int : Normally occupies 4 bytes */

typedef unsigned int uint;
typedef int number;
typedef int integer4;
typedef int pk2int;
typedef int pk3int;
typedef int pk5int;
typedef int pk9int;
typedef unsigned int Bitfield;
typedef unsigned int hex4;

typedef hex4 bufr;
typedef hex4 grib;

typedef integer4 integer;

/* These inherit corresponding packing method */

typedef pk9int yyyymmdd;
typedef pk9int hhmmss;

/* long : Occupies 4 (or sometimes even 8) bytes */

typedef unsigned long ulong;

/* long long: A non-standard way to access 8 byte integer(s) */

typedef          long long  longlong;
typedef unsigned long long ulonglong;
typedef          long long  integer8;

/* float : 32-bit flp (normally IEEE-754), 4 bytes */

typedef float real4;

/* double : 64-bit flp (normally IEEE-754), 8 bytes */

typedef double real8;
typedef double pk2real;
typedef double pk3real;
typedef double pk5real;
typedef double pk9real;
/* typedef pk3real string; */
typedef double string;

typedef real8 real;

/* S2D-business */

typedef union {
  double dval;
  uint ival[2];
  char str[9];
} S2D_Union;

typedef struct {
  uint ival[2];
} S2D_Type;


#define NIL "(nil)"
#define UNUSED "Unused"

#define INFOLEN 7

#define PRIVATE static
#define PUBLIC

#define SPACE(fp,n) { int l; for (l=0; l<(n); l++) fputc(' ', fp); }
#define TAB(fp) fprintf(fp,"  ")
#define NL(fp)  fprintf(fp,"\n")

#define FORPOOL for (p = first_pool; p != NULL; p = p->next)
#define FORFUNC for (pf = p->funcs; pf != NULL; pf = pf->next)

#define HASHFUNC(h,u,hashsize) ((u)%(hashsize) + 31U * (h))

#define R2D(x) (57.295779513082323e0 * (x))
#define D2R(x) (0.01745329251994329512e0 * (x))

#undef MIN
#define MIN(a,b) ( (a) < (b) ? (a) :  (b) )

#undef MAX
#define MAX(a,b) ( (a) > (b) ? (a) :  (b) )

#undef ABS
#define ABS(x)   ( (x) >= 0  ? (x) : -(x) )

#define Func_strequal(x,y) \
  (ODB_uint_equal((const uint *)&(x),(const uint *)&(y),sizeof(x)/sizeof(uint)))

/*
#define Func_strequal(x,y) \
  (ODB_uchar_equal((const uchar *)&(x),(const uchar *)&(y),sizeof(x)/sizeof(uchar)))
*/

#define Func_uintequal(x,y) \
  (ODB_uint_equal((const uint *)&(x),(const uint *)&(y),sizeof(x)/sizeof(uint)))

#define Func_twindow(tgdate, tgtime, andate, antime, lmargin, rmargin) \
  ODB_twindow(tgdate, tgtime, andate, antime, lmargin, rmargin)
#define Func_tdiff(tgdate, tgtime, andate, antime) \
  ODB_tdiff(tgdate, tgtime, andate, antime)

#define Func_int(x) floor(x)
#define Func_nint(x) ceil(x) 
#define Func_uint(x) ((uint)(x))
#define Func_float(x) ((float)(x))
#define Func_dble(x) ((double)(x))
#define Func_floor(x) floor(x)
#define Func_trunc(x) floor(x)
#define Func_ceil(x) ceil(x)
#define Func_ldexp(x,n) ldexp(x,n)
#define Func_touch(x) (1)
#define Func_maxcount(x) ((Count + tmpcount)<(x))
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
/* #define Func_paral(PEvar, targetPE) ((PEvar) < 0 || (PEvar) == (targetPE)) */
#define Func_paral(PEvar, targetPE) ((PEvar) < 0 || ((int)(targetPE)-1)%NPEs + 1 == (PEvar))

/* Special for the observation handling */

#define Func_rad(reflat, reflon, refdeg, obslat, obslon) \
(acos( \
      Func_cos(reflat) * Func_cos(obslat) * Func_cos(obslon-reflon) + \
      Func_sin(reflat) * Func_sin(obslat) ) <= D2R(refdeg))

#define R_Earth_km 6371e0

#define Func_dist(reflat, reflon, refdist_km, obslat, obslon) \
(R_Earth_km * acos( \
      Func_cos(reflat) * Func_cos(obslat) * Func_cos(obslon-reflon) + \
      Func_sin(reflat) * Func_sin(obslat) ) <= (refdist_km))


#define Func_Unique    ODB_Unique
#define Func_InList    odb_inlist_
#define Func_NotInList odb_notinlist_
#define Func_debug_print odb_debug_print_
#define Func_WildCard(x,y)  ODB_WildCard((const double *)&(x), (const char *)&(y))

extern boolean odb_inlist_(const double target, int n, ...);
extern boolean odb_notinlist_(const double target, int n, ...);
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
cma_open_(int *unit,
	  const char *filename,
	  const char *mode,
	  int *retcode,
	  /* Hidden arguments to Fortran-program */
	  int len_filename,
	  int len_mode);

extern void
cma_close_(int *unit,
	   int *retcode);

extern void
cma_readb_(int *unit,
	   unsigned char pbuf[],
	   const int *kbufsize,
	   int *retcode);

extern void
cma_writeb_(int *unit,
	    const unsigned char pbuf[],
	    const int *kbufsize,
	    int *retcode);

extern int
ODB_error(const char *where,
	  int how_much,
	  const char *what,
	  const char *srcfile,
	  int srcline,
	  int perform_abort);

extern void 
dd2ddl_(const char *dd_in,
	const char *ddl_out
	/* Hidden arguments */
	,int dd_in_len
	,int ddl_out_len
	);

#define valloc malloc

#define  ALLOC(x,size)    \
 { int bytes = sizeof(*x) * (size); \
   bytes = MAX(bytes, 1); \
   x = valloc(bytes); \
   if (!x) { ODB_error("valloc()", bytes, #x, __FILE__, __LINE__, 1); } }

#define CALLOC(x,size)  { ALLOC(x,size); memset(x,0,sizeof(*(x))*(size)); }

#define ALLOCMORE(type,name,table,x,xlen,size)   \
 if (x) { \
   void *foo; \
   int oldbytes = sizeof(*x) * (xlen); \
   int newbytes = sizeof(*x) * (size); \
   newbytes = MAX(newbytes, 1); \
   /* fprintf(stderr,"ALLOCMORE(%s:%s@%s) : old=%d, new=%d bytes\n",\
	   type,name,table,oldbytes,newbytes); */ \
   foo = valloc(newbytes); \
   if (!foo) { ODB_error("allocmore()", newbytes, #x , __FILE__, __LINE__, 1); } \
   memcpy(foo, x, oldbytes); \
   FREE(x); x = foo; \
 } else { ALLOC(x,size) }

#define REALLOC(x,size) x = realloc(x, sizeof(*x) * (size))

#define FREE(x) { if ((x)) {free((x)); (x) = NULL;} }

#define FREEINDEX(name) { if (P->Allocated_##name) { FREE(P->Index_##name); } }

#ifndef MIN_ALLOC
#define MIN_ALLOC 1
#endif

#define RNDUP(i,n) (( ( (i) + (n) - 1 ) / (n) ) * (n))

#define STRDUP  strdup
#define strequ(s1,s2)     (strcmp(s1,s2) == 0)
#define strnequ(s1,s2,n)  (strncmp(s1,s2,n) == 0)


#define LINKOFFSET(s) Link2##s##_offset
#define LINKLEN(s)    Link2##s##_length

#define MASK_0           0U  /*                                 0 */
#define MASK_1           1U  /*                                 1 */
#define MASK_2           3U  /*                                11 */
#define MASK_3           7U  /*                               111 */
#define MASK_4          15U  /*                              1111 */
#define MASK_5          31U  /*                             11111 */
#define MASK_6          63U  /*                            111111 */
#define MASK_7         127U  /*                           1111111 */
#define MASK_8         255U  /*                          11111111 */
#define MASK_9         511U  /*                         111111111 */
#define MASK_10       1023U  /*                        1111111111 */
#define MASK_11       2047U  /*                       11111111111 */
#define MASK_12       4095U  /*                      111111111111 */
#define MASK_13       8191U  /*                     1111111111111 */
#define MASK_14      16383U  /*                    11111111111111 */
#define MASK_15      32767U  /*                   111111111111111 */
#define MASK_16      65535U  /*                  1111111111111111 */
#define MASK_17     131071U  /*                 11111111111111111 */
#define MASK_18     262143U  /*                111111111111111111 */
#define MASK_19     524287U  /*               1111111111111111111 */
#define MASK_20    1048575U  /*              11111111111111111111 */
#define MASK_21    2097151U  /*             111111111111111111111 */
#define MASK_22    4194303U  /*            1111111111111111111111 */
#define MASK_23    8388607U  /*           11111111111111111111111 */
#define MASK_24   16777215U  /*          111111111111111111111111 */
#define MASK_25   33554431U  /*         1111111111111111111111111 */
#define MASK_26   67108863U  /*        11111111111111111111111111 */
#define MASK_27  134217727U  /*       111111111111111111111111111 */
#define MASK_28  268435455U  /*      1111111111111111111111111111 */
#define MASK_29  536870911U  /*     11111111111111111111111111111 */
#define MASK_30 1073741823U  /*    111111111111111111111111111111 */
#define MASK_31 2147483647U  /*   1111111111111111111111111111111 */
#define MASK_32 4294967295U  /*  11111111111111111111111111111111 */

#define MASK(n) MASK_##n

#define IOR(x,y)   ((x) | (y))
#define IAND(x,y)  ((x) & (y))

#define ISHFTL(x,n) ((x) << (n))
#define ISHFTR(x,n) ((x) >> (n))

#define GET_BITS(x, pos, len)      IAND(ISHFTR((uint)x, pos), MASK(len))

#define PUT_BITS(to, x, pos, len) \
  to = IOR(IAND(to, ~(ISHFTL(MASK(len), pos))), \
           IAND((uint)x, ISHFTL(MASK(len), pos)))

#define IS_TABLE(s) (s[0] == '@')

#define BYTESIZE(x) (x##len * sizeof(*##x))
#define CHECK_PDS_ERROR(x) \
  if (!PDS->on_error) Nbytes += BYTESIZE(PDS->pd); else return -(x)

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

typedef struct _ODB_Trace {
  int handle;
  int mode;
  char *msg;
  int msglen;
  int numargs;
  int args[MAXTRACEARGS];
} ODB_Trace;

typedef struct _ODB_Funcs {
  int   vhandle;
  int   it; /* virtual thread id: 0 for TABLEs, 1..N for VIEWs */
  char *name;
  void *data;
  struct _ODB_Pool *pool;
  int is_table;
  int ncols;
  ODB_Tags *tags;
  int *ntag;
  int has_select_distinct;
  void *(*init)(void *p, struct _ODB_Pool *pool, int is_new);
  void  (*swapout)(void *p);
  void  (*dim)(void *p, int *nrows, int *ncols, int *nrowoffset, int procid);
  int  *(*sortkeys)(void *p, int *nsortkeys);
  int   (*select)(void *p, ODB_PE_Info *PEinfo, int phase, void *feedback);
  ODB_PE_Info *(*peinfo)(void *p);
  void  (*cancel)(void *p);
  int   (*dget)(void *p,       double d[], 
	        int ldimd, int doffset, int nrows, int ncols, int procid, const int flag[]);
  int   (*dput)(void *p, const double d[], 
	        int ldimd, int doffset, int nrows, int ncols, int procid, const int flag[]);
  int   (*rget)(void *p,       float d[], 
	        int ldimd, int doffset, int nrows, int ncols, int procid, const int flag[]);
  int   (*rput)(void *p, const float d[], 
	        int ldimd, int doffset, int nrows, int ncols, int procid, const int flag[]);
  int   (*iget)(void *p,       uint d[], 
	        int ldimd, int doffset, int nrows, int ncols, int procid, const int flag[]);
  int   (*iput)(void *p, const uint d[], 
	        int ldimd, int doffset, int nrows, int ncols, int procid, const int flag[]);
  int   (*load)(void *p);
  int   (*store)(void *p);
  int   (*pack)(void *p);
  int   (*unpack)(void *p);
  int   *(*getindex)(void *p, const char *table, int *lenidx);
  int   (*putindex)(void *p, const char *table, int lenidx, int idx[], int by_address);
  int   (*sql)(FILE *fp, int mode, const char *prefix, const char *postfix, char **sqlout);
  struct _ODB_Funcs *next;
} ODB_Funcs;


typedef struct _ODB_Pool {
  int               handle;
  int               inuse;
  char             *dbname;
  char             *srcpath;
  int               poolno;
  void             (*add_var)(const char *dbname, 
			      const char *symbol, 
			      const char *viewname,
			      double *addr);
  int              (*load)(struct _ODB_Pool *pool);
  int              (*store)(const struct _ODB_Pool *pool);
  int               nfuncs;
  ODB_Funcs        *funcs;
  struct _ODB_Pool *next;
} ODB_Pool;


#if defined(ODB_POOLS)
ODB_Pool *first_pool = NULL;
ODB_Pool *last_pool = NULL;
#else
extern ODB_Pool *first_pool;
extern ODB_Pool *last_pool;
#endif


typedef struct _ODB_Anchor_Funcs {
  int  (*create_funcs)(ODB_Pool *pool, int is_new);
  int  (*load)(ODB_Pool *pool);
  int  (*store)(const ODB_Pool *pool);
} ODB_Anchor_Funcs;


#define ODB_ANCHOR(db) \
  { \
    extern ODB_Funcs *Anchor2##db(void *, ODB_Pool *, int *); \
    ODB_addstatfunc(#db, NULL, Anchor2##db); \
  }

#define ODB_ANCHOR_VIEW(db, view) \
  { \
    extern ODB_Funcs *Anchor2##db##_##view(void *, ODB_Pool *, int *); \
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
	    const char *dataname);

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
cmdb_debug_(const int *enforce,
	    const char *msg,
	    /* Hidden arguments */
	    int msg_len);


extern ODB_Pool *
ODB_create_pool(int handle, const char *dbname, int poolno, int is_new);

extern int
ODB_load_pool(ODB_Pool *P);

extern int
ODB_store_pool(const ODB_Pool *P);

extern void
ODB_del_vars(const char *dbname, const char *viewname);

extern int
ODB_get_vars(const char *dbname,
	     const char *viewname,
	     int nsetvar,
	     ODB_Setvar setvar[]);

extern void
ODB_add_var(const char *dbname, 
	    const char *symbol, 
	    const char *viewname,
	    double *addr);

extern int
ODB_add_funcs(ODB_Pool *pool, ODB_Funcs *funcs);

extern FILE *
ODB_getprt_FP();

extern void
codb_static_init_(const char *dbname,
		  const int *myproc,
		  int *retcode,
		  /* Hidden arguments */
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
codb_pc_filter_(const char *in,
		char *out,
		int *procid,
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

#define DECL_FTN_CHAR(x)  char *p_##x = NULL

#define COPY_2_FTN_CHAR(x) { \
  int plen = MIN(x##_len, strlen(p_##x)); \
  memset(x,' ',x##_len); \
  memcpy(x, p_##x, plen); }

#define ALLOC_FTN_CHAR(x) { \
  while ((x##_len > 0) && (*x != '\0') && (*x == ' ')) { x++; x##_len--; } \
  ALLOC(p_##x, x##_len + 1); \
  strncpy(p_##x, x, x##_len); \
  p_##x[x##_len] = '\0'; \
  /* { char *c = strchr(p_##x,' '); if (c) x##_len = c - p_##x + 1; } */ \
  while (x##_len > 0) { if (p_##x[x##_len-1] == ' ') x##_len--; else break; } \
  p_##x[x##_len] = '\0'; }

#define ALLOC_OUTPUT_FTN_CHAR(x) ALLOC(p_##x, x##_len + 1)

#define FREE_FTN_CHAR(x)  FREE(p_##x)

extern boolean 
ODB_packing_on();

extern double *
ODB_unpack_DBL(const uint pd[],
               const int  pdlen,
                     int *dlen,
                     int *method_used);

extern uint *
ODB_pack_DBL(const double d[],
               const int  dlen,
                     int *method,
                     int *pdlen);

extern int *
ODB_unpack_INT(const uint pd[],
               const int  pdlen,
                     int *dlen,
                     int *method_used);

extern uint *
ODB_pack_INT(const int  d[],
             const int  dlen,
                   int *method,
                   int *pdlen);

extern uint *
ODB_unpack_UINT(const uint pd[],
                const int  pdlen,
                      int *dlen,
                      int *method_used);

extern uint *
ODB_pack_UINT(const uint d[],
              const int  dlen,
                    int *method,
                    int *pdlen);

extern double *
ODB_alter_var(const char   *dbname, 
	      const char   *symbol,
	      const char   *viewname,
	      const double *newvalue,
	      double       *oldvalue);

extern double *
ODB_getaddr_var(const char   *dbname, 
		const char   *symbol,
		const char   *viewname);

extern double
ODB_getval_var(const char   *dbname, 
	       const char   *symbol,
	       const char   *viewname);

extern void
codb_print_vars_(const int *enforce,
		 const char *msg,
		 /* Hidden arguments */
		 int msg_len);

extern void
codb_procdata_(int *myproc,
	       int *nproc,
	       int *pid);

extern void
codb_init_(const int *myproc, 
	   const int *nproc);

extern void
codb_abort_func_(const char *msg,
		 /* Hidden arguments */
		 int msg_len);

extern void 
codb_register_abort_func_(const char *name,
                          /* Hidden arguments */
                          int name_len);

extern char *
codb_datetime_(int *date_out, int *time_out);

extern char *
codb_analysis_datetime_(int *date_out, int *time_out);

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
codb_dget_(const int *handle,
	   const int  *poolno,
	   const char *dataname,
	   double d[],
	   const int *doffset,
	   const int *ldimd,
	   const int *nrows,
	   const int *ncols,
	   const int *scalef,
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
	   const int *scalef,
	   const int  flag[],
	   const int *procid,
	   int *retcode,
	   /* Hidden arguments */
	   int dataname_len);

extern void
codb_rget_(const int *handle,
	   const int  *poolno,
	   const char *dataname,
	   float d[],
	   const int *doffset,
	   const int *ldimd,
	   const int *nrows,
	   const int *ncols,
	   const int *scalef,
	   const int  flag[],
	   const int *procid,
	   int *retcode,
	   /* Hidden arguments */
	   int dataname_len);

extern void
codb_rput_(const int *handle,
	   const int  *poolno,
	   const char *dataname,
	   const float d[],
	   const int *doffset,
	   const int *ldimd,
	   const int *nrows,
	   const int *ncols,
	   const int *scalef,
	   const int  flag[],
	   const int *procid,
	   int *retcode,
	   /* Hidden arguments */
	   int dataname_len);

extern void
codb_iget_(const int *handle,
	   const int  *poolno,
	   const char *dataname,
	   uint d[],
	   const int *doffset,
	   const int *ldimd,
	   const int *nrows,
	   const int *ncols,
	   const int *scalef,
	   const int  flag[],
	   const int *procid,
	   int *retcode,
	   /* Hidden arguments */
	   int dataname_len);

extern void
codb_iput_(const int *handle,
	   const int  *poolno,
	   const char *dataname,
	   const uint d[],
	   const int *doffset,
	   const int *ldimd,
	   const int *nrows,
	   const int *ncols,
	   const int *scalef,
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
		     int *retcode);

extern void
codb_write_metadata2_(const int  *handle,
		      const int  *iounit,
		      const int  *npools,
		      const int  *ntables,
		      const int   fsize[], /* Npools x Ntables */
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
		    int *retcode);

extern void
codb_read_metadata2_(const int  *handle,
		     const int  *iounit,
		     const int  *npools,
		     const int  *ntables,
		           int   fsize[], /* Npools x Ntables */
		     int *retcode);

extern void 
codb_getnames_(const int *handle,
	       const char *dataname,
	       const int *what, /* 1  = datatype, 
				   2  = varname, 
				   3  = tablename, 
				   4  = viewname,
				   11 = ftntype */
	       char *output,    /* Output string: "/xxx/yyy/zzz/" */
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
		ODB_Funcs *(*anchor)(void *V, ODB_Pool *pool, int *ntables));

extern int
ODB_undo_dynlink(const char *dbname, 
		 boolean views_only);

extern void 
codb_mask_control_word_(uint vec[],
			const int *inc,
			const int *k1, /* Note : C-indexing */
			const int *k2, /* Note : C-indexing */
			const int *doffset,
			const int poolno[]);

extern void 
codb_put_control_word_(uint vec[],
		       const int *inc,
		       const int *k1,
		       const int *k2,
		       const int *doffset,
		       const int *poolno,
		       const int *scalef,
		       const int *noffset);

extern void 
codb_get_control_word_(const uint vec[],
		       const int *inc,
		       const int *k1,
		       const int *k2,
		       const int *doffset,
		       uint ctrlw[]);

extern void
codb_get_pool_count_(uint vec[],
		     const int *inc,
		     const int *k1,
		     const int *k2,
		     const int *doffset,
		     const int *npools,
		     const int poolno[],
		     const int *scalef,
		     int *retcode);

extern void
codb_get_poolnos_(uint vec[],
		  const int *inc,
		  const int *k1,
		  const int *k2,
		  const int *doffset,
		  const int *scalef,
		  int poolno_out[]);

extern void
codb_vechash_(int *nval,
	      int *nlda,      /* the leading dimension of u ; >= Nval */
	      int *nelem, 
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

extern void
ODB_packing_setup(int *prtmsg, int *threshold, double *factor);

extern boolean
ODB_uint_equal(const uint u1[], const uint u2[], int n);

extern boolean
ODB_uchar_equal(const uchar u1[], const uchar u2[], int n);

extern void
ODB_get_packing_consts(uint *magic, uint *hdrlen, uint *maxshift);

extern void
codb_d2u_(const double *d, uint *u);

extern int
ODB_min_alloc();

extern void
codb_set_signals_();

extern void
codb_closeprt_(int *retcode);

extern void
codb_openprt_(const char *filename,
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
get_thread_id_();

extern int
get_max_threads_();

extern int
ODB_WildCard(const double *d, const char *s2);

extern void    destroy_alist();
extern char   *init_alist(const char *p);
extern boolean in_alist(const char *p);
extern char   *add_alist(const char *p);

/* Consistent logical filenames for TABLEs */

#define MakeFileName(filename, dbname, table, poolno) { \
 ALLOC(filename, strlen(dbname) + strlen(table) + 20); \
 sprintf(filename, "%s.%s.%d", dbname, table, poolno); \
}

#ifdef ODB_GENCODE
/* For generated codes only */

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
  Type *Ptr = UseDS(Dbase, Type, P->Var); \
  Copy##Key##Get_##Type##_T_##Table \
    (Flag[Num], Count, &D[Doffset + Num*LdimD], Ptr); \
  if (FLAG_PACK(Flag[Num])) PackDS(Dbase, Type, P->Var); \
}

#define Call_CopyPut_TABLE(Dbase, Key, Num, Table, Type, Var, D, Count) \
{ \
  Type *Ptr = UseDSalloc(Dbase, Type, P->Var, Offset, DoAlloc ? P->Nalloc : 0); \
  int Dlen = P->Var.dlen; \
  /* fprintf(stderr,"Call_CopyPut_TABLE(%s@%s): Ptr=0x%x, P->Var.d=0x%x, len(s)=%d, %d\n", \
	  P->Var.name, #Table, Ptr, P->Var.d, P->Var.dlen, Count); */ \
  Copy##Key##Put_##Type##_T_##Table \
    (Flag[Num], Count, Ptr, &D[Doffset + Num*LdimD]); \
  P->Var.dlen = Dlen + Count; \
  /* fprintf(stderr,"Call_CopyPut_TABLE(%s): P->Var.dlen=%d, Dlen=%d, Count=%d\n",\
	  #Table, P->Var.dlen, Dlen, Count); */ \
  if (FLAG_PACK(Flag[Num])) PackDS(Dbase, Type, P->Var); \
}

/* Gather/Scatter for Get/Put View */

#define DefineGatherGet_VIEW(Key, ExtType, View, Type, Macro, Var) \
PRIVATE void Gather##Key##Get_##Type##_V_##View##_##Macro \
(int K1, int K2, const int Index[], ExtType D[], const Type Var[]) \
{ int K; for (K=K1; K<K2; K++) Macro(D[K-K1], Index[K]); }

#define DefineScatterPut_VIEW(Key, ExtType, View, Type, Macro, Var) \
PRIVATE void Scatter##Key##Put_##Type##_V_##View##_##Macro \
(int K1, int K2, const int Index[], Type Var[], const ExtType D[]) \
{ int K; for (K=K1; K<K2; K++) Macro(Index[K], D[K-K1]); }

#define Call_GatherGet_VIEW(Dbase, Key, Num, View, Type, Macro, K1, K2, Table, D, Var) { \
 int is_packed = P->T_##Table##->Var.is_packed; \
 if (Num < Ncols && FLAG_FETCH(Flag[Num])) { \
    if (do_trace) { \
      ODB_Trace TracE; \
      TracE.handle = P->Funcs->pool->handle; \
      TracE.msg = "Fetching '" #Var "@" #Table "' in view '" #View "'"; \
      TracE.msglen = strlen(TracE.msg); \
      TracE.args[0] = P->Funcs->pool->poolno; \
      TracE.args[1] = Num; \
      TracE.args[2] = K1; \
      TracE.args[3] = K2; \
      TracE.args[4] = Doffset; \
      TracE.args[5] = LdimD; \
      TracE.args[6] = is_packed; \
      TracE.numargs = 7; \
      TracE.mode = -1; \
      codb_trace_(&TracE.handle, &TracE.mode, \
                  TracE.msg, TracE.args, &TracE.numargs, TracE.msglen); \
    } \
    Gather##Key##Get_##Type##_V_##View##_##Macro \
    (K1, K2, P->Index_##Table, &D[Doffset + Num*LdimD], UseDS(Dbase, Type, P->T_##Table##->Var)); \
 } \
 if (is_packed && FLAG_PACK(Flag[Num])) PackDS(Dbase, Type, P->T_##Table##->Var); \
}

#define Call_ScatterPut_VIEW(Dbase, Key, Num, View, Type, Macro, K1, K2, Table, Var, D) { \
 int is_packed = P->T_##Table##->Var.is_packed; \
 if (Num < Ncols && P->can_UPDATE[Num] && FLAG_UPDATE(Flag[Num])) { \
    if (do_trace) { \
      ODB_Trace TracE; \
      TracE.handle = P->Funcs->pool->handle; \
      TracE.msg = "Updating '" #Var "@" #Table "' in view '" #View "'"; \
      TracE.msglen = strlen(TracE.msg); \
      TracE.args[0] = P->Funcs->pool->poolno; \
      TracE.args[1] = Num; \
      TracE.args[2] = K1; \
      TracE.args[3] = K2; \
      TracE.args[4] = Doffset; \
      TracE.args[5] = LdimD; \
      TracE.args[6] = is_packed; \
      TracE.numargs = 7; \
      TracE.mode = -1; \
      codb_trace_(&TracE.handle, &TracE.mode, \
                  TracE.msg, TracE.args, &TracE.numargs, TracE.msglen); \
    } \
    Scatter##Key##Put_##Type##_V_##View##_##Macro \
    (K1, K2, P->Index_##Table, UseDS(Dbase, Type, P->T_##Table##->Var), &D[Doffset + Num*LdimD]); \
 } \
 if (is_packed && FLAG_PACK(Flag[Num])) PackDS(Dbase, Type, P->T_##Table##->Var); \
}

/* Macros for Load/Store tables */

#define Call_TABLE_Load(Table, Data, LoadFunc) \
{ \
   int bytes = LoadFunc(Data); \
   if (bytes < 0) { return bytes; } \
   Nbytes += bytes; \
}

#define Call_TABLE_Store(Table, Data, StoreFunc) \
{ \
   int bytes = StoreFunc(Data); \
   if (bytes < 0) { return bytes; } \
   Nbytes += bytes; \
}

/* Raw I/O */

#define Call_Read_Raw(fp_idx, filename, Nbytes, data, n)  \
{ \
  int bytes = sizeof(*data) * n; \
  if ( bytes > 0 ) { \
    P->read_func(&fp_idx, (unsigned char *)data, &bytes, &rc); \
    if (rc != bytes) { perror(filename); return -1; /* Error */ } \
  } \
  Nbytes += bytes; \
}

#define Call_Write_Raw(fp_idx, filename, Nbytes, data, n) \
{ \
  int bytes = sizeof(*data) * n; \
  P->write_func(&fp_idx, (const unsigned char *)data, &bytes, &rc); \
  if (rc != bytes) { perror(filename); return -1; /* Error */ }\
  Nbytes += bytes; }

/* DS I/O */

#define Call_Read_DS(Dbase, fp_idx, filename, Nbytes, Type, Var)  \
{ \
  int N[2]; \
  if (P->Nrows > 0) { \
    Call_Read_Raw(fp_idx, filename, Nbytes, N, 2); /* No of bytes & Pmethod */ \
    /* fprintf(stderr,"Call_Read_DS(%s %s << '%s'): N=%d bytes : Pmethod=%d\n", \
            #Type,#Var,filename,N[0],N[1]); */ \
  } \
  else { N[0] = 0; N[1] = P->Var.pmethod; } \
  if (N[1] > 0) { \
    int nw = N[0]/sizeof(*P->Var.pd); \
    uint magic, hdrlen = 0, maxshift; \
    FREE(P->Var.d); \
    P->Var.dlen = 0; \
    P->Var.nalloc = 0; \
    P->Var.pdlen = nw; \
    if (  N[0] == 0 ) ODB_get_packing_consts(&magic, &hdrlen, &maxshift); \
    nw += hdrlen; \
    ALLOC(P->Var.pd, nw); \
    if ( N[0] == 0 && hdrlen == 3 ) { \
      P->Var.pd[0] = magic; \
      P->Var.pd[1] = N[1] * maxshift + 0; \
      P->Var.pd[2] = 0; \
    } \
    else { \
      Call_Read_Raw(fp_idx, filename, Nbytes, P->Var.pd, P->Var.pdlen); \
    } \
    P->Var.is_packed = 1; \
  } \
  else { \
    int nw = N[0]/sizeof(Type); \
    Type *Ptr = UseDSalloc(Dbase, Type, P->Var, 0, nw); \
    P->Var.dlen = nw; \
    /* fprintf(stderr,"RDS(%s:%s@%s): d=0x%x, dlen=%d, nalloc=%d, Offset=%d, AllocM=%d, met=%d\n",\
	    P->Var.type, P->Var.name, P->Var.table, \
	    P->Var.d, P->Var.dlen, P->Var.nalloc, 0, nw, P->Var.pmethod); */ \
    if (nw > 0) Call_Read_Raw(fp_idx, filename, Nbytes, P->Var.d, P->Var.dlen); \
    P->Var.is_packed = 0; \
  } \
}

#define Call_Write_DS(Dbase, fp_idx, filename, Nbytes, Type, Var)  \
{ \
  Packed_DS *Packed = PackDS(Dbase, Type, P->Var); \
  int N[2]; \
  N[0] = P->Var.is_packed ? BYTESIZE(P->Var.pd) : BYTESIZE(P->Var.d); \
  N[1] = P->Var.is_packed ? P->Var.pmethod : 0; \
  /* fprintf(stderr, \
  "Call_Write_DS(%s %s >> '%s'): N=%d bytes: packing=(%d, %d, %.2f%%, %.2f%%) : len=(%d, %d)\n", \
          #Type, #Var,filename,N[0],N[1],(int)P->Var.is_packed,\
          P->Var.pkratio,P->Var.CMAratio,P->Var.dlen,P->Var.pdlen); */ \
  Call_Write_Raw(fp_idx, filename, Nbytes, N, 2); /* No of bytes & Pmethod */ \
  if (N[1] > 0) { \
    Call_Write_Raw(fp_idx, filename, Nbytes, P->Var.pd, P->Var.pdlen); \
  } \
  else { \
    Call_Write_Raw(fp_idx, filename, Nbytes, P->Var.d, P->Var.dlen); \
  } \
}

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
    int   dlen; \
    int   nalloc; \
    int   pdlen; \
    int   pmethod; \
    int   is_packed; \
    double pkratio; \
    double CMAratio; \
  } DS_##Type;

#ifndef ODB_MAINCODE
#define DS_DummyPacks(Dbase, FType, Type) \
extern Type *Dbase##_unpack_##FType##(const uint pd[], \
				  const int pdlen, int *dlen, int *method_used); \
extern uint *Dbase##_pack_##FType##(const Type d[], \
				const int dlen, int *method, int *pdlen);
#else
#define DS_DummyPacks(Dbase, FType, Type) \
PUBLIC Type \
*Dbase##_unpack_##FType##(const uint pd[], \
		      const int pdlen, int *dlen, int *method_used) \
{ *dlen = -1; return NULL; } \
PUBLIC uint \
*Dbase##_pack_##FType##(const Type d[], \
		    const int dlen, int *method, int *pdlen) \
{ *pdlen = -1; return NULL; }
#endif

#ifndef ODB_MAINCODE
#define DS_Unpacking(Dbase, FType, Type) \
extern Type *Dbase##_DoUnpackDS_##Type##(DS_##Type *Pvar, int Offset, int AllocMore);\
extern Type Dbase##_DoUnpackValueDS_##Type##(DS_##Type *Pvar, int Offset, int Nalloc);
#else
#define DS_Unpacking(Dbase, FType, Type) \
PUBLIC Type *Dbase##_DoUnpackDS_##Type##(DS_##Type *Pvar, int Offset, int AllocMore) \
{ \
  Type *d = Pvar->d; \
  int dlen = Pvar->dlen; \
  int nalloc = Pvar->nalloc; \
  if (Pvar->is_packed) { \
    d = Dbase##_unpack_##FType##(Pvar->pd, Pvar->pdlen, &dlen, &Pvar->pmethod); \
    /* fprintf(stderr,"Unpacking(%s): d=0x%x, dlen=%d\n",Pvar->name,d,dlen); */ \
    if (!d || dlen < 0) return NULL; /* Error */ \
    Pvar->is_packed = 0; \
    FREE(Pvar->pd); \
    Pvar->pdlen = 0; \
    nalloc = dlen; /* Guaranteed allocation */ \
  } \
  if (AllocMore > nalloc) { \
    ALLOCMORE(Pvar->type, Pvar->name, Pvar->table, d, nalloc, AllocMore); \
    nalloc = AllocMore; \
  } \
  Pvar->d = d; \
  Pvar->dlen = dlen; \
  Pvar->nalloc = nalloc; \
  /* fprintf(stderr,"UPK(%s:%s@%s): d=0x%x, dlen=%d, nalloc=%d, Offset=%d, AllocM=%d, met=%d\n",\
	  Pvar->type, Pvar->name, Pvar->table, \
	  Pvar->d, Pvar->dlen, Pvar->nalloc, Offset, AllocMore, Pvar->pmethod); */ \
  return &Pvar->d[Offset]; \
} \
PUBLIC Type Dbase##_DoUnpackValueDS_##Type##(DS_##Type *Pvar, int Offset, int Nalloc) \
{ \
  Type *P = Dbase##_DoUnpackDS_##Type##(Pvar, Offset, Nalloc); \
  return *P; \
}
#endif

#define PKRATIO(in,out) (((in) > 0) ? ((1 - ((out)/(in))) * 100.0) : 0)

#ifndef ODB_MAINCODE
#define DS_Packing(Dbase, FType, Type) \
extern Packed_DS *Dbase##_DoPackDS_##Type##(DS_##Type *Pvar);
#else
#define DS_Packing(Dbase, FType, Type) \
PUBLIC Packed_DS *Dbase##_DoPackDS_##Type##(DS_##Type *Pvar) \
{ \
  static Packed_DS PDS; \
  uint *pd = NULL; \
  int pdlen = 0; \
  double bytes_in = 0, bytes_out = 0; \
  double CMAbytes_in = Pvar->dlen * sizeof(double); \
  Here_##Type: \
  PDS.on_error = 0; \
  if (Pvar->pmethod > 0) { \
    if (!Pvar->is_packed) { \
      int prtmsg, threshold; \
      double factor; \
      ODB_packing_setup(&prtmsg, &threshold, &factor); \
      pd = Dbase##_pack_##FType##(Pvar->d, Pvar->dlen, &Pvar->pmethod, &pdlen); \
      /* fprintf(stderr,"Packing(%s): pd=0x%x, pdlen=%d, d=0x%x, plen=%d\n", \
              Pvar->name,pd,pdlen,Pvar->d,Pvar->dlen); */ \
      if (!pd || pdlen < 0) { PDS.on_error = 1; return &PDS; /* Error */ } \
      /* Turn packing off on the fly */ \
      bytes_in = BYTESIZE(Pvar->d); \
      bytes_out = BYTESIZE(pd); \
      if ((bytes_in > threshold && bytes_out > bytes_in) || \
          (bytes_out > factor*bytes_in)) { \
        if (prtmsg) { \
	  fprintf(stderr, \
		  "***Warning: Packed object (%.0f bytes) LARGER than unpacked (%.0f) : var='%s@%s'\n", \
		bytes_out, bytes_in, Pvar->name, Pvar->table); \
	  fprintf(stderr, \
		  "            Due to exceeded thresholds (%d, %f) packing for this var is turned off\n", \
		  threshold, factor); \
	} \
	FREE(pd); \
	Pvar->pmethod = 0; \
	goto Here_##Type; \
      } \
      Pvar->is_packed = 1; \
      FREE(Pvar->d); \
    } \
    else { \
      pd = Pvar->pd; \
      pdlen = Pvar->pdlen; \
    } \
    PDS.pd = Pvar->pd = pd; \
    PDS.pdlen = Pvar->pdlen = pdlen; \
    PDS.opaque = NULL; \
    PDS.nbytes = 0; \
    bytes_in = BYTESIZE(Pvar->d); \
    bytes_out = BYTESIZE(Pvar->pd); \
    Pvar->pkratio = PKRATIO(bytes_in, bytes_out); \
  } \
  else { \
    PDS.pd = NULL; \
    PDS.pdlen = 0; \
    PDS.opaque = Pvar->d; \
    PDS.nbytes = BYTESIZE(Pvar->d); \
    Pvar->pkratio = 0; \
    bytes_out = PDS.nbytes; \
  } \
  Pvar->CMAratio = PKRATIO(CMAbytes_in, bytes_out); \
  return &PDS; \
}
#endif

#define PackDS(Dbase, Type, Var) Dbase##_DoPackDS_##Type##(&Var)

#define DeclareDS(Type, Var) DS_##Type Var

#define UseDS(Dbase, Type, Var)                      Dbase##_DoUnpackDS_##Type##(&Var, 0, 0)
#define UseDSo(Dbase, Type, Var, Offset)             Dbase##_DoUnpackDS_##Type##(&Var, Offset, 0)
#define UseDSoVal(Dbase, Type, Var, Offset)          Dbase##_DoUnpackValueDS_##Type##(&Var, Offset, 0)
#define UseDSalloc(Dbase, Type, Var, Offset, Nalloc) Dbase##_DoUnpackDS_##Type##(&Var, Offset, Nalloc)
/* #define UseDSoDirect(Var, Offset)                    (Var[Offset]) */

#if !defined(ODB_MAINCODE) && !defined(IS_a_VIEW)
#define InitDS(Type, Var, Table, PMethod) { \
  P->Var.type = STRDUP(#Type); \
  P->Var.name = STRDUP(#Var); \
  ALLOC(P->Var.xname, strlen(#Var) + 3); \
  sprintf(P->Var.xname,"/%s/",#Var); \
  P->Var.table = STRDUP(#Table); \
  P->Var.d = NULL; \
  P->Var.pd = NULL; \
  P->Var.dlen = 0; \
  P->Var.nalloc = 0; \
  P->Var.pdlen = 0; \
  P->Var.pmethod = ODB_packing_on() ? PMethod : 0; \
  P->Var.is_packed = 0; \
  P->Var.pkratio = 0; \
  P->Var.CMAratio = 0; \
}

#define FreeDS(Var, Nbytes, Count) { \
  FREE(P->Var.type); \
  FREE(P->Var.name); \
  FREE(P->Var.xname); \
  FREE(P->Var.table); \
  if (P->Var.d) { Count++; Nbytes += P->Var.dlen * sizeof(*P->Var.d); } \
  FREE(P->Var.d); \
  if (P->Var.pd) { Count++; Nbytes += P->Var.pdlen * sizeof(*P->Var.pd); } \
  FREE(P->Var.pd); \
  P->Var.dlen = 0; \
  P->Var.nalloc = 0; \
  P->Var.pdlen = 0; \
}

#define PreInitTable(P, nc) { \
  P->PoolNo = PoolNo; \
  P->Funcs = NULL; \
  P->Is_loaded = 0; \
  P->Is_new = Is_new; \
  P->Swapped_out = 0; \
  P->Created[0] = 0; \
  P->Created[1] = 0; \
  P->LastUpdated[0] = 0; \
  P->LastUpdated[1] = 0; \
  P->Ncols = nc; \
  P->Nrows = 0; \
  P->Nalloc = 0; \
  P->open_func  = cma_open_; \
  P->close_func = cma_close_; \
  P->read_func  = cma_readb_; \
  P->write_func = cma_writeb_; \
}

#define Call_LookupTable(Table, T, Nrows, Ncols) \
  (void) Lookup_T_##Table##(T, Nrows, Ncols)

#define DefineLookupTable(Table) \
PRIVATE int \
Lookup_T_##Table##(void *T, int *Nrows, int *Ncols) \
{ \
  TABLE_##Table *P = T; \
  if (Nrows) *Nrows = 0; \
  if (Ncols) *Ncols = 0; \
  if (Nrows && !P->Is_new && !P->Is_loaded) { /* Can lookup only saved data */ \
    int rc, Nbytes = 0; \
    int PoolNo = P->PoolNo; \
    int fp_idx; \
    uint Magic, Ninfo[2]; \
    char *filename = NULL; \
    /* ODB_Pool *Pool = P->Funcs->pool; */ \
    MakeFileName(filename, ODB_LABEL, #Table, PoolNo); \
    /* fprintf(stderr,"Looking up TABLE %s from file %s ...\n",#Table, filename); */ \
    ODB_iolock(1); /* Acquire I/O-lock */ \
    P->open_func(&fp_idx, filename, "r", &rc, strlen(filename), 1); \
    if (rc != 1) { perror(filename); return -1; /* Error */ } \
    Call_Read_Raw(fp_idx, filename, Nbytes, Ninfo, 2); \
    Magic = Ninfo[0]; \
    if (Magic != ODB_) return -2; /* Error */ \
    if (Nrows) *Nrows = Ninfo[1]; \
    P->close_func(&fp_idx, &rc); \
    ODB_iolock(0);  /* Release I/O-lock */ \
    FREE(filename); \
  } \
  else { \
    if (Nrows) *Nrows = P->Nrows; \
  } \
  if (Ncols) *Ncols = P->Ncols; \
  return 0; \
}

#define PreLoadTable(Dbase, Table) \
PUBLIC int \
Dbase##_Load_T_##Table##(void *T) \
{ \
  TABLE_##Table *P = T; \
  int rc, Nbytes = 0; \
  int PoolNo = P->PoolNo; \
  int fp_idx; \
  char *filename = NULL; \
  int Nrows, Ncols; \
  uint Magic, Ninfo[INFOLEN]; \
  if (!P->Is_new) { /* Can only read saved data */ \
    FILE *do_trace = ODB_trace_fp(); \
    ODB_Pool *Pool = P->Funcs->pool; \
    MakeFileName(filename, ODB_LABEL, #Table, PoolNo); \
    if (do_trace) { \
      ODB_Trace TracE; \
      TracE.handle = P->Funcs->pool->handle; \
      TracE.msg = "Loading TABLE " #Table; \
      TracE.msglen = strlen(TracE.msg); \
      TracE.args[0] = PoolNo; \
      TracE.numargs = 1; \
      TracE.mode = 1; \
      codb_trace_(&TracE.handle, &TracE.mode, \
                  TracE.msg, TracE.args, &TracE.numargs, TracE.msglen); \
    } \
    if (P->Swapped_out) (void) P->Funcs->init(P, Pool, P->Is_new); \
    ODB_iolock(1);  /* Acquire I/O-lock */ \
    P->open_func(&fp_idx, filename, "r", &rc, strlen(filename), 1); \
    if (rc != 1) { perror(filename); return -1; /* Error */ } \
    Call_Read_Raw(fp_idx, filename, Nbytes, Ninfo, INFOLEN); \
    Magic = Ninfo[0]; \
    if (Magic != ODB_) return -2; /* Error */ \
    Nrows = Ninfo[1]; \
    Ncols = Ninfo[2]; \
    if (Ncols > 0 && Ncols != P->Ncols) return -3; /* Error */ \
    P->Created[0] = Ninfo[3]; \
    P->Created[1] = Ninfo[4]; \
    P->LastUpdated[0] = Ninfo[5]; \
    P->LastUpdated[1] = Ninfo[6]; \
    if (P->Nalloc < Nrows) { \
      int min_alloc = ODB_min_alloc(); \
      P->Nalloc = RNDUP(Nrows, min_alloc); \
    } \
    P->Nrows = Nrows

#define PostLoadTable(Table) \
    P->close_func(&fp_idx, &rc); \
    ODB_iolock(0);  /* Release I/O-lock */ \
    FREE(filename); \
    P->Is_loaded = 1; \
    P->Is_new = 0; \
    P->Swapped_out = 0; \
    if (do_trace) { \
      ODB_Trace TracE; \
      TracE.handle = P->Funcs->pool->handle; \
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
  } \
  return Nbytes; \
}

#define PreStoreTable(Dbase, Table) \
PUBLIC int \
Dbase##_Store_T_##Table##(void *T) \
{ \
  TABLE_##Table *P = T; \
  int rc, Nbytes = 0; \
  int PoolNo = P->PoolNo; \
  int fp_idx; \
  char *filename = NULL; \
  int Nrows, Ncols; \
  uint Ninfo[INFOLEN]; \
  FILE *do_trace = ODB_trace_fp(); \
  if (P->Swapped_out) return Nbytes; \
  MakeFileName(filename, ODB_LABEL, #Table, PoolNo); \
  if (!P->Is_loaded) { \
    int size; \
    codb_filesize_(filename, &size, strlen(filename)); \
    if (size >= 0) { FREE(filename); return Nbytes; /* Is indeed created => return */ } \
  } \
  if (do_trace) { \
    ODB_Trace TracE; \
    TracE.handle = P->Funcs->pool->handle; \
    TracE.msg = "Storing TABLE " #Table; \
    TracE.msglen = strlen(TracE.msg); \
    TracE.args[0] = PoolNo; \
    TracE.numargs = 1; \
    TracE.mode = 1; \
    codb_trace_(&TracE.handle, &TracE.mode, \
                TracE.msg, TracE.args, &TracE.numargs, TracE.msglen); \
  } \
  ODB_iolock(1);  /* Acquire I/O-lock */ \
  P->open_func(&fp_idx, filename, "w", &rc, strlen(filename), 1); \
  if (rc != 1) { perror(filename); return -1; /* Error */} \
  if (P->Created[0] == 0 && P->Created[1] == 0) { \
    (void) codb_datetime_(&P->Created[0], &P->Created[1]); \
    P->LastUpdated[0] = P->Created[0]; \
    P->LastUpdated[1] = P->Created[1]; \
  } \
  else { \
    (void) codb_datetime_(&P->LastUpdated[0], &P->LastUpdated[1]); \
  } \
  Ninfo[0] = ODB_; \
  Ninfo[1] = Nrows = P->Nrows; \
  Ninfo[2] = Ncols = P->Ncols; \
  Ninfo[3] = P->Created[0]; \
  Ninfo[4] = P->Created[1]; \
  Ninfo[5] = P->LastUpdated[0]; \
  Ninfo[6] = P->LastUpdated[1]; \
  Call_Write_Raw(fp_idx, filename, Nbytes, Ninfo, INFOLEN)

#define PostStoreTable(Table) \
  P->close_func(&fp_idx, &rc); \
  ODB_iolock(0);  /* Release I/O-lock */ \
  FREE(filename); \
  P->Is_new = 0; \
  if (do_trace) { \
    ODB_Trace TracE; \
    TracE.handle = P->Funcs->pool->handle; \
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
  return Nbytes; \
}

#define PreGetTable(Dbase, Key, ExtType, Table) \
PUBLIC int \
Dbase##_##Key##Get_T_##Table##(void *T, ExtType D[], \
			 int LdimD, int Doffset, int Nrows, int Ncols, \
                         int ProcID, const int Flag[]) \
{ \
  TABLE_##Table *P = T; \
  int Count; \
  if (!P->Is_new && !P->Is_loaded) { /* Delayed load of saved data */ \
    int Nbytes = 0; \
    Call_TABLE_Load(Table, P->Funcs->data, P->Funcs->load); \
  } \
  Count = MIN(Nrows, P->Nrows);

#define PostGetTable(Key, ExtType, Table) \
  return Count; \
}

#define PrePutTable(Dbase, Key, ExtType, Table) \
PUBLIC int \
Dbase##_##Key##Put_T_##Table##(void *T, const ExtType D[], \
			 int LdimD, int Doffset, int Nrows, int Ncols, \
                         int ProcID, const int Flag[]) \
{ \
  TABLE_##Table *P = T; \
  int Count = Nrows; \
  int Offset = P->Nrows; \
  boolean DoAlloc = 0; \
  if (P->Nrows == 0 && (P->Swapped_out || !P->Is_new)) { \
    int Nbytes = 0; \
    Call_TABLE_Load(Table, P->Funcs->data, P->Funcs->load); \
    if (P->Swapped_out) P->Swapped_out = 0; \
    Offset = P->Nrows; \
  } \
  if (P->Nalloc < (Offset + Count)) { \
    int min_alloc = ODB_min_alloc(); \
    P->Nalloc = RNDUP(Offset + Count, min_alloc); \
    DoAlloc = 1; \
  }

#define PostPutTable(Key, ExtType, Table) \
  P->Is_loaded = 1; \
  P->Is_new = 0; \
  P->Swapped_out = 0; \
  P->Nrows += Count; \
  /* fprintf(stderr,"PostPutTable(%s): P->Nrows=%d, Offset=%d, Count=%d, P->Nalloc=%d\n", \
	  #Table, P->Nrows, Offset, Count, P->Nalloc); */ \
  return P->Nrows; \
}

#endif /*  !defined(ODB_MAINCODE) && !defined(IS_a_VIEW) */


#ifdef ODB_MAINCODE
#define PreGetTable(Dbase, Key, ExtType, Table) \
extern int Dbase##_##Key##Get_T_##Table##(void *T, ExtType D[], \
			 int LdimD, int Doffset, int Nrows, int Ncols, \
                         int ProcID, const int Flag[]);

#define PrePutTable(Dbase, Key, ExtType, Table) \
extern int Dbase##_##Key##Put_T_##Table##(void *T, const ExtType D[], \
			 int LdimD, int Doffset, int Nrows, int Ncols, \
                         int ProcID, const int Flag[]);

#define PreLoadTable(Dbase, Table) \
extern int Dbase##_Load_T_##Table##(void *T)

#define PreStoreTable(Dbase, Table) \
extern int Dbase##_Store_T_##Table##(void *T)
#endif /*  ODB_MAINCODE */

#endif /* ODB_GENCODE */
