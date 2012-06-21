#ifdef SGI_PATCH

/* An attempt to fix SGI native f90 bugs with variable
   length character arguments that are optional */

#include <stdio.h>
#include <string.h>

/* #define SGI_debug */

typedef struct {
  int pad;
  int *addr;
  int size;
} intV;

typedef struct {
  int pad;
  double *addr;
  int size;
} doubleV;

typedef struct {
  int pad;
  char *addr;
  int size;
  int len;
} charV;

typedef struct {
  /* Optional arguments */
  intV *bufr_in;
  charV *bufrfile_in;
  intV *bufr_out; 
  char  *bufrfile_out;
  doubleV *ddr_in;
  doubleV *cma_in;
  charV *cmafile_in;
  doubleV *ddr_out;
  doubleV *cma_out;
  char  *cmafile_out;
  /* Hidden arguments (optional infos) */
  void *v_bufr_in;
  void *v_bufrfile_in;
  void *v_bufr_out;
  void *v_bufrfile_out;
  void *v_ddr_in;
  void *v_cma_in;
  void *v_cmafile_in;
  void *v_ddr_out;
  void *v_cma_out;
  void *v_cmafile_out;
  /* Hidden arguments (lengths) */
  int len_bufrfile_out;
  int len_cmafile_out;
} Dirty;

extern int etext[];

#define  ADDR (char *)etext
#define iADDR (intV *)etext
#define dADDR (doubleV *)etext
#define sADDR (charV *)etext

#define  pADDR (char **)etext
#define ipADDR (intV **)etext
#define dpADDR (doubleV **)etext
#define spADDR (charV **)etext

#define  PRESENT(x) ( (x) >  ADDR )
#define iPRESENT(x) ( (x) > iADDR && (int)(x)->addr >= 0 )
#define dPRESENT(x) ( (x) > dADDR && (int)(x)->addr >= 0 )
#define sPRESENT(x) ( (x) > sADDR && (int)(x)->addr >= 0 )

static Dirty p;

#define   Put(x)  p.x =   x
#define Get(x)    x = p.x

#define Put_Dirty_BUFR() \
Put(bufr_in); Put(bufrfile_in); \
Put(bufr_out); Put(bufrfile_out); \
Put(v_bufr_in); Put(v_bufrfile_in); \
Put(v_bufr_out); Put(v_bufrfile_out); \
Put(len_bufrfile_out)

#define Put_Dirty_CMA() \
Put(ddr_in); Put(cma_in); Put(cmafile_in); \
Put(ddr_out); Put(cma_out); Put(cmafile_out); \
Put(v_ddr_in); Put(v_cma_in); Put(v_cmafile_in); \
Put(v_ddr_out); Put(v_cma_out); Put(v_cmafile_out); \
Put(len_cmafile_out)

#define Get_Dirty_BUFR() \
Get(bufr_in); Get(bufrfile_in); \
Get(bufr_out); Get(bufrfile_out); \
Get(v_bufr_in); Get(v_bufrfile_in); \
Get(v_bufr_out); Get(v_bufrfile_out); \
Get(len_bufrfile_out)

#define Get_Dirty_CMA() \
Get(ddr_in); Get(cma_in); Get(cmafile_in); \
Get(ddr_out); Get(cma_out); Get(cmafile_out); \
Get(v_ddr_in); Get(v_cma_in); Get(v_cmafile_in); \
Get(v_ddr_out); Get(v_cma_out); Get(v_cmafile_out); \
Get(len_cmafile_out)

#define Print_CMA() \
     fprintf(stderr,"\tddr_in(doubleV,pres=%s,pad=%d,addr=%d %d) : size=%d\n", \
	     dPRESENT(ddr_in) ? "*" : "F", \
	     dPRESENT(ddr_in) ? ddr_in->pad : 0, \
	              ddr_in, ddr_in->addr, \
	     dPRESENT(ddr_in) ? ddr_in->size : 0); \
     fprintf(stderr,"\tcma_in(doubleV,pres=%s,pad=%d,addr=%d %d) : size=%d\n", \
	     dPRESENT(cma_in) ? "*" : "F", \
	     dPRESENT(cma_in) ? cma_in->pad : 0, \
	              cma_in, cma_in->addr, \
	     dPRESENT(cma_in) ? cma_in->size : 0); \
     fprintf(stderr,"\tcmafile_in(charV,pres=%s,pad=%d,addr=%d %d) : size=%d, len=%d\n", \
	     sPRESENT(cmafile_in) ? "*" : "F", \
	     sPRESENT(cmafile_in) ? cmafile_in->pad : 0, \
	              cmafile_in, cmafile_in->addr, \
	     sPRESENT(cmafile_in) ? cmafile_in->size : 0, \
	     sPRESENT(cmafile_in) ? cmafile_in->len  : 0); \
     fprintf(stderr,"\tddr_out(intV,pres=%s,pad=%d,addr=%d %d) : size=%d\n", \
	     dPRESENT(ddr_out) ? "*" : "F", \
	     dPRESENT(ddr_out) ? ddr_out->pad : 0, \
	              ddr_out, ddr_out->addr, \
	     dPRESENT(ddr_out) ? ddr_out->size : 0); \
     fprintf(stderr,"\tcma_out(intV,pres=%s,pad=%d,addr=%d %d) : size=%d\n", \
	     dPRESENT(cma_out) ? "*" : "F", \
	     dPRESENT(cma_out) ? cma_out->pad : 0, \
	              cma_out, cma_out->addr, \
	     dPRESENT(cma_out) ? cma_out->size : 0); \
     fprintf(stderr,"\tcmafile_out(char,pres=%s,addr=%d %d) : len=%d\n", \
	     PRESENT(cmafile_out) ? "*" : "F", \
	             cmafile_out, cmafile_out, \
	     PRESENT(cmafile_out) ? len_cmafile_out : 0)

#define Print_BUFR() \
     fprintf(stderr,"\tbufr_in(intV,pres=%s,pad=%d,addr=%d %d) : size=%d\n", \
	     iPRESENT(bufr_in) ? "*" : "F", \
	     iPRESENT(bufr_in) ? bufr_in->pad : 0, \
	              bufr_in, bufr_in->addr, \
	     iPRESENT(bufr_in) ? bufr_in->size : 0); \
     fprintf(stderr,"\tbufrfile_in(charV,pres=%s,pad=%d,addr=%d %d) : size=%d, len=%d\n", \
	     sPRESENT(bufrfile_in) ? "*" : "F", \
	     sPRESENT(bufrfile_in) ? bufrfile_in->pad : 0, \
	              bufrfile_in, bufrfile_in->addr, \
	     sPRESENT(bufrfile_in) ? bufrfile_in->size : 0, \
	     sPRESENT(bufrfile_in) ? bufrfile_in->len  : 0); \
     fprintf(stderr,"\tbufr_out(intV,pres=%s,pad=%d,addr=%d %d) : size=%d\n", \
	     iPRESENT(bufr_out) ? "*" : "F", \
	     iPRESENT(bufr_out) ? bufr_out->pad : 0, \
	              bufr_out, bufr_out->addr, \
	     iPRESENT(bufr_out) ? bufr_out->size : 0); \
     fprintf(stderr,"\tbufrfile_out(char,pres=%s,addr=%d %d) : len=%d\n", \
	     PRESENT(bufrfile_out) ? "*" : "F", \
	             bufrfile_out, bufrfile_out, \
	     PRESENT(bufrfile_out) ? len_bufrfile_out : 0)
     
void lib_obsort_(char *CD_run_id, 
		 int *klog_io, int *kcollect_node,
		 int  kinfo[],
		 int *kinfo_len,
		 int *kerror_code,
		 /* Optional arguments */
		 intV *bufr_in,  charV *bufrfile_in,
		 intV *bufr_out, char  *bufrfile_out,
		 doubleV *ddr_in,  doubleV *cma_in,  charV *cmafile_in,
		 doubleV *ddr_out, doubleV *cma_out, char  *cmafile_out,
		 /* Hidden arguments (optional infos) */
		 void *v_bufr_in,  void *v_bufrfile_in,
		 void *v_bufr_out, void *v_bufrfile_out,
		 void *v_ddr_in,   void *v_cma_in,  void *v_cmafile_in,
		 void *v_ddr_out,  void *v_cma_out, void *v_cmafile_out,
		 /* Hidden arguments (lengths) */
		 int len_CD_run_id,
		 int len_bufrfile_out,
		 int len_cmafile_out)
{

#ifdef SGI_debug
  fprintf(stderr,"  lib_sort_(address of etext=%d)\n",etext);

  fprintf(stderr,"\tCD_run_id(char,addr=%d) : len=%d\n",
	  CD_run_id, len_CD_run_id);
  fprintf(stderr,"\tklog_io=%d, kcollect_node=%d, kinfo_len=%d, kerror_code=%d\n",
	  *klog_io, *kcollect_node, *kinfo_len, *kerror_code);
  fprintf(stderr,"\tkinfo(addr=%d)\n",kinfo);

  Print_BUFR();
  Print_CMA();
#endif

  Put_Dirty_BUFR();
  Put_Dirty_CMA();

  f_lib_obsort_(CD_run_id, 
		klog_io, kcollect_node,
		kinfo,
		kinfo_len,
		kerror_code,
		/* Optional arguments */
		bufr_in,  bufrfile_in,
		bufr_out, bufrfile_out,
		ddr_in,  cma_in,  cmafile_in,
		ddr_out, cma_out, cmafile_out,
		/* Hidden arguments (optional infos) */
		v_bufr_in     ,
		v_bufrfile_in ,
		v_bufr_out    ,
  		v_bufrfile_out,
		v_ddr_in      ,
		v_cma_in      ,
		v_cmafile_in  ,
		v_ddr_out     ,
		v_cma_out     ,
		v_cmafile_out ,
		 /* Hidden arguments (lengths) */
		len_CD_run_id,
		len_bufrfile_out,
		len_cmafile_out);
}


void mapsort_(int *log_io, intV *info, int *retcode,
	      /* Optional arguments */
	      intV *bufr_in,     charV *bufrfile_in,
	      intV *bufr_out,    char  *bufrfile_out,
	      doubleV *ddr_in,  doubleV *cma_in,  charV *cmafile_in,
	      doubleV *ddr_out, doubleV *cma_out, char  *cmafile_out,
	      /* Hidden arguments (optional infos) */
	      void *v_bufr_in,  void *v_bufrfile_in,
	      void *v_bufr_out, void *v_bufrfile_out,
	      void *v_ddr_in,   void *v_cma_in,  void *v_cmafile_in,
	      void *v_ddr_out,  void *v_cma_out, void *v_cmafile_out,
	      /* Hidden arguments (not present in the Fortran-call) */
	      int len_bufrfile_out,
	      int len_cmafile_out)

{
  Get_Dirty_BUFR();
  Get_Dirty_CMA();

#ifdef SGI_debug
  fprintf(stderr,"  mapsort_(address of etext=%d)\n",etext);

  fprintf(stderr,"\tlog_io=%d, info(addr=%d %d,size=%d), retcode=%d\n",
	  *log_io, info, info->addr, info->size, *retcode);

  Print_BUFR();
  Print_CMA();
#endif

  f_mapsort_(log_io, info, retcode,
	     /* Optional arguments */
	     bufr_in,  bufrfile_in,
	     bufr_out, bufrfile_out,
	     ddr_in,  cma_in,  cmafile_in,
	     ddr_out, cma_out, cmafile_out,
	     /* Hidden arguments (optional infos) */
	     v_bufr_in     ,
	     v_bufrfile_in ,
	     v_bufr_out    ,
	     v_bufrfile_out,
	     v_ddr_in      ,
	     v_cma_in      ,
	     v_cmafile_in  ,
	     v_ddr_out     ,
	     v_cma_out     ,
	     v_cmafile_out ,
	     /* Hidden arguments (lengths) */
	     len_bufrfile_out,
	     len_cmafile_out);

}


void bufrsort_(int *log_io, intV *info, int *retcode,
	      /* Optional arguments */
	      intV *bufr_in,     charV *bufrfile_in,
	      intV *bufr_out,    char  *bufrfile_out,
	      /* Hidden arguments (optional infos) */
	      void *v_bufr_in,  void *v_bufrfile_in,
	      void *v_bufr_out, void *v_bufrfile_out,
	      /* Hidden arguments (not present in the Fortran-call) */
	      int len_bufrfile_out)
{
#ifdef SGI_debug
  fprintf(stderr,"  bufrsort_(address of etext=%d)\n",etext);

  fprintf(stderr,"\tlog_io=%d, info(addr=%d %d,size=%d), retcode=%d\n",
	  *log_io, info, info->addr, info->size, *retcode);

  Print_BUFR();
#endif  

  Get_Dirty_BUFR();

  f_bufrsort_(log_io, info, retcode,
	      /* Optional arguments */
	      bufr_in,  bufrfile_in,
	      bufr_out, bufrfile_out,
	      /* Hidden arguments (optional infos) */
	      v_bufr_in     ,
	      v_bufrfile_in ,
	      v_bufr_out    ,
	      v_bufrfile_out,
	      /* Hidden arguments (lengths) */
	      len_bufrfile_out);
  
}

#define   ccma_ddr    ddr_in
#define   ccma        cma_in
#define   ecma_ddr    ddr_out
#define   ecma        cma_out
#define v_ccma_ddr  v_ddr_in
#define v_ccma      v_cma_in
#define v_ecma_ddr  v_ddr_out
#define v_ecma      v_cma_out

void matchup_(int *log_io, intV *info, int *retcode,
	      /* Optional arguments */
              charV   *cmafile_in,
	      doubleV *ccma_ddr, doubleV *ccma,
	      doubleV *ecma_ddr, doubleV *ecma, 
              char    *cmafile_out,
	      /* Hidden arguments (optional infos) */
              void *v_cmafile_in,
	      void *v_ccma_ddr,  void *v_ccma,
	      void *v_ecma_ddr,  void *v_ecma, 
              void *v_cmafile_out,
	      /* Hidden arguments (not present in the Fortran-call) */
	      int len_cmafile_out)
{
#ifdef SGI_debug
  fprintf(stderr,"  matchup_(address of etext=%d)\n",etext);

  fprintf(stderr,"\tlog_io=%d, info(addr=%d %d,size=%d), retcode=%d\n",
	  *log_io, info, info->addr, info->size, *retcode);

  Print_CMA();
#endif  

  Get_Dirty_CMA();

  f_matchup_(log_io, info, retcode,
             /* Optional arguments */
             cmafile_in,
             ccma_ddr, ccma,
             ecma_ddr, ecma, 
             cmafile_out,
             /* Hidden arguments (optional infos) */
             v_cmafile_in,
             v_ccma_ddr, v_ccma,
             v_ecma_ddr, v_ecma, 
             v_cmafile_out,
             /* Hidden arguments (not present in the Fortran-call) */
             len_cmafile_out);
}

#else
void dummy_sgi_patch(){}
#endif
