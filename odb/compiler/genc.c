
/* genc.c */

#define SETMSG 1
#include "defs.h"

PRIVATE ODB_Filelist *flist_start = NULL;
PRIVATE ODB_Filelist *flist_last = NULL;
PRIVATE ODB_Filelist *flist = NULL;

PRIVATE char **tmpsym = NULL;
PRIVATE int ntmpsym = 0;

extern char *odb_label;
extern int optlevel;
extern int genstatic;
extern int incremental;
extern int merge_table_indices;
extern Boolean verbose;
extern char *one_tables;
extern Boolean safeguard;
extern Boolean reset_align_issued;
extern Boolean reset_onelooper_issued;
extern Boolean has_USD_symbols;
extern ODB_Table **table_hier;
extern int ODB_ntables;

extern char ARGH[];

extern FILE *fpdevnull;
PRIVATE FILE *fphdr     = NULL;
PRIVATE FILE *fptable   = NULL;

#define NL(n)  { if (cfp) { int l; for(l=0; l<(n); l++) fprintf(cfp,"\n"); }}
#define TAB(n) { if (cfp) { int l; for(l=0; l<(n); l++) fprintf(cfp,"  "); }}
#define LBDQ(n){ if (cfp) { TAB(1); fprintf(cfp,"\""); TAB(n); }}
#define LB(n)  { if (cfp) { TAB(1); fprintf(cfp,"{\""); TAB(n); }}
#define RB(n)  { if (cfp) { int l, lmax=(n); for(l=1; l<=lmax; l++) { \
	            fprintf(cfp,"\"},"); NL(1); if (l<lmax) LB(0); } }}
#define RBDQ(n){ if (cfp) { int l, lmax=(n); for(l=1; l<=lmax; l++) { \
	            fprintf(cfp,"\","); NL(1); if (l<lmax) LBDQ(0); } }}
#define WR(s)  { if (cfp) { fprintf(cfp,"%s",s); }}
#define WRCOMMA(s)  { if (cfp) { WR(s); fprintf(cfp,", "); }}
#define LP     { if (cfp) { fprintf(cfp,"("); }}
#define RP     { if (cfp) { fprintf(cfp,")"); }}

#define PREFETCH_CODE(ntabs, what) \
{ \
  for (i=0; i<nfrom; i++) { \
    if (i < nfrom - 1) { \
      Boolean link_found = 0; \
      char *snext = pview->from[i+1]->table->name; \
      char *snext_sharedlinkname = snext; \
      char *sthis = NULL; \
      for (j=0; j<=i; j++) { \
	ODB_Table *t = pview->from[j]; \
	if (t->link) { \
	  int l; \
	  for (l=0; l<t->nlink; l++) { \
	    char *s = t->link[l]->table->name; \
	    link_found = strequ(s, snext); \
	    if (link_found) { \
	      sthis = t->table->name; \
              if (t->sharedlink[l]) snext_sharedlinkname = t->sharedlinkname[l]; \
	      goto what##_prefetch_break; \
	    } \
	  } /* for (l=0; l<t->nlink; l++) */ \
	} /* if (t->link) */ \
      } /* for (j=0; j<=i; j++) */ \
    what##_prefetch_break: \
      if (link_found) { \
	TAB(ntabs); \
	ODB_fprintf(cfp,"%s *P%s_off = UseDSlong(P->T_%s, %s, %s, P->T_%s->LINKOFFSET(%s));\n", \
		LINKOFFSETTYPE, snext, sthis, \
		odb_label,LINKOFFSETTYPE,sthis,snext_sharedlinkname); \
	TAB(ntabs); \
	ODB_fprintf(cfp,"%s *P%s_len = UseDSlong(P->T_%s, %s, %s, P->T_%s->LINKLEN(%s));\n", \
		LINKLENTYPE, snext, sthis, \
		odb_label,LINKLENTYPE,sthis,snext_sharedlinkname); \
      } \
    } /* if (i < nfrom - 1) */ \
  } /* for (i=0; i<nfrom; i++) */ \
}

#define CONDCODE(cfp_io,rc) \
rc = 0; \
(void) tmp_symbols(cfp_io, pcond, done, i, 1+i+2); \
if (i < maxfrom) { \
  double dval = 0; \
  int evalok = (optlevel > 0) ? ODB_evaluate(pcond, &dval) : 0; \
  int count = 0; \
  if (optlevel > 0 && !evalok) { \
    /* Perform optimization */ \
    for (j=0; j<andlen; j++) { \
      if (andlist[j].maxfrom == i) { \
	ODB_Tree *expr = andlist[j].expr; \
             if (count == 0) { TAB(1+i+2); ODB_fprintf(cfp_io,"int cond%d = ",i); } \
	else if (count  > 0) { NL(1); TAB(6); ODB_fprintf(cfp_io,"&& "); } \
	dump_c(cfp_io,lineno,expr); \
	count++; \
      } \
    } /* for (j=0; j<andlen; j++) */ \
  } \
  if (count > 0) { \
    ODB_fprintf(cfp_io,";\n"); \
    TAB(1+i+2); ODB_fprintf(cfp_io,"if (cond%d == 0) continue;\n",i); \
    rc = count; \
  } else if (evalok) { \
    if (dval == 0) { TAB(1+i+2); ODB_fprintf(cfp_io,"continue; /* Always false */\n"); } \
    rc = -1; \
  } \
} \
else if (i == maxfrom) { \
  double dval = 0; \
  int evalok = (optlevel > 0) ? ODB_evaluate(pcond, &dval) : 0; \
  int count = 0; \
  if (optlevel > 0 && !evalok) { \
    /* Perform optimization */ \
    for (j=0; j<andlen; j++) { \
      if (andlist[j].maxfrom == i) { \
	ODB_Tree *expr = andlist[j].expr; \
	     if (count == 0) { TAB(1+i+2); ODB_fprintf(cfp_io,"int cond%d = ",i); } \
	else if (count > 0) { NL(1); TAB(6); ODB_fprintf(cfp_io,"&& "); } \
	dump_c(cfp_io,lineno,expr); \
	count++; \
      } \
    } /* for (j=0; j<andlen; j++) */ \
  } \
  else if (!evalok) { \
    dump_c(cfp_io,lineno,pcond); \
  } \
  if (count > 0) { \
    ODB_fprintf(cfp_io,";\n"); \
    TAB(1+i+2); ODB_fprintf(cfp_io,"if (cond%d != 0)\n",i); \
    rc = count; \
  } else if (evalok) { \
    if (dval == 0) { TAB(1+i+2); ODB_fprintf(cfp_io,"continue; /* Always false */\n"); } \
    rc = -1; \
  } \
  TAB(1+i+2); ODB_fprintf(cfp_io,"{ /* if-block start */\n"); \
  oneif++; \
}

#define NTYPES 1
static const int ntypes = NTYPES;
static char *Key[NTYPES]         = { "d"       };
static char *ExtType[NTYPES]     = { "double"  };
static char *KeyInfo[NTYPES]     = { "REAL(8)" };

PRIVATE void
vector_loop(FILE *cfp, Boolean on)
{
  /*
  if (cfp && on) {
    NL(1);
    ODB_fprintf(cfp,"#ifdef VPP\n");
    ODB_fprintf(cfp,"#pragma loop noalias\n");
    ODB_fprintf(cfp,"#pragma loop novrec\n");
    ODB_fprintf(cfp,"#pragma loop vector\n");
    ODB_fprintf(cfp,"#endif\n");
  }
  */
}

PRIVATE void
set_optlevel(FILE *cfp, int opt)
{
  if (cfp && opt >= 0) {
    /*
    NL(1);
    ODB_fprintf(cfp,"#ifdef RS6K\n");
    ODB_fprintf(cfp,"#pragma options optimize=%d\n",opt);
    ODB_fprintf(cfp,"#endif\n");
    NL(1);
    */
  }
}

PRIVATE char *
dblquotes(const char *s)
{
  char *p = NULL;
  if (s) {
    char *c;
    int len = 2*strlen(s) + 1;
    ALLOC(p,len);
    c = p;
    while (*s) {
      if (*s == '"') *c++ = '\\';
      *c++ = *s++;
    }
    *c = '\0';
  }
  return p ? p : STRDUP("");
}

PRIVATE void
free_tmpsym(Boolean all)
{
  if (tmpsym) {
    int j;
    for (j=0; j<ntmpsym; j++) {
      FREE(tmpsym[j]);
    }
    if (all) FREE(tmpsym);
    ntmpsym = 0;
  }
}


PUBLIC void
process_one_tables(FILE *cfp, const char *start, const char *end)
{
  ODB_linklist *list = manage_linklist(FUNC_LINKLIST_START,NULL,NULL,0);
  const char *p = one_tables;
  if (!list && p) {
    char tmp_delim = *p++;
    char delim[2];
    char *saved = STRDUP(p);
    char *s = saved;
    char *token = NULL;
    delim[0] = tmp_delim;
    delim[1] = '\0';
    token = strtok(s,delim);
    while (token) {
      char *t = STRDUP(token);
      char *onelooper = strchr(t,'=');
      char *align = strchr(t,'@');
      if (onelooper) {
	*onelooper++ = '\0'; /* sets end of string t implicitly to '\0' */
	if (ODB_lookup_table(onelooper,NULL) &&
	    !manage_linklist(FUNC_LINKLIST_QUERY,t,onelooper,1)) {
	  (void) manage_linklist(FUNC_LINKLIST_ADD,t,onelooper,1);
	}
      }
      else if (align) {
	*align++ = '\0'; /* sets end of string t implicitly to '\0' */
	if (ODB_lookup_table(align,NULL) &&
	    !manage_linklist(FUNC_LINKLIST_QUERY,t,align,2)) {
	  (void) manage_linklist(FUNC_LINKLIST_ADD,t,align,2);
	}
      }
      FREE(t);
      token = strtok(NULL,delim);
    }
    FREE(saved);
    list = manage_linklist(FUNC_LINKLIST_START,NULL,NULL,0);
  }
  if (list && cfp) {
    ODB_linklist *plinklist = list;
    while (plinklist) {
      if (plinklist->n_rhs > 0) {
	if (start) ODB_fprintf(cfp,"%s",start);
	if (plinklist->type == 1) {
	  ODB_fprintf(cfp,"-1%s=",plinklist->lhs);
	}
	else if (plinklist->type == 2) {
	  ODB_fprintf(cfp,"-A%s=",plinklist->lhs);
	}
	if (plinklist->n_rhs > 1) ODB_fprintf(cfp,"(");
	{ /* Loop over all rhs-(table)names */
	  struct _rhs_t *first_rhs = plinklist->rhs;
	  while (first_rhs) {
	    ODB_fprintf(cfp,"%s",first_rhs->name);
	    if (first_rhs != plinklist->last_rhs) ODB_fprintf(cfp,",");
	    first_rhs = first_rhs->next;
	  } /* while (first_rhs) */
	}
	if (plinklist->n_rhs > 1) ODB_fprintf(cfp,")");
	if (end) ODB_fprintf(cfp,"%s",end);
      }
      plinklist = plinklist->next;
    } /* while (plinklist) */
  } /* if (list && cfp) */
}


PRIVATE	int
is_master(const char *master, const char *slave)
{ /* This is not completely right ;-( .. but practically not used at all */
  int rc = 0;
  if (master && slave) {
    /* Precedence over ALIGN-table (=2) testing */
    /* "master@slave" */
    if (manage_linklist(FUNC_LINKLIST_QUERY,master,slave,2))
      rc = 1; /* master is a master against the given slave */
  }
  return rc;
}


PRIVATE int
onegrep(const char *master, const char *slave, int lineno)
{
  int icase = 0;
  if (master && slave) {
    int match = 0;
    ODB_Table *pm = ODB_lookup_table(master,NULL);
    ODB_Table *ps = ODB_lookup_table(slave,NULL);
    int m_tableno = pm ? pm->tableno : -1;
    int s_tableno = ps ? ps->tableno : -1;

    match = (pm && ps && ps->linktypemask[m_tableno] > 0);

    /* Precedence over ALIGN-table (=2) testing */
    if (match) {
      if ((ps->linktypemask[m_tableno] & 2) == 2) icase = 2;
      else if ((ps->linktypemask[m_tableno] & 1) == 1) icase = 1;
      else match = 0;
    }

    if (!match) {
      /* Swap master & slave with each other so that the table order doesn't matter */
      match = (ps && pm && pm->linktypemask[s_tableno] > 0);
      if (match) {
	if ((pm->linktypemask[s_tableno] & 2) == 2) icase = 2;
	else if ((pm->linktypemask[s_tableno] & 1) == 1) icase = 1;
	else match = 0;
      }
    }

    if (verbose) fprintf(stderr,"onegrep(%s,%s,#%d) = %d : match = %d\n",master,slave,lineno,icase,match);
  }
  return icase;
}

PUBLIC char *
ODB_get_sharedlinkname(const char *slave, const char *target)
{
  char *master = NULL;
  if (target && slave) {
    char *p;
    int len = strlen(slave) + 2;
    ALLOC(p,len);

    /* locate "&slave" */
    sprintf(p,"&%s",slave);
    master = in_extlist1(p,target);
    FREE(p);
  }
  return master;
}

PRIVATE int
get_PKmethod(const char *type, char **ftype, char **datatype)
{
  int method = 0;

  if (strequ(type,"pk2real")) {
    method = 2;
    if (ftype)    *ftype = STRDUP("DBL");
    if (datatype) *datatype = STRDUP("REAL8");
  }
  else if (strequ(type,"pk3real")) {
    method = 3; /* Method#3 now fixed (13/12/2000) */
    if (ftype) *ftype = STRDUP("DBL");
    if (datatype) *datatype = STRDUP("REAL8");
  }
  else if (strequ(type,"string")) {
    method = 3; /* Method#3 now fixed (13/12/2000) */
    if (ftype) *ftype = STRDUP("DBL");
    if (datatype) *datatype = STRDUP("STRING");
  }
  else if (strequ(type,"pk4real")) {
    method = 4;
    if (ftype) *ftype = STRDUP("DBL");
    if (datatype) *datatype = STRDUP("REAL8");
  }
  else if (strequ(type,"pk5real")) {
    method = 5;
    if (ftype) *ftype = STRDUP("DBL");
    if (datatype) *datatype = STRDUP("REAL8");
  }
  else if (strequ(type,"pk9real")) {
    method = 9;
    if (ftype) *ftype = STRDUP("DBL");
    if (datatype) *datatype = STRDUP("REAL8");
  }
  else if (strequ(type,"pk2int")) {
    method = 2;
    if (ftype) *ftype = STRDUP("INT");
    if (datatype) *datatype = STRDUP("INT4");
  }
  else if (strequ(type,"pk3int")) {
    method = 3;
    if (ftype) *ftype = STRDUP("INT");
    if (datatype) *datatype = STRDUP("INT4");
  }
  else if (strequ(type,"pk4int")) {
    method = 4;
    if (ftype) *ftype = STRDUP("INT");
    if (datatype) *datatype = STRDUP("INT4");
  }
  else if (strequ(type,"pk5int")) {
    method = 5;
    if (ftype) *ftype = STRDUP("INT");
    if (datatype) *datatype = STRDUP("INT4");
  }
  else if (strequ(type,"pk1int")) {
    method = 1;
    if (ftype) *ftype = STRDUP("INT");
    if (datatype) *datatype = STRDUP("INT4");
  }
  else if (strequ(type,"yyyymmdd")) {
    method = 1;
    if (ftype) *ftype = STRDUP("INT");
    if (datatype) *datatype = STRDUP("YYYYMMDD");
  }
  else if (strequ(type,"hhmmss")) {
    method = 1;
    if (ftype) *ftype = STRDUP("INT");
    if (datatype) *datatype = STRDUP("HHMMSS");
  }
  else if (strequ(type,BITFIELD)) {
    /* method = 3; Used to be 9 before 16/10/2000; SS */
    /* method = 9; Back to 9 since pcma_3 has failed ; SS 29/11/2000 */
    method = 1; /* Brand new method since 13/12/2000 */
    /* if (ftype) *ftype = STRDUP("UINT"); -- commented out on 29/05/2002 by SS */
    if (ftype) *ftype = STRDUP("INT");
    if (datatype) *datatype = STRDUP("BITFIELD");
  }
  else if (strequ(type,"linkoffset_t")) {
    method = 1;
    if (ftype) *ftype = STRDUP("INT");
    if (datatype) *datatype = STRDUP("LINKOFFSET");
  }
  else if (strequ(type,"linklen_t")) {
    method = 1;
    if (ftype) *ftype = STRDUP("INT");
    if (datatype) *datatype = STRDUP("LINKLEN");
  }
  else if (strequ(type,"pk9int")) {
    method = 9;
    if (ftype) *ftype = STRDUP("INT");
    if (datatype) *datatype = STRDUP("INT4");
  }
  else if (strequ(type,"pk11real")) {
    method = 11;
    if (ftype) *ftype = STRDUP("DBL");
    if (datatype) *datatype = STRDUP("REAL8");
  }
  else if (strequ(type,"pk12real")) {
    method = 12;
    if (ftype) *ftype = STRDUP("DBL");
    if (datatype) *datatype = STRDUP("REAL8");
  }
  else if (strequ(type,"pk13real")) {
    method = 13;
    if (ftype) *ftype = STRDUP("DBL");
    if (datatype) *datatype = STRDUP("REAL8");
  }
  else if (strequ(type,"pk14real")) {
    method = 14;
    if (ftype) *ftype = STRDUP("DBL");
    if (datatype) *datatype = STRDUP("REAL8");
  }
  else if (strequ(type,"pk15real")) {
    method = 15;
    if (ftype) *ftype = STRDUP("DBL");
    if (datatype) *datatype = STRDUP("REAL8");
  }
  else if (strequ(type,"pk16real")) {
    method = 16;
    if (ftype) *ftype = STRDUP("DBL");
    if (datatype) *datatype = STRDUP("REAL8");
  }
  else if (strequ(type,"pk17real")) {
    method = 17;
    if (ftype) *ftype = STRDUP("DBL");
    if (datatype) *datatype = STRDUP("REAL8");
  }
  else if (strequ(type,"pk18real")) {
    method = 18;
    if (ftype) *ftype = STRDUP("DBL");
    if (datatype) *datatype = STRDUP("REAL8");
  }
  else if (strequ(type,"pk19real")) {
    method = 19;
    if (ftype) *ftype = STRDUP("DBL");
    if (datatype) *datatype = STRDUP("REAL8");
  }
  else if (strequ(type,"pk21real")) {
    method = 21;
    if (ftype) *ftype = STRDUP("DBL");
    if (datatype) *datatype = STRDUP("REAL8");
  }
  else if (strequ(type,"pk22real")) {
    method = 22;
    if (ftype) *ftype = STRDUP("DBL");
    if (datatype) *datatype = STRDUP("REAL8");
  }
  else if (strequ(type,"pk23real")) {
    method = 23;
    if (ftype) *ftype = STRDUP("DBL");
    if (datatype) *datatype = STRDUP("REAL8");
  }
  else if (strequ(type,"pk24real")) {
    method = 24;
    if (ftype) *ftype = STRDUP("DBL");
    if (datatype) *datatype = STRDUP("REAL8");
  }
  else if (strequ(type,"pk25real")) {
    method = 25;
    if (ftype) *ftype = STRDUP("DBL");
    if (datatype) *datatype = STRDUP("REAL8");
  }
  else if (strequ(type,"pk26real")) {
    method = 26;
    if (ftype) *ftype = STRDUP("DBL");
    if (datatype) *datatype = STRDUP("REAL8");
  }
  else if (strequ(type,"pk27real")) {
    method = 27;
    if (ftype) *ftype = STRDUP("DBL");
    if (datatype) *datatype = STRDUP("REAL8");
  }
  else if (strequ(type,"pk28real")) {
    method = 28;
    if (ftype) *ftype = STRDUP("DBL");
    if (datatype) *datatype = STRDUP("REAL8");
  }
  else if (strequ(type,"pk29real")) {
    method = 29;
    if (ftype) *ftype = STRDUP("DBL");
    if (datatype) *datatype = STRDUP("REAL8");
  }
  else {
    method = 0;
    if (ftype) *ftype = STRDUP(type);
    if (datatype) {
      if (strequ(type,"double")) *datatype = STRDUP("REAL8");
      else if (strequ(type,"float")) *datatype = STRDUP("REAL4");
      else if (strequ(type,"int")) *datatype = STRDUP("INT4");
      else if (strequ(type,"uint")) *datatype = STRDUP("UINT4");
      else if (strequ(type,"char")) *datatype = STRDUP("INT1");
      else if (strequ(type,"uchar")) *datatype = STRDUP("UINT1");
      else if (strequ(type,"short")) *datatype = STRDUP("INT2");
      else if (strequ(type,"ushort")) *datatype = STRDUP("UINT2");
      else if (strequ(type,"bufr")) *datatype = STRDUP("BUFR");
      else if (strequ(type,"grib")) *datatype = STRDUP("GRIB");
      else if (strequ(type,"real4")) *datatype = STRDUP("REAL4");
      else if (strequ(type,"real8")) *datatype = STRDUP("REAL8");
      else if (strequ(type,"real")) *datatype = STRDUP("REAL8");
      else if (strequ(type,"integer1")) *datatype = STRDUP("INT1");
      else if (strequ(type,"integer2")) *datatype = STRDUP("INT2");
      else if (strequ(type,"integer4")) *datatype = STRDUP("INT4");
      else if (strequ(type,"integer8")) *datatype = STRDUP("INT8");
      else if (strequ(type,"longlong")) *datatype = STRDUP("INT8");
      else if (strequ(type,"ulonglong")) *datatype = STRDUP("UINT8");
      else *datatype = STRDUP("UNDEF");
    }
  }

  return method;
}


PRIVATE char *
get_typedef(const char *type, const char *name, const char *ptr)
{
  char *s = NULL;
  const char *p = ptr ? ptr : "";

  if (strnequ(type,"bit",3)) {
    char *t = "unsigned";
    int nbits = atoi(type+3);
    ALLOC(s,strlen(t) + strlen(name) + 20);
    sprintf(s,"%s %s : %d",t,name,nbits);
  }
  else {
    ALLOC(s,strlen(type) + strlen(name) + strlen(p) + 2);
    sprintf(s,"%s %s%s",type,p,name);
  }

  return s;
}


PRIVATE char *
get_typename(ODB_Type *ptype)
{
  char *tyname;
  if (ptype->bitstream) {
    tyname = BITFIELD;
  }
  else if (ptype->nsym == 1 && ptype->no_members) {
    tyname = ptype->sym[0]->name;
  }
  else {
    tyname = ptype->type->name;
  }
  return tyname;
}
	      

PRIVATE int
assign_USD_symbols(FILE *cfp, 
		   ODB_Tree *pnode, 
		   const int numtabs, 
		   const int phase,
		   const char *name,
		   const char *viewname)
{
  int rc = 0;
  if (!has_USD_symbols) return rc;

  if (pnode) {
    int what = pnode->what;
    
    switch (what) {
    case ODB_WHERE_SYMBOL:
      {
	Boolean is_ODB_OFFSET = (pnode->argc == 4) ? 1 : 0;
	if (is_ODB_OFFSET) {
	  ODB_Tree *usd_expr = pnode->argv[3];
	  if (usd_expr && usd_expr->what == ODB_USDNAME) {
	    rc += assign_USD_symbols(cfp, usd_expr, numtabs, phase, name, viewname);
	  }
	} /* if (is_ODB_OFFSET) */
      }
      break;

    case ODB_USDNAME:
      {
	ODB_Symbol *psym = pnode->argv[0];
	char *s = psym->name;
	uint flag = psym->flag;
	uint done = DONE_SYM(flag, phase);
	
	if (cfp && (phase >= 1 && phase <= 3) && !done) {
	  if (phase == 1) { /* Declare local USD-variable */
	    TAB(numtabs);
	    ODB_fprintf(cfp,"double lc_USD_%s_%s = 0;\n",s+1, odb_label);
	  }
	  else if (phase == 2) { /* Get the most recent value of the USD-variable */
	    TAB(numtabs);
	    if (name) {
	      ODB_fprintf(cfp,"if (strequ(%s,\"%s\")) {\n",name,s);
	      TAB(numtabs+1);
	    }
	    if (viewname) {
	      ODB_fprintf(cfp,
		      "lc_USD_%s_%s = ODB_getval_var(\"%s\", \"%s\", \"%s\", it);\n",
		      s+1, odb_label, odb_label, s, viewname);
	    }
	    else {
	      ODB_fprintf(cfp,
		      "lc_USD_%s_%s = ODB_getval_var(\"%s\", \"%s\", NULL, it);\n",
		      s+1, odb_label, odb_label, s);
	    }
	    if (name) {
	      TAB(numtabs+1); ODB_fprintf(cfp,"Addr_trigger = 1;\n");
	      TAB(numtabs);   ODB_fprintf(cfp,"}\n");
	    }
	  }
	  else if (phase == 3) { /* Add variable to the known variable list */
	    TAB(numtabs);
	    ODB_fprintf(cfp,"Pool->add_var(\"%s\", \"%s\", \"%s\", it, USD_%s_%s);\n",
		    odb_label, s, viewname ? viewname : "???", s+1, odb_label);
	    add_list(s);
	  }
	  
	  SET_SYM(psym->flag, phase);
	}
	else if (phase == 4) { /* $-symbol found in WHERE */
	  SET_SYM(psym->flag, 4);
	}
	else if (phase == 0) { /* Reset phase flags to zero */
	  RESET_SYM(psym->flag, 1);
	  RESET_SYM(psym->flag, 2);
	  RESET_SYM(psym->flag, 3);
	}
      }
      rc = 1;
      break;
      
    case ODB_FUNC:
      {
	int j, numargs = pnode->argc - 1;
	for (j=1; j<=numargs; j++) 
	  rc += assign_USD_symbols(cfp, pnode->argv[j], numtabs, phase, name, viewname);
      }
      break;

    case ODB_FILE:
      {
	rc += assign_USD_symbols(cfp, pnode->argv[2], numtabs, phase, name, viewname);
      }
      break;
      
    case ODB_LIKE:
    case ODB_GT:
    case ODB_GE:
    case ODB_EQ:
    case ODB_LE:
    case ODB_LT:
    case ODB_NE:
    case ODB_AND:
    case ODB_OR:
    case ODB_ADD:
    case ODB_SUB:
    case ODB_STAR:
    case ODB_DIV:
      rc += assign_USD_symbols(cfp, pnode->argv[0], numtabs, phase, name, viewname);
      rc += assign_USD_symbols(cfp, pnode->argv[1], numtabs, phase, name, viewname);
      break;
      
    case ODB_UNARY_PLUS:
    case ODB_UNARY_MINUS:
    case ODB_NOT:
      rc += assign_USD_symbols(cfp, pnode->argv[0], numtabs, phase, name, viewname);
      break;
      
    default:
      rc = 0;
      break;
    } /* switch (what) */
  } /* if (pnode) */

  return rc;
}


PRIVATE int
tmp_symbols(FILE *cfp, ODB_Tree *pnode, Boolean done[], 
	    int level, int numtabs)
{
  int rc = 0;

  if (pnode) {
    int what = pnode->what;

    switch (what) {
    case ODB_WHERE_SYMBOL:
      {
	char *s = pnode->argv[0];
	char *ptype = NULL;
	char *pvar = NULL;
	char *pmember = NULL;
	char *ptable = NULL;
	int ifrom, isym;
	Boolean is_ODB_OFFSET = (pnode->argc == 4) ? 1 : 0;

	(void) ODB_split(s, &ptype, &pvar, &pmember, &ptable);
	ifrom = atoi(pmember);

	if (ifrom == level) {
	  isym = atoi(pvar);
	  if (!done[isym]) {
	    int idx = -1;
	    int j;
	    int n = ntmpsym;
	    int len = strlen(ptype) + strlen(ptable) + 100;
	    char *s = NULL;
	    char *ps;

	    ALLOC(s,len);
	    if (is_ODB_OFFSET) {
	      ODB_Tree *usd_expr = pnode->argv[3];
	      if (usd_expr && usd_expr->what == ODB_USDNAME) {
		ODB_Symbol *psym = usd_expr->argv[0];
		char *name = psym->name;
		FREE(s);
		len += strlen(name) + strlen(odb_label);
		ALLOC(s,len);
		sprintf(s,"%d = OFFSET_Macro(%s,K%d,lc_USD_%s_%s)",
			isym,ptable,ifrom,name+1,odb_label);
		has_USD_symbols = 1;
	      }
	      else {
		double const_offset = pnode->dval;
		sprintf(s,"%d = OFFSET_Macro(%s,K%d,%.0f)",
			isym,ptable,ifrom,const_offset);
	      }
	    }
	    else {
	      sprintf(s,"%d = %s(K%d)",isym,ptable,ifrom);
	    }
	    ps = strchr(s,'=');

	    if (ps) {
	      for (j=0; j<n; j++) {
		/* Check if already declared */
		char *c = tmpsym[j];
		char *pc = strchr(c,'=');
		if (pc) {
		  if (strequ(ps,pc)) {
		    idx = j;
		    break;
		  }
		}
	      } /* for (j=0; j<n; j++) */
	    }
	    
	    TAB(numtabs);
	    if (idx == -1) {
	      n = ntmpsym;
	      tmpsym[n] = s;
	      ntmpsym++;
	      ODB_fprintf(cfp,"%s tmp%s",ptype,s);
	      ODB_fprintf(cfp,";\n");
	    }
	    else {
	      char *c = STRDUP(tmpsym[idx]);
	      char *p = strchr(c,'=');
	      n = 0;
	      if (p) {
		*p = '\0';
		n = atoi(c);
	      }
	      ODB_fprintf(cfp,"%s tmp%d = tmp%d;\n",ptype,isym,n);
	      FREE(c);
	      FREE(s);
	    }

	    done[isym] = 1;
	  }
	}

	FREE(ptype);
	FREE(pvar);
	FREE(pmember);
	FREE(ptable);
      }
      break;

    case ODB_FUNC:
      {
	int j, numargs = pnode->argc - 1;
	for (j=1; j<=numargs; j++) 
	  rc += tmp_symbols(cfp, pnode->argv[j], done, level, numtabs);
      }
      break;

    case ODB_FILE:
      {
	rc += tmp_symbols(cfp, pnode->argv[2], done, level, numtabs);
      }
      break;

    case ODB_LIKE:
    case ODB_GT:
    case ODB_GE:
    case ODB_EQ:
    case ODB_LE:
    case ODB_LT:
    case ODB_NE:
    case ODB_AND:
    case ODB_OR:
    case ODB_ADD:
    case ODB_SUB:
    case ODB_STAR:
    case ODB_DIV:
      rc += tmp_symbols(cfp, pnode->argv[0], done, level, numtabs);
      rc += tmp_symbols(cfp, pnode->argv[1], done, level, numtabs);
      break;

    case ODB_UNARY_PLUS:
    case ODB_UNARY_MINUS:
    case ODB_NOT:
      rc += tmp_symbols(cfp, pnode->argv[0], done, level, numtabs);
      break;

    default:
      rc = 0;
      break;
    } /* switch (what) */
  }

  return rc;
}


#define CHECK_LENOFS(pvar) { \
int linklen =  8; /* strlen("LINKLEN(") */ \
int linkofs = 11; /* strlen("LINKOFFSET(") */ \
if (strnequ(pvar,"LINKLEN(",linklen)) { \
  char *p = strchr(pvar,')'); \
  if (p) *p = '\0'; \
  p = STRDUP(pvar+linklen); \
  FREE(pvar); \
  ALLOC(pvar,strlen(p)+10); \
  sprintf(pvar,"%s.len",p); \
  FREE(p); \
} \
else if (strnequ(pvar,"LINKOFFSET(",linkofs)) { \
  char *p = strchr(pvar,')'); \
  if (p) *p = '\0'; \
  p = STRDUP(pvar+linkofs); \
  FREE(pvar); \
  ALLOC(pvar,strlen(p)+10); \
  sprintf(pvar,"%s.offset",p); \
  FREE(p); \
} }


PRIVATE void
where_cond(FILE *cfp, const ODB_Tree *pnode)
{
  if (cfp && pnode) {
    int what = pnode->what;

    switch (what) {
    case ODB_FUNC:
      {
	int j, jstart, numargs = pnode->argc - 1;
	ODB_Symbol *psym = pnode->argv[0];
	char *name = psym->name;
	if (strequ(name,"InList")) {
	  where_cond(cfp, pnode->argv[1]);
	  ODB_fprintf(cfp," IN (");
	  jstart = 3;
	}
	else if (strequ(name,"NotInList")) {
	  where_cond(cfp, pnode->argv[1]);
	  ODB_fprintf(cfp," NOT IN (");
	  jstart = 3;
	}
	else {
	  /* The normal case */
	  ODB_fprintf(cfp,"%s(",name);
	  jstart = 1;
	}
	for (j=jstart; j<=numargs; j++) {
	  where_cond(cfp, pnode->argv[j]);
	  ODB_fprintf(cfp,"%s",(j==numargs) ? ")" : ","); 
	}
      }
      break;

    case ODB_FILE:
      {
	ODB_Symbol *psym = pnode->argv[0];
	char *name = psym->name;
	char *filename = dblquotes(pnode->argv[1]);
	if (strequ(name,"InFile")) {
	  where_cond(cfp, pnode->argv[2]);
	  ODB_fprintf(cfp," IN FILE ('%s')",filename);
	}
	else if (strequ(name,"NotInFile")) {
	  where_cond(cfp, pnode->argv[2]);
	  ODB_fprintf(cfp," NOT IN FILE ('%s')",filename);
	}
	FREE(filename);
      }
      break;

    case ODB_LIKE:
    case ODB_AND:
    case ODB_OR:
    case ODB_NE:
    case ODB_EQ:
    case ODB_GT:
    case ODB_GE:
    case ODB_LE:
    case ODB_LT:
    case ODB_ADD:
    case ODB_SUB:
    case ODB_STAR:
    case ODB_DIV:
      LP;
      where_cond(cfp, pnode->argv[0]);
      ODB_fprintf(cfp,"%s ",ODB_keymap(what));
      if (what == ODB_AND || what == ODB_OR) {
	RB(1); LB(3);
      }
      where_cond(cfp, pnode->argv[1]);
      RP;
      break;

    case ODB_UNARY_PLUS:
    case ODB_UNARY_MINUS:
    case ODB_NOT:
      LP;
      ODB_fprintf(cfp,"%s",ODB_keymap(what));
      where_cond(cfp, pnode->argv[0]);
      RP;
      break;

    case ODB_NUMBER:
      {
	double dval = pnode->dval;
	ODB_fprintf(cfp,"%.15g ", dval);
      }
      break;

    case ODB_WHERE_SYMBOL:
      {
	char *tag = pnode->argv[2];
	char *s = strchr(tag,':');
	char *name = s ? STRDUP(s+1) : STRDUP(tag);
	if (s) CHECK_LENOFS(name);
	ODB_fprintf(cfp,"%s ", name);
	FREE(name);
      }
      break;

    case ODB_NAME:
    case ODB_HASHNAME:
    case ODB_USDNAME:
      {
	ODB_Symbol *psym = pnode->argv[0];
	char *name = psym->name;
	ODB_fprintf(cfp,"%s ", name);
      }
      break;

    case ODB_STRING:
    case ODB_WC_STRING:
      {
	ODB_Symbol *psym = pnode->argv[0];
	char *name = psym->dname;
	ODB_fprintf(cfp,"'%s' ", name);
      }
      break;

    default:
      break;
    } /* switch (what) */
  }
}


#define PROCESS_SPLIT(x,append) \
char *pvar=NULL, *pmember=NULL, *ptable=NULL; \
char *a = append?append:", "; \
ODB_split(v->tag[x],NULL,&pvar,&pmember,&ptable); \
if (pmember) {\
  ODB_fprintf(cfp,"%s.%s@%s%s",pvar,pmember,ptable,a); \
} \
else         { \
  CHECK_LENOFS(pvar); \
  ODB_fprintf(cfp,"%s@%s%s",pvar,ptable,a); \
} \
FREE(pvar); FREE(pmember); FREE(ptable);

PRIVATE void
write_sql_old(FILE *cfp, ODB_View *v, int start_bit)
{
  /* May become obsolete (used only if the new version fails) */
  const int step = 2;
  int j;

  if (start_bit) {
    NL(1);
    ODB_fprintf(cfp,"static const char *sql_%s[] = {\n",odb_label);
  }

  {
    ODB_Symbol *psym;
    for (psym = ODB_start_symbol(); psym != NULL; psym = psym->next) {
      if (psym->kind == ODB_USDNAME) {
	uint done = DONE_SYM(psym->flag, 4); /* write only if found in WHERE-statement */
	if (done) {
	  char *s = psym->name;
	  LB(0);
	  if (psym->dname) {
	    ODB_fprintf(cfp,"SET %s = '%s';",s,psym->dname);
	  }
	  else {
	    ODB_fprintf(cfp,"SET %s = %.15g;",s,psym->dval);
	  }
	  RB(1);
	}
      } /* if (psym->kind == ODB_USDNAME) */
    }
  }

  LB(0); RB(1);

  LB(0); ODB_fprintf(cfp,"CREATE VIEW %s AS",v->view->name); RB(1);

  LB(0); 
  ODB_fprintf(cfp,"SELECT%s",v->select_distinct ? " UNIQUE" : "");
  RB(1);

  for (j=0; j<v->nselect; j++) {
    if (j==0 || j%step == 0) LB(2);
    if (v->tag[j]) {
      PROCESS_SPLIT(j,NULL);
    }
    else {
      WRCOMMA(v->select[j]->name);
    }
    if (j==v->nselect-1 || (j+1)%step == 0) RB(1);
  }

  if (v->nuniqueby > 0 && !v->select_distinct) {
    LB(0); ODB_fprintf(cfp,"UNIQUEBY"); RB(1);
    LB(2);
    for (j=0; j<v->nuniqueby; j++) {
      int k = (v->nselect_all + v->nwhere - v->nuniqueby) + j;
      if (v->tag[k]) {
	PROCESS_SPLIT(k,NULL);
      }
      else {
	WRCOMMA(v->uniqueby[j]->name);
      }
    }
    RB(1);
  }

  LB(0); ODB_fprintf(cfp,"FROM"); RB(1);
  LB(2);
  for (j=0; j<v->nfrom; j++) {
    WRCOMMA(v->from[j]->table->name);
  }
  RB(1);

  if (v->cond) {
    ODB_Tree *pcond = v->cond;
    int what = pcond->what;
    LB(0); ODB_fprintf(cfp,"WHERE"); RB(1);
    if (what == ODB_AND) {
      /* Strip off the compiler generated call to the function Unique() */
      ODB_Tree *left = pcond->argv[0];
      ODB_Tree *right = pcond->argv[1];
      if (right->what == ODB_FUNC) {
	ODB_Symbol *psym = right->argv[0];
	char *name = psym->name;
	if (strequ(name,"Unique")) pcond = left;
      }
    }
    LB(3); where_cond(cfp,pcond); RB(1);
  }

  if (v->norderby > 0) {
    LB(0); ODB_fprintf(cfp,"ORDERBY"); RB(1);
    LB(2);
    for (j=0; j<v->norderby; j++) {
      int i = v->mkeys ? ABS(v->mkeys[j]) : 0;
      if (i >= 1 && i <= v->nselect) {
	char *sign = (v->mkeys[j] > 0) ? NULL : " DESC, ";
	i--;
	if (v->tag[i]) {
	  PROCESS_SPLIT(i,sign);
	}
	else {
	  WRCOMMA(v->select[i]->name);
	}
      }
      else {
	WRCOMMA(v->orderby[j]->name);
      }
    }
    RB(1);
  }

  LB(0); ODB_fprintf(cfp,";"); RB(2);
  TAB(1); ODB_fprintf(cfp,"NULL\n};\n");
  NL(1);
}

PRIVATE void
write_sql(FILE *cfp, ODB_View *v, int start_bit) 
{
  /* New version; takes original SQL-file from disk (if possible) */
  extern char *odb_source;

  if (start_bit) {
    NL(1);
    ODB_fprintf(cfp,"static const char *sql_%s[] = {\n",odb_label);
  }

  if (ODB_copyfile(cfp, odb_source, "  \"", "\",", 1) <= 0) {
    write_sql_old(cfp, v, 0);
  }
  else {
    LBDQ(0); ODB_fprintf(cfp,";"); RBDQ(2);
    TAB(1); ODB_fprintf(cfp,"NULL\n};\n");
    NL(1);   
  }
}

PRIVATE void
write_macros(FILE *cfp) 
{ /* Write macros (#defines) */
  ODB_View *pview;
  
  init_list(NULL);
  
  for (pview = ODB_start_view(); pview != NULL; pview = pview->next) {
    int nselect = pview->nselect;
    int nselect_all = pview->nselect_all;
    int nwhere = pview->nwhere;
    int nall = nselect_all + nwhere;
    int j;
    
    for (j=0; j<nselect; j++) {
      char *p;

      ALLOC(p, strlen(pview->def_get[j]) + strlen(pview->alias_get[j]) + 80);
      sprintf(p, "#define %s(d,i) %s\n", pview->def_get[j], pview->alias_get[j]);
      if (!in_list(p)) {
	add_list(p);
	ODB_fprintf(cfp,"%s", p);
      }
      FREE(p);

      if (!pview->readonly[j]) {
	ALLOC(p, strlen(pview->def_put[j]) + strlen(pview->alias_put[j]) + 80);
	sprintf(p, "#define %s(i,d) %s\n", pview->def_put[j], pview->alias_put[j]);
	if (!in_list(p)) {
	  add_list(p);
	  ODB_fprintf(cfp,"%s", p);
	}
	FREE(p);
      }
    }
    
    for (j=nselect_all; j<nall; j++) {
      char *p;

      if (IS_HASH(pview->where[j-(nselect_all)]->name)) continue;
      
      ALLOC(p, strlen(pview->def_put[j]) + strlen(pview->alias_put[j]) + 20);
      sprintf(p, "#define %s(i) %s\n", pview->def_put[j], pview->alias_put[j]);
      if (!in_list(p)) {
	add_list(p);
	ODB_fprintf(cfp,"%s", p);
      }
      FREE(p);
    }
    
  }
  
  destroy_list();
}


PRIVATE void
write_hollerith(FILE *cfp)
{
  /* Hollerith symbols (if any) */
  extern int ODB_hollerith_strings;
  int nhs = ODB_hollerith_strings;

  if (nhs > 0) {
    ODB_Symbol *psym;
    int j;
    
    ODB_fprintf(cfp, "PRIVATE    double S2Dd[%d];\n",nhs);
    NL(1);
    
    j = 0;
    ODB_fprintf(cfp, "PRIVATE  S2D_Type S2Dt[%d] = {\n",nhs);
    for (psym = ODB_start_symbol(); psym != NULL; psym = psym->next) {
      if (psym->kind == ODB_STRING ||
	  psym->kind == ODB_WC_STRING) {
	union {
	  double dval;
	  uint ival[2];
	  char str[sizeof(double)+1];
	} u;
	u.dval = psym->dval;
	u.str[sizeof(double)] = '\0';
	TAB(1); ODB_fprintf(cfp, 
			"{ %20uU, %20uU } /* \"%s\" */%s", 
			u.ival[0], u.ival[1],
			u.str,
			(j < nhs - 1) ? ",\n" : "\n");
	j++;
      } /* if (psym->kind == ODB_STRING || psym->kind == ODB_WC_STRING) */
    }
    ODB_fprintf(cfp, "};\n");
    NL(1);
  } /* if (nhs > 0) */

  ODB_fprintf(cfp, "PRIVATE void\nS2D_init() { ");
  if (nhs > 0) {
    ODB_fprintf(cfp, "\n");
    TAB(1); ODB_fprintf(cfp, "int j, nhs = %d;\n",nhs);
    TAB(1); ODB_fprintf(cfp, "for (j=0; j<nhs; j++) {\n");
    TAB(2); ODB_fprintf(cfp, "S2D_Union S2Du;\n");
    TAB(2); ODB_fprintf(cfp, "S2Du.ival[0] = S2Dt[j].ival[0];\n");
    TAB(2); ODB_fprintf(cfp, "S2Du.ival[1] = S2Dt[j].ival[1];\n");
    TAB(2); ODB_fprintf(cfp, "S2Dd[j] = S2Du.dval;\n");
    TAB(1); ODB_fprintf(cfp, "}\n");
  } /* if (nhs > 0) */
  ODB_fprintf(cfp, "}\n");
  
  if (nhs > 0) {
    ODB_Symbol *psym;
    int j = 0;
    NL(1);
    for (psym = ODB_start_symbol(); psym != NULL; psym = psym->next) {
      if (psym->kind == ODB_STRING ||
	  psym->kind == ODB_WC_STRING) {
	ODB_fprintf(cfp, "#define %s S2Dd[%d]\n",psym->name,j);
	j++;
      } /* if (psym->kind == ODB_STRING || psym->kind == ODB_WC_STRING) */
    }
    NL(1);
  } /* if (nhs > 0) */
}


void
write_setsymbols(FILE *cfp, const char *prefix, Boolean is_a_view)
{
  /* Set-symbols */
  ODB_Symbol *psym;

  for (psym = ODB_start_symbol(); psym != NULL; psym = psym->next) {
    if (psym->kind == ODB_USDNAME) {
      uint do_write = is_a_view ?
	DONE_SYM(psym->flag, 4) : /* write only if found in WHERE-statement */
	  1;                      /* Otherwise write always */
      if (do_write) {
	char *s = psym->name;
	char *tmp, *theprefix;
	ALLOC(tmp, strlen(s+1) + 5);
	sprintf(tmp, "USD_%s", s+1);
	
	has_USD_symbols = 1;
	
	if (is_a_view && psym->only_view) {
	  theprefix = STRDUP("PRIVATE");
	}
	else {
	  theprefix = STRDUP(prefix);
	}
	
	if (strequ(theprefix, "extern")) {
	  ODB_fprintf(cfp,"%s double %s_%s; /* %s */\n",
		  theprefix, tmp, odb_label, s);
	}
	else {
	  ODB_fprintf(cfp,"%s double %s_%s = %.20g; /* %s */\n",
		  theprefix, tmp, odb_label, psym->dval, s);
	}

	FREE(theprefix);
	FREE(tmp);
      } /* if (do_write) */
    }
  }
  if (has_USD_symbols) NL(1);
}

PUBLIC void 
dump_c(FILE *cfp, int lineno, ODB_Tree *pnode)
{
  extern int ODB_lineno;

  ODB_lineno = lineno;

  if (pnode) {
    int what = pnode->what;

    switch (what) {

    case ODB_LIKE:
    case ODB_EQ:
    case ODB_NE:
      {
	ODB_Tree *left  = pnode->argv[0];
	ODB_Tree *right = pnode->argv[1];

	if ((left  && (left->what == ODB_STRING ||
		       left->what == ODB_WC_STRING)) ||
	    (right && (right->what == ODB_STRING ||
		       right->what == ODB_WC_STRING))) {
	  if (what == ODB_NE) ODB_fprintf(cfp,"!");
	  if (what == ODB_EQ || what == ODB_NE) ODB_fprintf(cfp,"Func_strequal(");
	  if (what == ODB_LIKE) ODB_fprintf(cfp,"Func_WildCard(");
	  dump_c(cfp,lineno,left);
	  ODB_fprintf(cfp,", ");
	  dump_c(cfp,lineno,right);
	  ODB_fprintf(cfp,")");
	  break;
	}
	/* else : let fall through to the next block and use "=="'s */
      }

    case ODB_GT:
    case ODB_GE:
    case ODB_LE:
    case ODB_LT:
    case ODB_AND:
    case ODB_OR:
    case ODB_ADD:
    case ODB_SUB:
    case ODB_STAR:
    case ODB_DIV:
      ODB_fprintf(cfp,"(");
      dump_c(cfp,lineno,pnode->argv[0]);
      ODB_fprintf(cfp," %s ",ODB_keymap(what));
      if (what == ODB_AND || what == ODB_OR) { NL(1); TAB(6); }
      dump_c(cfp,lineno,pnode->argv[1]);
      ODB_fprintf(cfp,")");
      break;

    case ODB_UNARY_PLUS:
    case ODB_UNARY_MINUS:
    case ODB_NOT:
      ODB_fprintf(cfp,"(");
      ODB_fprintf(cfp,"%s",ODB_keymap(what));
      dump_c(cfp,lineno,pnode->argv[0]);
      ODB_fprintf(cfp,")");
      break;

    case ODB_NUMBER:
      ODB_fprintf(cfp,"((double)%.15g)",pnode->dval);
      break;

    case ODB_STRING:
    case ODB_WC_STRING:
    case ODB_NAME:
      {
	ODB_Symbol *psym = pnode->argv[0];
	ODB_fprintf(cfp,"%s",psym->name);
      }
      break;

    case ODB_HASHNAME:
      {
	ODB_Symbol *psym = pnode->argv[0];
	ODB_fprintf(cfp,"%s_ROW",psym->name+1);
      }
      break;

    case ODB_FUNC:
      {
	ODB_Symbol *pfunc = pnode->argv[0];
	int j, numargs = pnode->argc - 1;
	ODB_fprintf(cfp,"Func_%s(",pfunc->name);
	for (j=1; j<=numargs; j++) {
	  ODB_Tree *arg = pnode->argv[j];
	  dump_c(cfp,lineno,arg);
	  if (j<numargs) ODB_fprintf(cfp,", ");
	}
	ODB_fprintf(cfp,")");
      }
      break;

    case ODB_FILE:
      {
	ODB_Symbol *pfunc = pnode->argv[0];
	char *filename = dblquotes(pnode->argv[1]);
	ODB_Tree *arg = pnode->argv[2];
	ODB_fprintf(cfp,"Func_%s(\"%s\",",pfunc->name,filename);
	dump_c(cfp,lineno,arg);
	ODB_fprintf(cfp,")");
	FREE(filename);
      }
      break;

    case ODB_USDNAME:
      {
	ODB_Symbol *psym = pnode->argv[0];
	char *s = psym->name;
	ODB_fprintf(cfp,"lc_USD_%s_%s",s+1, odb_label);
	has_USD_symbols = 1;
      }
      break;

    case ODB_WHERE_SYMBOL:
      {
	char *s = pnode->argv[0];
	char *pvar = NULL;
	int isym;

	(void) ODB_split(s, NULL, &pvar, NULL, NULL);
	isym = atoi(pvar);

	ODB_fprintf(cfp,"tmp%d",isym);

	FREE(pvar);
      }
      break;

    case ODB_SET:
      break;

    case ODB_TYPE:
      {
	ODB_Type *ptype = pnode->argv[0];

	if (ptype) {
	  /* typedef for TYPE */
	  int nsym = ptype->nsym;
	  Boolean processed = ptype->processed;

	  if (nsym > 0 && !processed) {
	    char *name = ptype->type->name;

	    ODB_fprintf(cfp,"/* *************** TYPE \"%s\" *************** */\n",name);
	    if (nsym == 1 && ptype->no_members) {
	      int i = 0;
	      ODB_fprintf(cfp,
		      "\n/* typedef %s %s; */\n",
		      ptype->sym[i]->name, ptype->member[i]->name);
	      ODB_fprintf(cfp,
		      "#define %s %s\n",
		      ptype->member[i]->name, ptype->sym[i]->name);
	    }
	    else {
	      int i;
	      ODB_fprintf(cfp,"\n/* typedef struct {\n");
	      for (i=0; i<nsym; i++) {
		char *s = 
		  get_typedef(ptype->sym[i]->name, 
			      ptype->member[i]->name, NULL);
		TAB(1); ODB_fprintf(cfp,"%s;\n",s);
		FREE(s);
	      }
	      ODB_fprintf(cfp,"} %s; */\n",name);
	    }
	    NL(1);

	    ptype->processed = 1;
	    ODB_fprintf(cfp,"/* *************** End of TYPE \"%s\" *************** */\n",name);
	  }
	}
      }
      break;

    case ODB_TABLE:
      {
	ODB_Table *ptable = pnode->argv[0];

	ODB_pushFILE(fptable);

	if (ptable) {
	  char *typetag = NULL;
	  char *nametag = NULL;
	  char *exttypetag = NULL;
	  char *extnametag = NULL;
	  int typetag_len = 0;
	  int nametag_len = 0;
	  int exttypetag_len = 0;
	  int extnametag_len = 0;
	  int nsym = ptable->nsym;
	  int nmem = 0;

	  if (nsym > 0) {
	    int i, j;
	    int ntypes_table = ntypes;
	    Boolean typemask[NTYPES];
	    int numintcols = 0;
	    int numconfreal4 = 0;
	    char *name = ptable->table->name;

	    typemask[0] = 1;

	    if (verbose) 
	      fprintf(stderr,"genc: Processing TABLE='%s' ...\n",name);

	    if (fptable != fpdevnull) {
	      char *p, *dofunc;
	      int len;
	      
	      len = strlen(odb_label) + strlen(name) + 4;
	      ALLOC(dofunc, len);
	      sprintf(dofunc,"%s_T_%s", odb_label, name);

	      len = strlen(dofunc) + 3;
	      ALLOC(p, len);
	      sprintf(p, "%s.c", dofunc);

	      fptable = FOPEN(p, "w");
	      FREE(p);

	      ALLOC(flist, 1);
	      flist->filename = STRDUP(dofunc);
	      flist->create_so = 0;
	      flist->next = NULL;
	      if (!flist_start) {
		flist_start = flist;
	      }
	      else {
		flist_last->next = flist;
	      }
	      flist_last = flist;

	      FREE(dofunc);
	    }

	    cfp = fptable;

	    ODB_fprintf(cfp,"#undef ODB_MAINCODE\n");
	    ODB_fprintf(cfp,"#undef IS_a_VIEW\n");
	    ODB_fprintf(cfp,"#define IS_a_TABLE_%s 1\n",name);
	    /* set_optlevel(cfp, 2); */
	    set_optlevel(cfp, 0);
	    ODB_fprintf(cfp,"#include \"%s.h\"\n",odb_label);
	    NL(1);

	    ODB_pushFILE(cfp);
	    cfp = fphdr;

	    /* typedef for TABLE */

	    ODB_fprintf(cfp,"#if defined(IS_a_TABLE_%s) || defined(ODB_MAINCODE) || defined(IS_a_VIEW)\n",name);
	    NL(1);
	    ODB_fprintf(cfp,
			"/* *************** TABLE \"%s\" : "
			"appearance order#%d, hierarchy rank# %d, weight = %.6f *************** */\n",
			name, ptable->tableno, ptable->rank, ptable->wt);
	    ODB_fprintf(cfp,"\ntypedef struct {\n");
	    TAB(1); ODB_fprintf(cfp,"int Handle;\n");
	    TAB(1); ODB_fprintf(cfp,"int PoolNo;\n");
	    TAB(1); ODB_fprintf(cfp,"ODB_Funcs *Funcs;\n");
	    TAB(1); ODB_fprintf(cfp,"boolean Is_loaded;\n");
	    TAB(1); ODB_fprintf(cfp,"boolean Is_new;\n");
	    TAB(1); ODB_fprintf(cfp,"boolean Swapped_out;\n");
	    TAB(1); ODB_fprintf(cfp,"boolean Byteswap;\n");
	    TAB(1); ODB_fprintf(cfp,"int IO_method;\n");
	    TAB(1); ODB_fprintf(cfp,"int Created[2];\n");
	    TAB(1); ODB_fprintf(cfp,"int LastUpdated[2];\n");
	    TAB(1); ODB_fprintf(cfp,"int Ncols;\n");
	    TAB(1); ODB_fprintf(cfp,"int Nrows;\n");
	    TAB(1); ODB_fprintf(cfp,"int Nalloc;\n");
	    TAB(1); ODB_fprintf(cfp,"int Numreqs;\n");

	    for (i=0; i<nsym; i++) {
	      ODB_Type *ptype = ptable->type[i];
	      char *tyname = get_typename(ptype);
	      char *symname = ptable->sym[i]->name;
	      char *s = get_typedef(tyname, symname, NULL);

	      if (ptype->bitstream) {
		char *p = strchr(s,' ');
		if (p) *p = ',';
		TAB(1);
		ODB_fprintf(cfp,
			"DeclareDS(%s); /* Alias bit stream -typedef \"%s\" */\n",
			s,tyname);
	      }
	      else {
		char *p = strchr(s,' ');
		if (p) *p = ',';
		TAB(1);
		ODB_fprintf(cfp, "DeclareDS(%s);\n", s);
	      }

	      FREE(s);

	      if (strstr(tyname,"int") ||
		  strstr(tyname,"short") ||
		  strstr(tyname,"char") ||
		  strstr(tyname,"bufr") ||
		  strstr(tyname,"grib") ||
		  strequ(tyname,"linkoffset_t") ||
		  strequ(tyname,"linklen_t") ||
		  strequ(tyname,BITFIELD) ||
		  strequ(tyname,"yyyymmdd") ||
		  strequ(tyname,"hhmmss")) {
		numintcols++; /* Increment no. of INTEGER-like columns found */
	      }

	      if (strstr(tyname,"string")) {
		numconfreal4++;
	      }
	    }

	    ODB_fprintf(cfp,"} TABLE_%s;\n",name);
	    NL(1);
	    ODB_fprintf(cfp,
		    "#endif /* defined(IS_a_TABLE_%s) || defined(ODB_MAINCODE)  || defined(IS_a_VIEW) */\n",
		    name);
	    NL(1);

	    /* Tags for TABLE */

	    nametag = STRDUP("/");
	    nametag_len = 2;
	    typetag = STRDUP("/");
	    typetag_len = 2;
	    extnametag = STRDUP("/");
	    extnametag_len = 2;
	    exttypetag = STRDUP("/");
	    exttypetag_len = 2;

	    ODB_fprintf(cfp,"#if !defined(ODB_MAINCODE) && defined(IS_a_TABLE_%s)\n",name);
	    ODB_fprintf(cfp,"extern const ODB_Tags *%s_Set_T_%s_TAG(int *ntag_out, int *nmem_out);\n",odb_label,name);
	    ODB_fprintf(cfp,"extern const ODB_PrepTags *%s_Set_T_%s_PREPTAG(int *npreptag_out);\n",odb_label,name);
	    ODB_fprintf(cfp,"#elif defined(ODB_MAINCODE)\n");
	    ODB_fprintf(cfp,"PRIVATE const ODB_Tags *%s_T_%s_TAG = NULL;\n",odb_label,name);
	    ODB_fprintf(cfp,"PRIVATE const ODB_PrepTags *%s_T_%s_PREPTAG = NULL;\n",odb_label,name);
	    ODB_fprintf(cfp,"PRIVATE int %s_nT_%s_TAG = 0;\n",odb_label,name);
	    ODB_fprintf(cfp,"PRIVATE int %s_nT_%s_PREPTAG = 0;\n",odb_label,name);
	    ODB_fprintf(cfp,"PRIVATE int %s_nT_%s_MEM = 0;\n",odb_label,name);

	    ODB_fprintf(cfp,"PUBLIC const ODB_Tags *\n%s_Set_T_%s_TAG(int *ntag_out, int *nmem_out)\n",odb_label,name);
	    ODB_fprintf(cfp,"{\n");

	    nmem = 0;
	    if (nsym > 0) {
	      TAB(1); ODB_fprintf(cfp,"if (!%s_T_%s_TAG) {\n", odb_label,name);
	      TAB(2); ODB_fprintf(cfp,"int ntag = %d;\n", nsym);
	      TAB(2); ODB_fprintf(cfp,"ODB_Tags *T = NULL;\n");
	      TAB(2); ODB_fprintf(cfp,"ALLOC(T, ntag);\n");

	      for (i=0; i<nsym; i++) {
		ODB_Type *ptype = ptable->type[i];
		char *tyname = get_typename(ptype);
		char *symname = ptable->sym[i]->name;
		int ksym = ptype->nsym;
		ODB_Symbol **member = ptype->member;

		TAB(2);
		ODB_fprintf(cfp,
			"{ static char s[] = \"%s:%s@%s\"; T[%d].name = s; }\n",
			tyname,symname,name,i);

		nametag_len += strlen(symname) + 1 + strlen(name) + 1;
		REALLOC(nametag, nametag_len);
		strcat(nametag,symname);
		strcat(nametag,"@");
		strcat(nametag,name);
		strcat(nametag,"/");

		typetag_len += strlen(tyname) + 1;
		REALLOC(typetag, typetag_len);
		strcat(typetag,tyname);
		strcat(typetag,"/");

		TAB(2);
		ODB_fprintf(cfp,
			"T[%d].nmem = %d;\n",
			i,(ksym <= 1) ? 0 : ksym);

		TAB(2);
		if (ksym <= 1) {
		  ODB_fprintf(cfp,
			  "T[%d].memb = NULL;\n",i);
		}
		else {
		  int ii;
		  ODB_fprintf(cfp,
			  "ALLOC(T[%d].memb, %d);\n",i,ksym);
		  nmem += ksym;
		  for (ii=0; ii<ksym; ii++) {
		    char *member_name = member[ii]->name;
		    int nbits = ptype->len[ii];
		    char cbits[3];
		    TAB(3);
		    ODB_fprintf(cfp,
			    "{ static char s[] = \"%s %d\"; T[%d].memb[%d] = s; }\n",
			    member_name, nbits, i, ii);

		    extnametag_len += strlen(symname) + 1 + strlen(member_name) + 1 + strlen(name) + 1;
		    REALLOC(extnametag, extnametag_len);
		    strcat(extnametag,symname);
		    strcat(extnametag,".");
		    strcat(extnametag,member_name);
		    strcat(extnametag,"@");
		    strcat(extnametag,name);
		    strcat(extnametag,"/");

		    exttypetag_len += strlen("bit") + 2 + 1; /* The "2" since MAXBITS is always < 100 */
		    REALLOC(exttypetag, exttypetag_len);
		    strcat(exttypetag,"bit");
#ifdef VPP5000
		    sprintf(cbits,"%d",nbits);
#else
		    snprintf(cbits,sizeof(cbits),"%d",nbits);
#endif
		    strcat(exttypetag,cbits);
		    strcat(exttypetag,"/");
		  } /* for (ii=0; ii<ksym; ii++) */
		}
	      } /* for (i=0; i<nsym; i++) */
	      TAB(2); ODB_fprintf(cfp,"%s_T_%s_TAG = T;\n",odb_label,name);
	      TAB(2); ODB_fprintf(cfp,"%s_nT_%s_TAG = ntag;\n",odb_label,name);
	      TAB(2); ODB_fprintf(cfp,"%s_nT_%s_MEM = %d;\n",odb_label,name,nmem);
	    } /* if (nsym > 0) */
	
	    TAB(1); ODB_fprintf(cfp,"}\n");
	    TAB(1); ODB_fprintf(cfp,"if (ntag_out) *ntag_out = %s_nT_%s_TAG;\n",odb_label,name);
	    TAB(1); ODB_fprintf(cfp,"if (nmem_out) *nmem_out = %s_nT_%s_MEM;\n",odb_label,name);
	    TAB(1); ODB_fprintf(cfp,"return %s_T_%s_TAG;\n",odb_label,name);
	    ODB_fprintf(cfp,"}\n");

	    if (nmem > 0) {
	      char *p = NULL;
	      extnametag_len += nametag_len - 1;
	      p = STRDUP(extnametag+1); /* All, but the first "/" */
	      FREE(extnametag);
	      ALLOC(extnametag,extnametag_len);
	      strcpy(extnametag,nametag);
	      strcat(extnametag,p);
	      FREE(p);
	      exttypetag_len += typetag_len - 1;
	      p = STRDUP(exttypetag+1); /* All, but the first "/" */
	      FREE(exttypetag);
	      ALLOC(exttypetag,exttypetag_len);
	      strcpy(exttypetag,typetag);
	      strcat(exttypetag,p);
	      FREE(p);
	    }

	    ODB_fprintf(cfp,"PUBLIC const ODB_PrepTags *\n%s_Set_T_%s_PREPTAG(int *npreptag_out)\n",odb_label,name);
	    ODB_fprintf(cfp,"{\n");
	    TAB(1); ODB_fprintf(cfp,"if (!%s_T_%s_PREPTAG) {\n", odb_label,name);
	    TAB(2); ODB_fprintf(cfp,"int npreptag = %d;\n", (nmem > 0) ? 4 : 2);
	    TAB(2); ODB_fprintf(cfp,"ODB_PrepTags *T = NULL;\n");
	    TAB(2); ODB_fprintf(cfp,"ALLOC(T, npreptag);\n");
	    if (nmem > 0) {
	      TAB(2); ODB_fprintf(cfp,"T[0].tagtype = preptag_name;\n");
	      TAB(2); ODB_fprintf(cfp,"T[0].longname_len = %d;\n",strlen(nametag));
	      TAB(2); ODB_fprintf(cfp,"{ static char s[] = \"%s\"; T[0].longname = s; }\n",nametag);
	      TAB(2); ODB_fprintf(cfp,"T[1].tagtype = preptag_type;\n");
	      TAB(2); ODB_fprintf(cfp,"T[1].longname_len = %d;\n",strlen(typetag));
	      TAB(2); ODB_fprintf(cfp,"{ static char s[] = \"%s\"; T[1].longname = s; }\n",typetag);
	      TAB(2); ODB_fprintf(cfp,"T[2].tagtype = preptag_extname;\n");
	      TAB(2); ODB_fprintf(cfp,"T[2].longname_len = %d;\n",strlen(extnametag));
	      TAB(2); ODB_fprintf(cfp,"{ static char s[] = \"%s\"; T[2].longname = s; }\n",extnametag);
	      TAB(2); ODB_fprintf(cfp,"T[3].tagtype = preptag_exttype;\n");
	      TAB(2); ODB_fprintf(cfp,"T[3].longname_len = %d;\n",strlen(exttypetag));
	      TAB(2); ODB_fprintf(cfp,"{ static char s[] = \"%s\"; T[3].longname = s; }\n",exttypetag);
	    }
	    else {
	      TAB(2); ODB_fprintf(cfp,"T[0].tagtype = (preptag_name | preptag_extname);\n");
	      TAB(2); ODB_fprintf(cfp,"T[0].longname_len = %d;\n",strlen(nametag));
	      TAB(2); ODB_fprintf(cfp,"{ static char s[] = \"%s\"; T[0].longname = s; }\n",nametag);
	      TAB(2); ODB_fprintf(cfp,"T[1].tagtype = (preptag_type | preptag_exttype);\n");
	      TAB(2); ODB_fprintf(cfp,"T[1].longname_len = %d;\n",strlen(typetag));
	      TAB(2); ODB_fprintf(cfp,"{ static char s[] = \"%s\"; T[1].longname = s; }\n",typetag);
	    }
	    TAB(2); ODB_fprintf(cfp,"%s_T_%s_PREPTAG = T;\n",odb_label,name);
	    TAB(2); ODB_fprintf(cfp,"%s_nT_%s_PREPTAG = npreptag;\n",odb_label,name);
	    TAB(1); ODB_fprintf(cfp,"}\n");
	    TAB(1); ODB_fprintf(cfp,"if (npreptag_out) *npreptag_out = %s_nT_%s_PREPTAG;\n",odb_label,name);
	    TAB(1); ODB_fprintf(cfp,"return %s_T_%s_PREPTAG;\n",odb_label,name);
	    ODB_fprintf(cfp,"}\n");

	    ODB_fprintf(cfp,"#endif\n");
	    NL(1);
	    
	    FREE(nametag);
	    FREE(typetag);
	    FREE(extnametag);
	    FREE(exttypetag);

	    ODB_fprintf(cfp,"#ifdef ODB_MAINCODE\n");
	    NL(1);

	    cfp = ODB_popFILE();

	    write_setsymbols(cfp, "extern", 0);
	    NL(1);

	    /* CANCEL function for TABLE : removed */
	
	    /* 
	    ODB_fprintf(fphdr,"extern void %s_Ccl_T_%s(void *T);\n",odb_label,name);
	    ODB_fprintf(cfp,"PUBLIC void\n%s_Ccl_T_%s(void *T)\n{ }\n",odb_label,name);
	    NL(1);
	    */


	    /* PACK function for TABLE */
	    
	    ODB_fprintf(fphdr,"extern int %s_Pack_T_%s(void *T);\n",odb_label,name);
	    ODB_fprintf(cfp,"PUBLIC int\n%s_Pack_T_%s(void *T)\n{\n",odb_label,name);
	    TAB(1); ODB_fprintf(cfp,"TABLE_%s *P = T;\n",name);
	    TAB(1); ODB_fprintf(cfp,"Packed_DS *PDS;\n");
	    TAB(1); ODB_fprintf(cfp,"int Nbytes = 0;\n");
	    TAB(1); ODB_fprintf(cfp,"if (P->Is_loaded) {\n");
	    for (i=0; i<nsym; i++) {
	      ODB_Type *ptype = ptable->type[i];
	      char *tyname = get_typename(ptype);
	      char *symname = ptable->sym[i]->name;
	      TAB(2); 
	      ODB_fprintf(cfp,"PDS = PackDS(P, %s, %s, %s); ",odb_label,tyname,symname);
	      ODB_fprintf(cfp,"CHECK_PDS_ERROR(%d);\n",i+1);
	    }
	    TAB(1); ODB_fprintf(cfp,"}\n");
	    TAB(1); ODB_fprintf(cfp,"return Nbytes;\n");
	    ODB_fprintf(cfp,"}\n");
	    NL(1);

	    /* UNPACK function for TABLE */
	    
	    ODB_fprintf(fphdr,"extern int %s_Unpack_T_%s(void *T);\n",odb_label,name);
	    ODB_fprintf(cfp,"PUBLIC int\n%s_Unpack_T_%s(void *T)\n{\n",odb_label,name);
	    TAB(1); ODB_fprintf(cfp,"TABLE_%s *P = T;\n",name);
	    TAB(1); ODB_fprintf(cfp,"int Nbytes = 0;\n");
	    TAB(1); ODB_fprintf(cfp,"if (P->Is_loaded) {\n");
	    for (i=0; i<nsym; i++) {
	      ODB_Type *ptype = ptable->type[i];
	      char *tyname = get_typename(ptype);
	      char *symname = ptable->sym[i]->name;
	      TAB(2); ODB_fprintf(cfp,"UseDS(P, %s, %s, %s); Nbytes += BYTESIZE(P->%s.d);\n",
			      odb_label,tyname,symname,symname);
	    }
	    TAB(1); ODB_fprintf(cfp,"}\n");
	    TAB(1); ODB_fprintf(cfp,"return Nbytes;\n");
	    ODB_fprintf(cfp,"}\n");
	    NL(1);

	    /* SELECT function for TABLE */
	    
	    ODB_fprintf(fphdr,"extern int %s_Sel_T_%s(void *T, ODB_PE_Info *PEinfo, int phase, void *feedback);\n",
		    odb_label,name);
	    ODB_fprintf(cfp,"PUBLIC int\n%s_Sel_T_%s(void *T, ODB_PE_Info *PEinfo, int phase, void *feedback)\n{\n",
		    odb_label,name);
	    TAB(1); ODB_fprintf(cfp,"TABLE_%s *P = T;\n",name);
	    TAB(1); ODB_fprintf(cfp,"if (!P->Is_loaded) { /* Delayed load of existing data */\n");
	    TAB(2); ODB_fprintf(cfp,"int Nbytes = 0;\n");
	    TAB(2); ODB_fprintf(cfp,"Call_TABLE_Load(%s, P->Funcs->data, P->Funcs->load, P->Funcs->is_considered);\n",name);
	    TAB(1); ODB_fprintf(cfp,"}\n");
	    TAB(1); ODB_fprintf(cfp,"return P->Nrows;\n");
	    ODB_fprintf(cfp,"}\n");
	    NL(1);

	    for (j=0; j<ntypes_table; j++) {
	      char *pKey = Key[j];
	      char *pExtType = ExtType[j];
	      
	      if (!typemask[j]) continue;

	      /* GET function for TABLE */

	      init_list(NULL);
	      
	      for (i=0; i<nsym; i++) {
		char *p;
		ODB_Type *ptype = ptable->type[i];
		char *type = get_typename(ptype);
		
		ALLOC(p, strlen(type) + 3);
		sprintf(p, "/%s/", type);
		
		if (!in_list(p)) {
		  add_list(p);
		  vector_loop(cfp, 0);
		  ODB_fprintf(cfp,"DefineCopyGet_TABLE(%s, %s, %s, %s)\n", 
			  pKey, pExtType, name, type);
		}
		
		FREE(p);
	      } /* for (i=0; i<nsym; i++) */
	      NL(1);
	      
	      ODB_fprintf(fphdr,"PreGetTable(%s, %s, %s, %s)\n", odb_label, pKey, pExtType, name);
	      ODB_fprintf(cfp,"PreGetTable(%s, %s, %s, %s)\n", odb_label, pKey, pExtType, name);
	      
	      for (i=0; i<nsym; i++) {
		char *s = ptable->sym[i]->name;
		ODB_Type *ptype = ptable->type[i];
		char *type = get_typename(ptype);
		
		TAB(1);
		ODB_fprintf(cfp,
			"Call_CopyGet_TABLE(%s, %s, %d, %s, %s, D, %s, Count);\n",
			odb_label, pKey, i+1, name, type, s);
	      }
	      ODB_fprintf(cfp,"PostGetTable(%s, %s, %s)\n", pKey, pExtType, name);
	      
	      NL(1);
	      
	      /* PUT function for TABLE */
	      
	      init_list(NULL);
	      
	      for (i=0; i<nsym; i++) {
		char *p;
		/* char *s = ptable->sym[i]->name; */
		ODB_Type *ptype = ptable->type[i];
		char *type = get_typename(ptype);
		
		ALLOC(p, strlen(type) + 3);
		sprintf(p, "/%s/", type);
		
		if (!in_list(p)) {
		  add_list(p);
		  vector_loop(cfp, 0);
		  ODB_fprintf(cfp,"DefineCopyPut_TABLE(%s, %s, %s, %s)\n",
			    pKey, pExtType, name, type);
		}
		
		FREE(p);
	      }
	      NL(1);

	      ODB_fprintf(fphdr,"PrePutTable(%s, %s, %s, %s)\n", odb_label, pKey, pExtType, name);
	      ODB_fprintf(cfp,"PrePutTable(%s, %s, %s, %s)\n", odb_label, pKey, pExtType, name);
	      
	      for (i=0; i<nsym; i++) {
		char *s = ptable->sym[i]->name;
		ODB_Type *ptype = ptable->type[i];
		char *type = get_typename(ptype);
		
		TAB(1);
		ODB_fprintf(cfp,
			"Call_CopyPut_TABLE(%s, %s, %d, %s, %s, %s, D, Count);\n",
			odb_label, pKey, i+1, name, type, s);
	      }
	      ODB_fprintf(cfp,"PostPutTable(%s, %s, %s)\n", pKey, pExtType, name);

	      NL(1);
	    }/* for (j=0; j<ntypes_table; j++) */
	    
	    /* Load function for TABLE */

	    ODB_fprintf(fphdr,"PreLoadTable(%s, %s);\n",odb_label,name);
	    ODB_fprintf(cfp,"PreLoadTable(%s, %s);\n",odb_label,name);

	    for (i=0; i<nsym; i++) {
	      char *s = ptable->sym[i]->name;
	      ODB_Type *ptype = ptable->type[i];
	      char *type = get_typename(ptype);
	      char *datatype = NULL;
	      (void)get_PKmethod(type,NULL,&datatype);
	      TAB(1); 
	      ODB_fprintf(cfp,
		      "Call_Read_DS(%s, fp_idx, filename, Nbytes, %s, DATATYPE_%s, %s);\n",
		      odb_label, type, datatype, s);
	      FREE(datatype);
	    }
	    ODB_fprintf(cfp,"PostLoadTable(%s)\n",name);
	    NL(1);

	    /* Store function for TABLE */

	    ODB_fprintf(fphdr,"PreStoreTable(%s, %s);\n",odb_label,name);
	    ODB_fprintf(cfp,"PreStoreTable(%s, %s);\n",odb_label,name);

	    for (i=0; i<nsym; i++) {
	      char *s = ptable->sym[i]->name;
	      ODB_Type *ptype = ptable->type[i];
	      char *type = get_typename(ptype);
	      char *datatype = NULL;
	      (void)get_PKmethod(type,NULL,&datatype);
	      TAB(1); 
	      ODB_fprintf(cfp,
		      "Call_Write_DS(%s, fp_idx, filename, Nbytes, %s, DATATYPE_%s, %s);\n",
		      odb_label, type, datatype, s);
	      FREE(datatype);
	    }
	    ODB_fprintf(cfp,"PostStoreTable(%s)\n",name);
	    NL(1);

	    /* Dimension function for TABLE */

	    ODB_fprintf(cfp,"DefineLookupTable(%s)\n",name);
	    NL(1);

	    ODB_fprintf(fphdr,
		    "extern void %s_Dim_T_%s(void *T, int *Nrows, int *Ncols, ",
		    odb_label,name);
	    ODB_fprintf(cfp,
		    "PUBLIC void\n%s_Dim_T_%s(void *T, int *Nrows, int *Ncols,\n",
		    odb_label,name);
	    TAB(1);
	    ODB_fprintf(fphdr,"int *Nrowoffset, int ProcID);\n");
	    ODB_fprintf(cfp,"int *Nrowoffset, int ProcID)\n{\n");

	    TAB(1); ODB_fprintf(cfp,"TABLE_%s *P = T;\n",name);
	    TAB(1); ODB_fprintf(cfp,"Call_LookupTable(%s, P, Nrows, Ncols);\n",name);
	    TAB(1); ODB_fprintf(cfp,"if (Nrowoffset) *Nrowoffset = 0;\n");
	    ODB_fprintf(cfp,"}\n");
	    NL(1);

	    /* Removing from memory / swapping out a TABLE */

	    ODB_fprintf(fphdr,
		    "extern void %s_Swapout_T_%s(void *T, int free_str);\n",
		    odb_label,name);
	    ODB_fprintf(cfp,
		    "PUBLIC void\n%s_Swapout_T_%s(void *T, int free_str)\n{\n",
		    odb_label,name);
	    TAB(1); ODB_fprintf(cfp,"TABLE_%s *P = T;\n",name);
	    TAB(1); ODB_fprintf(cfp,"int Nbytes = 0;\n");
	    TAB(1); ODB_fprintf(cfp,"int Count = 0;\n");
	    TAB(1); ODB_fprintf(cfp,"int PoolNo = P->PoolNo;\n");
	    TAB(1); ODB_fprintf(cfp,"FILE *do_trace = ODB_trace_fp();\n");

	    TAB(1); ODB_fprintf(cfp,"if (free_str) {\n");
	    for (i=0; i<nsym; i++) {
	      char *s = ptable->sym[i]->name;
	      TAB(2); ODB_fprintf(cfp,"FreeStrDS(P, %s);\n",s);
	    } /* for (i=0; i<nsym; i++) */
	    TAB(1); ODB_fprintf(cfp,"}\n");

	    TAB(1); ODB_fprintf(cfp,"if (P->Swapped_out || !P->Is_loaded) return;\n");

	    for (i=0; i<nsym; i++) {
	      char *s = ptable->sym[i]->name;
	      TAB(1); ODB_fprintf(cfp,"FreeDS(P, %s, Nbytes, Count);\n",s);
	    } /* for (i=0; i<nsym; i++) */

	    TAB(1); ODB_fprintf(cfp,"P->Nrows = 0;\n");
	    TAB(1); ODB_fprintf(cfp,"P->Nalloc = 0;\n");
	    TAB(1); ODB_fprintf(cfp,"P->Is_loaded = 0;\n");
	    TAB(1); ODB_fprintf(cfp,"P->Swapped_out = P->Is_new ? 0 : 1;\n");

	    TAB(1); ODB_fprintf(cfp,"if (do_trace) {\n");
	    TAB(2); ODB_fprintf(cfp,"ODB_Trace TracE;\n");
	    TAB(2); ODB_fprintf(cfp,"TracE.handle = P->Handle;\n");
	    TAB(2); ODB_fprintf(cfp,"TracE.msg = \"TABLE %s swapped out\";\n",name);
	    TAB(2); ODB_fprintf(cfp,"TracE.msglen = strlen(TracE.msg);\n");
	    TAB(2); ODB_fprintf(cfp,"TracE.args[0] = PoolNo;\n");
	    TAB(2); ODB_fprintf(cfp,"TracE.args[1] = %d; /* no. of cols released */\n",nsym);
	    TAB(2); ODB_fprintf(cfp,"TracE.args[2] = Count; /* no. of free()'s for data & packed data */\n");
	    TAB(2); ODB_fprintf(cfp,"TracE.args[3] = Nbytes; /* no. of bytes freed */\n");
	    TAB(2); ODB_fprintf(cfp,"TracE.numargs = 4;\n");
	    TAB(2); ODB_fprintf(cfp,"TracE.mode = -1;\n");
	    TAB(2); ODB_fprintf(cfp,"codb_trace_(&TracE.handle, &TracE.mode,\n");
	    TAB(3); ODB_fprintf(cfp,"TracE.msg, TracE.args, &TracE.numargs, TracE.msglen);\n");
	    TAB(1); ODB_fprintf(cfp,"}\n");

	    ODB_fprintf(cfp,"}\n");
	    NL(1);

	    /* Remove function for TABLE */

	    ODB_fprintf(cfp,"DefineRemoveTable(%s, %s)\n", odb_label, name);
	    NL(1);

	    /* TABLE SQL : A dummy */

	    ODB_fprintf(fphdr, "extern int %s_Sql_T_%s(",odb_label,name);
	    ODB_fprintf(fphdr, "FILE *fp, int mode, ");
	    ODB_fprintf(fphdr, "const char *prefix, const char *postfix, char **sqlout);\n");

	    ODB_fprintf(cfp, "PUBLIC int\n%s_Sql_T_%s(\n",odb_label,name);
	    TAB(1); ODB_fprintf(cfp, "FILE *fp, int mode,\n");
	    TAB(1); ODB_fprintf(cfp, "const char *prefix, const char *postfix, char **sqlout)\n{\n");
	    TAB(1); ODB_fprintf(cfp, "if (sqlout) *sqlout = NULL;\n");
	    TAB(1); ODB_fprintf(cfp, "return 0;\n");
	    ODB_fprintf(cfp, "}\n");
	    NL(1);

	    /* Sorting keys for TABLE : removed */

	    /*
	    ODB_fprintf(fphdr,
		    "extern int *%s_SortKeys_T_%s(void *V, int *NSortKeys);\n",
		    odb_label,name);
	    ODB_fprintf(cfp,
		    "PUBLIC int *\n%s_SortKeys_T_%s(void *V, int *NSortKeys)\n{\n",
		    odb_label,name);
	    TAB(1); ODB_fprintf(cfp,"TABLE_%s *P = V;\n",name);
	    TAB(1); ODB_fprintf(cfp,"if (NSortKeys) *NSortKeys = 0;\n");
	    TAB(1); ODB_fprintf(cfp,"return NULL;\n");
	    ODB_fprintf(cfp,"}\n");
	    NL(1);
	    */

	    /* Initialization function for TABLE */

	    ODB_fprintf(fphdr,
		    "extern void *%s_Init_T_%s(void *T, ODB_Pool *Pool, int Is_new, int IO_method, int it);\n",
		    odb_label,name);
	    ODB_fprintf(cfp,
		    "PUBLIC void *\n%s_Init_T_%s(void *T, ODB_Pool *Pool, int Is_new, int IO_method, int it)\n{\n",
		    odb_label,name);
	    TAB(1); ODB_fprintf(cfp,"TABLE_%s *P = T;\n",name);
	    TAB(1); ODB_fprintf(cfp,"int PoolNo = Pool->poolno;\n");
	    TAB(1); ODB_fprintf(cfp,"ODB_Funcs *pf;\n");
	    TAB(1); ODB_fprintf(cfp,"if (!P) ALLOC(P, 1);\n");
	    TAB(1); ODB_fprintf(cfp,"PreInitTable(P, %d);\n",nsym);

	    for (i=0; i<nsym; i++) {
	      char *s = ptable->sym[i]->name;
	      ODB_Type *ptype = ptable->type[i];
	      char *type = get_typename(ptype);
	      char *datatype = NULL;
	      int pmethod = get_PKmethod(type,NULL,&datatype);
	      
	      TAB(1); 
	      ODB_fprintf(cfp,"InitDS(%s, DATATYPE_%s, %s, %s, %d);\n",type, datatype, s, name, pmethod);
	      FREE(datatype);
	    } /* for (i=0; i<nsym; i++) */

	    TAB(1); ODB_fprintf(cfp,"ALLOC(pf, 1);\n");

	    /* TAB(1); ODB_fprintf(cfp,"pf->handle = INTADDR(%s_Init_T_%s);\n",odb_label,name); */
	    TAB(1); ODB_fprintf(cfp,"pf->it = it;\n");
	    TAB(1); ODB_fprintf(cfp,"{ static char s[] = \"@%s\"; pf->name = s; }\n",name);
	    TAB(1); ODB_fprintf(cfp,"pf->data = P;\n");
	    TAB(1); ODB_fprintf(cfp,"pf->pool = Pool;\n");
	    TAB(1); ODB_fprintf(cfp,"pf->is_table = 1;\n");
	    TAB(1); ODB_fprintf(cfp,"pf->is_considered = 1;\n");
	    TAB(1); ODB_fprintf(cfp,"pf->ncols = %d;\n",nsym);

	    TAB(1); ODB_fprintf(cfp,"pf->tableno = %d;\n",ptable->tableno);
	    TAB(1); ODB_fprintf(cfp,"pf->rank = %d;\n",ptable->rank);
	    TAB(1); ODB_fprintf(cfp,"pf->wt = %.6f;\n",ptable->wt);

	    TAB(1); ODB_fprintf(cfp,"pf->tags = %s_Set_T_%s_TAG(&pf->ntag, &pf->nmem);\n",odb_label,name);
	    TAB(1); ODB_fprintf(cfp,"pf->preptags = %s_Set_T_%s_PREPTAG(&pf->npreptag);\n",odb_label,name);
	    
	    TAB(1); ODB_fprintf(cfp,"pf->init = %s_Init_T_%s;\n",odb_label,name);
	    TAB(1); ODB_fprintf(cfp,"pf->swapout = %s_Swapout_T_%s;\n",odb_label,name);
	    TAB(1); ODB_fprintf(cfp,"pf->dim = %s_Dim_T_%s;\n",odb_label,name);
	    /* TAB(1); ODB_fprintf(cfp,"pf->sortkeys = %s_SortKeys_T_%s;\n",odb_label,name); */
	    TAB(1); ODB_fprintf(cfp,"pf->sortkeys = NULL;\n");
	    TAB(1); ODB_fprintf(cfp,"pf->update_info = NULL;\n");
	    TAB(1); ODB_fprintf(cfp,"pf->getindex = NULL; /* N/A */\n");
	    TAB(1); ODB_fprintf(cfp,"pf->putindex = NULL; /* N/A */\n");
	    TAB(1); ODB_fprintf(cfp,"pf->select = %s_Sel_T_%s;\n",odb_label,name);
	    TAB(1); ODB_fprintf(cfp,"pf->remove = %s_Remove_T_%s;\n",odb_label,name);
	    TAB(1); ODB_fprintf(cfp,"pf->peinfo = NULL; /* N/A */\n");
	    /* TAB(1); ODB_fprintf(cfp,"pf->cancel = %s_Ccl_T_%s;\n",odb_label,name); */
	    TAB(1); ODB_fprintf(cfp,"pf->cancel = NULL;\n");

	    for (j=0; j<ntypes; j++) {
	      char *pKey = Key[j];
	      char *pKeyInfo = KeyInfo[j];


	      if (typemask[j]) {
		TAB(1); ODB_fprintf(cfp,"pf->%sget = %s_%sGet_T_%s; /* %s dbmgr */\n", 
				pKey, odb_label, pKey, name, pKeyInfo);
		TAB(1); ODB_fprintf(cfp,"pf->%sput = %s_%sPut_T_%s; /* %s dbmgr */\n", 
				pKey, odb_label, pKey, name, pKeyInfo);
	      }
	      else {
		TAB(1); ODB_fprintf(cfp,"pf->%sget = NULL; /* no %s dbmgr allowed */\n", 
				pKey, pKeyInfo);
		TAB(1); ODB_fprintf(cfp,"pf->%sput = NULL; /* no %s dbmgr allowed */\n", 
				pKey, pKeyInfo);
	      }
	    }
	    
	    TAB(1); ODB_fprintf(cfp,"pf->load = %s_Load_T_%s;\n",odb_label,name);
	    TAB(1); ODB_fprintf(cfp,"pf->store = %s_Store_T_%s;\n",odb_label,name);
	    TAB(1); ODB_fprintf(cfp,"pf->pack = %s_Pack_T_%s;\n",odb_label,name);
	    TAB(1); ODB_fprintf(cfp,"pf->unpack = %s_Unpack_T_%s;\n",odb_label,name);
	    TAB(1); ODB_fprintf(cfp,"pf->sql = %s_Sql_T_%s;\n",odb_label,name);
	    TAB(1); ODB_fprintf(cfp,"pf->has_select_distinct = 0;\n");

	    TAB(1); ODB_fprintf(cfp,"pf->next = NULL;\n");

	    TAB(1); ODB_fprintf(cfp,"P->Funcs = pf;\n");
	    TAB(1); ODB_fprintf(cfp,"P->Handle = P->Funcs->pool->handle;\n");

	    TAB(1); ODB_fprintf(cfp,"return P;\n");
	    ODB_fprintf(cfp,"}\n");
	    NL(1);

	    ODB_fprintf(fphdr,"\n");
	    ODB_fprintf(fphdr,"#endif /* ODB_MAINCODE */\n");
	    ODB_fprintf(fphdr,"\n");

	    ODB_fprintf(cfp,"/* *************** End of TABLE \"%s\" *************** */\n",name);

	    if (cfp != fpdevnull) FCLOSE(cfp);
	  } /* if (nsym > 0) */
	} /* if (ptable) */

	fptable = ODB_popFILE();
      }
      break;

    case ODB_VIEW:
      {
	ODB_View *pview = pnode->argv[0];

	ODB_pushFILE(cfp);

	if (pview) {
	  int nfrom = pview->nfrom;

	  if (nfrom > 0) {
	    int i, j;
	    int ntypes_view = ntypes;
	    int typemask[NTYPES];
	    int numintcols = 0;
	    int numconfreal4 = 0;
	    
	    char *name = pview->view->name;
	    ODB_Tree *pcond = pview->cond;
	    int nselect = pview->nselect;
	    int nselect_all = pview->nselect_all;
	    int nwhere = pview->nwhere;
	    int norderby = pview->norderby;
	    int nuniqueby = pview->nuniqueby;
	    int nall = nselect_all + nwhere;
	    int maxfrom = pview->maxfrom;
	    int oneif = 0;
	    int has_link = 0;
	    int linkless = 0;
	    Boolean *done = NULL;
	    FILE *fpview = NULL;
	    char *dofunc = NULL;
	    int pcond_USD_symbols = assign_USD_symbols(NULL, pcond, 0, 4, NULL, name);
	    ODB_AndList *andlist = pview->andlist;
	    int andlen = pview->andlen;
	    struct {
	      int len;
	      int i;
	    } *subloop = NULL;
	    int *close_bracket = NULL;
	    char **inlined_len = NULL;
	    int numsg = 0;
	    char *typetag = NULL;
	    char *nametag = NULL;
	    int typetag_len = 0;
	    int nametag_len = 0;
	    int numands = 0;

	    typemask[0] = 1;

	    if (verbose) 
	      fprintf(stderr,"genc: Processing VIEW='%s' ...\n",name);

	    if (!pcond) {
	      SETMSG1("*** Internal error: Unexpected empty WHERE-condition in view '%s'",
		      name);
	      YYerror(msg);
	    }

	    CALLOC(tmpsym, nall);

	    {
	      char *p;
	      int len;
	      
	      len = strlen(name) + strlen(odb_label) + 2;
	      ALLOC(dofunc, len);
	      sprintf(dofunc,"%s_%s", odb_label, name);

	      len = strlen(dofunc) + 3;
	      ALLOC(p, len);
	      sprintf(p, "%s.c", dofunc);

	      fpview = FOPEN(p, "w");
	      FREE(p);

	      ALLOC(flist, 1);
	      flist->filename = STRDUP(dofunc);
	      flist->create_so = 1;
	      flist->next = NULL;
	      if (!flist_start) {
		flist_start = flist;
	      }
	      else {
		flist_last->next = flist;
	      }
	      flist_last = flist;
	    }

	    cfp = fpview;

	    ODB_fprintf(cfp,"#define IS_a_VIEW 1\n");

	    ODB_fprintf(cfp,"/* Compilation options used :\n%s",ARGH);
	    process_one_tables(cfp, "\n\t ","");
	    ODB_fprintf(cfp,"\n\n*/\n\n");

	    /* -- ODB_fprintf(cfp,"#define NHASHVAL %d\n",nuniqueby); -- */

	    /*
	    if (nuniqueby > 0) {
	      char *p = getenv("ODB_HASHSIZE");
	      if (p) {
		int hashsize = atoi(p);
		hashsize = MAX(1,hashsize);
		ODB_fprintf(cfp,"#define HASHSIZE %d\n",hashsize);
	      }
	    }
	    */
	    
	    /* set_optlevel(cfp, 2); */
	    set_optlevel(cfp, 0);
	    ODB_fprintf(cfp,"#include \"%s.h\"\n",odb_label);
	    NL(1);

	    write_sql(cfp, pview, 1);
	    NL(1);
	
	    write_macros(cfp);
	    NL(1);

	    write_hollerith(cfp);
	    NL(1);

	    write_setsymbols(cfp, "extern", 1);
	    NL(1);

	    /* The special HASH-symbols to enable row number (#) access */
	    ODB_fprintf(cfp,"#if !defined(K0_lo_var) && !defined(K0_lo_const)\n");
	    ODB_fprintf(cfp,"#define K0_lo 0\n");
	    ODB_fprintf(cfp,"#endif\n");
	    for (i=0; i<nfrom; i++) {
	      char *s = pview->from[i]->table->name;
	      /* The meaning of the little advertised '#tblname' changed on 19/01/2004 by SS
		 to denote absolute rowid of table '@tblname', foreach at pool;
		 It used to denote relative rowid i.e. absolute - minus link_offset;
		 If you had used '#tblname' before, you may now have to change it and
		 calculate relativeness yourself by '#tblname - tblname.offset@parent + 1' */
	      /* ODB_fprintf(cfp,"#define %s_ROW ((double)((K%d - K%d_lo) + 1))\n",s,i,i); */
	      ODB_fprintf(cfp,"#define %s_ROW ((double)(K%d + 1))\n",s,i);
	    }
	    NL(1);

	    ALLOC(done, nall);
	    ZEROIT(done, 0, nall);

	    /* typedef for VIEW */

	    ODB_fprintf(cfp,"/* *************** VIEW \"%s\" *************** */\n",name);
	    ODB_fprintf(cfp,"\ntypedef struct {\n");
	    TAB(1); ODB_fprintf(cfp,"int Handle;\n");
	    TAB(1); ODB_fprintf(cfp,"int PoolNo;\n");
	    TAB(1); ODB_fprintf(cfp,"ODB_Funcs *Funcs;\n");
	    TAB(1); ODB_fprintf(cfp,"int Ncols;\n");
	    TAB(1); ODB_fprintf(cfp,"int Nrows;\n");
	    /* TAB(1); ODB_fprintf(cfp,"double MaxRows;\n"); ... may cause flp. exception if too large */
	    TAB(1); ODB_fprintf(cfp,"int  USD_symbols;\n");
	    TAB(1); ODB_fprintf(cfp,"int  Replicate_PE;\n");
	    TAB(1); ODB_fprintf(cfp,"int  Npes;\n");
	    TAB(1); ODB_fprintf(cfp,"int *NrowVec;\n");
	    TAB(1); ODB_fprintf(cfp,"int *NrowOffset;\n");
	    TAB(1); ODB_fprintf(cfp,"int  NSortKeys;\n");
	    if (pview->norderby > 0) {
	      TAB(1); ODB_fprintf(cfp,"int  SortKeys[%d];\n",pview->norderby);
	    }
	    else {
	      TAB(1); ODB_fprintf(cfp,"int *SortKeys;\n");
	    }
	    for (i=0; i<nfrom; i++) {
	      char *s = pview->from[i]->table->name;
	      TAB(1); ODB_fprintf(cfp,"TABLE_%s *T_%s;\n",s,s);
	    }
	    for (i=0; i<nfrom; i++) {
	      char *s = pview->from[i]->table->name;
	      if (pview->active[i]) { TAB(1); ODB_fprintf(cfp,"int *Index_%s;\n",s); }
	    }
	    for (i=0; i<nfrom; i++) {
	      char *s = pview->from[i]->table->name;
	      if (pview->active[i]) { TAB(1); ODB_fprintf(cfp,"int Allocated_%s;\n",s); }
	    }
	    TAB(1); ODB_fprintf(cfp,"boolean can_UPDATE[%d];\n",nselect);

	    ODB_fprintf(cfp,"} VIEW_%s;\n",name);
	    NL(1);

	    /* Setup master-slave relationship of ALIGNed items -- if merge_table_indices */

	    if (merge_table_indices) {
	      for (i=0; i<nfrom; i++) {
		/* Loop over "slaves" */
		if (pview->active[i]) {
		  char *slave = pview->from[i]->table->name;
		  for (j=0; j<nfrom; j++) {
		    /* Loop over ALL the "master" candidates : pick the first one */
		    if (pview->active[j]) {
		      char *master = pview->from[j]->table->name;
		      if (is_master(master,slave)) {
			pview->merged_with[i] = STRDUP(master); /* Yesh, index IS indeed 'i' !! */
			break; /* First found; quit loop "for (j=0; j<i; j++)" */
		      }
		    } /* if (pview->active[j]) */
		  } /* for (j=0; j<i; j++) */
		} /* if (pview->active[i]) */
	      } /* for (i=0; i<nfrom; i++) */
	    } /* if (merge_table_indices) */
      
	    /* Tags for VIEW */

	    ODB_fprintf(cfp,"PRIVATE int nV_%s_TAG = %d;\n",
		    name,nselect+nwhere+norderby+nuniqueby);
	    ODB_fprintf(cfp,"PRIVATE int nV_%s_MEM = 0;\n",name);
	    NL(1);

	    nametag = STRDUP("/");
	    nametag_len = 2;
	    typetag = STRDUP("/");
	    typetag_len = 2;

	    ODB_fprintf(cfp,"PRIVATE const ODB_Tags V_%s_TAG[%d] = {\n",
		    name,nselect+nwhere+norderby+nuniqueby);
	    TAB(1); ODB_fprintf(cfp,"/* SELECT-symbols */\n");
	    for (i=0; i<nselect; i++) {
	      char *ptag = pview->tag[i];
	      char *ptype = NULL;
	      char *pvar = NULL;
	      char *pmem = NULL;
	      char *ptable = NULL;
	      char *ptype_filter = NULL;

	      (void) ODB_split(ptag, &ptype, &pvar, &pmem, &ptable);
	      ptype_filter = STRDUP(ODB_getalias(ptype));

	      TAB(1); 
	      if (pmem) {
		ODB_fprintf(cfp,"{ \"%s:%s.%s@%s\", 0, NULL } ,\n",
			ptype_filter, pvar, pmem, ptable);
		nametag_len += strlen(pvar) + 1 + strlen(pmem) + 1 + strlen(ptable) + 1;
		REALLOC(nametag, nametag_len);
		strcat(nametag,pvar);
		strcat(nametag,".");
		strcat(nametag,pmem);
		strcat(nametag,"@");
		strcat(nametag,ptable);
		strcat(nametag,"/");
	      }
	      else {
		ODB_fprintf(cfp,"{ \"%s:%s@%s\", 0, NULL } ,\n",
			ptype_filter, pvar, ptable);
		nametag_len += strlen(pvar) + 1 + strlen(ptable) + 1;
		REALLOC(nametag, nametag_len);
		strcat(nametag,pvar);
		strcat(nametag,"@");
		strcat(nametag,ptable);
		strcat(nametag,"/");
	      }
	      typetag_len += strlen(ptype_filter) + 1;
	      REALLOC(typetag, typetag_len);
	      strcat(typetag, ptype_filter);
	      strcat(typetag,"/");

	      FREE(ptype);
	      FREE(pvar);
	      FREE(pmem);
	      FREE(ptable);

	      if (strstr(ptype_filter,"int") ||
		  strstr(ptype_filter,"short") ||
		  strstr(ptype_filter,"char") ||
		  strstr(ptype_filter,"bufr") ||
		  strstr(ptype_filter,"grib") ||
		  strequ(ptype_filter,"linkoffset_t") ||
		  strequ(ptype_filter,"linklen_t") ||
		  strequ(ptype_filter,BITFIELD) ||
		  strequ(ptype_filter,"yyyymmdd") ||
		  strequ(ptype_filter,"hhmmss")) {
		numintcols++; /* Increment no. of INTEGER-like columns found */
	      }

	      if (strstr(ptype_filter,"string")) {
		numconfreal4++;
	      }

	      FREE(ptype_filter);
	    } /* for (i=0; i<nselect; i++) */

	    TAB(1); ODB_fprintf(cfp,"/* WHERE-symbols */\n");
	    for (i=nselect_all; i<nselect_all+nwhere; i++) {
	      TAB(1); 
	      ODB_fprintf(cfp,"{ \"%s\", 0, NULL },\n",
		      pview->tag[i] ? pview->tag[i] : pview->where[i-(nselect_all)]->name);
	    }
	    TAB(1); ODB_fprintf(cfp,"/* ORDERBY-symbols */\n");
	    for (i=nselect_all+nwhere; i<nselect_all+nwhere+norderby; i++) {
	      TAB(1); ODB_fprintf(cfp,"{ \"%s\", %d, NULL },\n",
			      pview->tag[i],
			      pview->mkeys[i-(nselect_all+nwhere)]);
	    }
	    TAB(1); ODB_fprintf(cfp,"/* UNIQUEBY-symbols */\n");
	    for (i=0; i<nuniqueby; i++) {
	      int k = (nselect_all + nwhere - nuniqueby) + i;
	      char *ptag = pview->tag[k];
	      char *ptype = NULL;
	      char *pvar = NULL;
	      char *pmem = NULL;
	      char *ptable = NULL;
	      char *ptype_filter = NULL;

	      (void) ODB_split(ptag, &ptype, &pvar, &pmem, &ptable);
	      ptype_filter = STRDUP(ODB_getalias(ptype));

	      TAB(1); 
	      if (pmem) {
		ODB_fprintf(cfp,"{ \"%s:%s.%s@%s\", 0, NULL } ,\n",
			ptype_filter, pvar, pmem, ptable);
	      }
	      else {
		ODB_fprintf(cfp,"{ \"%s:%s@%s\", 0, NULL } ,\n",
			ptype_filter, pvar, ptable);
	      }
	      FREE(ptype);
	      FREE(pvar);
	      FREE(pmem);
	      FREE(ptable);
	      FREE(ptype_filter);
	    }
	    ODB_fprintf(cfp,"};\n");
	    NL(1);

	    ODB_fprintf(cfp,"PRIVATE int nV_%s_PREPTAG = 2;\n",name);
	    ODB_fprintf(cfp,"PRIVATE const ODB_PrepTags V_%s_PREPTAG[2] = {\n",name);
	    TAB(1); ODB_fprintf(cfp,"/* Prepared tags for faster codb_getnames() */\n");
	    TAB(1); ODB_fprintf(cfp,"{ (preptag_name | preptag_extname), %d,\n",strlen(nametag));
	    TAB(2); ODB_fprintf(cfp,"\"%s\" },\n",nametag);
	    TAB(1); ODB_fprintf(cfp,"{ (preptag_type | preptag_exttype), %d,\n",strlen(typetag));
	    TAB(2); ODB_fprintf(cfp,"\"%s\" },\n",typetag);
	    ODB_fprintf(cfp,"};\n");
	    NL(1);

	    FREE(nametag);
	    FREE(typetag);

	    /* CANCEL function for TABLE */
	    
	    ODB_fprintf(cfp,"PRIVATE void\nCcl_V_%s(void *T)\n{\n",name);
	    TAB(1); ODB_fprintf(cfp,"VIEW_%s *P = T;\n",name);

	    TAB(1); ODB_fprintf(cfp,"FREE(P->NrowVec);\n");
	    TAB(1); ODB_fprintf(cfp,"FREE(P->NrowOffset);\n");
	    TAB(1); ODB_fprintf(cfp,"P->Npes = 0;\n");

	    for (i=0; i<nfrom; i++) {
	      char *s = pview->from[i]->table->name;
	      if (pview->active[i]) { TAB(1); ODB_fprintf(cfp,"FREEINDEX(%s);\n",s); }
	    }

	    TAB(1); ODB_fprintf(cfp,"P->Nrows = 0;\n");

	    ODB_fprintf(cfp,"}\n");
	    NL(1);

	    /* SELECT function */

	    /* SELECT (Pre) : Gather the size of the set */

	    ODB_fprintf(cfp,"PRIVATE int\nPrS_V_%s(\n",name);
	    TAB(1); ODB_fprintf(cfp,"int it,\n");
	    TAB(1); ODB_fprintf(cfp,"ODB_PE_Info *PEinfo,\n");

	    for (i=0; i<nfrom; i++) {
	      TAB(1); ODB_fprintf(cfp,"int N%d%s",
			      i, (i<nfrom-1) ? ",\n" : "");
	    }

	    init_list(NULL);
	    ZEROIT(done, 0, nall);

	    for (i=nselect_all; i<nall; i++) {
	      char *call_arg = pview->call_arg[i];
	      char *pvar;
	      char *ptype;
	      char *p;
	      int plen;

	      if (!call_arg) continue;

	      (void) ODB_split(call_arg, &ptype, &pvar, NULL, NULL);
	      
	      plen = strlen(ptype) + strlen(pvar) + 10;
	      ALLOC(p, plen);
	      sprintf(p, "%s %s[]", ptype, pvar);

	      if (!in_list(p)) {
		add_list(p);
		ODB_fprintf(cfp,",\n");
		TAB(1); ODB_fprintf(cfp,"const %s",p);
		done[i] = 1;
	      }

	      FREE(p);
	      FREE(pvar);
	      FREE(ptype);
	    }

	    destroy_list();

	    ODB_fprintf(cfp,", VIEW_%s *P)\n{\n",name);

	    (void) assign_USD_symbols(NULL, pcond, 0, 0, NULL, name); /* Reset flags */
	    if (pcond_USD_symbols > 0) {
	      (void) assign_USD_symbols(cfp, pcond, 1, 1, NULL, name);
	    }

	    TAB(1); 
	    ODB_fprintf(cfp,
		    "double *Addr = (PEinfo && P->USD_symbols > 0) ? PEinfo->addr : NULL;\n");
	    TAB(1); ODB_fprintf(cfp,"boolean Addr_trigger = 0;\n");
	    TAB(1); ODB_fprintf(cfp,"int PE, PEstart = 1;\n");
	    TAB(1); ODB_fprintf(cfp,"int PEend = PEinfo ? PEinfo->npes : PEstart;\n");
	    TAB(1); ODB_fprintf(cfp,"int NPEs = PEend - PEstart + 1;\n");

	    TAB(1); ODB_fprintf(cfp,"int K0;\n");

	    ODB_fprintf(cfp,"#if defined(K0_lo_var)\n");
	    TAB(1); ODB_fprintf(cfp,"int K0_lo =  0;\n");
	    ODB_fprintf(cfp,"#elif defined(K0_lo_const)\n");
	    TAB(1); ODB_fprintf(cfp,"const int K0_lo =  0;\n");
	    ODB_fprintf(cfp,"#endif\n");

	    TAB(1); ODB_fprintf(cfp,"int K0_hi = N0;\n");
	    TAB(1); ODB_fprintf(cfp,"int Count = 0;\n");
	    PREFETCH_CODE(1,PRE); /* Prefetch possible OFFSETs & LENGTHs */
	    NL(1);

	    TAB(1); ODB_fprintf(cfp,"if (PEinfo) {\n");
	    TAB(2); ODB_fprintf(cfp,"int Npes = P->Npes = PEinfo->npes;\n");
	    TAB(2); ODB_fprintf(cfp,"FREE(P->NrowVec);\n");
	    TAB(2); ODB_fprintf(cfp,"FREE(P->NrowOffset);\n");
	    TAB(2); ODB_fprintf(cfp,"ALLOC(P->NrowVec, Npes);\n");
	    TAB(2); ODB_fprintf(cfp,"ALLOC(P->NrowOffset, Npes);\n");
	    TAB(2); ODB_fprintf(cfp,"P->Replicate_PE = PEinfo ? PEinfo->replicate_PE : 0;\n");
	    TAB(1); ODB_fprintf(cfp,"}\n");
	    NL(1);

	    if (pcond_USD_symbols > 0) {
	      (void) assign_USD_symbols(cfp, pcond, 1, 2, NULL, name);
	      NL(1);
	    }

#ifdef REMOVE_COMPLAINTS
	    TAB(1); ODB_fprintf(cfp,"NPEs=NPEs;   /* Removes some compiler complaints */\n");
#endif
	    TAB(1); ODB_fprintf(cfp,"for (PE=PEstart; PE<=PEend; PE++) {\n");
	    TAB(2); ODB_fprintf(cfp,"int tmpcount = 0;\n");

	    TAB(2); ODB_fprintf(cfp,"if (Addr) {\n");
	    TAB(3); ODB_fprintf(cfp,"*Addr = PE;\n");
	    (void) assign_USD_symbols(NULL, pcond, 0, 0, NULL, name); /* Reset flags */
	    if (pcond_USD_symbols > 0) {
	      (void) assign_USD_symbols(cfp, pcond, 3, 2, "PEinfo->varname", name);
	    }
	    TAB(3); ODB_fprintf(cfp,"if (!Addr_trigger) Addr = NULL;\n");
	    TAB(2); ODB_fprintf(cfp,"}\n");

	    TAB(2); 
	    ODB_fprintf(cfp,"if (!Addr && PE > PEstart && P->NrowVec && P->NrowOffset) {\n");
	    TAB(3); ODB_fprintf(cfp,"P->NrowVec[PE-1] = P->NrowVec[0];\n");
	    TAB(3); ODB_fprintf(cfp,"P->NrowOffset[PE-1] = P->NrowOffset[0];\n");
	    TAB(3); ODB_fprintf(cfp,"continue; /* Skip to end of the PE-loop */\n");
	    TAB(2); ODB_fprintf(cfp,"}\n");

	    ZEROIT(done, 0, nall);

	    CALLOC(subloop, nfrom);
	    CALLOC(close_bracket, nfrom);
	    CALLOC(inlined_len, nfrom);
	    
	    oneif = 0;
	    has_link = 0;
	    linkless = 0;
	    
	    for (i=0; i<nfrom; i++) {
	      numands = 0;
	      
	      if (i < nfrom - 1 || (i == nfrom - 1 && maxfrom == i)) {
		TAB(1+i+1+oneif); 
		if (subloop[i].len == 1) { /* The ONE-looper via '-1' */
		  int im1 = subloop[i].i;
		  ODB_fprintf(cfp,
			      "K%d = K%d_lo; { /* TABLE '%s' (due to ONELOOPER with '%s') : weight = %.6f */\n",
			      i,i,
			      pview->from[i]->table->name,
			      pview->from[im1]->table->name,
			      pview->from[i]->wt);
		}
		else if (subloop[i].len == 2) { /* ALIGN-table via '-A' */
		  int im1 = subloop[i].i;
		  ODB_fprintf(cfp,
			      "K%d = K%d_lo + (K%d - K%d_lo); { /* TABLE '%s' (due to ALIGN with '%s') : weight = %.6f */\n",
			      i,i,im1,im1,
			      pview->from[i]->table->name,
			      pview->from[im1]->table->name,
			      pview->from[i]->wt);
		}
		else {
		  ODB_fprintf(cfp,
			      "for (K%d=K%d_lo; K%d<K%d_hi; K%d++) { /* TABLE '%s' : weight = %.6f */\n",
			      i,i,i,i,i,pview->from[i]->table->name,pview->from[i]->wt);
		}
	      }
	      else if (i == nfrom - 1 && nfrom > 1 && !has_link) {
		TAB(1+i+1+oneif); 
		ODB_fprintf(cfp,
			    "for (K%d=K%d_lo; K%d<K%d_hi; K%d++) { /* Linkless TABLE '%s' : weight = %.6f */\n",
			    i,i,i,i,i,pview->from[i]->table->name,pview->from[i]->wt);
		linkless = 1;
	      }
	      
	      if (i < nfrom - 1) {
		Boolean link_found = 0;
		char *snext = pview->from[i+1]->table->name;
		char *sthis = NULL;
		int level = -1;
		
		for (j=i; j>=0; j--) {
		  ODB_Table *t = pview->from[j];
		  if (t->link) {
		    int l;
		    for (l=0; l<t->nlink; l++) {
		      char *s = t->link[l]->table->name;
		      link_found = strequ(s, snext);
		      if (link_found) {
			sthis = pview->from[j]->table->name;
			level = j;
			goto PRE_break;
		      }
		    } /* for (l=0; l<t->nlink; l++) */
		  } /* if (t->link) */
		} /* for (j=i; j>=0; j--) */
		
	      PRE_break:
		has_link = 0;
		
		if (!link_found) {
		  int ii = i+1;
		  {
		    /* Search for ALIGNs only */
		    sthis = pview->from[i]->table->name;
		    for (j=i+1; j<nfrom; j++) {
		      char *ssnext = pview->from[j]->table->name;
		      int align = onegrep(sthis, ssnext,__LINE__);
		      if (align == 2) {
			subloop[j].len = align;
			subloop[j].i = i;
			has_link = 1;
			snext = ssnext;
			ii = j;
			break;
		      }
		    } /* for (j=i+1; j<nfrom; j++) */
		    if (!has_link) {
		      /* Do "earlier" tables contain any ALIGN-ments ? */
		      for (j=i-1; j>=0; j--) {
			char *ssnext = pview->from[j]->table->name;
			int align = onegrep(sthis, ssnext,__LINE__);
			if (align == 2) {
			  subloop[j].len = align;
			  subloop[j].i = i;
			  has_link = 1;
			  snext = ssnext;
			  ii = j;
			  break;
			}
		      } /* for (j=i-1; j>=0; j--) */
		    }
		  }
		  ii = i + 1; /* Reset back to i + 1 */
		  TAB(1+i+2+oneif); ODB_fprintf(cfp,"int K%d_lo = 0;\n",ii);
		  /* TAB(1+i+2+oneif); ODB_fprintf(cfp,"int K%d_len = 1;\n",ii); */
		  inlined_len[ii] = STRDUP("1");
		  TAB(1+i+2+oneif); ODB_fprintf(cfp,"int K%d_hi = N%d;\n",ii,ii);
		  TAB(1+i+2+oneif); ODB_fprintf(cfp,"int K%d;\n",ii);
		}
		else {
		  int ii = i+1;
		  int test = onegrep(sthis, snext,__LINE__);
		  has_link = 1; /* some sort of LINK found anyway */
		  if (test == 0) {
		    /* Search for ALIGNs only */
		    sthis = pview->from[i]->table->name;
		    for (j=i+1; j<nfrom; j++) {
		      char *ssnext = pview->from[j]->table->name;
		      int align = onegrep(sthis, ssnext,__LINE__);
		      if (align == 2) {
			subloop[j].len = align;
			subloop[j].i = i;
			/* snext = ssnext; */
			ii = j;
			break;
		      }
		    } /* for (j=i+1; j<nfrom; j++) */
		  } /* if (test == 0) */
		  else {
		    subloop[ii].len = test;
		    subloop[ii].i = level;
		  }
		  ii = i + 1; /* Reset back to i + 1 */
		  
		  /*
		    TAB(1+i+2+oneif); 
		    ODB_fprintf(cfp,"int K%d_len = P%s_len[K%d];\n",ii,snext,level);
		  */
		  
		  ALLOC(inlined_len[ii],strlen(snext) + 30);
		  sprintf(inlined_len[ii],"P%s_len[K%d]",snext,level);
		  
		  if (safeguard) {
		    TAB(1+i+2+oneif);
		    ODB_fprintf(cfp,"if (%s > 0) { /* safeguard#%d */\n",inlined_len[ii],++numsg);
		    close_bracket[i] = 1+i+2+oneif;
		  }
		  
		  TAB(1+i+2+oneif); 
		  ODB_fprintf(cfp,"int K%d_lo = P%s_off[K%d];\n",ii,snext,level);
		  
		  if (subloop[ii].len == 0) {
		    TAB(1+i+2+oneif); 
		    ODB_fprintf(cfp,"int K%d_hi = K%d_lo + %s;\n",
				ii,ii,inlined_len[ii]);
		  }
		  TAB(1+i+2+oneif); ODB_fprintf(cfp,"int K%d;\n",ii);
		}
	      } /* if (i < nfrom - 1) */
	      
	      CONDCODE(cfp,numands);
	    }

	    i = nfrom-1;
	    if (numands == 0 && subloop[i].len == 0) {
	      TAB(1+nfrom+oneif); 
	      ODB_fprintf(cfp,"tmpcount += %s; /* TABLE '%s' : weight = %.6f */\n",
			  inlined_len[i],pview->from[i]->table->name,pview->from[i]->wt);
	    }
	    else {
	      TAB(1+nfrom+2+oneif); 
	      ODB_fprintf(cfp,"tmpcount++; /* TABLE '%s' : weight = %.6f */\n",
			  pview->from[i]->table->name,pview->from[i]->wt);
	    }
	    if (linkless && nfrom > 1 && !has_link) { /* i is now nfrom-1 */
	      TAB(1+i+1+oneif); 
	      ODB_fprintf(cfp,"} /* Linkless TABLE '%s' */\n",pview->from[i]->table->name);
	      linkless = 0;
	    }
	    
	    for (i=nfrom-1; i>=0; i--) {
	      if (pcond && (i == maxfrom)) {
		oneif--;
		TAB(1+i+2);
		ODB_fprintf(cfp,"} /* if-block end */\n");
	      }
	      
	      if (safeguard && close_bracket[i]) {
		int ii = i + 1; /* Reset back to i + 1 */
		int tabs = close_bracket[i];
		TAB(tabs); 
		ODB_fprintf(cfp,"} /* end safeguard#%d : if (%s > 0) ... */\n",numsg--,inlined_len[ii]);
		close_bracket[i] = 0;
	      }
	      
	      if (i < nfrom - 1 || (numands > 0 || numands == -1)) {
		TAB(1+i+1+oneif);
		ODB_fprintf(cfp,"} /* TABLE '%s' */\n", pview->from[i]->table->name);
	      }
	    }
	  
	    TAB(2); ODB_fprintf(cfp,"if (P->NrowVec && P->NrowOffset) {\n");
	    TAB(3); ODB_fprintf(cfp,"P->NrowVec[PE-1] = tmpcount;\n");
	    TAB(3); ODB_fprintf(cfp,"P->NrowOffset[PE-1] = Count;\n");
	    TAB(2); ODB_fprintf(cfp,"}\n");
	    TAB(2); ODB_fprintf(cfp,"Count += tmpcount;\n");
	    TAB(1); ODB_fprintf(cfp,"} /* for (PE=PEstart; PE<=PEend; PE++) */\n");
	    NL(1);

	    TAB(1); ODB_fprintf(cfp,"if (PEinfo && P->NrowVec) {\n");
	    TAB(2); ODB_fprintf(cfp,"for (PE=PEstart; PE<=PEend; PE++) {\n");
	    TAB(3); ODB_fprintf(cfp,"PEinfo->nrowvec[PE-1] += P->NrowVec[PE-1];\n");
	    TAB(2); ODB_fprintf(cfp,"} /* for (PE=PEstart; PE<=PEend; PE++) */\n");
	    TAB(1); ODB_fprintf(cfp,"}\n");

	    TAB(1); ODB_fprintf(cfp,"return Count;\n}\n");
	    NL(1);

	    /* SELECT (post) : Fill indices */

	    free_tmpsym(0);
	    
	    ODB_fprintf(cfp,"PRIVATE int\nPoS_V_%s(\n",name);
	    TAB(1); ODB_fprintf(cfp,"int it,\n");
	    TAB(1); ODB_fprintf(cfp,"ODB_PE_Info *PEinfo,\n");

	    for (i=0; i<nfrom; i++) {
	      char *s = pview->from[i]->table->name;
	      TAB(1); ODB_fprintf(cfp,"int N%d",i);
	      if (pview->active[i]) {
		ODB_fprintf(cfp,", int Index_%s[]", s);
	      }
	      ODB_fprintf(cfp,"%s", (i<nfrom-1) ? ",\n" : "");
	    }

	    init_list(NULL);
	    ZEROIT(done, 0, nall);

	    for (i=nselect_all; i<nall; i++) {
	      char *call_arg = pview->call_arg[i];
	      char *pvar;
	      char *ptype;
	      char *p;
	      int plen;

	      if (!call_arg) continue;

	      (void) ODB_split(call_arg, &ptype, &pvar, NULL, NULL);
	      
	      plen = strlen(ptype) + strlen(pvar) + 10;
	      ALLOC(p, plen);
	      sprintf(p, "%s %s[]", ptype, pvar);

	      if (!in_list(p)) {
		add_list(p);
		ODB_fprintf(cfp,",\n");
		TAB(1); ODB_fprintf(cfp,"const %s",p);
		done[i] = 1;
	      }

	      FREE(p);
	      FREE(pvar);
	      FREE(ptype);
	    }

	    destroy_list();

	    ODB_fprintf(cfp,", const VIEW_%s *P)\n{\n",name);

	    (void) assign_USD_symbols(NULL, pcond, 0, 0, NULL, name); /* Reset flags */
	    if (pcond_USD_symbols > 0) {
	      (void) assign_USD_symbols(cfp, pcond, 1, 1, NULL, name);
	    }
	    TAB(1); ODB_fprintf(cfp,"boolean Addr_trigger = 0;\n");
	    TAB(1); 
	    ODB_fprintf(cfp,
		    "double *Addr = (PEinfo && P->USD_symbols > 0) ? PEinfo->addr : NULL;\n");
	    TAB(1); ODB_fprintf(cfp,"int PE, PEstart = 1;\n");
	    TAB(1); ODB_fprintf(cfp,"int PEend = PEinfo ? PEinfo->npes : PEstart;\n");
	    TAB(1); ODB_fprintf(cfp,"int NPEs = PEend - PEstart + 1;\n");

	    TAB(1); ODB_fprintf(cfp,"int K0;\n");

	    ODB_fprintf(cfp,"#if defined(K0_lo_var)\n");
	    TAB(1); ODB_fprintf(cfp,"int K0_lo = 0;\n");
	    ODB_fprintf(cfp,"#elif defined(K0_lo_const)\n");
	    TAB(1); ODB_fprintf(cfp,"const int K0_lo = 0;\n");
	    ODB_fprintf(cfp,"#endif\n");

	    TAB(1); ODB_fprintf(cfp,"int K0_hi = N0;\n");
	    TAB(1); ODB_fprintf(cfp,"int Count = 0;\n");
	    TAB(1); ODB_fprintf(cfp,"int tmpcount = 0;\n");
	    PREFETCH_CODE(1,POST); /* Prefetch possible OFFSETs & LENGTHs */
	    NL(1);

	    if (pcond_USD_symbols > 0) {
	      (void) assign_USD_symbols(cfp, pcond, 1, 2, NULL, name);
	      NL(1);
	    }

#ifdef REMOVE_COMPLAINTS
	    TAB(1); ODB_fprintf(cfp,"Count=Count; /* Removes some compiler complaints */\n");
	    TAB(1); ODB_fprintf(cfp,"NPEs=NPEs;   /* Removes some compiler complaints */\n");
#endif
	    TAB(1); ODB_fprintf(cfp,"for (PE=PEstart; PE<=PEend; PE++) {\n");
	    TAB(2); ODB_fprintf(cfp,"if (Addr) {\n");
	    TAB(3); ODB_fprintf(cfp,"*Addr = PE;\n");
	    (void) assign_USD_symbols(NULL, pcond, 0, 0, NULL, name); /* Reset flags */
	    if (pcond_USD_symbols > 0) {
	      (void) assign_USD_symbols(cfp, pcond, 3, 2, "PEinfo->varname", name);
	    }
	    TAB(3); ODB_fprintf(cfp,"if (!Addr_trigger) Addr = NULL;\n");
	    TAB(2); ODB_fprintf(cfp,"}\n");
	    
	    TAB(2); 
	    ODB_fprintf(cfp,"if (!Addr && PE > PEstart && P->NrowVec && P->NrowOffset) {\n");
	    TAB(3); ODB_fprintf(cfp,"break; /* Break from the PE-loop */\n");
	    TAB(2); ODB_fprintf(cfp,"}\n");

	    ZEROIT(done, 0, nall);

	    oneif = 0;

	    for (i=0; i<nfrom; i++) {
	      numands = 0;

	      /* if (i < nfrom - 1 || (i == nfrom - 1 && maxfrom == i)) */ {
		TAB(1+i+1+oneif); 
		if (i > 0 && subloop[i].len == 1) { /* The ONE-looper via '-1' */
		  int im1 = subloop[i].i;
		  ODB_fprintf(cfp,
			      "K%d = K%d_lo; { /* TABLE '%s' (due to ONELOOPER with '%s') : weight = %.6f */\n",
			      i,i,
			      pview->from[i]->table->name,
			      pview->from[im1]->table->name,
			      pview->from[i]->wt);
		}
		else if (i > 0 && subloop[i].len == 2) { /* ALIGN-table via '-A' */
		  int im1 = subloop[i].i;
		  ODB_fprintf(cfp,
			      "K%d = K%d_lo + (K%d - K%d_lo); { /* TABLE '%s' (due to ALIGN with '%s') : weight = %.6f */\n",
			      i,i,im1,im1,
			      pview->from[i]->table->name,
			      pview->from[im1]->table->name,
			      pview->from[i]->wt);
		}
		else {
		  ODB_fprintf(cfp,
			  "for (K%d=K%d_lo; K%d<K%d_hi; K%d++) { /* TABLE '%s' : weight = %.6f */\n",
			  i,i,i,i,i,pview->from[i]->table->name,pview->from[i]->wt);
		}
	      }

	      if (i < nfrom - 1) {
		Boolean link_found = 0;
		char *snext = pview->from[i+1]->table->name;
		/* char *sthis = NULL; */
		int level = -1;
		
		for (j=i; j>=0; j--) {
		  ODB_Table *t = pview->from[j];
		  if (t->link) {
		    int l;
		    for (l=0; l<t->nlink; l++) {
		      char *s = t->link[l]->table->name;
		      link_found = strequ(s, snext);
		      if (link_found) {
			/* sthis = pview->from[j]->table->name; */
			level = j;
			goto POST_break;
		      }
		    } /* for (l=0; l<t->nlink; l++) */
		  } /* if (t->link) */
		} /* for (j=i; j>=0; j--) */

	      POST_break:
		
		if (!link_found) {
		  int ii = i + 1; /* Reset back to i + 1 */
		  TAB(1+i+2+oneif); ODB_fprintf(cfp,"int K%d_lo = 0;\n",ii);
		  /* TAB(1+i+2+oneif); ODB_fprintf(cfp,"int K%d_len = 1;\n",ii); */
		  inlined_len[ii] = STRDUP("1");
		  TAB(1+i+2+oneif); ODB_fprintf(cfp,"int K%d_hi = N%d;\n",ii,ii);
		  TAB(1+i+2+oneif); ODB_fprintf(cfp,"int K%d = K%d_lo;\n",ii,ii);
		}
		else {
		  int ii = i + 1; /* Reset back to i + 1 */
		  /*
		  TAB(1+i+2+oneif); 
		  ODB_fprintf(cfp,"int K%d_len = P%s_len[K%d];\n",ii,snext,level);
		  */

		  ALLOC(inlined_len[ii],strlen(snext) + 30);
		  sprintf(inlined_len[ii],"P%s_len[K%d]",snext,level);

		  if (safeguard) {
		    TAB(1+i+2+oneif);
		    ODB_fprintf(cfp,"if (%s > 0) { /* safeguard#%d */\n",inlined_len[ii],++numsg);
		    close_bracket[i] = 1+i+2+oneif;
		  }

		  TAB(1+i+2+oneif); 
		  ODB_fprintf(cfp,"int K%d_lo = P%s_off[K%d];\n",ii,snext,level);

		  if (subloop[ii].len == 0) {
		    TAB(1+i+2+oneif); 
		    ODB_fprintf(cfp,"int K%d_hi = K%d_lo + %s;\n",
			    ii,ii,inlined_len[ii]);
		  }
		  TAB(1+i+2+oneif); ODB_fprintf(cfp,"int K%d = K%d_lo;\n",ii,ii);
		}
	      } /* if (i < nfrom - 1) */
	      
	      CONDCODE(cfp,numands);
	    }
	    
	    for (i=0; i<nfrom; i++) {
	      char *s = pview->from[i]->table->name;
	      if (pview->active[i]) {
		TAB(1+nfrom+2); 
		ODB_fprintf(cfp,"Index_%s[tmpcount] = K%d;\n", s, i);
	      }
	    }
	    
	    TAB(1+nfrom+2);
	    ODB_fprintf(cfp,"tmpcount++;\n");
	    
	    for (i=nfrom-1; i>=0; i--) {
	      if (pcond && (i == maxfrom)) {
		oneif--;
		TAB(1+i+2);
		ODB_fprintf(cfp,"} /* if-block end */\n");
	      }

	      if (safeguard && close_bracket[i]) {
		int ii = i + 1; /* Reset back to i + 1 */
		int tabs = 1+i+2;
		TAB(tabs); ODB_fprintf(cfp,"} /* end safeguard#%d : if (%s > 0) ... */\n",numsg--,inlined_len[ii]);
		close_bracket[i] = 0;
	      }

	      /* if (i < nfrom - 1 || (numands > 0 || numands == -1)) */ {
		TAB(1+i+1+oneif); 
		ODB_fprintf(cfp,"} /* TABLE '%s' */\n", pview->from[i]->table->name);
	      }
	    }
	    NL(1);

	    TAB(1); ODB_fprintf(cfp,"} /* for (PE=PEstart; PE<=PEend; PE++) */\n");
	    NL(1);

	    TAB(1); ODB_fprintf(cfp,"return tmpcount;\n}\n");
	    NL(1);

	    free_tmpsym(1);
	    
	    FREE(subloop);
	    FREE(close_bracket);
	    for (i=0; i<nfrom; i++) {
	      if (inlined_len[i]) FREE(inlined_len[i]);
	    }
	    FREE(inlined_len);

	    /* SELECT : The parent SELECT-function for a view */

	    ODB_fprintf(cfp,
		    "PRIVATE int\nSel_V_%s(void *V, ODB_PE_Info *PEinfo, int phase, void *feedback)\n{\n",
		    name);
	    TAB(1); ODB_fprintf(cfp,"VIEW_%s *P = V;\n",name);
	    TAB(1); ODB_fprintf(cfp,"int CountPrS = 0;\n");
	    TAB(1); ODB_fprintf(cfp,"int CountPoS = 0;\n");
	    TAB(1); ODB_fprintf(cfp,"int Nbytes = 0;\n");
	    TAB(1); ODB_fprintf(cfp,"FILE *do_trace = ODB_trace_fp();\n");
	    TAB(1); ODB_fprintf(cfp,"ODB_Trace TracE;\n");
	    TAB(1); ODB_fprintf(cfp,"static char *MsG[] = {\n");
	    TAB(2); ODB_fprintf(cfp,"\"Some tables in the list of {");
	    for (i=0; i<nfrom; i++) {
	      char *s = pview->from[i]->table->name;
	      ODB_fprintf(cfp,"%s%s",s,(i==nfrom-1) ? "}" : ",");
	    }
	    ODB_fprintf(cfp," were loaded on demand for view='%s'\",\n",name);
	    TAB(2); ODB_fprintf(cfp,"\"PrS\",\n");
	    TAB(2); ODB_fprintf(cfp,"\"PoS\",\n");
	    TAB(2); ODB_fprintf(cfp,"NULL\n");
	    TAB(1); ODB_fprintf(cfp,"};\n");
	    TAB(1); ODB_fprintf(cfp,"int it = get_thread_id_();\n");
	    NL(1);

	    TAB(1); ODB_fprintf(cfp,"FREE(P->NrowVec);\n");
	    TAB(1); ODB_fprintf(cfp,"FREE(P->NrowOffset);\n");
	    TAB(1); ODB_fprintf(cfp,"P->Npes = 0;\n");
	    TAB(1); ODB_fprintf(cfp,"P->Replicate_PE = PEinfo ? PEinfo->replicate_PE : 0;\n");

	    for (i=0; i<nfrom; i++) {
	      char *s = pview->from[i]->table->name;
	      if (pview->active[i]) { TAB(1); ODB_fprintf(cfp,"FREEINDEX(%s);\n", s); }
	    }
	    NL(1);

	    TAB(1); ODB_fprintf(cfp,"if (do_trace) {\n");
	    TAB(2); ODB_fprintf(cfp,"TracE.handle = P->Handle;\n");
	    TAB(2); ODB_fprintf(cfp,"TracE.numargs = 3;\n");
	    TAB(2); ODB_fprintf(cfp,"TracE.args[0] = phase;\n");
	    TAB(2); ODB_fprintf(cfp,"TracE.args[1] = P->PoolNo;\n");
	    TAB(1); ODB_fprintf(cfp,"}\n");
	    NL(1);

	    for (i=0; i<nfrom; i++) {
	      char *s = pview->from[i]->table->name;
	      TAB(1); 
	      ODB_fprintf(cfp,"if (!P->T_%s->Is_loaded) { /* Delayed load */\n",s);
	      TAB(2); 
	      ODB_fprintf(cfp,
		      "Call_TABLE_Load(%s, P->T_%s->Funcs->data, P->T_%s->Funcs->load, P->T_%s->Funcs->is_considered);\n",
		      s,s,s,s);
	      TAB(1); ODB_fprintf(cfp,"}\n");
	    }
	    NL(1);

	    TAB(1); ODB_fprintf(cfp,"if (do_trace && Nbytes > 0) {\n");
	    TAB(2); ODB_fprintf(cfp,"TracE.msg = MsG[0];\n");
	    TAB(2); ODB_fprintf(cfp,"TracE.msglen = strlen(MsG[0]);\n");
	    TAB(2); ODB_fprintf(cfp,"TracE.args[2] = Nbytes;\n");
	    TAB(2); ODB_fprintf(cfp,"TracE.mode = -1;\n");
	    TAB(2); ODB_fprintf(cfp,"codb_trace_(&TracE.handle, &TracE.mode,\n");
	    TAB(4); ODB_fprintf(cfp,"TracE.msg, TracE.args, &TracE.numargs, TracE.msglen);\n");
	    TAB(1); ODB_fprintf(cfp,"}\n");
	    NL(1);

	    /*
	    TAB(1); ODB_fprintf(cfp,"P->MaxRows = ");
	    for (i=0; i<nfrom; i++) {
	      char *s = pview->from[i]->table->name;
	      if (i>0 && nfrom > 2) { NL(1); TAB(2); }
	      if (i>0)              { ODB_fprintf(cfp,"* "); }
	      ODB_fprintf(cfp,"P->T_%s->Nrows%s",s,(i<nfrom-1) ? "" : ";\n");
	    }
	    NL(1);
	    */

	    if (nuniqueby > 0) {
	      TAB(1); ODB_fprintf(cfp,"codb_hash_set_lock_();\n");
	      TAB(1); ODB_fprintf(cfp,"codb_hash_init_();\n");
	      NL(1);
	    }

	    TAB(1); ODB_fprintf(cfp,"if (do_trace) {\n");
	    TAB(2); ODB_fprintf(cfp,"TracE.msg = MsG[1];\n");
	    TAB(2); ODB_fprintf(cfp,"TracE.msglen = strlen(MsG[1]);\n");
	    TAB(2); ODB_fprintf(cfp,"TracE.args[2] = 0;\n");
	    TAB(2); ODB_fprintf(cfp,"TracE.mode = 1;\n");
	    TAB(2); ODB_fprintf(cfp,"codb_trace_(&TracE.handle, &TracE.mode,\n");
	    TAB(4); ODB_fprintf(cfp,"TracE.msg, TracE.args, &TracE.numargs, TracE.msglen);\n");
	    TAB(1); ODB_fprintf(cfp,"}\n");
	    NL(1);

	    TAB(1); ODB_fprintf(cfp,"CountPrS = PrS_V_%s(\n",name);
	    TAB(2); ODB_fprintf(cfp,"it,\n");
	    TAB(2); ODB_fprintf(cfp,"PEinfo,\n");
	    
	    for (i=0; i<nfrom; i++) {
	      char *s = pview->from[i]->table->name;
	      TAB(2); ODB_fprintf(cfp,
			      "P->T_%s->Nrows%s",
			      s,
			      (i<nfrom-1) ? ",\n" : "");
	    }

	    init_list(NULL);
	    ZEROIT(done, 0, nall);

	    for (i=nselect_all; i<nall; i++) {
	      char *tag = pview->tag[i];
	      char *ptype;
	      char *pvar;
	      char *ptable;
	      char *p;
	      int plen;

	      if (!tag) continue;

	      (void) ODB_split(tag, &ptype, &pvar, NULL, &ptable);
	      
	      plen = strlen(pvar) + strlen(ptable) + 10;
	      ALLOC(p, plen);
	      sprintf(p, "P->T_%s->%s", ptable, pvar);

	      if (!in_list(p)) {
		add_list(p);
		ODB_fprintf(cfp,",\n");
		TAB(2); ODB_fprintf(cfp,"UseDSlong(P->T_%s, %s, %s, %s)", ptable, odb_label, ptype, p);
		done[i] = 1;
	      }

	      FREE(p);
	      FREE(ptype);
	      FREE(pvar);
	      FREE(ptable);
	    }

	    destroy_list();

	    ODB_fprintf(cfp,", P);\n");
	    NL(1);

	    TAB(1); ODB_fprintf(cfp,"if (do_trace) {\n");
	    TAB(2); ODB_fprintf(cfp,"TracE.args[2] = CountPrS;\n");
	    TAB(2); ODB_fprintf(cfp,"TracE.mode = 0;\n");
	    TAB(2); ODB_fprintf(cfp,"codb_trace_(&TracE.handle, &TracE.mode,\n");
	    TAB(4); ODB_fprintf(cfp,"TracE.msg, TracE.args, &TracE.numargs, TracE.msglen);\n");
	    TAB(1); ODB_fprintf(cfp,"}\n");
	    NL(1);

	    if (!merge_table_indices) {
	      for (i=0; i<nfrom; i++) {
		char *s = pview->from[i]->table->name;
		if (pview->active[i]) { 
		  TAB(1); 
		  ODB_fprintf(cfp, "ALLOC(P->Index_%s, CountPrS); P->Allocated_%s = 1;\n", s, s); 
		}
	      } /* for (i=0; i<nfrom; i++) */
	    }
	    else {
	      /* In index allocation take into account the merging of 
		 certain ALIGNed (or -A) table indices */

	      TAB(1); ODB_fprintf(cfp,"/* Index merge requested via '-O3 -m' options */\n");

	      /* Masters first */
	      for (i=0; i<nfrom; i++) {
		char *master = pview->from[i]->table->name;
		if (pview->active[i] && !pview->merged_with[i]) { 
		  TAB(1); 
		  ODB_fprintf(cfp, "ALLOC(P->Index_%s, CountPrS); P->Allocated_%s = 1;\n", 
			  master, master); 
		}
	      } /* for (i=0; i<nfrom; i++) */

	      /* Slaves last */
	      for (i=0; i<nfrom; i++) {
		char *master = pview->from[i]->table->name;
		if (pview->active[i] && pview->merged_with[i]) { 
		  char *slave = pview->merged_with[i];
		  TAB(1); 
		  ODB_fprintf(cfp, "P->Index_%s = P->Index_%s; P->Allocated_%s = 0;\n", 
			  master, slave, master); 
		}
	      } /* for (i=0; i<nfrom; i++) */
	    }
	    NL(1);

	    if (nuniqueby > 0) {
	      TAB(1); ODB_fprintf(cfp,"codb_hash_reset_();\n");
	      NL(1);
	    }

	    TAB(1); ODB_fprintf(cfp,"if (do_trace && CountPrS > 0) {\n");
	    TAB(2); ODB_fprintf(cfp,"TracE.msg = MsG[2];\n");
	    TAB(2); ODB_fprintf(cfp,"TracE.msglen = strlen(MsG[2]);\n");
	    TAB(2); ODB_fprintf(cfp,"TracE.args[2] = 0;\n");
	    TAB(2); ODB_fprintf(cfp,"TracE.mode = 1;\n");
	    TAB(2); ODB_fprintf(cfp,"codb_trace_(&TracE.handle, &TracE.mode,\n");
	    TAB(4); ODB_fprintf(cfp,"TracE.msg, TracE.args, &TracE.numargs, TracE.msglen);\n");
	    TAB(1); ODB_fprintf(cfp,"}\n");
	    NL(1);

	    TAB(1); ODB_fprintf(cfp,"if (CountPrS > 0) {\n");
	    TAB(2); ODB_fprintf(cfp,"CountPoS = PoS_V_%s(\n",name);
	    TAB(3); ODB_fprintf(cfp,"it,\n");
	    TAB(3); ODB_fprintf(cfp,"PEinfo,\n");

	    for (i=0; i<nfrom; i++) {
	      char *s = pview->from[i]->table->name;
	      TAB(3); ODB_fprintf(cfp,"P->T_%s->Nrows",s);
	      if (pview->active[i]) {
		ODB_fprintf(cfp,", P->Index_%s",s);
	      }
	      ODB_fprintf(cfp,"%s",(i<nfrom-1) ? ",\n" : "");
	    }

	    init_list(NULL);
	    ZEROIT(done, 0, nall);

	    for (i=nselect_all; i<nall; i++) {
	      char *tag = pview->tag[i];
	      char *ptype;
	      char *pvar;
	      char *ptable;
	      char *p;
	      int plen;

	      if (!tag) continue;

	      (void) ODB_split(tag, &ptype, &pvar, NULL, &ptable);
	      
	      plen = strlen(pvar) + strlen(ptable) + 10;
	      ALLOC(p, plen);
	      sprintf(p, "P->T_%s->%s", ptable, pvar);

	      if (!in_list(p)) {
		add_list(p);
		ODB_fprintf(cfp,",\n");
		TAB(3); ODB_fprintf(cfp,"UseDSlong(P->T_%s, %s, %s, %s)", ptable, odb_label, ptype, p);
		done[i] = 1;
	      }

	      FREE(p);
	      FREE(ptype);
	      FREE(pvar);
	      FREE(ptable);
	    }

	    destroy_list();

	    ODB_fprintf(cfp,", P); } else { CountPoS = CountPrS; }\n");
	    NL(1);

	    if (nuniqueby > 0) {
	      TAB(1); ODB_fprintf(cfp,"codb_hash_init_();\n");
	      TAB(1); ODB_fprintf(cfp,"codb_hash_unset_lock_();\n");
	      NL(1);
	    }

	    TAB(1); ODB_fprintf(cfp,"if (do_trace && CountPoS > 0) {\n");
	    TAB(2); ODB_fprintf(cfp,"TracE.args[2] = CountPoS;\n");
	    TAB(2); ODB_fprintf(cfp,"TracE.mode = 0;\n");
	    TAB(2); ODB_fprintf(cfp,"codb_trace_(&TracE.handle, &TracE.mode,\n");
	    TAB(4); ODB_fprintf(cfp,"TracE.msg, TracE.args, &TracE.numargs, TracE.msglen);\n");
	    TAB(1); ODB_fprintf(cfp,"}\n");
	    NL(1);

	    TAB(1); ODB_fprintf(cfp,"if (CountPrS != CountPoS) {\n");
	    TAB(2); ODB_fprintf(cfp,"char msg[%d];\n",MAXLINE);
	    TAB(2); 
	    ODB_fprintf(cfp,
		    "sprintf(msg,\"CountPrS=%%d differs from CountPoS=%%d in Sel_V_%s()\",CountPrS,CountPoS);\n",
		    name);
	    TAB(2); ODB_fprintf(cfp,"codb_abort_func_(msg,strlen(msg));\n");
	    TAB(1); ODB_fprintf(cfp,"}\n");
	    NL(1);
	    
	    /* TAB(1); ODB_fprintf(cfp,"if (getenv(\"ODB_DEBUG_PRINT_INDEX\")) {\n"); */
	    TAB(1); ODB_fprintf(cfp,"if (ODB_debug_print_index()) {\n");
	    TAB(2); ODB_fprintf(cfp,"int poolno = P->PoolNo;\n");
	    TAB(2); ODB_fprintf(cfp,"int myproc = 0;\n");
	    TAB(2); ODB_fprintf(cfp,"int it = 0;\n");
	    TAB(2); ODB_fprintf(cfp,"codb_procdata_(&myproc, NULL, NULL, &it, NULL);\n");
	    for (i=0; i<nfrom; i++) {
	      char *s = pview->from[i]->table->name;
	      if (pview->active[i]) {
		TAB(2); 
		ODB_fprintf(cfp,"DEBUG_PRINT_INDEX(stdout, myproc, it, poolno, %s, %s, CountPrS);\n", s, name);
	      }
	    }
	    TAB(1); ODB_fprintf(cfp,"}\n");
	    NL(1);

	    TAB(1); ODB_fprintf(cfp,"P->Nrows = CountPrS;\n");
	    TAB(1); ODB_fprintf(cfp,"return CountPrS;\n");
	    ODB_fprintf(cfp,"}\n");
	    NL(1);

	    for (j=0; j<ntypes_view; j++) {
	      char *pKey = Key[j];
	      char *pExtType = ExtType[j];

	      if (!typemask[j]) continue;

	      /* GET function for VIEW */

	      init_list(NULL);
	      
	      for (i=0; i<nselect; i++) {
		char *p;
		char *define = pview->def_get[i];
		
		ALLOC(p, strlen(define) + 3);
		sprintf(p, "/%s/", define);
		
		if (!in_list(p)) {
		  char *call_arg = pview->call_arg[i];
		  char *pvar = NULL;
		  char *ptype = NULL;
		  
		  (void) ODB_split(call_arg, &ptype, &pvar, NULL, NULL);
		  
		  vector_loop(cfp, 0);
		  ODB_fprintf(cfp, 
			  "DefineGatherGet_VIEW(%s, %s, %s, %s, %s, %s)\n",
			  pKey, pExtType, name, ptype, define, pvar);
		  
		  FREE(pvar);
		  FREE(ptype);
		  
		  add_list(p);
		}
		
		FREE(p);
	      }
	      NL(1);

	      destroy_list();

	      ODB_fprintf(cfp,"PRIVATE int\n%sGet_V_%s(void *V, %s D[],\n",
		      pKey, name, pExtType);
	      TAB(1); ODB_fprintf(cfp,"int LdimD, int Nrows, int Ncols,\n");
	      TAB(1); ODB_fprintf(cfp,"int ProcID, const int Flag[])\n{\n");

	      TAB(1); ODB_fprintf(cfp,"VIEW_%s *P = V;\n",name);
	      TAB(1); ODB_fprintf(cfp,"int Count = MIN(Nrows, P->Nrows);\n");
	      TAB(1); ODB_fprintf(cfp,"int K1 = 0, K2 = Count;\n");
	      TAB(1); ODB_fprintf(cfp,"int Npes = P->Npes;\n");
	      TAB(1); ODB_fprintf(cfp,"FILE *do_trace = ODB_trace_fp();\n");
	      NL(1);

	      TAB(1); 
	      ODB_fprintf(cfp,
		      "if (ProcID > 0 && ProcID <= Npes && P->NrowVec && P->NrowOffset) {\n");
	      TAB(2); ODB_fprintf(cfp,"K1 = P->NrowOffset[ProcID-1];\n");
	      TAB(2); ODB_fprintf(cfp,"K2 = K1 + P->NrowVec[ProcID-1];\n");
	      TAB(1); ODB_fprintf(cfp,"}\n");
	      NL(1);

	      for (i=0; i<nselect; i++) {
		int ifrom = pview->table_index[i];
		ODB_Table *from = pview->from[ifrom];
		char *tname = from->table->name;
		char *tag = pview->tag[i];
		char *define = pview->def_get[i];
		char *ptype = NULL;
		char *pvar = NULL;
		
		(void) ODB_split(tag, &ptype, &pvar, NULL, NULL);
		
		TAB(1); 
		ODB_fprintf(cfp,
			"Call_GatherGet_VIEW(%s, %s, %d, %s, %s, %s, K1, K2, %s, D, %s);\n",
			odb_label, pKey, i+1, name, ptype, define, tname, pvar);

		FREE(pvar);
		FREE(ptype);
	      }
	      NL(1);

	      TAB(1); ODB_fprintf(cfp,"return K2-K1;\n");
	      ODB_fprintf(cfp,"}\n");
	      NL(1);	    

	      /* PUT function for VIEW */

	      init_list(NULL);
	      
	      for (i=0; i<nselect; i++) {
		if (!pview->readonly[i]) {
		  char *p;
		  char *define = pview->def_put[i];
		  
		  ALLOC(p, strlen(define) + 3);
		  sprintf(p, "/%s/", define);
		  
		  if (!in_list(p)) {
		    char *call_arg = pview->call_arg[i];
		    char *pvar = NULL;
		    char *ptype = NULL;
		    
		    (void) ODB_split(call_arg, &ptype, &pvar, NULL, NULL);
		    
		    vector_loop(cfp, 0);
		    ODB_fprintf(cfp, 
			    "DefineScatterPut_VIEW(%s, %s, %s, %s, %s, %s)\n",
			    pKey, pExtType, name, ptype, define, pvar);
		    
		    FREE(pvar);
		    FREE(ptype);
		    
		    add_list(p);
		  }

		  FREE(p);
		}
	      } /* for (i=0; i<nselect; i++) */
	      NL(1);

	      destroy_list();

	      if (!pview->all_readonly) {
		ODB_fprintf(cfp,"PRIVATE int\n%sPut_V_%s(void *V, const %s D[],\n",
			pKey, name, pExtType);
		TAB(1); ODB_fprintf(cfp,"int LdimD, int Nrows, int Ncols,\n");
		TAB(1); ODB_fprintf(cfp,"int ProcID, const int Flag[])\n{\n");
		
		TAB(1); ODB_fprintf(cfp,"VIEW_%s *P = V;\n",name);
		TAB(1); ODB_fprintf(cfp,"int Count = MIN(Nrows, P->Nrows);\n");
		TAB(1); ODB_fprintf(cfp,"int K1 = 0, K2 = Count;\n");
		TAB(1); ODB_fprintf(cfp,"int Npes = P->Npes;\n");
		TAB(1); ODB_fprintf(cfp,"FILE *do_trace = ODB_trace_fp();\n");
		NL(1);
		
		TAB(1); 
		ODB_fprintf(cfp,"if (ProcID > 0 && ProcID <= Npes && P->NrowVec && P->NrowOffset) {\n");
		TAB(2); ODB_fprintf(cfp,"K1 = P->NrowOffset[ProcID-1];\n");
		TAB(2); ODB_fprintf(cfp,"K2 = K1 + P->NrowVec[ProcID-1];\n");
		TAB(1); ODB_fprintf(cfp,"}\n");
		NL(1);
		
		for (i=0; i<nselect; i++) {
		  if (!pview->readonly[i]) {
		    int ifrom = pview->table_index[i];
		    ODB_Table *from = pview->from[ifrom];
		    char *tname = from->table->name;
		    char *tag = pview->tag[i];
		    char *define = pview->def_put[i];
		    char *ptype = NULL;
		    char *pvar = NULL;
		    
		    (void) ODB_split(tag, &ptype, &pvar, NULL, NULL);
		    
		    TAB(1); 
		    ODB_fprintf(cfp,
			    "Call_ScatterPut_VIEW(%s, %s, %d, %s, %s, %s, K1, K2, %s, %s, D);\n",
			    odb_label, pKey, i+1, name, ptype, define, tname, pvar);
		    
		    FREE(pvar);
		    FREE(ptype);
		  }
		} /* for (i=0; i<nselect; i++) */
		NL(1);
		
		TAB(1); ODB_fprintf(cfp,"return K2-K1;\n}\n");
		NL(1);
	      } /* if (!pview->all_readonly) */
	    }/* for (j=0; j<ntypes_view; j++) */

	    /* Dimension function for VIEW */

	    ODB_fprintf(cfp,
		    "PRIVATE void\nDim_V_%s(void *V, int *Nrows, int *Ncols, int *Nrowoffset, int ProcID)\n{\n",name);
	    TAB(1); ODB_fprintf(cfp,"VIEW_%s *P = V;\n",name);
	    TAB(1); ODB_fprintf(cfp,"int Npes = P->Npes;\n");
	    TAB(1); ODB_fprintf(cfp,"if (Nrows) {\n");
	    TAB(2); ODB_fprintf(cfp,"*Nrows = (ProcID > 0 && ProcID <= Npes && P->NrowVec) ?\n");
	    TAB(4); ODB_fprintf(cfp,"P->NrowVec[ProcID-1] : P->Nrows;\n");
	    TAB(1); ODB_fprintf(cfp,"}\n");
	    TAB(1); ODB_fprintf(cfp,"if (Ncols) *Ncols = P->Ncols;\n");
	    TAB(1); ODB_fprintf(cfp,"if (Nrowoffset) {\n");
	    TAB(2); ODB_fprintf(cfp,"*Nrowoffset = (ProcID > 0 && ProcID <= Npes && P->NrowOffset) ?\n");
	    TAB(4); ODB_fprintf(cfp,"P->NrowOffset[ProcID-1] : 0;\n");
	    TAB(1); ODB_fprintf(cfp,"}\n");
	    ODB_fprintf(cfp,"}\n");
	    NL(1);

	    /* Removing and deallocating VIEW */

	    ODB_fprintf(cfp,
		    "PRIVATE void \nSwapout_V_%s(void *T, int free_str)\n{\n",
		    name);
	    TAB(1); ODB_fprintf(cfp,"VIEW_%s *P = T;\n",name);

	    TAB(1); ODB_fprintf(cfp,"FREE(P->NrowVec);\n");
	    TAB(1); ODB_fprintf(cfp,"FREE(P->NrowOffset);\n");
	    TAB(1); ODB_fprintf(cfp,"P->Npes = 0;\n");

	    for (i=0; i<nfrom; i++) {
	      char *s = pview->from[i]->table->name;
	      if (pview->active[i]) { TAB(1); ODB_fprintf(cfp,"FREEINDEX(%s);\n",s); }
	    }

	    TAB(1); ODB_fprintf(cfp,"P->Nrows = 0;\n");

	    ODB_fprintf(cfp,"}\n");
	    NL(1);
    

	    /* VIEW SQL */

	    ODB_fprintf(cfp, "PRIVATE int\nSql_V_%s(\n", name);
	    TAB(1); ODB_fprintf(cfp, "FILE *fp, int mode, ");
	    TAB(1); ODB_fprintf(cfp, "const char *prefix, const char *postfix, char **sqlout)\n{\n");
	    TAB(1); ODB_fprintf(cfp, "int rc = 0;\n");
	    TAB(1); ODB_fprintf(cfp, "if (fp) {\n");
	    TAB(2); ODB_fprintf(cfp, "int j=0;\n");
	    TAB(2); ODB_fprintf(cfp, "const char *s;\n");
	    TAB(2); ODB_fprintf(cfp, "while ((s = sql_%s[j]) != NULL) {\n", odb_label);
	    TAB(3); ODB_fprintf(cfp, "fprintf(fp,\"%%s%%s%%s\",\n");
	    TAB(5); ODB_fprintf(cfp, "prefix ? prefix : \"\", s,\n");
	    TAB(5); ODB_fprintf(cfp, "postfix ? postfix : \"\\n\"); j++;\n");
	    TAB(2); ODB_fprintf(cfp, "} /* while ... */\n");
	    TAB(2); ODB_fprintf(cfp, "rc = j;\n");
	    TAB(1); ODB_fprintf(cfp, "}\n");
	    TAB(1); ODB_fprintf(cfp, "if (sqlout) *sqlout = NULL; /* Not implemented */\n");
	    TAB(1); ODB_fprintf(cfp, "return rc;\n");
	    ODB_fprintf(cfp, "}\n");
	    NL(1);

	    /* Sorting keys */

	    ODB_fprintf(cfp,
		    "PRIVATE int *\nSortKeys_V_%s(void *V, int *NSortKeys)\n{\n",
		    name);
	    TAB(1); ODB_fprintf(cfp,"VIEW_%s *P = V;\n",name);
	    TAB(1); ODB_fprintf(cfp,"if (NSortKeys) *NSortKeys = P->NSortKeys;\n");
	    TAB(1); ODB_fprintf(cfp,"return P->SortKeys;\n");
	    ODB_fprintf(cfp,"}\n");
	    NL(1);

	    /* Inquire update status per column of SQL */

	    ODB_fprintf(cfp,
		    "PRIVATE int \nUpdateInfo_V_%s(void *V, const int *ncols, int can_UPDATE[])\n{\n",
		    name);
	    TAB(1); ODB_fprintf(cfp,"VIEW_%s *P = V;\n",name);
	    TAB(1); ODB_fprintf(cfp,"int j, Ncols = *ncols;\n");
	    TAB(1); ODB_fprintf(cfp,"Ncols = MIN(Ncols, P->Ncols);\n");
	    TAB(1); ODB_fprintf(cfp,"for (j=0; j<Ncols; j++) can_UPDATE[j] = P->can_UPDATE[j];\n");
	    TAB(1); ODB_fprintf(cfp,"return Ncols;\n");
	    ODB_fprintf(cfp,"}\n");
	    NL(1);

	    /* Get indices */

	    ODB_fprintf(cfp,
		    "PRIVATE int *\nGetIndex_V_%s(void *V, const char *Table, int *Nidx)\n{\n",
		    name);
	    TAB(1); ODB_fprintf(cfp,"VIEW_%s *P = V;\n",name);
	    TAB(1); ODB_fprintf(cfp,"int Dummy = 0;\n");
	    TAB(1); ODB_fprintf(cfp,"int *Nlen = Nidx ? Nidx : &Dummy;\n");
	    for (i=0; i<nfrom; i++) {
	      char *s = pview->from[i]->table->name;
	      if (pview->active[i]) { 
		TAB(1); 
		ODB_fprintf(cfp,
			"if (strequ(Table,\"%s\")) { *Nlen = P->Nrows; return P->Index_%s; }\n",s,s); 
	      }
	    }
	    TAB(1); ODB_fprintf(cfp,"return NULL;\n");
	    ODB_fprintf(cfp,"}\n");
	    NL(1);

	    ODB_fprintf(cfp,
		    "PRIVATE int\nPutIndex_V_%s(void *V, const char *Table, int Nidx, int idx[], int by_address)\n{\n",
		    name);
	    TAB(1); ODB_fprintf(cfp,"/* *** Warning: This is a VERY DANGEROUS routine -- if misused !!! */\n");
	    TAB(1); ODB_fprintf(cfp,"VIEW_%s *P = V;\n",name);
	    TAB(1); ODB_fprintf(cfp,"int rc = 0;\n");
	    for (i=0; i<nfrom; i++) {
	      char *s = pview->from[i]->table->name;
	      if (pview->active[i]) { 
		TAB(1); ODB_fprintf(cfp,"if (strequ(Table,\"%s\")) {\n",s);
		TAB(2); ODB_fprintf(cfp,"FREEINDEX(%s); /* !!! Got possibly rid of an existing good index !!!*/\n",s);
		TAB(2); ODB_fprintf(cfp,"if (by_address) {\n");
		TAB(3); ODB_fprintf(cfp,"P->Index_%s = idx; P->Allocated_%s = 0;\n",s,s);
		TAB(2); ODB_fprintf(cfp,"} else { int j;\n");
		TAB(3); ODB_fprintf(cfp,"ALLOC(P->Index_%s, Nidx); P->Allocated_%s = 1;\n",s,s);
		TAB(3); ODB_fprintf(cfp,"for (j=0; j<Nidx; j++) P->Index_%s[j] = idx[j];\n",s);
		TAB(2); ODB_fprintf(cfp,"}\n");
		TAB(2); ODB_fprintf(cfp,"P->Nrows = Nidx; /* !!! Resets Nrows just like that !!! */\n");
		TAB(2); ODB_fprintf(cfp,"{ /* Perform delayed load of this table -- if necessary */\n");
		TAB(3); ODB_fprintf(cfp,"int Nbytes = 0;\n");
		TAB(3); ODB_fprintf(cfp,"if (!P->T_%s->Is_loaded) {\n",s);
		TAB(4); ODB_fprintf(cfp,
				"Call_TABLE_Load(%s, P->T_%s->Funcs->data, P->T_%s->Funcs->load, P->T_%s->Funcs->is_considered);\n",
				s,s,s,s);
		TAB(3); ODB_fprintf(cfp,"}\n");
		TAB(2); ODB_fprintf(cfp,"}\n");
		TAB(2); ODB_fprintf(cfp,"return Nidx;\n");
		TAB(1); ODB_fprintf(cfp,"}\n");
	      }
	    }
	    TAB(1); ODB_fprintf(cfp,"return rc;\n");
	    ODB_fprintf(cfp,"}\n");
	    NL(1);

	    /* PE-info */

	    ODB_fprintf(cfp,"PRIVATE void\nPEinfo_V_%s(void *V, ODB_PE_Info *PEinfo)\n{\n",name);
	    TAB(1); ODB_fprintf(cfp,"VIEW_%s *P = V;\n",name);
	    TAB(1); ODB_fprintf(cfp,"if (PEinfo) {\n");
	    TAB(2); ODB_fprintf(cfp,"PEinfo->addr = NULL;\n");
	    TAB(2); ODB_fprintf(cfp,"PEinfo->varname = NULL;\n");
	    TAB(2); ODB_fprintf(cfp,"PEinfo->varname_len = 0;\n");
	    TAB(2); ODB_fprintf(cfp,"PEinfo->npes = P->Npes;\n");
	    TAB(2); ODB_fprintf(cfp,"PEinfo->nrowvec = P->NrowVec;\n");
	    TAB(2); ODB_fprintf(cfp,"PEinfo->replicate_PE = P->Replicate_PE;\n");
	    TAB(1); ODB_fprintf(cfp,"}\n");
	    ODB_fprintf(cfp,"}\n");
	    NL(1);

	    /* Initialization function for VIEW (table pointers are resolved at Create_Pool) */

	    ODB_fprintf(cfp,
		    "PRIVATE void *\nInit_V_%s(void *V, ODB_Pool *Pool, int Dummy1, int Dummy2, int it)\n{\n",
		    name);
	    TAB(1); ODB_fprintf(cfp,"VIEW_%s *P = V;\n",name);
	    TAB(1); ODB_fprintf(cfp,"int PoolNo = Pool->poolno;\n");
	    TAB(1); ODB_fprintf(cfp,"ODB_Funcs *pf;\n");
	    TAB(1); ODB_fprintf(cfp,"static boolean s2d_init = 0;\n");
	    TAB(1); ODB_fprintf(cfp,"/* static boolean added_vars = 0; */\n");
	    TAB(1); ODB_fprintf(cfp,"if (!P) ALLOC(P, 1);\n");
	    TAB(1); ODB_fprintf(cfp,"if (!s2d_init) { S2D_init(); s2d_init = 1; }\n");
	    TAB(1); ODB_fprintf(cfp,"P->PoolNo = PoolNo;\n");
	    TAB(1); ODB_fprintf(cfp,"P->Ncols = %d;\n",nselect);
	    TAB(1); ODB_fprintf(cfp,"P->Nrows = 0;\n");
	    /* TAB(1); ODB_fprintf(cfp,"P->MaxRows = 0;\n"); */

	    TAB(1); ODB_fprintf(cfp,"P->USD_symbols = %d;\n",pcond_USD_symbols);

	    TAB(1); ODB_fprintf(cfp,"P->Replicate_PE = 0;\n");
	    TAB(1); ODB_fprintf(cfp,"P->Npes = 0;\n");
	    TAB(1); ODB_fprintf(cfp,"P->NrowVec = NULL;\n");
	    TAB(1); ODB_fprintf(cfp,"P->NrowOffset = NULL;\n");

	    TAB(1); ODB_fprintf(cfp,"P->NSortKeys = %d;\n",pview->norderby);
	    if (pview->norderby > 0) {
	      for (i=0; i<pview->norderby; i++) {
		TAB(1); 
		ODB_fprintf(cfp,"P->SortKeys[%d] = %d;\n",
			i,pview->mkeys[i]);
	      }
	    }
	    else {
	      TAB(1); ODB_fprintf(cfp,"P->SortKeys = NULL;\n");
	    }

	    for (i=0; i<nselect; i++) {
	      TAB(1); 
	      ODB_fprintf(cfp,"P->can_UPDATE[%d] = %d; /* %s */\n",
		      i,
		      pview->readonly[i] ? 0 : 1,
		      pview->tag[i]);
	    }

	    TAB(1); ODB_fprintf(cfp,"{\n");
	    TAB(2); ODB_fprintf(cfp,"ODB_Pool *p = Pool;\n");

	    for (i=0; i<nfrom; i++) {
	      char *s = pview->from[i]->table->name;
	      TAB(2); ODB_fprintf(cfp,"P->T_%s = NULL;\n",s);
	      TAB(2); ODB_fprintf(cfp,"FORFUNC {\n");
	      TAB(3); ODB_fprintf(cfp,"if (pf->is_table && strequ(pf->name,\"@%s\"))\n",s);
	      TAB(4); ODB_fprintf(cfp,"{ P->T_%s = pf->data; break; }\n",s);
	      TAB(2); ODB_fprintf(cfp,"}\n");
	    }
	    TAB(1); ODB_fprintf(cfp,"}\n");
	    
	    for (i=0; i<nfrom; i++) {
	      char *s = pview->from[i]->table->name;
	      if (pview->active[i]) { 
		TAB(1); ODB_fprintf(cfp,"P->Index_%s = NULL;\n",s); 
		TAB(1); ODB_fprintf(cfp,"P->Allocated_%s = 0;\n",s); 
	      }
	    }

	    TAB(1); ODB_fprintf(cfp,"ALLOC(pf, 1);\n");

	    /* TAB(1); ODB_fprintf(cfp,"pf->handle = INTADDR(Init_V_%s);\n",name); */
	    TAB(1); ODB_fprintf(cfp,"pf->it = it;\n");
	    TAB(1); ODB_fprintf(cfp,"{ static char s[] = \"%s\"; pf->name = s; }\n",name);
	    TAB(1); ODB_fprintf(cfp,"pf->data = P;\n");
	    TAB(1); ODB_fprintf(cfp,"pf->pool = Pool;\n");
	    TAB(1); ODB_fprintf(cfp,"pf->is_table = 0;\n");
	    TAB(1); ODB_fprintf(cfp,"pf->is_considered = 0;\n");
	    TAB(1); ODB_fprintf(cfp,"pf->ncols = P->Ncols;\n");

	    TAB(1); ODB_fprintf(cfp,"pf->tableno = 0;\n");
	    TAB(1); ODB_fprintf(cfp,"pf->rank = 0;\n");
	    TAB(1); ODB_fprintf(cfp,"pf->wt = 0;\n");

	    TAB(1); ODB_fprintf(cfp,"pf->tags = V_%s_TAG;\n",name);
	    TAB(1); ODB_fprintf(cfp,"pf->preptags = V_%s_PREPTAG;\n",name);
	    TAB(1); ODB_fprintf(cfp,"pf->ntag = nV_%s_TAG;\n",name);
	    TAB(1); ODB_fprintf(cfp,"pf->npreptag = nV_%s_PREPTAG;\n",name);
	    TAB(1); ODB_fprintf(cfp,"pf->nmem = nV_%s_MEM;\n",name);
	    
	    TAB(1); ODB_fprintf(cfp,"pf->init = Init_V_%s;\n",name);
	    TAB(1); ODB_fprintf(cfp,"pf->swapout = Swapout_V_%s;\n",name);
	    TAB(1); ODB_fprintf(cfp,"pf->dim = Dim_V_%s;\n",name);
	    TAB(1); ODB_fprintf(cfp,"pf->sortkeys = SortKeys_V_%s;\n",name);
	    TAB(1); ODB_fprintf(cfp,"pf->update_info = UpdateInfo_V_%s;\n",name);
	    TAB(1); ODB_fprintf(cfp,"pf->getindex = GetIndex_V_%s;\n",name);
	    TAB(1); ODB_fprintf(cfp,"pf->putindex = PutIndex_V_%s;\n",name);
	    TAB(1); ODB_fprintf(cfp,"pf->peinfo = PEinfo_V_%s;\n",name);
	    TAB(1); ODB_fprintf(cfp,"pf->select = Sel_V_%s;\n",name);
	    TAB(1); ODB_fprintf(cfp,"pf->remove = NULL;\n");
	    TAB(1); ODB_fprintf(cfp,"pf->cancel = Ccl_V_%s;\n",name);

	    for (j=0; j<ntypes; j++) {
	      char *pKey = Key[j];
	      if (typemask[j]) {
		TAB(1); ODB_fprintf(cfp,"pf->%sget = %sGet_V_%s;\n", 
				pKey, pKey, name);
		if (pview->all_readonly) {
		  TAB(1); ODB_fprintf(cfp,"pf->%sput = NULL; /* All view entries read-only */\n", 
				  pKey);
		}
		else {
		  TAB(1); ODB_fprintf(cfp,"pf->%sput = %sPut_V_%s;\n", 
				  pKey, pKey, name);
		}
	      }
	      else {
		TAB(1); ODB_fprintf(cfp,"pf->%sget = NULL; /* no dbmgr allowed for this type */\n", 
				pKey);
		TAB(1); ODB_fprintf(cfp,"pf->%sput = NULL; /* no dbmgr allowed for this type */\n", 
				pKey);
	      }
	    }
	    
	    TAB(1); ODB_fprintf(cfp,"pf->load = NULL;\n");
	    TAB(1); ODB_fprintf(cfp,"pf->store = NULL;\n");
	    TAB(1); ODB_fprintf(cfp,"pf->pack = NULL;\n");
	    TAB(1); ODB_fprintf(cfp,"pf->unpack = NULL;\n");
	    TAB(1); ODB_fprintf(cfp,"pf->sql = Sql_V_%s;\n",name);
	    TAB(1); ODB_fprintf(cfp,"pf->has_select_distinct = %d;\n",(int)pview->select_distinct);

	    TAB(1); ODB_fprintf(cfp,"pf->next = NULL;\n");

	    TAB(1); ODB_fprintf(cfp,"P->Funcs = pf;\n");
	    TAB(1); ODB_fprintf(cfp,"P->Handle = P->Funcs->pool->handle;\n");
	    
	    (void) assign_USD_symbols(NULL, pcond, 0, 0, NULL, name); /* Reset flags */

	    if (has_USD_symbols > 0) {
	      /* Set-symbols */
	      ODB_Symbol *psym;

	      TAB(1); ODB_fprintf(cfp,"/* if (!added_vars) */ {\n");

	      init_list(NULL);

	      if (pcond_USD_symbols > 0) {
		/* Give priority to WHERE-symbols over other symbols */
		(void) assign_USD_symbols(cfp, pcond, 2, 3, name, name);
	      } /* if (pcond_USD_symbols > 0) */

	      for (psym = ODB_start_symbol(); psym != NULL; psym = psym->next) {
		if (psym->kind == ODB_USDNAME && psym->only_view) {
		  if (DONE_SYM(psym->flag, 4)) {
		    char *s = psym->name;
		    if (!in_list(s)) {
		      TAB(2);
		      ODB_fprintf(cfp,"Pool->add_var(\"%s\", \"%s\", \"%s\", it, USD_%s_%s);\n",
			      odb_label, s, name ? name : "???", s+1, odb_label);
		    }
		  } /* if (DONE_SYM(psym->flag, 4)) */
		}
		if (psym->kind == ODB_USDNAME) {
		  RESET_SYM(psym->flag, 4); /* Reset for subsequent uses */
		}
	      }

	      destroy_list();

	      TAB(2); ODB_fprintf(cfp,"/* added_vars = 1; */\n");
	      TAB(1); ODB_fprintf(cfp,"}\n");
	    } /* if (has_USD_symbols > 0) */
	      
	    
	    TAB(1); ODB_fprintf(cfp,"return P;\n");
	    ODB_fprintf(cfp,"}\n");
	    NL(1);

	    ODB_fprintf(cfp,"/* *************** End of VIEW \"%s\" *************** */\n",name);
	    NL(1);

	    FREE(done);

	    ODB_fprintf(cfp,
		    "PUBLIC ODB_Funcs *\nAnchor2%s(void *V, ODB_Pool *pool, int *nviews, int it)\n{\n",
		    dofunc);
	    TAB(1); ODB_fprintf(cfp,"VIEW_%s *P = V;\n",name);
	    TAB(1); ODB_fprintf(cfp,"ODB_Funcs *pf;\n");
	    TAB(1); ODB_fprintf(cfp,"if (!P) P = Init_V_%s(NULL, pool, -1, -1, it);\n",name);
	    TAB(1); ODB_fprintf(cfp,"if (nviews) *nviews = 1;\n");
	    TAB(1); ODB_fprintf(cfp,"pf = P->Funcs;\n");
	    TAB(1); ODB_fprintf(cfp,"return pf;\n");
	    ODB_fprintf(cfp,"}\n");

	    FREE(dofunc);

	    FCLOSE(fpview);
	  } /* if (nfrom > 0) */
	} /* if (pview) */ 

	cfp = ODB_popFILE();
      }
      break;

    default:
      SETMSG3("DDL-source line#%d: Key '%s' (%d) not implemented\n",
	      lineno, ODB_keymap(what), what);
      YYerror(msg);
      break;
    } /* switch (what) */
  }
}



PUBLIC ODB_Filelist *
genc(Boolean views_only)
{
  FILE *cfp = NULL;

  {
    char *p;
    int len;

    len = strlen(odb_label);

    if (views_only) {
      fphdr = fpdevnull;
      fptable = fpdevnull;
    }
    else {
      ALLOC(p, len + 5);
      sprintf(p, "%s.h", odb_label);
      fphdr = FOPEN(p, "w");
      FREE(p);

      ALLOC(p, len + 3);
      sprintf(p, "%s.c", odb_label);
      fptable = FOPEN(p, "w");
      FREE(p);
    }
  }
  
  cfp = fphdr;

  if (!views_only) { /* Part#1 */
    char *odb_h = strrchr(ODB_H,'/');
    if (odb_h) odb_h++; else odb_h = ODB_H;

    ODB_fprintf(cfp,"#ifndef ODB_GENCODE\n");
    ODB_fprintf(cfp,"#define ODB_GENCODE 1\n");
    ODB_fprintf(cfp,"#endif\n");
    NL(1);

#ifdef INLINE_ODB_H
    ODB_fprintf(cfp,"#ifdef ODB_H\n");
    ODB_fprintf(cfp,"#include \"%s\"\n",odb_h);
    ODB_fprintf(cfp,"#else\n");
    NL(1);
    ODB_fprintf(cfp,"/* Start of include '%s' */\n",ODB_H);
    NL(1);
    {
      if (ODB_copyfile(cfp, ODB_H, NULL, NULL, 0) <= 0) {
	SETMSG1("Problems with master include file '%s'",ODB_H);
	YYerror(msg);
      }
    }
    NL(1);
    ODB_fprintf(cfp,"/* End of include '%s' */\n",ODB_H);
    NL(1);
    ODB_fprintf(cfp,"#endif /* ifdef ODB_H */\n");
#else
    ODB_fprintf(cfp,"#include \"%s\"\n",odb_h);
#endif
    NL(1);

    ODB_fprintf(cfp,"#define ODB_LABEL    \"%s\"\n",odb_label);
    NL(1);

    /* Table hierarchy */
    if (table_hier && ODB_ntables > 0) {
      int j;
      int len = 10;
      ODB_fprintf(cfp,
		  "/* ----- Table hierarchy (= the default scanning order) : # of tables = %d\n",
		  ODB_ntables);
      NL(1);
      for (j=0; j<ODB_ntables; j++) {
	ODB_Table *ptable = table_hier[j];
	int len_t = strlen(ptable->table->name);
	len = MAX(len, len_t);
      }
      TAB(1);
      ODB_fprintf(cfp,"%10s    %*s : %10s   %s\n",
		  "Rank#", len, "Table", "Order#", "Weight");
      TAB(1);
      ODB_fprintf(cfp,"%10s    %*s : %10s   %s\n",
		  "-----", len, "-----", "------", "------");
      for (j=0; j<ODB_ntables; j++) {
	ODB_Table *ptable = table_hier[j];
	TAB(1);
	ODB_fprintf(cfp,"%10d    %*s : %10d   %.6f\n",
		    ptable->rank, len, ptable->table->name,
		    ptable->tableno, ptable->wt);
      }
      NL(1);
      ODB_fprintf(cfp,"   ----- End of table hierarchy ----- */\n"); 
      NL(1);
    } /* if (table_hier && ODB_ntables > 0) */

    /* One common function to print flags-file */

    ODB_fprintf(cfp,"PUBLIC void %s_print_flags_file(void);\n",odb_label);
    NL(1);

    ODB_fprintf(cfp,"#if defined(ODB_MAINCODE)\n");
    NL(1);
    write_setsymbols(cfp, "PUBLIC", 0);
    ODB_fprintf(cfp,"#endif /* defined(ODB_MAINCODE) */\n");
    NL(1);

    /* Just in case there are no views, which would have invoked ... */
    ODB_link_massage();

    /* Write alias types only */
    {
      ODB_Cmd *pcmd;
      for (pcmd = ODB_start_cmd(); pcmd != NULL; pcmd = pcmd->next) {
	ODB_Tree *pnode = pcmd->node;
	if (pnode) {
	  if (pnode->what == ODB_TYPE) {
	    dump_c(cfp, pcmd->lineno, pcmd->node);
	    NL(1);
	  }
	} /* if (pnode) */
      } /* for (pcmd = ODB_start_cmd(); pcmd != NULL; pcmd = pcmd->next) */
    }
    
    /* Create data structures */
    {
      ODB_Table *ptable;
      Boolean done_INT = 0;
      Boolean done_UINT = 0;
      Boolean done_DBL = 0;
      
      init_list(NULL);
      
      for (ptable = ODB_start_table(); ptable != NULL; ptable = ptable->next) {
	int j, nsym = ptable->nsym;
	
	for (j=0; j<nsym; j++) {
	  char *p;
	  ODB_Type *ptype = ptable->type[j];
	  /* ODB_Symbol *psym = ptable->sym[j]; */
	  char *type = get_typename(ptype);
	  
	  ALLOC(p, strlen(type) + 3);
	  sprintf(p, "/%s/", type);
	  
	  if (!in_list(p)) {
	    char *ftype = NULL;
	    int pmethod = get_PKmethod(type, &ftype, NULL);
	    
	    add_list(p);
	    ODB_fprintf(cfp,"DefineDS(%s);\n",type);
	    
	    if (pmethod == 0) {
	      ODB_fprintf(cfp,"DS_DummyPacks(%s, %s, %s)\n",odb_label,ftype,type);
	    }
	    else {
	      if      (!done_INT  && strequ(ftype,"INT")) {
		ODB_fprintf(cfp,"#define %s_pack_%s ODB_pack_%s\n",odb_label,ftype,ftype);
		ODB_fprintf(cfp,"#define %s_unpack_%s ODB_unpack_%s\n",odb_label,ftype,ftype);
		done_INT = 1;
	      }
	      else if (!done_UINT && strequ(ftype,"UINT")) {
		ODB_fprintf(cfp,"#define %s_pack_%s ODB_pack_%s\n",odb_label,ftype,ftype);
		ODB_fprintf(cfp,"#define %s_unpack_%s ODB_unpack_%s\n",odb_label,ftype,ftype);
		done_UINT = 1;
	      }
	      else if (!done_DBL  && strequ(ftype,"DBL")) {
		ODB_fprintf(cfp,"#define %s_pack_%s ODB_pack_%s\n",odb_label,ftype,ftype);
		ODB_fprintf(cfp,"#define %s_unpack_%s ODB_unpack_%s\n",odb_label,ftype,ftype);
		done_DBL = 1;
	      }
	    }
	    ODB_fprintf(cfp,"DS_Unpacking(%s, %s, %s)\n", odb_label, ftype, type); 
	    ODB_fprintf(cfp,"DS_Packing(%s, %s, %s)\n", odb_label, ftype, type); 
	    NL(1);
	    
	    FREE(ftype);
	  }
	  
	  FREE(p);
	} /* for (j=0; j<nsym; j++) */
      }
      
      destroy_list();
    }
    NL(1);
  }  /* if (!views_only) { -- Part#1 */

  /* Write statements (type, table, view etc. defs) */
  
  cfp = fptable;
    
  ODB_fprintf(cfp,"#define ODB_MAINCODE 1\n");
  NL(1);
  set_optlevel(cfp, 0);
  ODB_fprintf(cfp,"#include \"%s.h\"\n",odb_label);
  NL(1);
  ODB_fprintf(cfp,"/* Compilation options used :\n%s",ARGH);
  process_one_tables(cfp, "\n\t ","");
  ODB_fprintf(cfp,"\n\n*/\n\n");
  NL(1);
    
  {
    ODB_Cmd *pcmd;
    for (pcmd = ODB_start_cmd(); pcmd != NULL; pcmd = pcmd->next) {
      dump_c(cfp, pcmd->lineno, pcmd->node);
    }
  }

  if (!views_only) { /* Part#2 */
    /* Write the "odb_label" specific information */

    /* Printing of flags-file */

    ODB_fprintf(cfp,
	    "PUBLIC void \n%s_print_flags_file(void)\n{\n", odb_label);
    TAB(1); ODB_fprintf(cfp,"int rc = 0, io = -1;\n");
    TAB(1); ODB_fprintf(cfp,"FILE *fp = NULL;\n");
    TAB(1); 
    ODB_fprintf(cfp,
	    "cma_open_(&io, \"%s.flags\", \"w\", &rc, strlen(\"%s.flags\"), strlen(\"w\"));\n",
	    odb_label, odb_label);
    TAB(1); ODB_fprintf(cfp, "if (rc != 1) return; /* multi-bin file ==> forget flags-file */\n");
    TAB(1); ODB_fprintf(cfp, "fp = CMA_get_fp(&io);\n");
    TAB(1); ODB_fprintf(cfp, "if (!fp) return; /* pointer NULL ==> forget the flags-file ;-( */\n");
    if (!reset_align_issued) {
      /* grep for lines starting with "-A" */
      if (ODB_grepfile(cfp, "^-A",
		       "$ODB_COMPILER_FLAGS", 
		       "  fprintf(fp,\"%s\\n\",\"", "\");", 1) < 0) { 
	/* < 0, not <= 0 to allow file '/dev/null' in $ODB_COMPILER_FLAGS */
	char *env = getenv("ODB_COMPILER_FLAGS");
	SETMSG1("Problems accessing $ODB_COMPILER_FLAGS-file '%s'", env ? env : "");
	YYerror(msg);
      }
    }
    if (!reset_onelooper_issued) {
      /* grep for lines starting with "-1" */
      if (ODB_grepfile(cfp, "^-1",
		       "$ODB_COMPILER_FLAGS", 
		       "  fprintf(fp,\"%s\\n\",\"", "\");", 1) < 0) { 
	/* < 0, not <= 0 to allow file '/dev/null' in $ODB_COMPILER_FLAGS */
	char *env = getenv("ODB_COMPILER_FLAGS");
	SETMSG1("Problems accessing $ODB_COMPILER_FLAGS-file '%s'", env ? env : "");
	YYerror(msg);
      }
    }
    if (one_tables) {
      process_one_tables(cfp,"  fprintf(fp,\"","\\n\");\n");
    }
    TAB(1); ODB_fprintf(cfp, "cma_close_(&io, &rc);\n");
    ODB_fprintf(cfp,"}\n");
    NL(1);

    /* Add funcs */
    
    ODB_fprintf(cfp,
	    "PRIVATE int \nCreate_Funcs(ODB_Pool *pool, int is_new, int io_method, int it)\n{\n");
    TAB(1); ODB_fprintf(cfp,"int nfuncs = 0;\n");
    TAB(1); ODB_fprintf(cfp,"ODB_Funcs *pf;\n");
    
    {
      ODB_Table *ptable;
      
      /* Declare tables */
      
      for (ptable = ODB_start_table(); ptable != NULL; ptable = ptable->next) {
	char *name = ptable->table->name;
	TAB(1); ODB_fprintf(cfp,"TABLE_%s *T_%s = %s_Init_T_%s(NULL, pool, is_new, io_method, it);\n",
			name, name, odb_label, name);
      }
    }
    
    NL(1);
    
    /* Setup and alloc function table entries */
    
    { /* Add table funcs */
      ODB_Table *ptable;
      
      for (ptable = ODB_start_table(); ptable != NULL; ptable = ptable->next) {
	char *name = ptable->table->name;
	/* int nsym = ptable->nsym; */
	/* int j; */
	
	TAB(1); ODB_fprintf(cfp,"pf = T_%s->Funcs;\n",name);
	TAB(1); ODB_fprintf(cfp,"nfuncs = ODB_add_funcs(pool, pf, it);\n");
      }
    }
    
    NL(1);
    TAB(1); ODB_fprintf(cfp,"return nfuncs;\n");
    ODB_fprintf(cfp,"}\n");
    NL(1);

    /* Establish the data "load" and "store" -functions for the pool */
    
    /* Load */
    
    {
      ODB_Table *ptable;
      
      ODB_fprintf(cfp,"PRIVATE int\nLoad_Pool(ODB_Pool *P)\n{\n");
      TAB(1); ODB_fprintf(cfp,"int rc = 0;\n");
      TAB(1); ODB_fprintf(cfp,"int Nbytes = 0;\n");
      TAB(1); ODB_fprintf(cfp,"ODB_Funcs *pf = P->funcs;\n");
      NL(1);
      
      /* Read tables */
      
      for (ptable = ODB_start_table(); ptable != NULL; ptable = ptable->next) {
	char *s = ptable->table->name;
	TAB(1); 
	ODB_fprintf(cfp,
		"Call_TABLE_Load(%s, pf->data, pf->load, pf->is_considered); pf = pf->next;\n", s);
      }

      TAB(1); ODB_fprintf(cfp,"return (rc < 0) ? rc : Nbytes;\n");
      ODB_fprintf(cfp,"}\n");
      NL(1);
    }
  
    /* Store */
    
    {
      ODB_Table *ptable;
      
      ODB_fprintf(cfp,"PRIVATE int\nStore_Pool(const ODB_Pool *P)\n{\n");
      TAB(1); ODB_fprintf(cfp,"int rc = 0;\n");
      TAB(1); ODB_fprintf(cfp,"int Nbytes = 0;\n");
      TAB(1); ODB_fprintf(cfp,"ODB_Funcs *pf = P->funcs;\n");
      NL(1);
      
      /* Write tables */
      
      for (ptable = ODB_start_table(); ptable != NULL; ptable = ptable->next) {
	char *s = ptable->table->name;
	TAB(1); 
	ODB_fprintf(cfp,
		"Call_TABLE_Store(%s, pf->data, pf->store, pf->is_considered); pf = pf->next;\n", s);
      }

      TAB(1); ODB_fprintf(cfp,"return (rc < 0) ? rc : Nbytes;\n");
      ODB_fprintf(cfp,"}\n");
      NL(1);
    }
  }  /* if (!views_only) { -- Part#2 */

  if (fphdr != fpdevnull) FCLOSE(fphdr);

  if (views_only) {
    if (fptable != fpdevnull) FCLOSE(fptable);
    goto finish;
  }

  /* Anchor-function to bind the database dynamically with
     its create, load and store functions */

  cfp = fptable;

  ODB_fprintf(cfp,
	  "PUBLIC ODB_Funcs *\nAnchor2%s(void *V, ODB_Pool *pool, int *ntables, int it)\n{\n",
	  odb_label);
  TAB(1); ODB_fprintf(cfp,"/* static boolean added_vars = 0; */\n");
  TAB(1); ODB_fprintf(cfp,"ODB_Anchor_Funcs *func = V;\n");
  TAB(1); ODB_fprintf(cfp,"ODB_Pool *p = pool;\n");
  NL(1);

  TAB(1); 
  ODB_fprintf(cfp,
	  "/* A special case : ntables not a NULL => return no. of tables */\n");
  TAB(1); ODB_fprintf(cfp,"if (ntables) {\n");
  /* Fixed no. of TABLEs for this definition */
  {
    int ntables = 0;
    ODB_Table *ptable;
    
    for (ptable = ODB_start_table(); ptable != NULL; ptable = ptable->next) {
      ntables++;
    }
    TAB(2); ODB_fprintf(cfp,"*ntables = %d;\n",ntables);
  }

  TAB(2); ODB_fprintf(cfp,"return NULL;\n");
  TAB(1); ODB_fprintf(cfp,"}\n");

  TAB(1); ODB_fprintf(cfp,"func->create_funcs = Create_Funcs;\n");
  TAB(1); ODB_fprintf(cfp,"func->load         = Load_Pool;\n");
  TAB(1); ODB_fprintf(cfp,"func->store        = Store_Pool;\n");
  NL(1);

  /* Set-symbols */
  TAB(1); ODB_fprintf(cfp,"/* if (!added_vars) */ {\n");
  {
    ODB_Symbol *psym;
    for (psym = ODB_start_symbol(); psym != NULL; psym = psym->next) {
      if (psym->kind == ODB_USDNAME) {
	char *s = psym->name;
	char *tmp;
	ALLOC(tmp, strlen(s+1) + 5);
	sprintf(tmp, "USD_%s", s+1);
	TAB(2); ODB_fprintf(cfp,
			"p->add_var(p->dbname, \"%s\", NULL, it, %s_%s);\n",
			s, tmp, odb_label);
	FREE(tmp);
      }
    }
  }
  TAB(2); ODB_fprintf(cfp,"/* added_vars = 1; */\n");
  TAB(1); ODB_fprintf(cfp,"}\n");
  NL(1);
      
  TAB(1); ODB_fprintf(cfp,"return NULL;\n");
  ODB_fprintf(cfp,"}\n");

  if (fptable != fpdevnull) FCLOSE(fptable);


 finish:

  if (!views_only) {

    /* Create setup file for subsequent uses */

    extern char *IOresolve_env(const char *str); /* from libioassign.a */
    ODB_Table *ptable;
    char *setup_file = getenv("ODB_SETUP_FILE");
    char *params, *maxproc;
    char *odb_ld, *odb_libs;
    char *shell;
    Boolean opened = 0;
    FILE *fp = stderr;
    
    if (setup_file) {
      char *file = IOresolve_env(setup_file);
      fp = strequ(file,"/dev/null") ? NULL : FOPEN(file, "w");
      if (!fp) {
	fp = stderr;
	if (!strequ(file,"/dev/null")) perror(file);
      }
      else {
	fprintf(stderr,"Creating ODB setup-file '%s' ...\n",file);
	opened = 1;
      }
      FREE(file);
    }

    odb_ld = getenv("ODB_LD");
    odb_ld = odb_ld ? STRDUP(odb_ld) : STRDUP("");

    odb_libs = getenv("ODB_LIBS");
    odb_libs = odb_libs ? STRDUP(odb_libs) : STRDUP("");

    shell = getenv("ODB_SETUP_SHELL");
    if (!shell) shell = getenv("SHELL");
    shell = shell ? STRDUP(shell) : STRDUP("/bin/ksh");
   
    ODB_fprintf(fp,"#!%s\n",shell);
    if (strstr(shell,"/ksh")) {
      ODB_fprintf(fp,"%sexport ODB_LD=\"%s\"\n",
	      strlen(odb_ld) > 0 ? "" : "# ",
	      odb_ld);
      ODB_fprintf(fp,"%sexport ODB_LIBS=\"%s\"\n",
	      strlen(odb_libs) > 0 ? "" : "# ",
	      odb_libs);
    }
    else if (strstr(shell,"/sh")) {
      ODB_fprintf(fp,"%sODB_LD=\"%s\"; export ODB_LD\n",
	      strlen(odb_ld) > 0 ? "" : "# ",
	      odb_ld);
      ODB_fprintf(fp,"%sODB_LIBS=\"%s\"; export ODB_LIBS\n",
	      strlen(odb_libs) > 0 ? "" : "# ",
	      odb_libs);
    }
    else {
      ODB_fprintf(fp,"%ssetenv ODB_LD \"%s\"\n",
	      strlen(odb_ld) > 0 ? "" : "# ",
	      odb_ld);
      ODB_fprintf(fp,"%ssetenv ODB_LIBS \"%s\"\n",
	      strlen(odb_libs) > 0 ? "" : "# ",
	      odb_libs);
    }

    params = getenv("ODB_IOASSIGN_PARAMS");
    params = params ? STRDUP(params) : STRDUP("");

    /* Value for the following variable doesn't matter anymore (since 30R2 onwards) */
    maxproc = getenv("ODB_IOASSIGN_MAXPROC");
    maxproc = maxproc ? STRDUP(maxproc) : STRDUP("64");

    ODB_fprintf(fp,
	    "ioassign -s -a \\$ODB_SRCPATH_%s/%s.dd %s\n",
	    odb_label,odb_label,odb_label);

    ODB_fprintf(fp,
	    "ioassign -s -a \\$ODB_SRCPATH_%s/%s.sch %s.sch\n",
	    odb_label,odb_label,odb_label);

    ODB_fprintf(fp,
	    "ioassign -s %s -a \\$ODB_SRCPATH_%s/%s.iomap %s.iomap\n",
	    params, odb_label,odb_label,odb_label);

    ODB_fprintf(fp,
	    "ioassign -s -a \\$ODB_SRCPATH_%s/%s.flags %s.flags\n",
	    odb_label,odb_label,odb_label);

    for (ptable = ODB_start_table(); ptable != NULL; ptable = ptable->next) {
      char *s = ptable->table->name;

      ODB_fprintf(fp,
	      "ioassign -s %s -a \\$ODB_SRCPATH_%s/dca/%s.dca %s.%s.dca\n",
	      params,
	      odb_label, s,
	      odb_label, s);
    }

    for (ptable = ODB_start_table(); ptable != NULL; ptable = ptable->next) {
      char *s = ptable->table->name;

      ODB_fprintf(fp,
	      "ioassign -s %s -a \\$ODB_SRCPATH_%s/idx/%s.idx %s.%s.idx\n",
	      params,
	      odb_label, s,
	      odb_label, s);
    }

    for (ptable = ODB_start_table(); ptable != NULL; ptable = ptable->next) {
      char *s = ptable->table->name;

      ODB_fprintf(fp,
	      "ioassign -s -n %s %s -a \\$ODB_DATAPATH_%s/%%d/%s %s.%s.%%d\n",
	      maxproc, params,
	      odb_label, s,
	      odb_label, s);
    }

    if (opened) FCLOSE(fp);

    ALLOC(flist, 1);
    flist->filename = STRDUP(odb_label);
    flist->create_so = 1;
    flist->next = NULL;
    if (!flist_start) {
      flist_start = flist;
    }
    else {
      flist_last->next = flist;
    }
    flist_last = flist;

    FREE(odb_ld);
    FREE(odb_libs);
    FREE(shell);
    FREE(params);
    FREE(maxproc);
  }

  if (genstatic) {
    ODB_View *pview;
    char *pstatic, *p;
    FILE *cfp;
    int viewlen = 0;
    extern int Ccompile_Sstatic_stubb;
    
    extern int file_exist_(const char *s);
    int len = strlen(odb_label);

    ALLOC(p, len + 9);
    sprintf(p,"%s_Sstatic", odb_label);

    if (Ccompile_Sstatic_stubb) {
      ALLOC(flist, 1);
      flist->filename = STRDUP(p);
      flist->create_so = 0;
      flist->next = NULL;
      if (!flist_start) {
	flist_start = flist;
      }
      else {
	flist_last->next = flist;
      }
      flist_last = flist;
    }

    ALLOC(pstatic, strlen(p) + 3);
    sprintf(pstatic,"%s.c", p);

    if (incremental) {
      if (file_exist_(pstatic)) {
	extern int rename_file_(const char *, const char *);
	char *newname = NULL;
	ALLOC(newname, strlen(pstatic) + 5);
	sprintf(newname,"%s.old",pstatic);
	if (rename_file_(pstatic,newname) != 0) {
	  incremental = 0; /* Rename failed, but we don't want to abort */
	}
	FREE(newname);
      }
      else {
	incremental = 0;
      }
    }

    cfp = FOPEN(pstatic, "w");
    FREE(p);

    ODB_fprintf(cfp,"#define ODB_GENCODE 0\n");
    
    set_optlevel(cfp, 0);
    ODB_fprintf(cfp,"#include \"%s.h\"\n",odb_label);

    NL(1);

    ODB_fprintf(cfp,"PUBLIC void %s_static_init() {\n",odb_label);
    ODB_fprintf(cfp,"ODB_ANCHOR(%s);\n",odb_label);

    viewlen = 0;
    for (pview = ODB_start_view(); pview != NULL; pview = pview->next) {
      char *name = pview->view->name;
      ODB_fprintf(cfp,"ODB_ANCHOR_VIEW(%s, %s );\n",odb_label,name);
      viewlen += strlen(name) + 1;
    }

    if (incremental && viewlen > 0) {
      /* Strip away those views that were just recompiled */
      char *cmd = NULL;
      char *delim = "(";
      FCLOSE(cfp);
      viewlen += 2 * strlen(pstatic) + 256;
      ALLOC(cmd, viewlen);

      if (verbose) {
	sprintf(cmd,"ls -l %s.old",pstatic);
        fprintf(stderr,"## Executing: %s\n",cmd);
	system(cmd);
      }

      if (verbose) {
	sprintf(cmd,"wc -l %s.old",pstatic);
	fprintf(stderr,"## Executing: %s\n",cmd);
	system(cmd);
      }

      sprintf(cmd,"egrep ODB_ANCHOR_VIEW %s.old | egrep -v ' ",pstatic);
      for (pview = ODB_start_view(); pview != NULL; pview = pview->next) {
	char *name = pview->view->name;
	strcat(cmd,delim);
	strcat(cmd,name);
	delim = "|";
      }
      delim = ") ' >> ";
      strcat(cmd,delim);
      strcat(cmd,pstatic);
      if (verbose) fprintf(stderr,"## Executing\n\t%s\n",cmd);
      system(cmd);
      FREE(cmd);
      {
	extern char *IOresolve_env(const char *str); /* from libioassign.a */
	char *pfile = IOresolve_env(pstatic);
	cfp = fopen(pfile,"a");
	ODB_fprintf(cfp,"}\n");
	fclose(cfp);
	FREE(pfile);
      }
    }
    else {
      ODB_fprintf(cfp,"}\n");
      FCLOSE(cfp);
    }

    FREE(pstatic);
  }

  return flist_start;
}
