
/* tree.c */

#include "defs.h"
#include "magicwords.h"

extern Boolean verbose;
extern int reorder_tables;

/* PRIVATE int GP_Counter = 0; */
PRIVATE int GP_Counter = -1; /* Get & Put counter for def_get & def_put */

PUBLIC  Boolean ODB_tables_done = 0;

PUBLIC  Boolean ODB_in_tabledef = 0;
PUBLIC  Boolean has_USD_symbols = 0;

PUBLIC int ODB_nsymbols = 0;
PUBLIC int ODB_nUSDsymbols = 0;
PUBLIC int ODB_nHASHsymbols = 0;
PUBLIC int ODB_ntypes = 0;
PUBLIC int ODB_ntables = 0;
PUBLIC int ODB_nviews = 0;
PUBLIC int ODB_nnodes = 0;
PUBLIC int ODB_hollerith_strings = 0;
PUBLIC Boolean ODB_has_links = 0;

PRIVATE ODB_Symbol *first_symbol      = NULL;
PRIVATE ODB_Symbol *last_symbol = NULL;

PRIVATE ODB_Type *first_type      = NULL;
PRIVATE ODB_Type *last_type = NULL;

PRIVATE ODB_Table *first_table      = NULL;
PRIVATE ODB_Table *last_table = NULL;

PUBLIC ODB_Table **table_hier = NULL;

PRIVATE ODB_View *first_view      = NULL;
PRIVATE ODB_View *last_view = NULL;

/* Registered functions */

PRIVATE struct {
  char *name;
  int numargs;
} funcs[] = {
  "WildCard", 2,
  "touch", 1,
  "Unique", -1,
  "InList", -1,
  "NotInList", -1,
  "InFile", 2,
  "NotInFile", 2,
  "maxcount", 1,
  "maxrows", 0,
  "twindow", 6,
  "tdiff", 4,
  "paral", 2,
  "abs", 1,
  "max", 2,
  "min", 2,
  "cos", 1,
  "sin", 1,
  "tan", 1,
  "acos", 1,
  "asin", 1,
  "atan", 1,
  "atan2", 2,
  "cosh", 1,
  "sinh", 1,
  "tanh", 1,
  "sqrt", 1,
  "mod", 2,
  "pow", 2,
  "exp", 1,
  "log", 1,
  "ln", 1,
  "lg", 1,
  "log10", 1,
  "floor", 1,
  "trunc", 1,
  "ceil", 1,
  "ldexp", 2,
  "rad", 5,
  "dist", 5,
  "distance", 4,
  "km", 4,
  "ibits", 3,
  "degrees", 1,
  "deg2rad", 1,
  "rad2deg", 1,
  "radians", 1,
  "circle", 5,
  "int", 1,
  "nint", 1,
  "uint", 1,
  "float", 1,
  "dble", 1,
  "strequal", 2,
  "user0", 0,
  "user1", 1,
  "user2", 2,
  "user3", 3,
  "user4", 4,
  "user5", 5,
  "debug_print", 1,
  NULL
};

PRIVATE struct {
  char *name;
  int   token_def;
} keyword[] = {
  "number", ODB_NUMBER,
  "symref", ODB_NAME,
  "$symref", ODB_USDNAME,
  "#symref", ODB_HASHNAME,
  "hollerith", ODB_STRING,
  "wildcard", ODB_WC_STRING,
  "LIKE", ODB_LIKE,
  "==", ODB_EQ,
  "+", ODB_ADD,
  "-", ODB_SUB,
  "*", ODB_STAR,
  "/", ODB_DIV,
  "", ODB_UNARY_PLUS,
  "-", ODB_UNARY_MINUS,
  "||", ODB_OR,
  "&&", ODB_AND,
  "!", ODB_NOT,
  ">", ODB_GT,
  ">=", ODB_GE,
  "<", ODB_LT,
  "<=", ODB_LE,
  "!=", ODB_NE,
  "set", ODB_SET,
  "typeref", ODB_TYPE,
  "tableref", ODB_TABLE,
  "viewref", ODB_VIEW,
  "function", ODB_FUNC,
  "where_symbol",ODB_WHERE_SYMBOL,
  NULL
};

typedef struct cmptable_t { /* Idea borrowed from yacc.y */
  double wt;
  ODB_Table *p;
} Cmptable_t;

PRIVATE int cmptable(const Cmptable_t *a, const Cmptable_t *b) { /* Borrowed from yacc.y */
  if      ( a->wt < b->wt ) return -1;
  else if ( a->wt > b->wt ) return  1;
  else			    return  0;
}

PUBLIC char *
ODB_keymap(int what)
{
  static char unknown[] = "<unknown>";
  int i;
  for (i=0; keyword[i].name != NULL; i++) {
    if (what == keyword[i].token_def) return keyword[i].name;
  }
  return unknown;
}

PUBLIC ODB_Symbol *
ODB_start_symbol() { return first_symbol; }

PUBLIC ODB_Type *
ODB_start_type() { return first_type; }

PUBLIC ODB_Table *
ODB_start_table() { return first_table; }

PUBLIC ODB_View *
ODB_start_view() { return first_view; }

PUBLIC char *
ODB_extract(const char *in, int left_delim, int right_delim)
{
  char *rc = NULL;
  if (in) {
    char *p = STRDUP(in);
    int lenp = strlen(p);
    char *pleft = 
      BETWEEN(left_delim,0,255) ? strchr(p, left_delim) : p - 1;
    rc = STRDUP(in);
    if (pleft) {
      char *pright = NULL;
      pleft++;
      pright = 
	BETWEEN(right_delim,0,255) ? strchr(pleft, right_delim) : &p[lenp];
      if (pright) {
	*pright = '\0';
	FREE(rc);
	rc = STRDUP(pleft);
      }
    } /* if (pleft) */
    FREE(p);
  }

  /*
  if (rc) fprintf(stderr,
		  "ODB_extract: from='%s' with delims %c and %c gives '%s'\n",
		  in, left_delim, right_delim, rc);
		  */

  return rc;
}


PRIVATE void
check_func(const char *name, int numargs)
{
  int i;
  for (i=0; funcs[i].name != NULL; i++) {
    if (strequ(funcs[i].name, name)) {
      if (funcs[i].numargs == -1) return; /* Variable no. of arguments */
      if (funcs[i].numargs == numargs) return;
      SETMSG3("Incorrect no. of args (%d) passed to the function '%s'. Expecting %d.",
	      numargs,name,funcs[i].numargs);
      YYerror(msg);
      break;
    }
  }
  SETMSG1("Unrecognized function '%s'",name);
  YYerror(msg);
}


PRIVATE char *
symref(const ODB_Symbol *p)
{
  char *s, *name = NULL;
  int len = 20;

  if (p) {
    if (p->name) {
      name = p->name;
      len += strlen(name);
    }
  }
  ALLOC(s, len);
  sprintf(s,"[0x%x,'%s']",p,name ? name : NIL);

  return s;
}


PUBLIC void
ODB_print_symbols(FILE *fp)
{
  int j;

  fprintf(fp,"*** ODB_print_symbols() ***\n");

  fprintf(fp,"\tNo. of symbols = %d : kind = ODB_NAME = %d\n",
	  ODB_nsymbols, ODB_NAME);
  fprintf(fp,"\tNo. of $-symbols = %d : kind = ODB_USDNAME = %d\n",
	  ODB_nUSDsymbols, ODB_USDNAME);
  fprintf(fp,"\tNo. of #-symbols = %d : kind = ODB_HASHNAME = %d\n",
	  ODB_nHASHsymbols, ODB_HASHNAME);
  fprintf(fp,"\tNo. of holleriths = %d : kind = ODB_STRING = %d\n",
	  ODB_hollerith_strings, ODB_STRING);
  fprintf(fp,"\tNo. of types   = %d : kind = ODB_TYPE = %d\n",
	  ODB_ntypes, ODB_TYPE);
  fprintf(fp,"\tNo. of tables  = %d : kind = ODB_TABLE = %d\n",
	  ODB_ntables, ODB_TABLE);
  fprintf(fp,"\tNo. of views   = %d : kind = ODB_VIEW = %d\n",
	  ODB_nviews, ODB_VIEW);

  { /* Symbol table */
    ODB_Symbol *p = ODB_start_symbol();
    for (; p != NULL; p = p->next) {
      fprintf(fp,"symref=0x%x: name='%s', kind=(%d,%s), dval=%g, dname='%s', flag=0x%x\n",
	      p, p->name, 
	      p->kind, ODB_keymap(p->kind),
	      p->dval, p->dname ? p->dname : "<UNDEFINED>",
	      p->flag);
    }
  }

  { /* Type definitions */
    ODB_Type *p = ODB_start_type();
    for (; p != NULL; p = p->next) {
      char *s = symref(p->type);
      fprintf(fp,"typeref=0x%x: symref=%s, nsym=%d, no_members=%d, bitstream=%d\n",
	      p, s, p->nsym, (int)p->no_members, (int)p->bitstream);
      FREE(s);

      if (p->nsym > 0) {
	fprintf(fp,"  : symrefs & members=\n");
	for (j=0; j<p->nsym; j++) {
	  s = symref(p->sym[j]);
	  fprintf(fp,"\t%s",s);
	  FREE(s);
	  s = symref(p->member[j]);
	  fprintf(fp," & %s",s);
	  FREE(s);
	  if (p->bitstream) {
	    fprintf(fp," : bit (pos=%d,len=%d)",p->pos[j],p->len[j]);
	  }
	  fprintf(fp,"\n");
	}
      } /* if (p->nsym > 0) */

    }
  }

  { /* Table definitions */
    ODB_Table *p = ODB_start_table();
    for (; p != NULL; p = p->next) {
      char *s = symref(p->table);
      fprintf(fp,"tableref=0x%x: symref=%s, nsym=%d\n",
	      p, s, p->nsym);
      FREE(s);

      if (p->nsym > 0) {
	char **expname = p->expname;
	fprintf(fp,"  : typerefs & symrefs=\n");
	for (j=0; j<p->nsym; j++) {
	  ODB_Type *type = p->type[j];
	  int linkmode;
	  s = symref(type ? type->type : NULL);
	  fprintf(fp,"\t0x%x : %s",type,s);
	  FREE(s);
	  if (expname) {
	    s = expname[j] ? expname[j] : NULL;
	    fprintf(fp," & expname='%s'",s);
	  }
	  s = symref(p->sym[j]);
	  linkmode = p->linkmode[j];
	  fprintf(fp," & %s & linkmode = %d\n",s,linkmode);
	  FREE(s);
	}
      } /* if (p->nsym > 0) */

      if (p->nlink > 0) {
	int nlink = p->nlink; 
	fprintf(fp,"  : nlink=%d\n",nlink);
	for (j=0; j<nlink; j++) {
	  fprintf(fp,"\tlink#%d, linkname='%s' ",j,p->linkname[j]);
	  if (p->link[j]) {
	    fprintf(fp,": tableref=0x%x, symref=%s\n",
		    p->link[j],symref(p->link[j]->table));
	  }
	  else {
	   fprintf(fp,": tableref=UNDEFINED\n"); 
	  }
	}
      } /* if (p->nlink > 0) */

    }
  }

  { /* View definitions */
    ODB_View *p = ODB_start_view();
    for (; p != NULL; p = p->next) {
      char *s = symref(p->view);
      fprintf(fp,"viewref=0x%x: symref=%s\n",p, s);
      FREE(s);
      fprintf(fp,"  : nselect=%d, nselect_all=%d, nfrom=%d, nwhere=%d, norderby=%d",
	      p->nselect, p->nselect_all, p->nfrom, p->nwhere, p->norderby);
      fprintf(fp,", WHERE-code is %s",
	      p->cond ? "present" : "NOT present");
      if (p->cond) fprintf(fp," at 0x%x",p->cond);

      if (p->nselect > 0) {
	fprintf(fp,"  : symrefs(SELECT)=\n");
	for (j=0; j<p->nselect; j++) {
	  s = symref(p->select[j]);
	  fprintf(fp,"\t%s",s);
	  FREE(s);
	  if (p->table_index) {
	    fprintf(fp," : tid = %d", p->table_index[j]);
	  }
	  if (p->tag) {
	    fprintf(fp," : tag = '%s'",p->tag[j] ? p->tag[j] : NIL);
	  }
	  if (p->call_arg) {
	    fprintf(fp," : arg = '%s'",p->call_arg[j] ? p->call_arg[j] : NIL);
	  }
	  if (p->def_put && p->alias_put) {
	    fprintf(fp,"\n\t  : #define %s(d,i) %s",
		    p->def_put[j], p->alias_put[j]);
	  }
	  if (p->def_get && p->alias_get) {
	    fprintf(fp,"\n\t  : #define %s(d,i) %s",
		    p->def_get[j], p->alias_get[j]);
	  }
	  fprintf(fp,"\n");
	}
      } /* if (p->nselect > 0) */

      if (p->nfrom > 0) {
	fprintf(fp,"  : tablerefs(FROM)=\n");
	for (j=0; j<p->nfrom; j++) {
	  ODB_Table *table = p->from[j];
	  s = symref(table ? table->table : NULL);
	  fprintf(fp,"\t0x%x : %s\n",table,s);
	  FREE(s);
	}
      } /* if (p->nfrom > 0) */

      if (p->nwhere > 0) {
	int k;
	fprintf(fp,"  : symrefs(WHERE)=\n");
	for (j=0, k=p->nselect_all; j<p->nwhere; j++, k++) {
	  s = symref(p->where[j]);
	  fprintf(fp,"\t%s",s);
	  FREE(s);
	  if (p->table_index) {
	    fprintf(fp," : table_index = %d", p->table_index[k]);
	  }
	  if (p->tag) {
	    fprintf(fp," : tag = '%s'",p->tag[k] ? p->tag[k] : NIL);
	  }
	  if (p->def_put && p->alias_put) {
	    fprintf(fp,"\n\t  : #define %s(i,d) %s",
		    p->def_put[k]   ? p->def_put[k]   : NIL, 
		    p->alias_put[k] ? p->alias_put[k] : NIL);
	  }
	  if (p->def_get && p->alias_get) {
	    fprintf(fp,"\n\t  : #define %s(i,d) %s",
		    p->def_get[k]   ? p->def_get[k]   : NIL,
		    p->alias_get[k] ? p->alias_get[k] : NIL);
	  }
	  fprintf(fp,"\n");
	}
      } /* if (p->nwhere > 0) */

      if (p->norderby > 0) {
	int k;
	fprintf(fp,"  : symrefs(ORDERBY)=\n");
	for (j=0, k=p->nselect_all+p->nwhere; j<p->norderby; j++, k++) {
	  int key = p->mkeys[j];
	  s = symref(p->orderby[j]);
	  fprintf(fp,"\t%s : sorting key#%d",s,key);
	  FREE(s);
	  if (p->tag) {
	    fprintf(fp," : tag = '%s'",p->tag[k] ? p->tag[k] : NIL);
	  }
	  fprintf(fp,"\n");
	}
      } /* if (p->norderby > 0) */

    }
  }

  fprintf(fp,"*** End of ODB_print_symbols() ***\n");
}

PRIVATE char *
hash_massage(const char *s)
{
  char *p;
  ALLOC(p, strlen(s) + 2);
  sprintf(p,"#%s",s);
  return p;
}

PRIVATE char *
s2d_join(const char *s, int count)
{
  char *p;
  ALLOC(p,strlen(s)+20);
  sprintf(p,"%s%d",s,count);
  return p;
}

PRIVATE char *
s2d_massage(const char *s, int kind)
{
  char *psm, *sm;

  if (kind == ODB_STRING) {
    /* Leading blank removal */
    while (*s) {
      if (*s != ' ') break;
      s++;
    }
  }

  ALLOC(sm, S2DLEN + strlen(s) + 1);
  sprintf(sm,"%s%s",S2D,s);

  if (kind == ODB_STRING) {
    psm = sm + S2DLEN;
    while (*psm) {
      /* Replace non-printables with a question mark */
      if (!isprint(*psm)) *psm = '?';
      psm++;
    }
  }

  return sm;
}


PRIVATE double
s2d(const char *s, int kind)
{
  const int ns = sizeof(double);
  union {
    double dval;
    char   s[sizeof(double)+1];
  } u;
  int len = strlen(s);

  memset(u.s,' ',ns);

  if (len < ns && kind == ODB_STRING) {
    /* Right justify */
    int offset = ns - len;
    strncpy(&u.s[offset],s,len);
  }
  else {
    strncpy(u.s, s, ns);
  }
  u.s[ns] = '\0';

  /* fprintf(stderr,"s2d: in='%s', out='%s'\n",s,u.s); */

  return u.dval;
}


PRIVATE char *
d2s(double d)
{
  const int ns = sizeof(double);
  union {
    double dval;
    char   s[sizeof(double)+1];
  } u;
  u.dval = d;
  u.s[ns] = '\0';
  return STRDUP(u.s);
}


PUBLIC ODB_Symbol *
ODB_lookup(int kind, const char *name, ODB_Symbol *start_symbol)
{
  ODB_Symbol *psym = start_symbol ? start_symbol : ODB_start_symbol();
  if (kind == ODB_STRING || kind == ODB_WC_STRING) {
    for (; psym != NULL; psym = psym->next) {
      if (psym->kind == kind && psym->dname) {
	char *s = s2d_massage(name, kind);
	if (strequ(psym->dname, &s[S2DLEN])) {
	  FREE(s);
	  return psym;
	}
	FREE(s);
      }
    }
  }
  else { /* Speeded up lookup */
    uint hash = ODB_hash(kind, name);
    for (; psym != NULL; psym = psym->next) {
      if (psym->hash == hash && psym->kind == kind && strequ(psym->name, name)) return psym;
    }
  }
  return NULL; /* No symbol found */
}

PUBLIC ODB_Type *
ODB_lookup_type(const char *name, ODB_Type *start_type)
{
  ODB_Type *ptype = start_type ? start_type : ODB_start_type();

  for (; ptype != NULL; ptype = ptype->next) {
    ODB_Symbol *psym = ptype->type;
    if (strequ(psym->name, name)) return ptype;
  }

  return NULL; /* No type found */
}

PUBLIC ODB_Table *
ODB_lookup_table(const char *name, ODB_Table *start_table)
{
  ODB_Table *ptable = start_table ? start_table : ODB_start_table();
  uint hash = ODB_hash(ODB_TABLE, name);
  for (; ptable != NULL; ptable = ptable->next) {
    ODB_Symbol *psym = ptable->table;
    if (psym->hash == hash && strequ(psym->name, name)) return ptable;
  }

  return NULL; /* No table found */
}


PUBLIC Boolean
ODB_in_table(int kind, const char *name, const ODB_Table *ptable, int *index)
{
  /* "name" can be a (a) string "#table_name"
                     (b) column entry name, when kind = ODB_NAME
		     (c) column type name, when kind = ODB_TYPE
  */
  Boolean in_table = 0;

  if (index) *index = -1; /* Not found (or a HASH-symbol) */

  if (name && ptable) {
    if (IS_HASH(name)) {
      char *p = hash_massage(ptable->table->name);
      in_table = strequ(p,name);
      FREE(p);
    }
    else {
      int j, nsym = ptable->nsym;
      for (j=0; j<nsym; j++) {
	ODB_Symbol *psym = (kind == ODB_TYPE) ? ptable->type[j]->type : ptable->sym[j];
	if (psym && strequ(psym->name, name)) {
	  if (index) *index = j;
	  in_table = 1;
	  break;
	}
      } /* for (j=0; j<nsym; j++) */
    }
  }

  return in_table;
}


PUBLIC Boolean
ODB_in_type(const char *name, const ODB_Type *ptype, int *index)
{
  Boolean in_type = 0;

  if (index) *index = -1; /* Not found */

  if (name && ptype) {
    int j, nsym = ptype->nsym;

    for (j=0; j<nsym; j++) {
      ODB_Symbol *psym = ptype->member[j];
      if (strequ(psym->name, name)) {
	if (index) *index = j;
	in_type = 1;
	break;
      }
    } /* for (j=0; j<nsym; j++) */
  }

  return in_type;
}


PUBLIC ODB_View *
ODB_lookup_view(const char *name, ODB_View *start_view)
{
  ODB_View *pview = start_view ? start_view : ODB_start_view();

  for (; pview != NULL; pview = pview->next) {
    ODB_Symbol *psym = pview->view;
    if (strequ(psym->name, name)) return pview;
  }

  return NULL; /* No type found */
}

PUBLIC ODB_Symbol *
ODB_new_symbol(int kind, const char *s)
{
  ODB_Symbol *psym = ODB_lookup(kind, s, NULL);

  if (!psym) {
    Boolean okay = 0;
    okay |= (kind == ODB_NAME);
    okay |= (kind == ODB_STRING);
    okay |= (kind == ODB_WC_STRING);
    okay |= (ODB_in_tabledef && (kind == ODB_TYPE));

    if (!okay) {
      if (strchr(s, '@') || strchr(s, '.')) {
	SETMSG3("Symbol '%s' of kind=(%d,%s) cannot contain \"@\" or \".\"",
		s, kind, ODB_keymap(kind));
	YYerror(msg);
      }
    }

    ALLOC(psym, 1);

    if (first_symbol)  
      last_symbol->next = psym;
    else 
      first_symbol = psym;
    last_symbol = psym;

    psym->kind = kind;

    if (kind == ODB_STRING || kind == ODB_WC_STRING) {
      char *sm = s2d_massage(s, kind);
      psym->name = s2d_join(S2D,ODB_hollerith_strings);
      psym->dname = STRDUP(&sm[S2DLEN]);
      psym->dval = s2d(psym->dname, kind);
      FREE(sm);
    }
    else if (kind == ODB_HASHNAME) {
      psym->name = hash_massage(s+1);
      psym->dname = NULL;
      psym->dval = 0;
    }
    else {
      psym->name = STRDUP(s);
      psym->dname = NULL;
      psym->dval = 0;
    }
    psym->hash = ODB_hash(psym->kind, psym->name);

    if (kind == ODB_USDNAME) has_USD_symbols = 1;

    psym->flag = 0;
    psym->only_view = 0;
    psym->next = NULL;

    if (IS_DOLLAR(s)) {
      psym->only_view = (ODB_tables_done || ODB_ntables > 0);
      ODB_nUSDsymbols++;
    }
    else if (kind == ODB_STRING || kind == ODB_WC_STRING)
      ODB_hollerith_strings++;
    else if (kind == ODB_HASHNAME)
      ODB_nHASHsymbols++;
    else 
      ODB_nsymbols++;
  }

  return psym;
}

PUBLIC ODB_Type *
ODB_new_type(const char *s, Boolean reuse_okay)
{
  ODB_Type *ptype = ODB_lookup_type(s, NULL);

  if (ptype && !reuse_okay) {
    SETMSG1("An attempt to redefine an existing type '%s'",s);
    YYerror(msg);
  }

  if (!ptype) {
    ODB_Symbol *psym = ODB_new_symbol(ODB_TYPE, s);

    ALLOC(ptype, 1);
    
    if (first_type)  
      last_type->next = ptype;
    else 
      first_type = ptype;
    last_type = ptype;
    
    ptype->type = psym;
    ptype->nsym = 0;
    ptype->sym  = NULL;
    ptype->member = NULL;
    
    ptype->bitstream = 0;
    ptype->no_members = 0;
    ptype->processed = 0;
    ptype->pos = NULL;
    ptype->len = NULL;
    
    ptype->next = NULL;

    ODB_ntypes++;
  }    

  return ptype;
}

PUBLIC ODB_Table *
ODB_copy_table(const ODB_Table *from, const char *name)
{
  ODB_Table *p = ODB_lookup_table(name, NULL);

  if (p && name) {
    ODB_Table *ptable = ODB_start_table();
    ODB_Table *prev = NULL;
    
    for (; ptable != NULL; ptable = ptable->next) {
      if (ptable == p) {
	/* The "ptable" becomes obsolete and will be replaced by the "new" */
	ODB_Table *new;
	ALLOC(new, 1);
	/* Copy "from" to "new" ; as-is */
	memcpy(new, from, sizeof(*new));
	/*
	fprintf(stderr,
		"$$$ copy_table: from=('%s' at 0x%x), to='%s' <i.e. '%s' at 0x%x>\n",
		from->table->name, from,
		name,
		ptable->table->name, ptable);
		*/
	/* .. but retain some old entries */
	new->table = ptable->table;
	new->tableno = ptable->tableno;
	new->rank = ptable->rank;
	new->wt = ptable->wt;
	/* correct expanded names */
	{
	  int nsym = new->nsym;
	  int j;
	  ALLOC(new->expname, nsym);
	  for (j=0; j<nsym; j++) {
	    char *x;
	    char *oldname = STRDUP(from->expname[j]);
	    x = strchr(oldname,'@');
	    if (x) {
	      char *newname;
	      int newlen;
	      *++x = '\0';
	      newlen = strlen(oldname) + strlen(name) + 1;
	      ALLOC(newname, newlen);
	      sprintf(newname,"%s%s",oldname,name);
	      new->expname[j] = newname;
	    }
	    else {
	      new->expname[j] = STRDUP(oldname);
	    }
	    FREE(oldname);
	  } /* for (j=0; j<nsym; j++) */
	}
	/* Don't forget to update the chain */
	new->next = ptable->next;
	if (prev) prev->next = new;
	if (ptable == first_table) first_table = new;
	if (ptable == last_table)  last_table = new;
	p = new;
	break;
      }
      prev = ptable;
    } /* for (; ptable != NULL; ptable = ptable->next) */
  } /* if (p) */

  return p;
}

PUBLIC ODB_Table *
ODB_new_table(const char *s, Boolean reuse_okay)
{
  ODB_Table *ptable = ODB_lookup_table(s, NULL);

  if (ptable && !reuse_okay) {
    SETMSG1("An attempt to redefine an existing table '%s'",s);
    YYerror(msg);
  }

  if (ODB_tables_done) {
    SETMSG1("No more table defs allowed after view defs. Occured at table '%s'",s);
    YYerror(msg);
  }

  if (!ptable) {
    ODB_Symbol *psym = ODB_new_symbol(ODB_TABLE, s);

    ALLOC(ptable, 1);

    if (first_table)  
      last_table->next = ptable;
    else 
      first_table = ptable;
    last_table = ptable;

    ptable->table = psym;
    ptable->tableno = ODB_ntables++;
    ptable->rank = ptable->tableno; /* the default in absence of a better value so far */
    ptable->nsym = 0;
    ptable->wt = 0;
    ptable->type = NULL;
    ptable->sym  = NULL;
    ptable->expname = NULL;
    ptable->linktypemask = NULL;
    ptable->nlink = 0;
    ptable->link  = NULL;
    ptable->sharedlink = NULL;
    ptable->sharedlinkname = NULL;
    ptable->any_sharedlinks = 0;

    ptable->next = NULL;
  }    

  return ptable;
}

PUBLIC ODB_View *
ODB_new_view(const char *s, Boolean reuse_okay)
{
  ODB_View *pview = ODB_lookup_view(s, NULL);

  if (pview && !reuse_okay) {
    SETMSG1("An attempt to redefine an existing view '%s'",s);
    YYerror(msg);
  }

  if (!pview) {
    ODB_Symbol *psym = ODB_new_symbol(ODB_VIEW, s);

    ALLOC(pview, 1);

    if (first_view)  
      last_view->next = pview;
    else 
      first_view = pview;
    last_view = pview;

    pview->view    = psym;

    pview->nselect = 0;
    pview->nselect_all = 0;
    pview->select  = NULL;
    pview->select_distinct = 0;

    pview->reorder_tables = reorder_tables;

    pview->nfrom   = 0;
    pview->from    = NULL;
    pview->maxfrom = INT_MAX;
    pview->active  = NULL;
    pview->merged_with = NULL;

    pview->nwhere  = 0;
    pview->where   = NULL;

    pview->nuniqueby = 0;
    pview->uniqueby = NULL;

    pview->norderby = 0;
    pview->orderby = NULL;
    pview->mkeys = NULL;

    pview->table_index = NULL;
    pview->tag = NULL;

    pview->call_arg = NULL;

    pview->def_put = NULL;
    pview->alias_put = NULL;

    pview->def_get = NULL;
    pview->alias_get = NULL;

    pview->cond = NULL;
    pview->andlist = NULL;
    pview->andlen = 0;

    pview->next = NULL;

    ODB_nviews++;
  }    

  return pview;
}

PUBLIC int
ODB_remove_duplicates(SymbolParam_t *in, 
		      int  *table_index,
		      char **tag,
		      char **call_arg,
		      char **def_put,
		      char **alias_put,
		      char **def_get,
		      char **alias_get)
{
  int ndrem = 0;
  if (in) {
    int j;
    int nsym = in->nsym;

    init_list(NULL);
    for (j=0; j<nsym; j++) {
      char *s = tag ? tag[j] : in->sym[j]->name;
      char *p;
      ALLOC(p, strlen(s) + 3);
      sprintf(p, "/%s/", s);
      if (!in_list(p)) {
	add_list(p);
	in->sym[ndrem] = in->sym[j];
	in->readonly[ndrem] = in->readonly[j];
	if (table_index) table_index[ndrem] = table_index[j];
	if (tag) tag[ndrem] = STRDUP(tag[j]);
	if (call_arg) call_arg[ndrem] = STRDUP(call_arg[j]);
	if (def_put) def_put[ndrem] = STRDUP(def_put[j]);
	if (alias_put) alias_put[ndrem] = STRDUP(alias_put[j]);
	if (def_get) def_get[ndrem] = STRDUP(def_get[j]);
	if (alias_get) alias_get[ndrem] = STRDUP(alias_get[j]);
	ndrem++;
      }
      FREE(p);
    }
    destroy_list();

    in->nsym = ndrem;
  }
  return ndrem;
}


PUBLIC Boolean 
ODB_dupl_symbols(ODB_Symbol **psym, int nsym, Boolean extract)
{
  Boolean dupl_exist = 0;
  int dupl_count = 0;
  int j;

  init_list(NULL);

  if (extract) {
    for (j=0; j<nsym; j++) {
      char *name = psym[j]->name;
      if (!strnequ(name,"LINKLEN(",8)) {
	char *s = ODB_extract(name,'(',')');
	char *p;
	
	ALLOC(p, strlen(s) + 3);
	sprintf(p, "/%s/", s);
	
	if (!in_list(p)) {
	  add_list(p);
	  FREE(p);
	}
	else {
	  FREE(p);
	  dupl_count++;
	}

	FREE(s);
      }
    } /* for (j=0; j<nsym; j++) */
  }
  else {
    for (j=0; j<nsym; j++) {
      char *s = psym[j]->name;
      char *p;
      
      ALLOC(p, strlen(s) + 3);
      sprintf(p, "/%s/", s);
      
      if (!in_list(p)) {
	add_list(p);
	FREE(p);
      }
      else {
	FREE(p);
	dupl_count++;
      }
    } /* for (j=0; j<nsym; j++) */
  }

  destroy_list();

  dupl_exist = (dupl_count > 0);

  return dupl_exist;
}


PUBLIC void
ODB_link_massage()
{
  if (!ODB_tables_done) {
    /* Resolve any outstanding links to the other tables */

    ODB_Table *ptable;
    Boolean on_error = 0;
    
    for (ptable = ODB_start_table(); ptable != NULL; ptable = ptable->next) {
      int nlink = ptable->nlink;

      CALLOC(ptable->linktypemask,ODB_ntables);
      
      if (nlink > 0) {
	int j;
	char *tablename = ptable->table->name;

	ODB_has_links = 1;
	
	for (j=0; j<nlink; j++) {
	  char *xx = ptable->linkname[j];
	  char *yy = ptable->sharedlinkname[j];
	  /* fprintf(stderr,"ODB_link_massage(): <%s> : j/nlink=%d,%d : xx='%s', yy='%s'\n",
		  tablename, j,nlink, xx, yy); */
	  if (!ptable->link[j]) {
	    char *linkname = ptable->linkname[j];
	    ODB_Table *p = ODB_lookup_table(linkname, NULL);
	    if (!p) {
	      fprintf(stderr,
		      "Unable to establish a link from table '%s' to the undefined table '%s'\n",
		      tablename, linkname);
	      on_error = 1;
	    }
	    ptable->link[j] = p;
	  } /* if (!ptable->link[j]) */

	  /* Shareable links (if any) */
	  if (ptable->sharedlinkname[j] && !ptable->sharedlink[j]) {
	    char *linkname = ptable->sharedlinkname[j];
	    ODB_Table *p = ODB_lookup_table(linkname, NULL);
	    if (!p) {
	      fprintf(stderr,
		      "Unable to establish shareable link from table '%s' to a non-existent table '%s'\n",
		      tablename, linkname);
	      on_error = 1;
	    }
	    ptable->sharedlink[j] = p;
	  } /* Shareable links (if any) */
	} /* for (j=0; j<nlink; j++) */
      } /* if (nlink > 0) */
    }
    
    if (on_error) YYerror("Table linking failed");

    process_one_tables(NULL,NULL,NULL);

    { 
      /* 
	 Assign weights for use by FROM-stmt based on how the links span 
         Fill in the linktypemask, too 
      */

      ODB_linklist *list = manage_linklist(FUNC_LINKLIST_START,NULL,NULL,0);
      int j;
      double delta_link = 1;
      double delta_align = 1;
      double delta_onelooper = 1;

      for (ptable = ODB_start_table(); ptable != NULL; ptable = ptable->next) {
	int nlink = ptable->nlink;
	if (nlink > 0) {
	  int jtbl = ptable->tableno;
	  for (j=0; j<nlink; j++) {
	    ODB_Table *p = ptable->link[j];
	    p->linktypemask[jtbl] = 4; /* Is behind a link */
	    p->wt += delta_link; /* Increase weight by delta for direct links (on slave-side only) */
	  } /* for (j=0; j<nlink; j++) */
	} /* if (nlink > 0) */
      }

      if (verbose) {
	fprintf(stderr,"Initial weights :\n");
	for (ptable = ODB_start_table(); ptable != NULL; ptable = ptable->next) {
	  fprintf(stderr,"[%d] ptable->table->name = '%s' : initial weight = %.6f\n",
		  ptable->tableno, ptable->table->name, ptable->wt);
	}
      }

      if (list) { /* Indirect LINKs (via ALIGN/ONELOOPER) */
	ODB_Table **ptcache = NULL;
	ALLOC(ptcache,ODB_ntables);
	while (list) {
	  if (list->n_rhs > 0 && 
	      (list->type == 1 || list->type == 2)) {
	    int n = 0;

	    { /* Calculate n (= count of existing tables) and 
		 fill ptcache (= participating & existing tables) */
	      struct _rhs_t *first_rhs = list->rhs;
	      ptable = ODB_lookup_table(list->lhs, NULL);
	      if (ptable) ptcache[n++] = ptable;
	      while (first_rhs) {
		ptable = ODB_lookup_table(first_rhs->name, NULL);
		if (ptable) ptcache[n++] = ptable;
		first_rhs = first_rhs->next;
	      } /* while (first_rhs) */
	    }

	    if (n > 1) {
	      int j1, j2, jtbl;
	      if (list->type == 2) { /* ALIGN'ed (or -A) tables */
		/* 
		   Add delta-weight to BOTH tables' weights, but make sure
		   you do this only once, since there maybe redundant
		   -A or ALIGN-statements for a subset of tables; like
		   -Aa=(b,c,d)
		   -Ab=(c,d)
		*/
		for (j1=0; j1<n; j1++) {
		  ptable = ptcache[j1];
		  jtbl = ptable->tableno;
		  for (j2=j1+1; j2<n; j2++) {
		    ODB_Table *p = ptcache[j2];
		    int jj = p->tableno;
		    if ((ptable->linktypemask[jj] & list->type) != list->type) { /* "master" */
		      ptable->wt += delta_align;
		      ptable->linktypemask[jj] |= list->type; /* No more updates for this */
		    }
		    if ((p->linktypemask[jtbl] & list->type) != list->type) { /* "slave" */
		      p->wt += delta_align;
		      p->linktypemask[jtbl] |= list->type; /* No more updates for this */
		    }
		  } /* for (j2=j1+1; j2<n; j2++) */
		} /* for (j1=0; j1<n; j1++) */
	      }
	      else if (list->type == 1) { /* ONELOOPER's (or -1) tables */
		/*
		  Add delta-weight to slave-table only and also make sure
		  this is done only once (the reason is the same as with ALIGN).
		  Also add delta-weight only if master & slave have a true "LINK-manship"
		  i.e. linktype[] & 4 at slave is equal to 4
		*/
		for (j1=0; j1<n; j1++) {
		  ptable = ptcache[j1];
		  jtbl = ptable->tableno;
		  for (j2=j1+1; j2<n; j2++) {
		    ODB_Table *p = ptcache[j2];
		    int jj = p->tableno;
		    if ((ptable->linktypemask[jj] & list->type) != list->type) {
		      if ((ptable->linktypemask[jj] & 4) == 4) { /* I'm slave */
			ptable->wt += delta_onelooper;
			ptable->linktypemask[jj] |= list->type; /* No more updates for this */
		      }
		    }
		    if ((p->linktypemask[jtbl] & list->type) != list->type) {
		      if ((p->linktypemask[jtbl] & 4) == 4) { /* I'm slave */
			p->wt += delta_onelooper;
			p->linktypemask[jtbl] |= list->type; /* No more updates for this */
		      }
		    }
		  } /* for (j2=j1+1; j2<n; j2++) */
		} /* for (j1=0; j1<n; j1++) */
	      } /* if (list->type == 2) ... else if (list->type == 1) ... */
	    } /* if (n > 1) */
	  } /* if (list->n_rhs > 0 && ... */
	  list = list->next;
	} /* while (list) */
	FREE(ptcache);
      } /* if (list) */

      /* Now make sure that ALIGNed tables have themselves the same weight
	 Iterate until convergence (as in "final order" below) */
      {
	int changed;
	int iter = 0;
	const int maxiter = 2 * ODB_ntables;
	do {
	  changed = 0;
	  list = manage_linklist(FUNC_LINKLIST_START,NULL,NULL,0);
	  if (list) {
	    ODB_Table **ptcache = NULL;
	    ALLOC(ptcache,ODB_ntables);
	    while (list) {
	      if (list->n_rhs > 0 && 
		  list->type == 2) { /* 2 --> consider ALIGNed (or -A) tables only */
		int n = 0;
		
		{ /* Calculate n (= count of existing tables) and 
		     fill ptcache (= participating & existing tables) */
		  struct _rhs_t *first_rhs = list->rhs;
		  ptable = ODB_lookup_table(list->lhs, NULL);
		  if (ptable) ptcache[n++] = ptable;
		  while (first_rhs) {
		    ptable = ODB_lookup_table(first_rhs->name, NULL);
		    if (ptable) ptcache[n++] = ptable;
		    first_rhs = first_rhs->next;
		  } /* while (first_rhs) */
		}

		if (n > 1) {
		  int jtbl;
		  double maxwt = 0; /* Puts tables lower in the hierarchy */
		  for (jtbl=0; jtbl<n; jtbl++) {
		    ODB_Table *p = ptcache[jtbl];
		    maxwt = MAX(maxwt,p->wt);
		  } /* for (jtbl=0; jtbl<n; jtbl++) */
		  for (jtbl=0; jtbl<n; jtbl++) {
		    ODB_Table *p = ptcache[jtbl];
		    if (p->wt != maxwt) {
		      p->wt = maxwt;
		      changed++;
		    }
		  } /* for (jtbl=0; jtbl<n; jtbl++) */
		} /* if (n > 1) */
	      } /* if (list->n_rhs > 0 && ... */
	      list = list->next;
	    } /* while (list) */
	    FREE(ptcache);
	  } /* if (list) */
	} while (changed && ++iter < maxiter);

	if (changed && iter >= maxiter) { /* Abort */
	  SETMSG1("Cannot resolve ALIGNed tables' ordering in %d iterations. Check for possible table-recursion",iter);
	  YYerror(msg);
	}
      }

      if (verbose) {
	fprintf(stderr,"Intermediate weights :\n");
	for (ptable = ODB_start_table(); ptable != NULL; ptable = ptable->next) {
	  fprintf(stderr,"[%d] ptable->table->name = '%s' : intermed. weight = %.6f : mask=\n",
		  ptable->tableno, ptable->table->name, ptable->wt);
	  for (j=0; j<ODB_ntables; j++) fprintf(stderr," %d",(int)ptable->linktypemask[j]);
	  fprintf(stderr,"\n");
	}
      }

      /* The semi-final order : a tie-breaker
	 Add "seed" to weight from initial table ordering (1 millionth)
       */

      {
	const double eps = 0.000001;
	for (ptable = ODB_start_table(); ptable != NULL; ptable = ptable->next) {
	  ptable->wt += eps * ptable->tableno;
	}
      }

      /* The final order : 
	 Adjust weights so that master (parent) table can never have 
	 larger weight than the slave (child) table.
	 This examination and alteration goes on over the genuine links only.
	 As result, the smaller the weight, the higher in the hierarchy
	 the FROM-table ends up being placed.
      */

      {
	const double eps = 0.001;
	int changed;
	int iter = 0;
	const int maxiter = 2 * ODB_ntables;
	do {
	  changed = 0;
	  for (ptable = ODB_start_table(); ptable != NULL; ptable = ptable->next) {
	    int nlink = ptable->nlink;
	    if (nlink > 0) { /* Check only genuine links (for now) */
	      double parent_wt = ptable->wt;
	      for (j=0; j<nlink; j++) {
		ODB_Table *p = ptable->link[j];
		if (p->wt <= parent_wt) {
		  /* child receives parent weight 
		     (+ epsilon to make it really bigger i.e. lower in the hierarchy) */
		  p->wt = parent_wt + eps;
		  changed++;
		}
	      } /* for (j=0; j<nlink; j++) */
	    } /* if (nlink > 0) */
	  }
	} while (changed && ++iter < maxiter);

	if (changed && iter >= maxiter) { /* Abort */
	  SETMSG1("Cannot resolve table ordering in %d iterations. Check for possible table-recursion",iter);
	  YYerror(msg);
	}
      }

      { /* Calculate rank order number in the hierarchy */
	int j;
	Cmptable_t *cmp = NULL;
	ALLOC(cmp, ODB_ntables);
	for (ptable = ODB_start_table(), j=0; ptable != NULL; ptable = ptable->next, j++) {
	  cmp[j].wt = ptable->wt;
	  cmp[j].p  = ptable;
	}
	qsort(cmp, ODB_ntables, sizeof(*cmp), 
	      (int (*)(const void *, const void *))cmptable);
	ALLOC(table_hier, ODB_ntables);
	for (j=0; j<ODB_ntables; j++) {
	  table_hier[j] = cmp[j].p;
	  cmp[j].p->rank = j;
	}
	FREE(cmp);
      }

      if (verbose) {
	fprintf(stderr,"Final weights & rank :\n");
	for (ptable = ODB_start_table(); ptable != NULL; ptable = ptable->next) {
	  fprintf(stderr,"[%d] [rank=%d] ptable->table->name = '%s' : final weight = %.6f\n",
		  ptable->tableno, ptable->rank, ptable->table->name, ptable->wt);
	}
      }
    }

    ODB_tables_done = 1;
  }
}


/* === PRIVATE routines === */


PRIVATE ODB_Tree *
new_node(int what)
{
  ODB_Tree *pnode;

  ALLOC(pnode, 1);
  pnode->what    = what;
  pnode->dval    = 0.0;
  pnode->argc    = 0;
  pnode->argv    = NULL;
  pnode->level   = -1;

  ODB_nnodes++;

  return pnode;
}


typedef struct Alias_Type_t {
  char *true_type;
  char *your_type;
  struct Alias_Type_t *next;
} AliasType;

PRIVATE AliasType *alias_type_start = NULL;
PRIVATE AliasType *alias_type = NULL;

PRIVATE Boolean
add_alias(const char *true_type, const char *your_type)
{
  Boolean already_there = 0;
  AliasType *p;

  for (p = alias_type_start; p != NULL; p = p->next) {
    if (strequ(p->your_type, your_type)) {
      already_there = 1;
      break;
    }
  }

  if (!already_there) {
    ALLOC(p, 1);

    if (!alias_type_start) {
      /* Get started */
      alias_type_start = p;
      alias_type_start->true_type = NULL;
      alias_type_start->your_type = NULL;
      alias_type_start->next      = NULL;
    }

    /* Add it */
    p->true_type = STRDUP(true_type);
    p->your_type = STRDUP(your_type);
    p->next      = NULL;
    if (alias_type) alias_type->next = p;
    alias_type = p;
  }

  return already_there;
}

PUBLIC const char *
ODB_getalias(const char *your_type)
{
  const char *true_type = your_type;
  AliasType *p;

  for (p = alias_type_start; p != NULL; p = p->next) {
    if (strequ(p->your_type, your_type)) {
      true_type = p->true_type;
      break;
    }
  }
  return true_type;
}


PUBLIC int 
ODB_evaluate(ODB_Tree *pnode, double *dval)
     /* For compile-time expression evalution only */
{
  int irc = 0;

  *dval = 0;

  if (pnode) {
    switch (pnode->what) {

    case ODB_NUMBER:
      *dval = pnode->dval;
      irc = 1;
      break;

    case ODB_ADD: 
    case ODB_SUB: 
    case ODB_STAR: 
    case ODB_DIV: 
    case ODB_UNARY_PLUS:
    case ODB_UNARY_MINUS:
      {
	double arg[2];
	int i, numargs = MIN(pnode->argc,2);

	if (numargs <= 0) {
	  SETMSG1("Zero number of args for operation '%s'",ODB_keymap(pnode->what));
	  YYerror(msg);
	  break;
	}

	irc = 1;
	for (i=0; i<numargs; i++) {
	  irc *= ODB_evaluate(pnode->argv[i], &arg[i]);
	}

	if (!irc) break;

	switch (pnode->what) {
	case ODB_ADD: 
	  *dval = arg[0] + arg[1];
	  break;
	case ODB_SUB: 
	  *dval = arg[0] - arg[1];
	  break;
	case ODB_STAR: 
	  *dval = arg[0] * arg[1];
	  break;
	case ODB_DIV: 
	  {
	    if (arg[1] != 0) 
	      *dval = arg[0] / arg[1];
	    else {
	      SETMSG0("Division by zero");
	      YYerror(msg);
	    }
	  }
	  break;

	case ODB_UNARY_PLUS:
	  *dval = arg[0];
	  break;

	case ODB_UNARY_MINUS:
	  *dval = -arg[0];
	  break;

	} /* switch (pnode->what) [inner] */
      }
      break;

    default:
      irc = 0;
      break;

    } /* switch (pnode->what) [outer] */
  } /* if (pnode) */

  return irc;
}

PRIVATE double 
dval_assign(double *dval) { return *dval; }

PRIVATE double 
ival_assign(int *ival) { return *ival; }

PUBLIC Boolean
ODB_split(const char *s, char **type, char **var, char **member, char **table)
{
  Boolean rc = 0;
  char *p = STRDUP(s);
  char *pcolon = strchr(p, ':');
  char *pdot = strchr(p, '.');
  char *pat  = strchr(p, '@');
  char *ptype, *pvar, *pmember, *ptable;

  if (type) *type = NULL;
  if (var) *var = NULL;
  if (member) *member = NULL;
  if (table) *table = NULL;

  if (pdot && pat) {
    if (pat < pdot) {
      SETMSG1("An '@'-sign precedes a '.'-sign in SELECT/WHERE/ORDERBY-symbol '%s'\n",s);
      PRTMSG(msg);
      rc = 1;
      goto finish;
    }
  }

  ptype = pcolon ? p : NULL;
  pvar = pcolon ? pcolon + 1 : p;
  if (pcolon) *pcolon = '\0';
  ptable = pat ? pat + 1 : NULL;
  if (pat) *pat = '\0';
  pmember = pdot ? pdot + 1 : NULL;
  if (pdot) *pdot = '\0';

  if (ptable) {
    char *pbrL = strchr(ptable,'[');
    char *pbrR = pbrL ? strchr(ptable,']') : 0;

    if (pbrR - pbrL > 0) {
      char *x1, *x2;
      int len = (pbrL - ptable) + (pbrR - pbrL) + 1;
      char *ptable_actual = NULL;
      ALLOC(ptable_actual, len);
      x1 = ptable;
      x2 = ptable_actual;
      while (*x1 && x1 < pbrL) {
	*x2++ = *x1++;
      }
      *x2++ = '_';
      x1++;
      while (*x1 && x1 < pbrR) {
	*x2++ = *x1++;
      }
      *x2++ = '\0';
      ptable = STRDUP(ptable_actual);
      FREE(ptable_actual);
    } /* if (pbrR - pbrL > 0) */
  }

  if (type)   *type = ptype ? STRDUP(ptype) : NULL;
  if (var)    *var = STRDUP(pvar);
  if (member) *member = pmember ? STRDUP(pmember) : NULL;
  if (table)  *table = ptable ? STRDUP(ptable) : NULL;

 finish:

  FREE(p);
  return rc;
}


PRIVATE char *
join(int icase, const char *var, const char *member, 
     const ODB_Table *t, const ODB_Type *type,
     Boolean is_where)
{
  char *p = NULL;
  
  if (!IS_HASH(var)) {
    int len = 100;
    char *table = t ? t->table->name : NULL;
    Boolean bitstream = type ? type->bitstream : 0;
    char *typename = "undefined";
    Boolean not_valid_char = 0;
    int j;
    const char *c;
    char *xvar = NULL;
    
    ALLOC(xvar, strlen(var) + 1);
    c = var;
    j = 0;
    while ( *c ) {
      if (IS_VARCHAR(c)) xvar[j++] = *c;
      else not_valid_char = 1;
      c++;
    }
    xvar[j] = '\0';
    
    if (xvar) len += strlen(xvar);
    if (member) len += strlen(member);
    if (table) len += strlen(table);
    if (type) {
      typename = bitstream ? BITFIELD : type->type->name;
    }
    if (typename) len += strlen(typename);
    
    ALLOC(p, len);
    *p = '\0';
    
    switch (icase) {
    case -1: /* def_put */
      {
	char *ptable = ODB_uppercase(table);
	char *pvar = not_valid_char ? STRDUP(xvar) : ODB_capitalize(xvar);
	char *pmember = member ? ODB_capitalize(member) : NULL;
	
	if (GP_Counter >= 0) {
	  GP_Counter++;
	  sprintf(p, "%s_%d_%s", ptable, GP_Counter,
		  is_where ? "EXPR" : "PUT");
	}
	else {
	  /* Never executed code, if GP_Counter initially >= 0 */
	  if (pmember) 
	    sprintf(p, "%s_%s_%s_%s", ptable, pvar, pmember, 
		    is_where ? "EXPR" : "PUT");
	  else
	    sprintf(p, "%s_%s_all_%s", ptable, pvar, 
		    is_where ? "EXPR" : "PUT");
	}
	
	FREE(pmember);
	FREE(pvar);
	FREE(ptable);
      }
      break;
      
    case -2: /* alias_put */
      if (bitstream && member) {
	int index = -1;
	Boolean member_present = ODB_in_type(member, type, &index);
	
	if (!is_where) {
	  sprintf(p, "PUT_BITS(T_%sX%s[i], d, %d, %d)", 
		  table, xvar,
		  type->pos[index], type->len[index]);
	}
	else {
	  sprintf(p, "GET_BITS(T_%sX%s[i], %d, %d)", 
		  table, xvar, type->pos[index], type->len[index]);
	}
      }
      else {
	if (!is_where) {
	  if (member) 
	    sprintf(p, "T_%sX%s[i].%s = d", table, xvar, member);
	  else
	    sprintf(p, "T_%sX%s[i] = d", table, xvar);
	}
	else {
	  if (member) 
	    sprintf(p, "T_%sX%s[i].%s", table, xvar, member);
	  else
	    sprintf(p, "T_%sX%s[i]", table, xvar);
	}
      }
      break;
      
    case 0: /* Tag */
      if (member)
	sprintf(p, "%s:%s.%s@%s", typename, var, member, table);
      else
	sprintf(p, "%s:%s@%s", typename, var, table);
      break;
      
    case 1: /* def_get */
      {
	char *ptable = ODB_uppercase(table);
	char *pvar = not_valid_char ? STRDUP(xvar) : ODB_capitalize(xvar);
	char *pmember = member ? ODB_capitalize(member) : NULL;
	
	if (GP_Counter >= 0) {
	  GP_Counter++;
	  sprintf(p, "%s_%d_GET", ptable, GP_Counter);
	}
	else {
	  /* Never executed code, if GP_Counter initially >= 0 */
	  if (pmember) 
	    sprintf(p, "%s_%s_%s_GET", ptable, pvar, pmember);
	  else
	    sprintf(p, "%s_%s_all_GET", ptable, pvar);
	}
	
	FREE(pmember);
	FREE(pvar);
	FREE(ptable);
      }
      break;
      
    case 2: /* alias_get */
      if (bitstream && member) {
	int index = -1;
	Boolean member_present = ODB_in_type(member, type, &index);
	
	sprintf(p, "d = GET_BITS(T_%sX%s[i], %d, %d)", 
		table, xvar, type->pos[index], type->len[index]);
      }
      else {
	if (member) 
	  sprintf(p, "d = T_%sX%s[i].%s", table, xvar, member);
	else
	  sprintf(p, "d = T_%sX%s[i]", table, xvar);
      }
      break;
      
    case 3: /* call_arg */
      sprintf(p, "%s:T_%sX%s", typename, table, xvar);
      break;
      
    }
    
    FREE(xvar);
  }

  return p;
}

/* === PUBLIC routines === */

PRIVATE ODB_Stack *stack = NULL;

PRIVATE int stack_debug = 0;
PRIVATE int stack_first_time = 1;

PRIVATE void check_stack_debug()
{
  if (stack_first_time) {
    char *env = getenv("ODB_STACK_DEBUG");
    if (env) stack_debug = atoi(env);
    stack_first_time = 0;
  }
}

PRIVATE void stack_error(const char *errmsg)
{
  fprintf(stderr,"***Stack handling error: %s\n",errmsg);
  fprintf(stderr,"\tFor more info: Please re-run the compilation with -v option and ODB_STACK_DEBUG=1\n");
  raise(SIGABRT);
  exit(1);
}

#define POPSTACK(x,f) \
ODB_Stack *this = NULL; \
if (stack) { \
  x = stack->u.x; \
  f = stack->flag; \
  this = stack; \
  stack = stack->prev; \
} \
FREE(this);

PUBLIC char *
ODB_popstr()
{
  if (stack_first_time) check_stack_debug();
  {
    char *s = NULL;
    unsigned int flag = 0;
    const unsigned int flag_expected = 0x1;
    POPSTACK(s,flag);
    if (stack_debug) {
      fprintf(stderr,"<<< ODB_popstr() = 0x%x ('%s') : flag=0x%x, flag_expected=0x%x\n",s?s:0,s?s:"(nil)",flag,flag_expected);
    }
    if (flag != flag_expected) stack_error("ODB_popstr(): flag != flag_expected");
    return s;
  }
}

PUBLIC int
ODB_popi()
{
  if (stack_first_time) check_stack_debug();
  {
    int i = 0;
    unsigned int flag = 0;
    const unsigned int flag_expected = 0x2;
    POPSTACK(i,flag);
    if (stack_debug) {
      fprintf(stderr,"<<< ODB_popi() = %d : flag=0x%x, flag_expected=0x%x\n",i,flag,flag_expected);
    }
    if (flag != flag_expected) stack_error("ODB_popi(): flag != flag_expected");
    return i;
  }
}

PUBLIC ODB_Tree *
ODB_popexpr()
{
  if (stack_first_time) check_stack_debug();
  {
    ODB_Tree *expr = NULL;
    unsigned int flag = 0;
    const unsigned int flag_expected = 0x4;
    POPSTACK(expr,flag);
    if (stack_debug) {
      fprintf(stderr,"<<< ODB_popexpr() = 0x%x : flag=0x%x, flag_expected=0x%x\n",expr?expr:0,flag,flag_expected);
    }
    if (flag != flag_expected) stack_error("ODB_popexpr(): flag != flag_expected");
    return expr;
  }
}

PUBLIC FILE *
ODB_popFILE()
{
  if (stack_first_time) check_stack_debug();
  {
    FILE *fp = NULL;
    unsigned int flag = 0;
    const unsigned int flag_expected = 0x8;
    POPSTACK(fp,flag);
    if (stack_debug) {
      fprintf(stderr,"<<< ODB_popFILE() = 0x%x : flag=0x%x, flag_expected=0x%x\n",fp?fp:0,flag,flag_expected);
    }
    if (flag != flag_expected) stack_error("ODB_popFILE(): flag != flag_expected");
    return fp;
  }
}

#define PUSHSTACK(x,f) \
{ \
  ODB_Stack *prev = NULL; \
  ODB_Stack *this = stack; \
  if (this) { \
    prev = this; \
    ALLOC(this->next,1); \
    this = this->next; \
  } \
  else { \
    ALLOC(this,1); \
  } \
  this->u.x = x; \
  this->flag = f; \
  this->prev = prev; \
  this->next = NULL; \
  stack = this; \
}

PUBLIC void 
ODB_pushstr(char *s)
{
  const unsigned int flag = 0x1;
  if (stack_first_time) check_stack_debug();
  if (stack_debug) {
    fprintf(stderr,">>> ODB_pushstr(0x%x) '%s'\n",s?s:0,s?s:"(nil)");
  }
  PUSHSTACK(s,flag);
}

PUBLIC void 
ODB_pushi(int i)
{
  const unsigned int flag = 0x2;
  if (stack_first_time) check_stack_debug();
  if (stack_debug) {
    fprintf(stderr,">>> ODB_pushi(%d)\n",i);
  }
  PUSHSTACK(i,flag);
}

PUBLIC void 
ODB_pushexpr(ODB_Tree *expr)
{
  const unsigned int flag = 0x4;
  if (stack_first_time) check_stack_debug();
  if (stack_debug) {
    fprintf(stderr,">>> ODB_pushexpr(0x%x)\n",expr?expr:0);
  }
  PUSHSTACK(expr,flag);
}

PUBLIC void 
ODB_pushFILE(FILE *fp)
{
  const unsigned int flag = 0x8;
  if (stack_first_time) check_stack_debug();
  if (stack_debug) {
    fprintf(stderr,">>> ODB_pushFILE(0x%x)\n",fp?fp:0);
  }
  PUSHSTACK(fp,flag);
}


PUBLIC int
ODB_pick_tables()
{
  int count = 0;
  ODB_Table *ptable = ODB_start_table();

  for ( ; ptable != NULL; ptable = ptable->next) {
    ODB_pushstr(ptable->table->name);
    count++;
  }
  return count;
}

PUBLIC int
ODB_pick_symbols(ODB_Table **from, int nfrom)
{
  int count = 0;

  if (from && nfrom > 0) {
    int i;
    for (i=0; i<nfrom; i++) {
      ODB_Table *ptable = from[i];
      char *tname = ptable->table->name;
      int tname_len = strlen(tname);
      int j, nsym = ptable->nsym;

      for (j=0; j<nsym; j++) {
	ODB_Symbol *psym = ptable->sym[j];
	if (psym) {
	  char *symname = psym->name;
	  char *s;
	  ALLOC(s, strlen(symname) + tname_len + 2);
	  sprintf(s, "%s@%s", symname, tname);
	  ODB_pushstr(s);
	  count++;
	}
      } /* for (j=0; j<nsym; j++) */
    } /* for (i=0; i<nfrom; i++) */
  }

  return count;
}


PRIVATE Boolean
check_string2(Boolean is_error, char **tag, const ODB_Tree *p1, const ODB_Tree *p2)
{
  /* Check that if a string expression is present, then
     the counterpart argument (or expr) must be either
     another string expression or an ODB_NAME with a correct
     datatype ("string") */

  Boolean on_error = 0;
  char *name = NULL;

  if (p1) {
    Boolean is_string = (p1->what == ODB_STRING ||
			 p1->what == ODB_WC_STRING);

    if (p2) {
      is_string |= (p2->what == ODB_STRING ||
		    p2->what == ODB_WC_STRING);

      if (is_string) {
	Boolean in_business = 
	  (
	   ((p1->what == ODB_STRING || p1->what == ODB_WC_STRING)
	    && p2->what == ODB_WHERE_SYMBOL) ||
	   ((p2->what == ODB_STRING || p2->what == ODB_WC_STRING)
	    && p1->what == ODB_WHERE_SYMBOL));

	if (in_business) {
	  char *swhere     = (p1->what == ODB_WHERE_SYMBOL) ? p1->argv[0] : p2->argv[0];
	  char *ptype = NULL;
	  char *pvar = NULL;
	  char *ptable = NULL;
	  int isym;
	  ODB_Symbol *psym = (p1->what == ODB_STRING || p1->what == ODB_WC_STRING) 
	    ? p1->argv[0] : p2->argv[0];

	  (void) ODB_split(swhere, NULL, &pvar, NULL, NULL);
	  isym = atoi(pvar); /* Order no. of a view symbol */
	  
	  (void) ODB_split(tag[isym], &ptype, &pvar, NULL, &ptable);

	  if (!strequ(ptype,STRING)) {
	    SETMSG4("Can't compare non-string symbol '%s' (type='%s', table='%s') against string symbol '%s'",
		    pvar, ptype, ptable, psym->name);
	    YYerror(msg);
	  }

	  FREE(ptype);
	  FREE(pvar);
	  FREE(ptable);
	}

      } /* if (is_string) */
    }
  }
    
  if (on_error && is_error) {
    SETMSG1("Cannot compare a non-string variable '%s' against a string expression",
	    name);
    YYerror(msg);
  }

  return on_error;
}


PUBLIC int
ODB_trace_symbols(ODB_Tree *pnode, ODB_Tracesym *t)
{
  int rc = 0;

  if (pnode) {
    int what = pnode->what;

    switch (what) {
    case ODB_WHERE_SYMBOL:
      if (t) {
	if (t->flag == 0) {
	  t->next++;
	  rc = 1; /* Already resolved, but must be accounted for */
	}
	else if (t->flag == 2) {
	  t->maxfrom = MAX(t->maxfrom, pnode->level);
	}
      }
      break;
      
    case ODB_NAME:
    case ODB_OFFSET:
      {
	ODB_Symbol *psym = pnode->argv[0];
	char *name = psym->name;
	Boolean addone = (what == ODB_OFFSET) ? 1 : 0;

	if (t) {
	  if (t->flag == 0) {
	    int j = t->next++;
	    int ifrom = t->table_index[j];
	    char *tag = t->tag[j];
	    char *s = t->where[j];
	    int len = strlen(s) + 50;
	    char *p;
	    
	    t->maxfrom = MAX(t->maxfrom, ifrom);
	    
	    ALLOC(p, len);
	    sprintf(p, "double:%d.%d@%s", j, ifrom, s);
	    
	    {
	      int numargs = 3 + addone;
	      void **tmp;
	      ALLOC(tmp, numargs);
	      tmp[0] = p;
	      tmp[1] = psym;
	      tmp[2] = tag;
	      if (what == ODB_OFFSET) tmp[3] = pnode->argv[1]; /* an expression to get the $variable */
	      pnode->argc = numargs;
	      FREE(pnode->argv);
	      pnode->argv = tmp;
	    }

	    pnode->level = ifrom;
	    pnode->what = ODB_WHERE_SYMBOL;
	  }
	  else if (t->flag == 2) {
	    t->maxfrom = MAX(t->maxfrom, pnode->level);
	  }
	}
	else if (!t) {
	  ODB_pushstr(name);
	}
      }
      rc = 1;
      break;

    case ODB_HASHNAME:
      {
	ODB_Symbol *psym = pnode->argv[0];
	char *name = psym->name;

	if (t) {
	  if (t->flag == 0) {
	    int j = t->next++;
	    int ifrom = t->table_index[j];
	    /* fprintf(stderr,"TRACE_SYMBOLS: HASHNAME='%s' --> ifrom=%d\n",name,ifrom); */
	    t->maxfrom = MAX(t->maxfrom, ifrom);
	    pnode->level = ifrom;
	  }
	  else if (t->flag == 2) {
	    t->maxfrom = MAX(t->maxfrom, pnode->level);
	  }
	}
	else if (!t) {
	  ODB_pushstr(name);
	}
      }
      rc = 1;
      break;

    case ODB_FUNC:
      {
	int j, numargs = pnode->argc - 1;

	if (t) {
	  ODB_Symbol *psym = pnode->argv[0];
	  char *name = psym->name;
	  if (t->flag == 0) {
	    t->has_maxcount |= strequ(name,"maxcount");
	    t->has_Unique |= strequ(name,"Unique");
	  }
	  else if (t->flag == 2) {
	    t->has_maxcount |= strequ(name,"maxcount");
	    t->has_Unique |= strequ(name,"Unique");
	    t->maxfrom = MAX(t->maxfrom, pnode->level);
	  }
	}

	for (j=1; j<=numargs; j++) 
	  rc += ODB_trace_symbols(pnode->argv[j], t);
      }
      break;

    case ODB_FILE:
      {
	int numargs = pnode->argc - 1;

	if (t) {
	  if (t->flag == 0) {
	    /* t->has_infile = 1; */
	  }
	  else if (t->flag == 2) {
	    /* t->has_infile = 1; */
	    t->maxfrom = MAX(t->maxfrom, pnode->level);
	  }
	}

	rc += ODB_trace_symbols(pnode->argv[2], t);
      }
      break;

    case ODB_LIKE:
    case ODB_NE:
    case ODB_EQ:
      if (t && t->flag == 1) {
	check_string2(1, t->tag, pnode->argv[0], pnode->argv[1]);
      }

      /* No break */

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
      rc += ODB_trace_symbols(pnode->argv[0], t);
      rc += ODB_trace_symbols(pnode->argv[1], t);
      break;

    case ODB_UNARY_PLUS:
    case ODB_UNARY_MINUS:
    case ODB_NOT:
      rc += ODB_trace_symbols(pnode->argv[0], t);
      break;

    default:
      rc = 0;
      break;
    } /* switch (what) */
  }

  return rc;
}


#define PROCESS(SYMBOL, symbol, nsymbol, ifrom, in_flag, is_where) \
for (j=0; j<nsymbol; j++) { \
  ODB_Symbol *psym = v->symbol[j]; \
  char *s = STRDUP(psym->name); \
  Boolean found = 0; \
  char *pvar = NULL; \
  char *pmember = NULL; \
  char *ptable = NULL; \
  if (ODB_split(s, NULL, &pvar, &pmember, &ptable) == 0) { \
    int index = -1; \
    found = ODB_in_table(ODB_NAME, pvar, t, &index); \
    if (found && ptable) found = strequ(tname, ptable); \
    if (found && pmember && index >= 0) { \
      ODB_Type *type = t->type[index]; \
      Boolean member_present = ODB_in_type(pmember, type, NULL); \
      if (!member_present) { \
	char *tyname = type->type->name; \
	SETMSG3("Member '%s' is not present in type '%s' (variable '%s')\n", \
		pmember, tyname, pvar); \
	PRTMSG(msg); \
	SETMSG2("  Error occurred while processing table '%s' in view '%s'\n", \
		tname, vname); \
	PRTMSG(msg); \
	error_count++; \
      } \
    } /* if (found && pmember) */ \
    if (found) { \
      ODB_Type *type = (index >= 0) ? t->type[index] : NULL; \
      v->table_index[k] = ifrom; \
      v->tag[k] = join(0, pvar, pmember, t, type, is_where); \
      v->call_arg[k] = join(3, pvar, pmember, t, type, is_where); \
      v->def_put[k] = join(-1, pvar, pmember, t, type, is_where); \
      v->alias_put[k] = join(-2, pvar, pmember, t, type, is_where); \
      v->def_get[k] = join(1, pvar, pmember, t, type, is_where); \
      v->alias_get[k] = join(2, pvar, pmember, t, type, is_where); \
    } \
  } \
  else { \
    SETMSG3("Invalid %s-symbol '%s' encountered in view '%s'\n", \
	    SYMBOL, s, vname);  \
    PRTMSG(msg);  \
    error_count++; \
  } \
  if (found) refsym[k]++; \
  if (found) reftab[ifrom] = 1; \
  FREE(s); \
  FREE(pvar); \
  FREE(pmember); \
  FREE(ptable); \
  in_flag[k] = 1; \
  k++; \
} /* for (j=0; j<nsymbol; j++) */


PRIVATE Boolean
check_string(Boolean is_error, int what, const ODB_Tree *p1, const ODB_Tree *p2)
{
  /* A string can only be part of the ODB_EQ or ODB_NE or ODB_LIKE expressions, 
     and can only appear in either LHS or RHS of the full expression.
     Furthermore if ODB_EQ/ODB_NE expr, then the other side of the
     expr must be an ODB_NAME */

  Boolean on_error = 0;

  if (p1) {
    Boolean is_string = (p1->what == ODB_STRING || p1->what == ODB_WC_STRING);

    if (p2) {
      is_string |= (p2->what == ODB_STRING || p2->what == ODB_WC_STRING);

      if (is_string) {
	on_error = ((what != ODB_EQ) && (what != ODB_NE) && (what != ODB_LIKE));
	if (!on_error) {
	  on_error = !(
		       ((p1->what == ODB_STRING || p1->what == ODB_WC_STRING)
			&& 
			(p2->what == ODB_STRING || p2->what == ODB_NAME))
		       ||
		       ((p2->what == ODB_STRING || p2->what == ODB_WC_STRING)
			 && 
			(p1->what == ODB_STRING || p1->what == ODB_NAME)));
	}
      } /* if (is_string) */
    }
    else {
      /* No second parameter ==> a unary operation or so */
      on_error = is_string; /* No unary operations available for ODB_STRING */
    }
  }
    
  if (on_error && is_error) {
    SETMSG0("Invalid presence of a string expression");
    YYerror(msg);
  }

  return on_error;
}

PUBLIC ODB_Tree *
ODB_oper(int what, void *p1, void *p2, void *p3,
	 const char *filename, int lineno)
{		
  ODB_Tree *pnode = new_node(what);
  extern Boolean debug;

  if (debug) {
    fprintf(stderr,
	    "0x%x = ODB_oper(what=%d i.e. %s [called from %s:%d], p1=0x%x, p2=0x%x, p3=0x%x)\n",
	    pnode, what, ODB_keymap(what), filename, lineno, p1, p2, p3);
  }

  switch (what) {
  case ODB_NUMBER:
    pnode->dval = dval_assign(p1);  /* "p1" used to be a ptr to yylval.dval */
    break;

  case ODB_USDNAME:
    {
      char *pname = p1;
      ODB_Symbol *psym = ODB_lookup(ODB_USDNAME,pname,NULL);
      if (!psym) {
	SETMSG1("Attempt to use undefined SET-variable '%s'",pname);
	YYerror(msg);
      }
    }
    /* fprintf(stderr,"----> ODB_oper(what=USDNAME): %s\n",p1); */

    /* no break; fall through */
  case ODB_HASHNAME:
  case ODB_NAME:
  case ODB_STRING:
  case ODB_WC_STRING:
    {
      ODB_Symbol *psym = ODB_new_symbol(what, p1);
      pnode->argc = 1;
      ALLOC(pnode->argv,1);
      pnode->argv[0] = psym;
    }
    break;

  case ODB_OFFSET: 
    /* Usage : OFFSET(column_name,pure_const_expr) */
    /*     or  OFFSET(column_name,$variable) */
    {
      ODB_Symbol *psym = ODB_new_symbol(what, p1);
      int numargs = 2;
      pnode->argc = numargs;
      ALLOC(pnode->argv,numargs);
      pnode->argv[0] = psym;
      if (!p2 && p3) { /* OFFSET(column_name,$variable) */
	pnode->argv[1] = p3; /* an expression to get the $variable */
      }
      else { /* OFFSET(column_name,pure_const_expr) */
	pnode->argv[1] = NULL; /* For now; In the future ? p2 could be the genuine expression */
	pnode->dval = dval_assign(p2);  /* For now; And "p2" used to be a ptr to yylval.dval */
      }
    }
    break;

  case ODB_FUNC:
    {
      ODB_Symbol *pfunc = ODB_new_symbol(what, p1); /* function name */
      int j, numargs = p2 ? ival_assign(p2) : 0;

      check_func(pfunc->name, numargs);

      pnode->argc = numargs + 1;
      ALLOC(pnode->argv,pnode->argc);
      pnode->argv[0] = pfunc;
      for (j=numargs; j>=1; j--) pnode->argv[j] = ODB_popexpr();
    }
    break;

  case ODB_FILE:
    {
      ODB_Symbol *pfunc = ODB_new_symbol(what, p1); /* function name */
      int numargs = 2;

      check_func(pfunc->name, numargs);

      pnode->argc = numargs + 1;
      ALLOC(pnode->argv,pnode->argc);
      pnode->argv[0] = pfunc;
      pnode->argv[1] = p2; /* filename */
      pnode->argv[2] = p3; /* expression */
    }
    break;

  case ODB_LIKE:
  case ODB_EQ:
  case ODB_ADD:
  case ODB_SUB:
  case ODB_STAR:
  case ODB_DIV:
  case ODB_GT:
  case ODB_GE:
  case ODB_LE:
  case ODB_LT:
  case ODB_NE:
  case ODB_AND:
  case ODB_OR:
    check_string(1,what,p1,p2);
    pnode->argc = 2;
    ALLOC(pnode->argv,2);
    pnode->argv[0] = p1;   /* left expr */
    pnode->argv[1] = p2;  /* right expr */
    break;

  case ODB_UNARY_PLUS: 
  case ODB_UNARY_MINUS: 
  case ODB_NOT: 
    check_string(1,what,p1,NULL);
    pnode->argc = 1;
    ALLOC(pnode->argv,1);
    pnode->argv[0] = p1;   /* unary expr */
    break;

  case ODB_GTGT:
  case ODB_GTGE:
  case ODB_GEGE:
  case ODB_GEGT:
  case ODB_LTLT:
  case ODB_LTLE:
  case ODB_LELE:
  case ODB_LELT:
    {
      int XX = what / ODB_SCALE;
      int YY = what % ODB_SCALE;
      pnode->argc = 2;
      ALLOC(pnode->argv,2);
      what = pnode->what = ODB_AND;   /* Switch 'what' to ODB_AND */
      pnode->argv[0] = ODBOPER(XX, p1, p2, NULL);  /* left & middle expr */
      pnode->argv[1] = ODBOPER(YY, p2, p3, NULL);  /* middle & right expr */
    }
    break;   

  case ODB_SET:
    {
      ODB_Symbol *psym = p1;
      ODB_Tree *expr = p2;
      Boolean is_string = check_string(0, what, expr, NULL);
      if (!is_string) {
	double dval = 0;
	int irc = ODB_evaluate(expr, &dval);
	
	if (irc) psym->dval = dval;
	
	pnode->argc = 1;
	ALLOC(pnode->argv,1);
	pnode->argv[0] = psym;
      }
      else {
	if (expr->what == ODB_STRING && expr->argc == 1) {
	  ODB_Symbol *psym1 = expr->argv[0];
	  double dval = s2d(psym1->name, expr->what);
	  char *str = d2s(dval);
	  ODB_Symbol *psym2 = ODB_new_symbol(expr->what, str);
	  pnode->argc = 1;
	  ALLOC(pnode->argv,1);
	  pnode->argv[0] = psym2;
	  FREE(str);
	}
	else {
	  SETMSG1("Invalid expression in SET-variable '%s' declaration",psym->name);
	  YYerror(msg);
	}
      }
    }
    break;

  case ODB_TYPE:
    pnode->argc = 1;
    ALLOC(pnode->argv,1);
    pnode->argv[0] = p1;
    
    if (p1) {
      ODB_Type *type = p1;
      char *tyname = type->type->name;
      int nsym = ival_assign(p2);
      int j, bitcount;
      
      /* Note overallocation for use by UNUSED if applicable */

      type->nsym = nsym;
      ALLOC(type->sym, nsym + 1);
      ALLOC(type->member, nsym + 1);
      
      for (j=nsym-1; j>=0; j--) {
	char *s;
	s = ODB_popstr(); /* member name from stack */
	type->member[j] = ODB_lookup(ODB_NAME, s, NULL);
	s = ODB_popstr(); /* type string from stack */
	type->sym[j] = ODB_lookup(ODB_TYPE, s, NULL);
      }

      type->no_members = (nsym == 1 && strequ(type->member[0]->name,EMPTY_MEMBER));

      if (type->no_members) {
	Boolean already_in_list;

	type->member[0] = ODB_lookup(ODB_TYPE, tyname, NULL);
	already_in_list = add_alias(type->sym[0]->name, type->member[0]->name);

	if (already_in_list) {
	  SETMSG2("Attempt to supersede already defined type '%s' with '%s'",
		  type->member[0]->name, type->sym[0]->name);
	  YYerror(msg);
	}
      }
      
      /* Check if solely a bit stream */

      ALLOC(type->pos, nsym + 1);
      ALLOC(type->len, nsym + 1);

      for (j=0; j<nsym; j++) {
	type->pos[j] = 0;
	type->len[j] = 0;
      }

      type->bitstream = (!type->no_members);
      bitcount = 0;

      if (type->bitstream) {
	for (j=0; j<nsym; j++) {
	  char *s = type->sym[j]->name;
	  
	  if (strnequ(s,"bit",3)) {
	    int nbits = atoi(s+3);
	    type->pos[j] = bitcount;
	    type->len[j] = nbits;
	    bitcount += nbits;
	  }
	  else {
	    type->bitstream = 0;
	    break;
	  }
	} /* for (j=0; j<nsym; j++) */
      }

      if (type->bitstream) {
	if (bitcount > MAXBITS) {
	  SETMSG2("Exceeded maximum no. of bits (%d) allowed per data struct in type '%s'",
		  MAXBITS, tyname);
	  YYerror(msg);
	}

#ifdef EXCLUDE_THIS
	if (bitcount < MAXBITS) {
	  /* Allocate an extra field called UNUSED */

	  int nbits = MAXBITS - bitcount;
	  /* char unused[] = UNUSED; */
	  char pbit[10];
	  sprintf(pbit,"bit%d",nbits);

	  type->member[nsym] = ODB_new_symbol(ODB_NAME, UNUSED);
	  type->sym[nsym] = ODB_new_symbol(ODB_TYPE, pbit);
	  type->pos[nsym] = bitcount;
	  type->len[nsym] = nbits;

	  type->nsym = ++nsym;

	  bitcount += nbits; /* Now this should equal to MAXBITS */
	}
#endif

      } /* if (type->bitstream) */
    }
    break;

  case ODB_TABLE:
    pnode->argc = 1;
    ALLOC(pnode->argv,1);
    pnode->argv[0] = p1;
    break;

  case ODB_VIEW:
    pnode->argc = 1;
    ALLOC(pnode->argv,1);
    pnode->argv[0] = p1;
    
    if (p1) {
      ODB_View *v = p1;
      char *vname = v->view->name;
      int nselect = v->nselect;
      int nselect_all = v->nselect_all;
      int nfrom   = v->nfrom;
      int nwhere  = v->nwhere;
      int norderby = v->norderby;
      int nsym = nselect_all + nwhere + norderby;
      int *refsym;
      int i, j, k;
      int error_count = 0;
      Boolean redundant_tables = 1;
      Boolean *in_select, *in_where, *in_orderby;
      
      ODB_link_massage();
      
      CALLOC(in_select, nsym);
      CALLOC(in_where, nsym);
      CALLOC(in_orderby, nsym);

      ALLOC(v->table_index, nsym);
      CALLOC(v->tag, nsym);
      CALLOC(v->call_arg, nsym);
      CALLOC(v->def_get, nsym);
      CALLOC(v->alias_get, nsym);
      CALLOC(v->def_put, nsym);
      CALLOC(v->alias_put, nsym);
      
      while (redundant_tables) {
	Boolean *reftab = NULL;
	ODB_Table **from = NULL;
	int new_nfrom = 0;

	ALLOC(reftab, nfrom);
	ALLOC(from, nfrom);
	
	ALLOC(refsym, nsym);
	for (k=0; k<nsym; k++) refsym[k] = 0;

	for (i=0; i<nfrom; i++) {
	  ODB_Table *t = v->from[i];
	  char *tname = t->table->name;
	  int nlink = t->nlink;
	  
	  reftab[i] = 0;
	  
	  k = 0;
	  PROCESS("SELECT", select, nselect, i, in_select, 0);
	  
	  k = nselect_all;
	  PROCESS("WHERE", where, nwhere, i, in_where, 1);

	  k = nselect_all + nwhere;
	  PROCESS("ORDERBY", orderby, norderby, i, in_orderby, 0);

	  if (!reftab[i] && nlink > 0) {
	    /* Check if LINKs to any tables that follow are found */
	    int jj;
	    for (jj=0; jj<nlink && !reftab[i]; jj++) {
	      char *linkname = t->linkname[jj];
	      int ii;
	      for (ii=i+1; ii<nfrom && !reftab[i]; ii++) {
		ODB_Table *tii = v->from[ii];
		char *tiiname = tii->table->name;
		reftab[i] = strequ(tiiname, linkname);
	      } /* for (ii=i+1; ii<nfrom && !reftab[i]; ii++) */
	    } /* for (jj=0; jj<nlink && !reftab[i]; jj++) */
	  }
	} /* for (i=0; i<nfrom; i++) */

	redundant_tables = 0;
	new_nfrom = 0;

	for (i=0; i<nfrom; i++) {
	  if (reftab[i]) {
	    from[new_nfrom] = v->from[i];
	    new_nfrom++;
	  } 
	  else {
	    ODB_Table *t = v->from[i];
	    char *tname = t->table->name;
	    
	    SETMSG2("*** Warning: Table '%s' is not referenced in view '%s'\n", 
		    tname, vname);
	    PRTMSG(msg);

	    redundant_tables = 1;
	  }
	}

	if (nfrom == 0) {
	  SETMSG1("No active tables in view '%s'",vname);
	  YYerror(msg);
	}

	if (redundant_tables) {
	  for (i=0; i<new_nfrom; i++) {
	    v->from[i] = from[i];
	  }
	  nfrom = v->nfrom = new_nfrom;

	  FREE(refsym);
	}

	FREE(from);
	FREE(reftab);
      } /* while (redundant_tables) */
      
      for (k=0; k<nsym; k++) {
	int count = refsym[k];
	
	if (count != 1) {
	  char *w;
	  ODB_Symbol *psym = NULL;
	  char *name;
	  Boolean is_error = 0;
	  Boolean is_where = 0;
	  
	  if (in_select[k]) {
	    w = "SELECT";
	    psym = v->select[k];
	  }
	  else if (in_where[k]) {
	    w = "WHERE";
	    psym = v->where[k-(nselect_all)];
	    is_where = 1;
	  }
	  else if (in_orderby[k]) {
	    w = "ORDERBY";
	    psym = v->orderby[k-(nselect_all+nwhere)];
	  }
	  else {
	    psym = NULL; /* Impossible */
	  }

	  name = psym->name;

	  if (is_where && (IS_DOLLAR(name) || IS_HASH(name))) {
	    is_error = 0;
	  }
	  else if (count < 1) {
	    SETMSG3("No active table for %s-variable '%s' in view '%s'\n",
		    w, name, vname);
	    is_error = 1;
	  }
	  else if (count > 1) {
	    SETMSG3("%s-variable '%s' specified more than once in view '%s'\n",
		    w, name, vname);
	    is_error = 1;
	  }

	  if (is_error) {
	    PRTMSG(msg);
	    error_count++;
	  }
	}
      }
      
      if (error_count == 0) { 
	/* Re-assign SELECT/WHERE/ORDERBY-variables to the exact symbol entries */
	
	for (k=0; k<nsym; k++) {
	  ODB_Symbol *psym = NULL;
	  char *s;
	  char *pvar = NULL;

	  if (in_select[k]) {
	    psym = v->select[k];
	  }
	  else if (in_where[k]) {
	    psym = v->where[k-(nselect_all)];
	  }
	  else if (in_orderby[k]) {
	    psym = v->orderby[k-(nselect_all+nwhere)];
	  }

	  s = psym->name;

	  if (IS_HASH(s)) {
	    pvar = STRDUP(s);
	    psym = ODB_lookup(ODB_HASHNAME, pvar, NULL);
	  }
	  else {
	    ODB_split(s, NULL, &pvar, NULL, NULL);
	    psym = ODB_lookup(ODB_NAME, pvar, NULL);
	  }

	  if (!psym) {
	    SETMSG2("Undefined symbol '%s' in view '%s'",s,vname);
	    PRTMSG(msg);
	    error_count++;
	  }

	  if (in_select[k]) {
	    v->select[k] = psym;
	  }
	  else if (in_where[k]) {
	    v->where[k-(nselect_all)] = psym;
	  }
	  else if (in_orderby[k]) {
	    v->orderby[k-(nselect_all+nwhere)] = psym;
	  }

	  FREE(pvar);
	} /* for (k=0; k<nsym; k++) */
	
      }
      
      FREE(refsym);

      
      if (error_count == 0) {
	/* Check for duplicate symbols in SELECT */

	Boolean dupl_exist = 1;
	int n = nselect_all;

	while (dupl_exist) {
	  ODB_Symbol **seltag;

	  ALLOC(seltag, n);

	  for (k=0; k<n; k++) {
	    ODB_Symbol *psym;
	    ALLOC(psym, 1);
	    psym->name = v->tag[k];
	    seltag[k] = psym;
	  }

	  dupl_exist = ODB_dupl_symbols(seltag, n, 0);

	  /*
	  if (dupl_exist) {
	    for (k=0; k<n; k++) {
	      fprintf(stderr,"k=%d: '%s' ('%s')\n",k,seltag[k]->name,v->select[k]->name);
	    }
	  }
	  */
	  
	  for (k=0; k<n; k++) {
	    FREE(seltag[k]);
	  }
	  FREE(seltag);

	  if (dupl_exist) {
	    SymbolParam_t *sp;

	    ALLOC(sp,1);
	    sp->nsym = n;
	    sp->sym = v->select;
	    sp->readonly = v->readonly;

	    SETMSG1("Duplicate SELECT-variables encountered in the view '%s' => removing\n", 
		    vname);
	    PRTMSG(msg);
	    
	    
	    /* error_count++; */
	    
	    n = ODB_remove_duplicates(sp,
				      v->table_index,
				      v->tag,
				      v->call_arg,
				      v->def_put,
				      v->alias_put,
				      v->def_get,
				      v->alias_get);
	  }
	} /* while (dupl_exist) */

	v->nselect = n;
      }

      if (error_count == 0 && norderby>0) {
	/* Check for duplicate symbols in ORDERBY */

	ODB_Symbol **seltag;
	Boolean dupl_exist;

	ALLOC(seltag, norderby);
	for (k=0; k<norderby; k++) {
	  int kk = k + (nselect_all + nwhere);
	  ODB_Symbol *psym;

	  ALLOC(psym, 1);
	  psym->name = v->tag[kk];

	  seltag[k] = psym;
	}

	dupl_exist = ODB_dupl_symbols(seltag, norderby, 0);

	if (dupl_exist) {
	  for (k=0; k<norderby; k++) {
	    fprintf(stderr,"k=%d: '%s'\n",k,seltag[k]->name);
	  }

	  SETMSG1("Duplicate ORDERBY-variables encountered in the view '%s'\n", vname);
	  PRTMSG(msg);

	  error_count++;
	}

	for (k=0; k<norderby; k++) {
	  FREE(seltag[k]);
	}
	FREE(seltag);
      }

      FREE(in_select);
      FREE(in_where);
      FREE(in_orderby);
      
      if (error_count > 0) YYerror("Syntax error");
    }
    break;

  default:
    SETMSG1("Operation '%s' not supported/implemented",ODB_keymap(what));
    YYerror(msg);
    break;
  }

  return pnode;
}


PUBLIC ODB_Symbol **
ODB_resolve_relations(const char *label,
		      SymbolParam_t *inout,
		      const char *vname,
		      ODB_Table **table, 
		      int ntable,
		      ODB_Symbol **sym, 
		      int *sign,
		      int nsym,
		      Boolean allow_dollar,
		      Boolean allow_hash,
		      int *nsym_out,
		      int **sign_out)
{
  ODB_Symbol **newsym = NULL;
  Boolean has_symbol_param = (inout != NULL);
  Boolean on_error = 0;
  Boolean has_sign = (sign != NULL && sign_out != NULL);
  int linkmode_1 = 1;
  int linkmode_2 = 2;
  int ReadOnly = 1;
  int *refcount = NULL;
  int *linkmode = NULL;
  int i,j;
  int more_than_one;
  int less_than_one;
  int zero = 0;

  /* fprintf(stderr,"ODB_resolve_relations('%s')\n",label); */

  *nsym_out = 0;

  ALLOC(refcount, nsym);
  ALLOC(linkmode, nsym);

  for (j=0; j<nsym; j++) {
    char *s = sym[j]->name;
    char *pvar = NULL;
    char *pmember = NULL;
    char *ptable = NULL;
    char *xpvar = NULL;
    Boolean is_hash = IS_HASH(s);
    Boolean linkoffset = 0;
    Boolean linklen = 0;

    /* fprintf(stderr,"ODB_resolve_relations(A): name[%d]='%s'\n",j,s); */

    refcount[j] = 0;
    linkmode[j] = 0;

    if (!allow_hash && is_hash) {
      fprintf(stderr,
	      "Hash symbols ('%s') cannot be present in %s-clause; view '%s'\n",
	      s, label, vname);
      on_error++;
      continue;
    }
    if (allow_dollar && IS_DOLLAR(s)) continue;

    if (is_hash) {
      pvar = STRDUP(s);
      ptable = STRDUP(s+1);
    }
    else {
      ODB_split(s, NULL, &pvar, &pmember, &ptable);
    }

    if (pmember) {
      if (strequ(pmember,"off") || strequ(pmember,"offset")) {
	ALLOC(xpvar, strlen(pvar) + 20);
	sprintf(xpvar,"LINKOFFSET(%s)",pvar);
	linkoffset = 1;
      }
      else if (strequ(pmember,"len") || strequ(pmember,"length")) {
	ALLOC(xpvar, strlen(pvar) + 20);
	sprintf(xpvar,"LINKLEN(%s)",pvar);
	linklen = 1;
      }
    }

    for (i=0; i<ntable; i++) {
      extern char *one_tables;
      ODB_Table *t = table[i];
      char *tname = t->table->name;
      int index = -1;
      Boolean found = 0;
      Boolean retry = 0;

    retry_again:
      index = -1;
      found = ODB_in_table(ODB_NAME, pvar, t, &index);

      if (found && ptable) found = strequ(tname, ptable);

      if (!found) {
	/* No progress; Try with links if applicable ... */

	if (t->nlink > 0 && pmember && xpvar) {
	  found = ODB_in_table(ODB_NAME, xpvar, t, &index);

	  if (found && ptable) found = strequ(tname, ptable);
	  if (found) found = (t->linkmode[index] > 0);
	} /* if (t->nlink > 0 && ... */
      } /* if (!found) */

      if (!found && one_tables && t->any_sharedlinks && !retry) {
	/* Still no progress; Try sharedlinks if applicable ... */
	char *x = xpvar ? ODB_extract(xpvar, '(',')') : STRDUP(pvar);
	char *y = strchr(x,'.');
	retry = 1;
	if (!y) {
	  char *master = ODB_get_sharedlinkname(x, one_tables);
	  FREE(x);
	  if (master) {
	    char *new_s;
	    int len_new_s = 0;
	    int len_master = strlen(master);
	    FREE(pvar);
	    if (linkoffset || linklen) {
	      ALLOC(pvar,len_master+20);
	      sprintf(pvar,"%s.%s",master,linkoffset?"offset":"length");
	      FREE(xpvar);
	      ALLOC(xpvar, len_master + 20);
	      sprintf(xpvar,"%s(%s)",linkoffset?"LINKOFFSET":"LINKLEN",master);
	    }
	    else {
	      ALLOC(pvar,len_master+1);
	      sprintf(pvar,"%s",master);
	    }
	    len_new_s += strlen(pvar);
	    if (ptable)  len_new_s += strlen(ptable) + 1;
	    ALLOC(new_s, len_new_s + 1);
	    sprintf(new_s,"%s%s%s",
		    pvar, 
		    ptable  ? "@" : "", ptable  ? ptable  : "");
	    sym[j] = ODB_new_symbol(ODB_NAME, new_s); /* change sym[j] !!!! */
	    FREE(new_s);
	    FREE(master);
	    goto retry_again;
	  }
	}
	FREE(x);
      }

      if (found) {
	refcount[j]++;
	linkmode[j] = (index >= 0) ? t->linkmode[index] : 0;
	/*
	{
	  char *typename = (index >= 0) ? t->type[index]->type->name : NIL;
	  int klinkmode = (index >= 0) ? t->linkmode[index] : -1;
	  fprintf(stderr,"resolve(j=%d,i=%d): refcount=%d, linkmode=%d",
		  j,i,refcount[j],linkmode[j]);
	  fprintf(stderr,
		  ", pvar='%s', xpvar='%s', pmember='%s', ptable='%s', index=%d, type='%s', linkmode=%d\n",
		  pvar, xpvar ? xpvar : NIL, pmember ? pmember : NIL,
		  ptable ? ptable : NIL, index, typename, klinkmode);
	}
	*/
      }
    } /* for (i=0; i<ntable; i++) */

    FREE(xpvar);
    FREE(pvar);
    FREE(pmember);
    FREE(ptable);
  } /* for (j=0; j<nsym; j++) */

  /* Check if any "refcount[]" greater than one.
     That means ambiguous tables found i.e.
     a symbol can be present in more than one table.
     This is an error. */

  more_than_one = 0;
  for (j=0; j<nsym; j++) {
    more_than_one |= (refcount[j] > 1);
  }

  if (more_than_one) {
    on_error = 1;

    for (j=0; j<nsym; j++) {
      if (refcount[j] > 1) {
	fprintf(stderr,"Ambiguous %s-symbol '%s' encountered in view '%s'. ",
		label, sym[j]->name, vname);
	fprintf(stderr,"Related to more than one FROM-table.\n");
      }
    } /* for (j=0; j<nsym; j++) */
  }

  /* Check if any "refcount[]" equal to zero.
     That may be mean that one of LINKOFFSET or LINKLEN 
     or even both is present.
     Alternatively it means that a symbol is not present 
     in any given table, which is an error (except of course
     when a $-symbol is in concern in the WHERE-part) */

  less_than_one = 0;
  for (j=0; j<nsym; j++) {
    char *s = sym[j]->name;
    if (allow_dollar && IS_DOLLAR(s)) continue; /* Disregard, if a dollar */
    less_than_one |= (refcount[j] < 1);
  }

  /* Check if any links are present in the given tables */
      
  if (!on_error) {
    if (less_than_one) {
      int links_present = 0;

      for (i=0; i<ntable; i++) {
	ODB_Table *t = table[i];
	links_present |= (t->nlink > 0);
      }

      if (!links_present) 
	on_error = 1; /* I.e. no reason to search for LINKLEN or so */
    } /* if (less_than_one) */
  }

  /* Search tables for a matching LINKOFFSET/LINKLEN or name.offset/name.len 
     Expand partial names */

  if (!on_error) {
    int count = 0;

    for (j=0; j<nsym; j++) {
      Boolean is_readonly = (has_symbol_param && inout->readonly[j]);
      char *s = sym[j]->name;
      char *pvar = NULL;
      char *pmember = NULL;
      char *ptable = NULL;
      Boolean is_hash = IS_HASH(s);

      ODB_pushi(has_sign ? sign[j] : zero);

      if (refcount[j] == 1 || (allow_dollar && IS_DOLLAR(s))) {
	char *st = s;
	ODB_pushi(linkmode[j]);

	if (!(allow_dollar && IS_DOLLAR(s))) {
	  if (is_hash) {
	    pvar = STRDUP(s);
	    ptable = STRDUP(s+1);
	  }
	  else {
	    ODB_split(s, NULL, &pvar, &pmember, &ptable);
	  }
	  if (!ptable) {
	    char *xtable = NULL;
	    for (i=0; i<ntable; i++) {
	      ODB_Table *t = table[i];
	      char *tname = t->table->name;
	      Boolean found = ODB_in_table(ODB_NAME, pvar, t, NULL);
	      if (found) { /* The only occurence, since refcount[j] == 1 is checked */
		if (pmember) {
		  ALLOC(st, strlen(pvar) + strlen(pmember) + strlen(tname) + 10);
		  sprintf(st, "%s.%s@%s", pvar, pmember, tname);
		}
		else {
		  ALLOC(st, strlen(pvar) + strlen(tname) + 10);
		  sprintf(st, "%s@%s", pvar, tname);
		}
		break;
	      }
	    } /* for (i=0; i<ntable; i++) */
	    FREE(xtable);
	  }
	  FREE(pvar);
	  FREE(pmember);
	  FREE(ptable);
	}

	ODB_pushstr(st);
	ODB_pushi(is_readonly ? ReadOnly : zero);
	count++;
	continue; /* next j */
      }

      if (is_hash) {
	pvar = STRDUP(s);
	ptable = STRDUP(s+1);
      }
      else {
	ODB_split(s, NULL, &pvar, &pmember, &ptable);
      }
      
      if (!ptable) {
	char *xtable = NULL;
	char *xpvar = NULL;

	ALLOC(xpvar, strlen(pvar) + 20);
	sprintf(xpvar,"LINKOFFSET(%s)",pvar);

	refcount[j] = 0;

	for (i=0; i<ntable; i++) {
	  ODB_Table *t = table[i];
	  char *tname = t->table->name;
	  Boolean found = ODB_in_table(ODB_NAME, xpvar, t, NULL);
	  if (found && ptable) found = strequ(tname, ptable);
	  if (found) refcount[j]++;
	  if (found && !xtable && refcount[j] == 1) xtable = STRDUP(tname);
	} /* for (i=0; i<ntable; i++) */

	if (refcount[j] == 1) {
	  /* Bingo ! */
	  char *soffset = NULL;
	  char *slen = NULL;

	  ODB_pushi(linkmode_1);
	  if (xtable) {
	    ALLOC(soffset, strlen(xpvar) + strlen(xtable) + 5);
	    sprintf(soffset,"%s@%s",xpvar,xtable);
	  }
	  else {
	    soffset = STRDUP(xpvar);
	  }
	  ODB_pushstr(soffset);
	  ODB_pushi(is_readonly ? ReadOnly : zero);

	  if (xtable) {
	    ALLOC(slen, strlen(pvar) + strlen(xtable) + 20);
	    sprintf(slen,"LINKLEN(%s)@%s",pvar,xtable);
	  }
	  else {
	    ALLOC(slen, strlen(pvar) + 20);
	    sprintf(slen,"LINKLEN(%s)",pvar);
	  }

	  ODB_pushi(has_sign ? sign[j] : zero);
	  ODB_pushi(linkmode_2);
	  ODB_pushstr(slen);
	  ODB_pushi(is_readonly ? ReadOnly : zero);

	  count += 2;
	}
	else {
	  /* No luck */
	  fprintf(stderr,
		  "Variable '%s' is not uniquely found from any FROM-tables; view '%s'\n",
		  s, vname);
	  on_error = 1;
	}

	FREE(xpvar);
	FREE(xtable);
      }
      else {
	fprintf(stderr,
		"Error in variable '%s', view '%s'. No such table '%s' in FROM-list\n",
		s, vname, ptable);
	on_error = 1;
      }
      
      FREE(pvar);
      FREE(pmember);
      FREE(ptable);
    } /* for (j=0; j<nsym; j++) */

    if (!on_error) {
      SymbolParam_t *out = NULL;
      ALLOC(newsym, count);
      if (has_sign) ALLOC(*sign_out, count);
      if (has_symbol_param) {
	ALLOC(out, 1);
	out->nsym = count;
	ALLOC(out->sym, count);
	ALLOC(out->readonly, count);
      }

      *nsym_out = count;

      for (j=count-1; j>=0; j--) {
	int dummy = ODB_popi(); /* this is the readonly guy if applicable */
	char *s = ODB_popstr();
	Boolean is_hash = IS_HASH(s);
	int  lnmode = ODB_popi();
	int  key = ODB_popi();

	if (has_sign) (*sign_out)[j] = key;

	if (lnmode == 0) {
	  newsym[j] = ODB_new_symbol(is_hash ? ODB_HASHNAME : ODB_NAME, s);
	}
	else if (lnmode == 1) {
	  char *tname = strrchr(s,'@');
	  char *x = ODB_extract(s,'(',')');
	  char *y = strchr(x,'.');
	  if (y) *y = '\0';
	  if (!tname) tname = "";
	  ALLOC(y, strlen(x) + strlen(tname) + 20);
	  sprintf(y,"LINKOFFSET(%s)%s",x,tname);
	  newsym[j] = ODB_new_symbol(ODB_NAME, y);
	  FREE(x);
	}
	else if (lnmode == 2) {
	  char *tname = strrchr(s,'@');
	  char *x = ODB_extract(s,'(',')');
	  char *y = strchr(x,'.');
	  if (y) *y = '\0';
	  if (!tname) tname = "";
	  ALLOC(y, strlen(x) + strlen(tname) + 20);
	  sprintf(y,"LINKLEN(%s)%s",x,tname);
	  newsym[j] = ODB_new_symbol(ODB_NAME, y);
	  FREE(x);
	}
	if (has_symbol_param) {
	  out->sym[j] = newsym[j];
	  out->readonly[j] = dummy;
	}
      } /* for (j=count-1; j>=0; j--) */

      if (has_symbol_param) {
	int jj;
	/* fprintf(stderr,"<before> inout->nsym = %d\n",inout->nsym); 
	for (jj=0; jj<inout->nsym; jj++) {
	  fprintf(stderr,"@%d: '%s', readonly=%d\n",
		  jj,inout->sym[jj]->name,inout->readonly[jj]);
	}
	*/
	inout->nsym = out->nsym;
	inout->sym = out->sym;
	inout->readonly = out->readonly;
	/*
	fprintf(stderr,"<afterr> inout->nsym = %d\n",inout->nsym);
	for (jj=0; jj<inout->nsym; jj++) {
	  fprintf(stderr,"@%d: '%s', readonly=%d\n",
		  jj,inout->sym[jj]->name,inout->readonly[jj]);
	}
	*/
      }
    } /* if (!on_error) */
  }
  
  /* Errors ? */

  if (on_error) {
    SETMSG2("Error in building table-to-%s-symbol relations in view '%s'",
	    label, vname);
    YYerror(msg);
  }

  /*
  if (newsym) {
    int count = *nsym_out;
    for (j=0; j<count; j++) {
      fprintf(stderr,"resolve(%s, %s): %d : symref=%s\n",
	      vname,label,j,symref(newsym[j]));
    }
  }
  */

  FREE(refcount);
  FREE(linkmode);

  return newsym;
}


Boolean
ODB_matchup_sym(Boolean report_error,
		const char *target_label,
		ODB_Symbol **target,
		int ntarget,
		const char *with_label,
		ODB_Symbol **with,
		int nwith,
		int *key)
{
  int i, j, errcnt = 0;
  Boolean has_key = (key != NULL);

  for (j=0; j<ntarget; j++) {
    char *st = target[j]->name;
    Boolean found = 0;

    for (i=0; i<nwith; i++) {
      char *sw = with[i]->name;
      if (strequ(st,sw)) {
	found = 1;
	/* if (has_key) key[j] = key[j] * (i + 1); */
	if (has_key) {
	  int maxcols = ODB_maxcols();
	  if (ABS(key[j]) != maxcols) {
	    key[j] = key[j] * (i + 1);
	  }
	  else if (key[j] ==  maxcols) { /* ABS-sorting, ascending */
	    key[j] =  maxcols + i + 1;
	  }
	  else if (key[j] == -maxcols) { /* ABS-sorting, descending */
	    key[j] = -(maxcols + i + 1);
	  }
	}
	break;
      }
    } /* for (i=0; i<nwith; i++) */

    if (!found) {
      if (report_error) {
	fprintf(stderr,
		"%s-variable '%s' is not specified in the %s-list\n",
		target_label, st, with_label);
      }
      if (has_key) key[j] = 0;
      errcnt++;
    }
  } /* for (j=0; j<ntarget; j++) */

  if (report_error && errcnt > 0) {
    fprintf(stderr,"%s-variables:\n",target_label);
    for (j=0; j<ntarget; j++) {
      char *st = target[j]->name;
      fprintf(stderr,"\t%d:\t%s\n",j,st);
    }
    fprintf(stderr,"%s-variables:\n",with_label);
    for (i=0; i<nwith; i++) {
      char *sw = with[i]->name;
      fprintf(stderr,"\t%d:\t%s\n",i,sw);
    }
  } /* if (report_error && errcnt > 0) */

  return (errcnt > 0);
}


int
ODB_wildcard(const char *s,
	     ODB_Table **from,
	     int nfrom)
{
  int j, count = 0;
  Boolean found;
  int table_idx = -1;
  int name_idx = -1;
  char *pvar = NULL;
  char *pmember = NULL;
  char *ptable = NULL;

  (void) ODB_split(s, NULL, &pvar, &pmember, &ptable);

  if (!ptable) {
    SETMSG1("Table not speficied in SELECT-wildcard definition '%s'",s);
    YYerror(msg);
  }
  else {
    /* Cross-check that the ptable is a valid one */
    found = 0;
    for (j=0; j<nfrom; j++) {
      found = strequ(ptable,from[j]->table->name);
      if (found) {
	table_idx = j;
	break;
      }
    }
    if (!found) {
      SETMSG2("Invalid table name '%s' in SELECT-wildcard definition '%s'",
	      ptable,s);
      YYerror(msg);
    }
  }

  if (!pvar) {
    SETMSG1("Variable name not speficied in SELECT-wildcard definition '%s'",s);
    YYerror(msg);
  }
  
  if (!pmember) {
    /* A Bitfield member is NOT to be scanned */
    if (!strequ(pvar,"*")) {
      SETMSG1("Invalid SELECT-wildcard definition '%s'. Use '*@table'",s);
      YYerror(msg);
    }
    /* All okay */
    count = from[table_idx]->nsym;
    for (j=0; j<count; j++) {
      char *p = from[table_idx]->sym[j]->name;
      char *c;
      ALLOC(c, strlen(p) + 1 + strlen(ptable) + 1);
      sprintf(c,"%s@%s",p,ptable);
      ODB_pushstr(c);
    }
  }
  else {
    /* Bitfield members are to be scanned */
    if (!strequ(pmember,"*")) {
      SETMSG1("Invalid SELECT-wildcard definition '%s'. Use 'name.*@table'",s);
      YYerror(msg);
    }
    /* Cross-check that the pvar exists in the ptable i.e. from[table_idx] */
    found = 0;
    for (j=0; j<from[table_idx]->nsym; j++) {
      found = strequ(pvar, from[table_idx]->sym[j]->name);
      if (found) {
	name_idx = j;
	break;
      }
    }
    if (!found) {
      SETMSG3("Error in SELECT-wildcard '%s': Variable '%s' is not present in table '%s'",
	      s, pvar, ptable);
      YYerror(msg);
    }
    /* Make sure it is a Bitfield */
    if (!from[table_idx]->type[name_idx]->bitstream) {
      SETMSG2("Error in SELECT-wildcard '%s': Variable '%s' is not a bitfield",s,pvar);
      YYerror(msg);
    }
    /* All okay */
    count = from[table_idx]->type[name_idx]->nsym;
    for (j=0; j<count; j++) {
      char *p = from[table_idx]->type[name_idx]->member[j]->name;
      char *c;
      ALLOC(c, strlen(pvar) + 1 + strlen(p) + 1 + strlen(ptable) + 1);
      sprintf(c,"%s.%s@%s",pvar,p,ptable);
      ODB_pushstr(c);
    }
  }
  

  FREE(pvar);
  FREE(pmember);
  FREE(ptable);

  return count;
}


PUBLIC Boolean
ODB_is_integer(const char *s)
{
  Boolean is_integer = 0;
  if (s && (isdigit(*s) || (*s == '+') || (*s == '-'))) {
    double d = atof(s);
    double flr = floor(d);
    is_integer = (d == flr && flr >= -INT_MAX && flr <= INT_MAX);
  }
  /*
  fprintf(stderr,
	  "ODB_is_integer('%s'): is_integer = %d\n",
	  s ? s : NIL,(int)is_integer);
  */
  return is_integer;
}


PRIVATE void
Form_AND_expr(ODB_View *pview, ODB_Tree *pcond)
{
  if (pcond) {
    int what = pcond->what;
    if (what == ODB_AND) {
      ODB_Tree *left = pcond->argv[0];
      ODB_Tree *right = pcond->argv[1];

      if (left && left->what != ODB_AND) {
	ODB_pushexpr(left);
	pview->andlen++;
      } 
      else {
	Form_AND_expr(pview, left);
      }

      if (right && right->what != ODB_AND) {
	ODB_pushexpr(right);
	pview->andlen++;
      }
      else {
	Form_AND_expr(pview, right);
      }
    } /* if (what == ODB_AND) */
  }
}


PUBLIC void
ODB_setup_where(ODB_View *pview)
{
  int j;
  ODB_Tracesym t;
  Boolean *has_Unique;
  
  t.flag = 0;
  t.next = pview->nselect_all;
  t.maxfrom = 0;
  t.table_index = pview->table_index;
  t.where = pview->def_put;
  t.tag = pview->tag;
  t.has_maxcount = 0;
  t.has_Unique = 0;
  
  (void) ODB_trace_symbols(pview->cond, &t);
  
  /* Check if the special maxcount() function has been referred */
  if (t.has_maxcount) t.maxfrom = pview->nfrom - 1;
  pview->maxfrom = t.maxfrom;
  
  /* fprintf(stderr,"ODB_VIEW(%s): maxfrom = %d\n",name,maxfrom); */
  
  /* Check "string"'s */
  
  t.flag = 1;
  t.next = pview->nselect_all;
  t.maxfrom = 0;
  t.table_index = pview->table_index;
  t.where = pview->def_put;
  t.tag = pview->tag;
  t.has_maxcount = 0;
  t.has_Unique = 0;
  
  (void) ODB_trace_symbols(pview->cond, &t);

  /* Active TABLEs */

  CALLOC(pview->active, pview->nfrom);

  for (j=0; j<pview->nselect; j++) {
    int tidx = pview->table_index[j];
    pview->active[tidx] = 1;
  }

  /* Prepare for merged table indices */

  CALLOC(pview->merged_with, pview->nfrom);
  for (j=0; j<pview->nselect; j++) {
    int tidx = pview->table_index[j];
    pview->merged_with[tidx] = NULL;
  } /* for (j=0; j<pview->nselect; j++) */

  /* Form the AND-expression list */

  pview->andlen = 0;
  FREE(pview->andlist);

  Form_AND_expr(pview, pview->cond);

  if (pview->andlen == 0) {
    ODB_pushexpr(pview->cond);
    pview->andlen = 1;
  }

  ALLOC(pview->andlist, pview->andlen);
  ALLOC(has_Unique, pview->andlen);

  for (j=pview->andlen-1; j>=0; j--) {
    ODB_Tree *expr = ODB_popexpr();
    pview->andlist[j].expr = expr;
    t.flag = 2;
    t.next = 0;
    t.maxfrom = 0;
    t.table_index = NULL;
    t.where = NULL;
    t.tag = NULL;
    t.has_maxcount = 0;
    t.has_Unique = 0;

    (void) ODB_trace_symbols(expr, &t);

    if (t.has_maxcount) t.maxfrom = pview->nfrom - 1;
    has_Unique[j] = t.has_Unique;

    pview->andlist[j].maxfrom = t.maxfrom;
  }

  /* Unhoist the Unique() AND-expr to the most inner loop (i.e. pview->maxfrom) */
  for (j=0; j<pview->andlen; j++) {
    if (has_Unique[j]) pview->andlist[j].maxfrom = pview->maxfrom;
  }

  FREE(has_Unique);

  /*
  fprintf(stderr,"*** DEBUG print from ODB_setup_where ***\n");
  fprintf(stderr,"View='%s' : No. of AND-expressions = %d\n",
	  pview->view->name,pview->andlen);
  for (j=0; j<pview->andlen; j++) {
    ODB_Tree *expr = pview->andlist[j].expr;
    fprintf(stderr,"\t(%d) : addr=0x%x : maxfrom = %d (nfrom-1=%d, Views maxfrom=%d)\n",
	    j,
	    expr, pview->andlist[j].maxfrom,
	    pview->nfrom - 1, pview->maxfrom);
    dump_c(stderr, 0, expr);
    fprintf(stderr,"\n");
  }
  fprintf(stderr,"*** End of DEBUG print ***\n");
  */
}


Boolean ODB_fixconv(ODB_Tree *pnode)
{
  Boolean fixed = 0;
  extern int LEX_convflag;
  extern double LEX_unconv_value;
  if (LEX_convflag) {
    if (pnode->what == ODB_NUMBER) {
      double dval = pnode->dval;
      switch (LEX_convflag) {
      case 1: /* Celsius */
	dval = -LEX_unconv_value + 273.15e0;
	fixed = 1;
	break;
      case 2: /* Fahrenheit */
	dval = -LEX_unconv_value;
	dval = ((-LEX_unconv_value - 32)*5)/9 + 273.15e0;
	fixed = 1;
	break;
      }
      pnode->dval = dval;
    }
    LEX_convflag = 0;
    LEX_unconv_value = 0;
  }
  return fixed;
}
