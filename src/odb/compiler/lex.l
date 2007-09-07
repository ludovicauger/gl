%{ 

/* Important:
   If compiling with flex, please *DO COMPILE* with lex-compatibility option
   "-l" in order to get effect of %array instead of %pointer i.e. 
   extern char yytext[] instead of extern char *yytext !! ;-(
 */

#include "defs.h" 

#if defined(YYLMAX)
#undef YYLMAX
#define YYLMAX 65536
#endif

extern FILE *fpsrc;
extern int optlevel;
extern Boolean verbose;
extern int include_nesting;
extern FILE *yyin;
extern char *odb_source;
extern int ODB_lineno;

int LEX_convflag = 0;
double LEX_unconv_value = 0;

int LEX_in_where = 0;
int LEX_auto_usd_count = 0;

%}

%p 15000
%a 9000
%n 4000
%e 4000
%o 8000

%s LEX_NORMAL
%s LEX_INCLUDE
%s LEX_SET
%s LEX_TYPE
%s LEX_TABLE
%s LEX_VIEW
%s LEX_FROM
%s LEX_ORDERBY
%s LEX_EXCLUDED_BY_IFDEF

%{

PRIVATE Boolean in_comment = 0;

#define ZEROSTR  "\0"
#define DBLSLASH "// "

#define SRC(s) { if (fpsrc) { fprintf(fpsrc,"%s%s ",s,yytext); } }
#define ZSRC   SRC(ZEROSTR)
#define NEWLINE  { if (fpsrc) { fprintf(fpsrc,"\n%s",in_comment ? DBLSLASH : ZEROSTR); } }

PUBLIC  int ODB_lineno = 1;

PRIVATE int first_time = 1;

#define NSTATE_STACK_DEPTH 32
PRIVATE int state[NSTATE_STACK_DEPTH] = { 0 };
PRIVATE int *p_state = state;

PRIVATE void
LEX_next_state(int next) {
	BEGIN(next); 
	/* fprintf(stderr,"==> Entering LEX_next_state(%d)\n",next); */
	*++p_state = next; 
	LEX_in_where = 0;
}

PUBLIC void
LEX_prev_state() {
	int lstate = *p_state;
	if (lstate == LEX_INCLUDE && fpsrc) { in_comment = 0; NEWLINE;  }
	p_state--; 
	/* fprintf(stderr,"<== Leaving LEX_prev_state(): %d : %d\n",
	           lstate, *p_state); */
	LEX_in_where = 0;
	BEGIN(*p_state); 
}

PRIVATE void
LEX_all_states(FILE *fp)
{
	fprintf(fp,"*** LEX state numbers:\n");
	fprintf(fp,"LEX_NORMAL            = %d\n",LEX_NORMAL);
	fprintf(fp,"LEX_INCLUDE           = %d\n",LEX_INCLUDE);
	fprintf(fp,"LEX_SET               = %d\n",LEX_SET);
	fprintf(fp,"LEX_TYPE              = %d\n",LEX_TYPE);
	fprintf(fp,"LEX_TABLE             = %d\n",LEX_TABLE);
	fprintf(fp,"LEX_VIEW              = %d\n",LEX_VIEW);
	fprintf(fp,"LEX_FROM              = %d\n",LEX_FROM);
	fprintf(fp,"LEX_ORDERBY           = %d\n",LEX_ORDERBY);
	fprintf(fp,"LEX_EXCLUDED_BY_IFDEF = %d\n",LEX_EXCLUDED_BY_IFDEF);
}

PUBLIC void 
LEX_print_state(FILE *fp)
{
	int level = 0;
	int *p = NULL;
	LEX_all_states(fp);
	do {
	  p = &state[level];
	  fprintf(fp,"LEX-state nesting level#%d : %d\n",level,*p);
	  level++;
	} while ( p != p_state && level < NSTATE_STACK_DEPTH );
}

#ifdef FLEX_SCANNER
/* Specific to flex scanner */
#define MAX_INCLUDE_DEPTH NSTATE_STACK_DEPTH
PRIVATE YY_BUFFER_STATE include_stack[MAX_INCLUDE_DEPTH];
PRIVATE int include_stack_ptr = 0;
#endif

PUBLIC FILE *
LEX_open_include(const char *filename)
{
  FILE *fp = FOPEN(filename, "r");
  int lineno = 0;

  if (verbose) fprintf(stderr,"*** Including \"%s\"\n",filename);

  if (!fp) {
    SETMSG1("Can't open include-file '%s'",filename);
    YYerror(msg);
  }

#ifdef FLEX_SCANNER
  /* Specific to flex scanner */
  if (include_stack_ptr >= MAX_INCLUDE_DEPTH) {
    SETMSG1("Includes nested too deeply. Maximum depth = %d",MAX_INCLUDE_DEPTH);
    YYerror(msg);
  }
  include_stack[include_stack_ptr++] = YY_CURRENT_BUFFER;
#endif

  lineno = ODB_lineno;
  
  ODB_pushFILE(yyin);
  ODB_pushstr(odb_source);
  ODB_pushi(lineno);
  
  yyin = fp;
  odb_source = STRDUP(filename);
  ODB_lineno = 1;
  include_nesting++;

#ifdef FLEX_SCANNER
  /* Specific to flex scanner */
  yy_switch_to_buffer(yy_create_buffer(yyin, YY_BUF_SIZE));
  BEGIN(*p_state);
#endif

  return fp;
}


PUBLIC void
LEX_close_include()
{
  FILE *tmp = yyin;
  int lineno = ODB_popi();
  extern int ODB_lineno;
  
  if (verbose) 
    fprintf(stderr,"*** End of Include with \"%s\"***\n",odb_source);
    
  ODB_lineno = lineno;
  odb_source = ODB_popstr();
  yyin = ODB_popFILE();
  
  FCLOSE(tmp);

  include_nesting--;

#ifdef FLEX_SCANNER
  /* Specific to flex scanner */
  if ( --include_stack_ptr < 0 ) {
    YYerror("Programming error: Include stack underflow");
  }
  else {
    yy_delete_buffer(YY_CURRENT_BUFFER);
    yy_switch_to_buffer(include_stack[include_stack_ptr]);
  }
#endif

  if (verbose) 
    fprintf(stderr,"*** Proceeding with \"%s\"***\n",odb_source);
}


PUBLIC
double Atof(char *s) /* Modifies the argument (length unchanged) */
{
  double res = 0;
  if (s) {
    char *p = s;
    while (*p) { if (*p == 'd' || *p == 'D') *p = 'e'; ++p; }
    res = atof(s);
  }
  return res;
}


#undef yywrap

PUBLIC 
int yywrap(void) 
{
  int rc = 1; /* No more input to come */
  if (include_nesting > 0) {
    LEX_close_include();
    rc = 0; /* There IS indeed more input to come */
  } 
  return rc;
}

%}

Number	((([0-9]+)|([0-9]*\.[0-9]+))([eEdD][-+]?[0-9]+)?)
Name	[_@A-Za-z][@\._A-Za-z0-9]*
USDName	[$]([_A-Za-z0-9]*|[#])
HASHName [#][_A-Za-z0-9]*
String	(\"[^"\n]*\")|(\'[^'\n]*\')
OptLevel [ \t]*[/][/][ \t]*[\@]OPT[ \t]*=[ \t]*[0-9]*[ \t]*[\n]
Comment  (([/][/].*)|([-][-][ \t]).*)[\n]
Define  [#][ \t]*define[ \t]+[_A-Za-z0-9]*[ \t]*[0-9]*[ \t]*[\n]
Undef   [#][ \t]*undef[ \t]+[_A-Za-z0-9]*[ \t]*[0-9]*[ \t]*[\n]
Ifdef   [#][ \t]*ifdef[ \t]+[_A-Za-z0-9]*[ \t]*[\n]
Ifndef  [#][ \t]*ifndef[ \t]+[_A-Za-z0-9]*[ \t]*[\n]
Endif   [#][ \t]*endif[ \t]*.*[\n]
Include ([#][ \t]*include)|(INCLUDE)|(include)

%%

%{
	if (first_time) {
   	  /* LEX_all_states(stderr); */
	  LEX_next_state(LEX_NORMAL);
	  first_time = 0;
	}

%}

\n		{ ODB_lineno++; NEWLINE; }

^[ \t]*\n	{ ODB_lineno++; }

[ \t\\]+	;

^{Ifdef}	{
			double value = ODB_get_define(yytext);
			ODB_lineno++; 
			if (value == 0) {
				LEX_next_state(LEX_EXCLUDED_BY_IFDEF);
				/* if (verbose) fprintf(stderr,"==> Entering %s",yytext); */
			}
			/* if (fpsrc) fprintf(fpsrc,"// %s",yytext); */
		}

^{Ifndef}	{
			double value = ODB_get_define(yytext);
			ODB_lineno++; 
			if (value != 0) {
				LEX_next_state(LEX_EXCLUDED_BY_IFDEF);
				/* if (verbose) fprintf(stderr,"==> Entering %s",yytext); */
			}
			/* if (fpsrc) fprintf(fpsrc,"// %s",yytext); */
		}

^{Endif}	{
			/* if (fpsrc) fprintf(fpsrc,"// %s",yytext); */
			ODB_lineno++; 
			if (*p_state == LEX_EXCLUDED_BY_IFDEF) {
				/* if (verbose) fprintf(stderr,"==> Leaving %s",yytext); */
				LEX_prev_state();
			}
		}

<LEX_EXCLUDED_BY_IFDEF>.*[\n] {
			/* if (fpsrc) fprintf(fpsrc,"//!!! %s",yytext); */
			ODB_lineno++; 
		}

^{Define}	{ 
			char *p = strstr(yytext, "#define");
			if (p) {
			  p += 7;
			  ODB_put_define(p,1);
			}
			ODB_lineno++; 
		}

^{Undef}	{ 
			char *p = strstr(yytext, "#undef");
			if (p) {
			  p += 6;
			  ODB_put_define(p,0);
			}
			ODB_lineno++; 
		}

";"		{ 
		  Boolean do_newline = 1;
		  if (	 *p_state == LEX_SET
		      || *p_state == LEX_TYPE
		      || *p_state == LEX_TABLE
		      || *p_state == LEX_VIEW
		      || *p_state == LEX_FROM
		      || *p_state == LEX_ORDERBY
		      ) 
		  { 
			if (*p_state == LEX_SET) do_newline = 0;
			LEX_prev_state();
			if (*p_state == LEX_VIEW) LEX_prev_state();
		  } 
		  if (fpsrc) { 
			ZSRC; 
			if (do_newline) NEWLINE;
			in_comment = 0; 
		  }
		  LEX_in_where = 0;
		  return ODB_SEMICOLON;
		}


^{OptLevel}	{ 
			char *p = strchr(yytext, '=');
			if (p) optlevel = atoi(p+1);
			optlevel = MAX(0,optlevel);
			if (verbose) {
			   fprintf(stderr,
				"*** Warning: Optlevel = %d\n",optlevel);
			}
			ODB_lineno++; 
		}

{Comment}	{ 
			if (fpsrc) fprintf(fpsrc,"%s%s",yytext,
					   in_comment ? DBLSLASH : ZEROSTR);
			ODB_lineno++; 
		}

<LEX_NORMAL>^{Include} {
	LEX_next_state(LEX_INCLUDE);
	/* LEX_print_state(stderr); */
	SRC(DBLSLASH);
	in_comment = 1;
	return ODB_INCLUDE; }

<LEX_NORMAL>SET |
<LEX_NORMAL>set {
	LEX_next_state(LEX_SET);
	ZSRC;
	return ODB_SET; }

READONLY	|
readonly	{ ZSRC; return ODB_READONLY; }

READ_ONLY	|
read_only	{ ZSRC; return ODB_READONLY; }

READ[ \t\n]*ONLY	|
read[ \t\n]*only	{ ZSRC; return ODB_READONLY; }

UPDATED		|
updated		{ ZSRC; return ODB_UPDATED; }

UPDATABLE	|
updatable	{ ZSRC; return ODB_UPDATED; }

<LEX_NORMAL>REORDER |
<LEX_NORMAL>reorder { ZSRC; return ODB_REORDER; }

<LEX_NORMAL>NO[ \t\n]*REORDER |
<LEX_NORMAL>NO[ \t\n]*reorder |
<LEX_NORMAL>no[ \t\n]*reorder |
<LEX_NORMAL>no[ \t\n]*REORDER { ZSRC; return ODB_NOREORDER; }

<LEX_NORMAL>INSERT |
<LEX_NORMAL>insert { ZSRC; return ODB_INSERT; }

<LEX_NORMAL>NO[ \t\n]*INSERT |
<LEX_NORMAL>NO[ \t\n]*insert |
<LEX_NORMAL>no[ \t\n]*insert |
<LEX_NORMAL>no[ \t\n]*INSERT { ZSRC; return ODB_NOINSERT; }

<LEX_NORMAL>SAFE[ \t\n]*GUARD |
<LEX_NORMAL>SAFE[ \t\n]*guard |
<LEX_NORMAL>safe[ \t\n]*GUARD |
<LEX_NORMAL>safe[ \t\n]*guard { ZSRC; return ODB_SAFEGUARD; }

<LEX_NORMAL>NO[ \t\n]*SAFE[ \t\n]*GUARD |
<LEX_NORMAL>NO[ \t\n]*SAFE[ \t\n]*guard |
<LEX_NORMAL>NO[ \t\n]*safe[ \t\n]*GUARD |
<LEX_NORMAL>NO[ \t\n]*safe[ \t\n]*guard { ZSRC; return ODB_NOSAFEGUARD; }

<LEX_NORMAL>no[ \t\n]*SAFE[ \t\n]*GUARD |
<LEX_NORMAL>no[ \t\n]*SAFE[ \t\n]*guard |
<LEX_NORMAL>no[ \t\n]*safe[ \t\n]*GUARD |
<LEX_NORMAL>no[ \t\n]*safe[ \t\n]*guard { ZSRC; return ODB_NOSAFEGUARD; }

<LEX_NORMAL>RESET	|
<LEX_NORMAL>reset	{ ZSRC; return ODB_RESET; }

<LEX_NORMAL>ALIGN	|
<LEX_NORMAL>align	{ ZSRC; return ODB_ALIGN; }

<LEX_NORMAL>ONELOOPER	|
<LEX_NORMAL>onelooper	{ ZSRC; return ODB_ONELOOPER; }

<LEX_NORMAL>SHAREDLINK	|
<LEX_NORMAL>sharedlink	{ ZSRC; return ODB_SHAREDLINK; }

<LEX_NORMAL>CREATE[ \t\n]*TYPE |
<LEX_NORMAL>CREATE[ \t\n]*type |
<LEX_NORMAL>create[ \t\n]*TYPE |
<LEX_NORMAL>create[ \t\n]*type |
<LEX_NORMAL>typedef	       |
<LEX_NORMAL>TYPEDEF	       {
	LEX_next_state(LEX_TYPE);
	ZSRC;
	return ODB_TYPE; }

<LEX_NORMAL>CREATE[ \t\n]*TABLE |
<LEX_NORMAL>CREATE[ \t\n]*table |
<LEX_NORMAL>create[ \t\n]*TABLE |
<LEX_NORMAL>create[ \t\n]*table {
	LEX_next_state(LEX_TABLE);
	ZSRC;
	return ODB_TABLE; }

<LEX_TABLE>TYPE[ \t\n]*OF |
<LEX_TABLE>TYPE[ \t\n]*of |
<LEX_TABLE>type[ \t\n]*of |
<LEX_TABLE>type[ \t\n]*OF { 
		 ZSRC;
		 return ODB_TYPEOF;  }

<LEX_NORMAL>CREATE[ \t\n]*VIEW |
<LEX_NORMAL>CREATE[ \t\n]*view |
<LEX_NORMAL>CREATE[ \t\n]*VIEW |
<LEX_NORMAL>create[ \t\n]*view {
	LEX_next_state(LEX_VIEW);
	SRC(DBLSLASH);
	in_comment = 1;
	return ODB_VIEW; }

<LEX_NORMAL>EXIT |
<LEX_NORMAL>exit { SRC(DBLSLASH); return ODB_EXIT; }

<LEX_NORMAL>SELECT[ \t\n]*UNIQUE    |
<LEX_NORMAL>SELECT[ \t\n]*unique    |
<LEX_NORMAL>select[ \t\n]*unique    |
<LEX_NORMAL>select[ \t\n]*UNIQUE    |
<LEX_NORMAL>SELECT[ \t\n]*DISTINCT  |
<LEX_NORMAL>SELECT[ \t\n]*distinct  |
<LEX_NORMAL>select[ \t\n]*distinct  |
<LEX_NORMAL>select[ \t\n]*DISTINCT  { 
	LEX_next_state(LEX_VIEW);			
	ZSRC; 
	return ODB_SELECT_DISTINCT; }

<LEX_VIEW>SELECT[ \t\n]*UNIQUE	  |
<LEX_VIEW>SELECT[ \t\n]*unique	  |
<LEX_VIEW>select[ \t\n]*unique	  |
<LEX_VIEW>select[ \t\n]*UNIQUE	  |
<LEX_VIEW>SELECT[ \t\n]*DISTINCT  |
<LEX_VIEW>SELECT[ \t\n]*distinct  |
<LEX_VIEW>select[ \t\n]*distinct  |
<LEX_VIEW>select[ \t\n]*DISTINCT  { 
	ZSRC; 
	return ODB_SELECT_DISTINCT; }

<LEX_NORMAL>SELECT[ \t\n]*ALL	|
<LEX_NORMAL>select[ \t\n]*all	|
<LEX_NORMAL>select[ \t\n]*ALL	|
<LEX_NORMAL>SELECT[ \t\n]*all	|
<LEX_NORMAL>SELECT		|
<LEX_NORMAL>select		{
	LEX_next_state(LEX_VIEW);			
	ZSRC; 
	return ODB_SELECT_ALL; }

<LEX_VIEW>SELECT[ \t\n]*ALL	|
<LEX_VIEW>select[ \t\n]*all	|
<LEX_VIEW>select[ \t\n]*ALL	|
<LEX_VIEW>SELECT[ \t\n]*all	|
<LEX_VIEW>SELECT		|
<LEX_VIEW>select		{
	ZSRC; 
	return ODB_SELECT_ALL; }

<LEX_VIEW>FROM			|
<LEX_VIEW>from			{ 
	LEX_next_state(LEX_FROM);			
	ZSRC;
	return ODB_FROM; }

<LEX_FROM>WHERE			|
<LEX_FROM>where			{ 
	LEX_prev_state(); /* back to LEX_VIEW */
	LEX_in_where = 1;
	LEX_auto_usd_count = 0;
        ZSRC; 
	return ODB_WHERE; }

<LEX_VIEW>WHERE			|
<LEX_VIEW>where			{ 
	LEX_in_where = 1;
	LEX_auto_usd_count = 0;
        ZSRC; 
	return ODB_WHERE; }

<LEX_VIEW>OFFSET		|	
<LEX_VIEW>offset		{ ZSRC; return ODB_OFFSET; }

<LEX_VIEW>UNIQUE[ \t\n]*BY	|
<LEX_VIEW>UNIQUE[ \t\n]*by	|
<LEX_VIEW>unique[ \t\n]*by	|
<LEX_VIEW>unique[ \t\n]*BY	{ ZSRC; return ODB_UNIQUEBY; }

<LEX_VIEW>DISTINCT[ \t\n]*BY	|
<LEX_VIEW>DISTINCT[ \t\n]*by	|
<LEX_VIEW>distinct[ \t\n]*by	|
<LEX_VIEW>distinct[ \t\n]*BY	{ ZSRC; return ODB_UNIQUEBY; }

<LEX_VIEW>DISTINCT              |
<LEX_VIEW>distinct              |
<LEX_VIEW>UNIQUE                |
<LEX_VIEW>unique                {
	ZSRC; 
	return ODB_DISTINCT;    }

<LEX_VIEW>ORDER[ \t\n]*BY	|
<LEX_VIEW>ORDER[ \t\n]*by	|
<LEX_VIEW>order[ \t\n]*by	|
<LEX_VIEW>order[ \t\n]*BY	|
<LEX_VIEW>SORT[ \t\n]*BY	|
<LEX_VIEW>SORT[ \t\n]*by	|
<LEX_VIEW>sort[ \t\n]*by  	|
<LEX_VIEW>sort[ \t\n]*BY  	{ 
	LEX_next_state(LEX_ORDERBY);			
        ZSRC;
	return ODB_ORDERBY; }

<LEX_FROM>ORDER[ \t\n]*BY	|
<LEX_FROM>ORDER[ \t\n]*by	|
<LEX_FROM>order[ \t\n]*by	|
<LEX_FROM>order[ \t\n]*BY	|
<LEX_FROM>SORT[ \t\n]*BY	|
<LEX_FROM>SORT[ \t\n]*by	|
<LEX_FROM>sort[ \t\n]*by  	|
<LEX_FROM>sort[ \t\n]*BY  	{ 
	LEX_prev_state(); /* back to LEX_VIEW */
	LEX_next_state(LEX_ORDERBY);			
        ZSRC;
	return ODB_ORDERBY; }

<LEX_VIEW>AND			| 
<LEX_VIEW>and			| 
<LEX_VIEW>"&&"			{ ZSRC; return ODB_AND; }

<LEX_VIEW>"|"			{ ZSRC; return ODB_NORM; }

<LEX_VIEW>OR			| 
<LEX_VIEW>or			| 
<LEX_VIEW>"||"			{ ZSRC; return ODB_OR; }

<LEX_VIEW>BETWEEN		|
<LEX_VIEW>between		{ ZSRC; return ODB_BETWEEN; }

<LEX_VIEW>NOT[ \t\n]*LIKE	|
<LEX_VIEW>NOT[ \t\n]*like	|
<LEX_VIEW>not[ \t\n]*LIKE	|
<LEX_VIEW>not[ \t\n]*like	{ ZSRC; return ODB_NOTLIKE; }

<LEX_VIEW>LIKE			|
<LEX_VIEW>like			{ ZSRC; return ODB_LIKE; }

<LEX_VIEW>NOT[ \t\n]*RLIKE	|
<LEX_VIEW>NOT[ \t\n]*rlike	|
<LEX_VIEW>not[ \t\n]*RLIKE	|
<LEX_VIEW>not[ \t\n]*rlike	{ ZSRC; return ODB_NOTLIKE; }

<LEX_VIEW>RLIKE			|
<LEX_VIEW>rlike			{ ZSRC; return ODB_LIKE; }

<LEX_VIEW>"<>"		| 
<LEX_VIEW>"!="		|
<LEX_VIEW>"/="		{ ZSRC; return ODB_NE; }

<LEX_VIEW>"="		|
<LEX_VIEW>"=="		{ ZSRC; return ODB_EQ; }

<LEX_VIEW>">"		{ ZSRC; return ODB_GT; }
<LEX_VIEW>"<"		{ ZSRC; return ODB_LT; }
<LEX_VIEW>">="		{ ZSRC; return ODB_GE; }
<LEX_VIEW>"<="		{ ZSRC; return ODB_LE; }

<LEX_VIEW>NOT[ \t\n]*IN[ \t\n]*FILE	|
<LEX_VIEW>not[ \t\n]*in[ \t\n]*file	|
<LEX_VIEW>"!"[ \t\n]*IN[ \t\n]*FILE	|
<LEX_VIEW>"!"[ \t\n]*in[ \t\n]*file	{ ZSRC; return ODB_NOTINFILE; }

<LEX_VIEW>NOT[ \t\n]*IN |
<LEX_VIEW>not[ \t\n]*in |
<LEX_VIEW>"!"[ \t\n]*IN	|
<LEX_VIEW>"!"[ \t\n]*in	{ ZSRC; return ODB_NOTIN; }

<LEX_VIEW>IN[ \t\n]*FILE	|
<LEX_VIEW>in[ \t\n]*file	{ ZSRC; return ODB_INFILE; }

<LEX_VIEW>IN		|
<LEX_VIEW>in		{ ZSRC; return ODB_IN; }

<LEX_VIEW>"!" |
<LEX_VIEW>NOT |
<LEX_VIEW>not	{ ZSRC; return ODB_NOT; }

<LEX_ORDERBY>ASC	|
<LEX_ORDERBY>asc	{ ZSRC; return ODB_ASC; }

<LEX_ORDERBY>DESC	|
<LEX_ORDERBY>desc	{ ZSRC; return ODB_DESC; }

<LEX_ORDERBY>ABS	|
<LEX_ORDERBY>abs	{ ZSRC; return ODB_ABS; }

<LEX_VIEW>IS		|
<LEX_VIEW>is		{ ZSRC; return ODB_IS; }

<LEX_VIEW>NULL		|
<LEX_VIEW>null		{ ZSRC; return ODB_NULL; }

<LEX_VIEW>[?]		{ 
  int rc = LEX_in_where ? ODB_USDNAME : ODB_QMARK;
  if (LEX_in_where) {
    ODB_Symbol *psym = NULL;
    char *auto_usd = NULL;
    ALLOC(auto_usd,20);
    sprintf(auto_usd,"$%d",++LEX_auto_usd_count);
    psym = ODB_lookup(ODB_USDNAME,auto_usd,NULL);
    if (!psym) {
      const double auto_value = 0;
      psym = ODB_new_symbol(ODB_USDNAME,auto_usd);
      psym->dval = auto_value;
    }
    yylval.str = STRDUP(auto_usd);
    FREE(auto_usd);
  }
  ZSRC;
  return rc;
}

AS  |
as  { ZSRC; return ODB_AS; }

":" { ZSRC; return ODB_COLON; }

"[" { ZSRC; return ODB_LB; }
"]" { ZSRC; return ODB_RB; }
"(" { ZSRC; return ODB_LP; }
")" { ZSRC; return ODB_RP; }
"{" { ZSRC; return ODB_LCB; }
"}" { ZSRC; return ODB_RCB; }

"," { ZSRC; return ODB_COMMA; }

"**" | 
"^" { ZSRC; return ODB_POWER; }

"=" { ZSRC; return ODB_EQ; }
"+" { ZSRC; return ODB_ADD; }
"-" { ZSRC; return ODB_SUB; }

<LEX_VIEW>".*" { ZSRC; return ODB_DOTP; }

"*" { ZSRC; return ODB_STAR; }
"/" { ZSRC; return ODB_DIV; }
"%" { ZSRC; return ODB_MODULO; }

{String}	{ /* Either "string" or 'string' */
		  char quote = yytext[0];
		  ZSRC; 
		  yylval.str = STRDUP(yytext+1); /* skip open quote */
		  if (yytext[yyleng-1] != quote) {
			YYerror("Unterminated string");
		  } else  
			yylval.str[yyleng-2] = '\0';  /* remove close quote */
		  /*
		  if (strlen(yylval.str) != 8) {
			YYerror("String length not equal to 8");
		  }
		  */
		  return ODB_STRING;
		}

{Name}		{ /* A pure symbol;  
		     ODB_lowercase will do the STRDUP() as well */
		  ZSRC; 
		  yylval.str = ODB_lowercase(yytext);
		  return ODB_NAME;
		}

{USDName}	{ /* A symbol starting with a dollar;  
		     ODB_lowercase will do the STRDUP() as well */
		  ZSRC; 
		  yylval.str = ODB_lowercase(yytext);
		  return ODB_USDNAME;
		}

{HASHName}	{ /* A symbol starting with a hash (#);  
		     ODB_lowercase will do the STRDUP() as well */
		  ZSRC; 
		  yylval.str = ODB_lowercase(yytext);
		  return ODB_HASHNAME;
		}

{Number}[ \t\n]*[hH][pP][aA] { /* Hecto-Pascals to Pascals (hPa) (case doesn't matter) */
		  ZSRC; 
		  yytext[strlen(yytext)-1] = '\0';
		  yylval.dval = 100*Atof(yytext);
		  /* Reset the latest conversion (in case of unary-minus) */
		  LEX_convflag = 0;
		  LEX_unconv_value = 0;
		  return ODB_NUMBER; 
		}

{Number}[ \t\n]*[mM][bB][aA][rR] { /* mbar's to Pascals (case doesn't matter) */
		  ZSRC; 
		  yytext[strlen(yytext)-1] = '\0';
		  yylval.dval = 100*Atof(yytext);
		  /* Reset the latest conversion (in case of unary-minus) */
		  LEX_convflag = 0;
		  LEX_unconv_value = 0;
		  return ODB_NUMBER; 
		}

{Number}[ \t\n]*[wWsS]	{ /* longitude west or latitude south (case doesn't matter) */
		  ZSRC; 
		  yytext[strlen(yytext)-1] = '\0';
		  yylval.dval = -Atof(yytext);
		  /* Reset the latest conversion (in case of unary-minus) */
		  LEX_convflag = 0;
		  LEX_unconv_value = 0;
		  return ODB_NUMBER; 
		}

{Number}[ \t\n]*[eEnN]	{ /* longitude east or latitude north (case doesn't matter) */
		  ZSRC; 
		  yytext[strlen(yytext)-1] = '\0';
		  yylval.dval = +Atof(yytext);
		  /* Reset the latest conversion (in case of unary-minus) */
		  LEX_convflag = 0;
		  LEX_unconv_value = 0;
		  return ODB_NUMBER; 
		}

{Number}[ \t\n]*C	{ /* Celsius (Capital "C" at the end) */
		  double celsius;
		  ZSRC; 
		  yytext[strlen(yytext)-1] = '\0';
		  celsius = Atof(yytext);
		  /* Remember the latest conversion (in case of unary-minus) */
		  LEX_convflag = 1;
		  LEX_unconv_value = celsius;
		  yylval.dval = celsius + ZERO_POINT; /* Value is now in Kelvin */
		  return ODB_NUMBER; 
		}

{Number}[ \t\n]*F { /* Fahrenheit (Capital "F" at the end) */
		  double fahrenheit, celsius;
		  ZSRC; 
		  yytext[strlen(yytext)-1] = '\0';
		  fahrenheit = Atof(yytext);
		  /* Remember the latest conversion (in case of unary-minus) */
		  LEX_convflag = 2;
		  LEX_unconv_value = fahrenheit;
		  celsius = ((fahrenheit - 32)*5)/9;
		  yylval.dval = celsius + ZERO_POINT; /* Value is now in Kelvin */
		  return ODB_NUMBER; 
		}

{Number}[ \t\n]*K { /* Kelvin (Capital "K" at the end) ; 
		     just for convenience; no conversions performed */
		  ZSRC; 
		  yytext[strlen(yytext)-1] = '\0';
		  yylval.dval = Atof(yytext);
		  /* Reset the latest conversion (in case of unary-minus) */
		  LEX_convflag = 0;
		  LEX_unconv_value = 0;
		  return ODB_NUMBER;  /* Value is now in Kelvin */
		}

{Number}[ \t\n]*km { /* Kilometres (lowercase "km") */
		     ZSRC; 
		     yytext[strlen(yytext)-1] = '\0';
		     yylval.dval = 1000 * Atof(yytext);
		     /* Reset the latest conversion (in case of unary-minus) */
		     LEX_convflag = 0;
		     LEX_unconv_value = 0;
		     return ODB_NUMBER;  /* Value is now in metres */
		   }

{Number}[ \t\n]*miles { /* Kilometres (lowercase word "miles") */
		     ZSRC; 
		     yytext[strlen(yytext)-1] = '\0';
		     yylval.dval = 1609.34 * Atof(yytext);
		     /* Reset the latest conversion (in case of unary-minus) */
		     LEX_convflag = 0;
		     LEX_unconv_value = 0;
		     return ODB_NUMBER;  /* Value is now in metres */
		   }

{Number}	{
		  ZSRC; 
		  yylval.dval = Atof(yytext);
		  /* Reset the latest conversion (in case of unary-minus) */
		  LEX_convflag = 0;
		  LEX_unconv_value = 0;
		  return ODB_NUMBER; 
		}

.		{ ZSRC; return yytext[0]; }

%%


