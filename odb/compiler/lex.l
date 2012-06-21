%{ 

/* Important:
   If compiling with flex, please do compile with lex-compatibility option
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

%}

%p 10000
%a 5000
%n 4000

%s LEX_NORMAL
%s LEX_INCLUDE
%s LEX_SET
%s LEX_TYPE
%s LEX_TABLE
%s LEX_VIEW
%s LEX_EXCLUDED_BY_IFDEF

%{

PRIVATE Boolean in_comment = 0;

#define ZEROSTR  "\0"
#define DBLSLASH "// "

#define SRC(s) { if (fpsrc) { fprintf(fpsrc,"%s%s ",s,yytext); } }
#define ZSRC   SRC(ZEROSTR)
#define NEWLINE  { if (fpsrc) { fprintf(fpsrc,"\n%s",in_comment ? DBLSLASH : ZEROSTR); } }

PUBLIC  int ODB_lineno = 1;
PUBLIC  Boolean LEX_select_distinct = 0;

PRIVATE int first_time = 1;

#define NSTATE_STACK_DEPTH 32
PRIVATE int state[NSTATE_STACK_DEPTH] = { 0 };
PRIVATE int *p_state = state;

PRIVATE void
LEX_next_state(int next) {
	BEGIN(next); 
	/* fprintf(stderr,"==> Entering LEX_next_state(%d)\n",next); */
	*++p_state = next; 
}

PUBLIC void
LEX_prev_state() {
	int lstate = *p_state;
	if (lstate == LEX_INCLUDE && fpsrc) { in_comment = 0; NEWLINE;  }
	p_state--; 
	/* fprintf(stderr,"<== Leaving LEX_prev_state(): %d : %d\n",
	           lstate, *p_state); */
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
  int *lineno = NULL;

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

  ALLOC(lineno, 1);
  *lineno = ODB_lineno;
  
  ODB_push(yyin);
  ODB_push(odb_source);
  ODB_push(lineno);
  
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
  int *lineno = ODB_pop();
  extern int ODB_lineno;
  
  if (verbose) 
    fprintf(stderr,"*** End of Include with \"%s\"***\n",odb_source);
    
  ODB_lineno = *lineno;
  odb_source = ODB_pop();
  yyin = ODB_pop();
  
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

#undef yywrap

PUBLIC 
int yywrap() 
{
  int rc = 1; /* No more input to come */
  if (include_nesting > 0) {
    LEX_close_include();
    rc = 0; /* There IS indeed more input to come */
  } 
  return rc;
}

%}

Number	(([0-9]+)|([0-9]*\.[0-9]+)|([eE][-+]?[0-9]+)?)
Name	[_@A-Za-z][@\._A-Za-z0-9]*
USDName	[$][_A-Za-z0-9]*
HASHName [#][_A-Za-z0-9]*
String	(\"[^"\n]*\")|(\'[^'\n]*\')
OptLevel [ \t]*[/][/][ \t]*[\@]OPT[ \t]*=[ \t]*[0-9]*[ \t]*[\n]
Comment  [/][/].*[\n]
Define  [#][ \t]*define[ \t]+[_A-Za-z][_A-Za-z0-9]*[ \t]*[0-9]*[ \t]*[\n]
Ifdef   [#][ \t]*ifdef[ \t]+[_A-Za-z][_A-Za-z0-9]*[ \t]*[\n]
Endif   [#][ \t]*endif[ \t]*.*[\n]
Include ([#][ \t]*include)|(INCLUDE)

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

[ \t]+		;

^{Ifdef}	{
			double value = ODB_get_define(yytext);
			ODB_lineno++; 
			if (value == 0) {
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
			  ODB_put_define(p);
			}
			ODB_lineno++; 
		}

";"		{ 
		  Boolean do_newline = 1;
		  if (	*p_state == LEX_SET  ||
			*p_state == LEX_TYPE    ||
			*p_state == LEX_TABLE   || 
			*p_state == LEX_VIEW ) 
		  { 
			if (*p_state == LEX_SET) do_newline = 0;
			LEX_prev_state();
		  } 
		  if (fpsrc) { 
			ZSRC; 
			if (do_newline) NEWLINE;
			in_comment = 0; 
		  }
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

<LEX_NORMAL>SET {
	LEX_next_state(LEX_SET);
	ZSRC;
	return ODB_SET; }

READONLY	{ ZSRC; return ODB_READONLY; }

UPDATED		{ ZSRC; return ODB_UPDATED; }

<LEX_NORMAL>RESET	{ ZSRC; return ODB_RESET; }

<LEX_NORMAL>ALIGN	{ ZSRC; return ODB_ALIGN; }

<LEX_NORMAL>ONELOOPER	{ ZSRC; return ODB_ONELOOPER; }

<LEX_NORMAL>SHAREDLINK { ZSRC; return ODB_SHAREDLINK; }

<LEX_NORMAL>CREATE[ \t\n]*TYPE |
<LEX_NORMAL>TYPEDEF | 
<LEX_NORMAL>TYPE { 
	LEX_next_state(LEX_TYPE);
	ZSRC;
	return ODB_TYPE; }

<LEX_NORMAL>CREATE[ \t\n]*TABLE |
<LEX_NORMAL>TABLE { 
	LEX_next_state(LEX_TABLE);
	ZSRC;
	return ODB_TABLE; }

<LEX_NORMAL>CREATE[ \t\n]*VIEW |
<LEX_NORMAL>VIEW { 
	LEX_next_state(LEX_VIEW);
	SRC(DBLSLASH);
	in_comment = 1;
	return ODB_VIEW; }

<LEX_NORMAL>EXIT { SRC(DBLSLASH); return ODB_EXIT; }

<LEX_VIEW>SELECT[ \t\n]*UNIQUE |
<LEX_VIEW>SELECT[ \t\n]*DISTINCT { 
	ZSRC; 
	LEX_select_distinct = 1; 
	return ODB_SELECT; }

<LEX_VIEW>SELECT { 
	ZSRC; 
	LEX_select_distinct = 0;
	return ODB_SELECT; }

<LEX_VIEW>ALL			{ ZSRC; return ODB_ALL; }

<LEX_VIEW>FROM			{ ZSRC; return ODB_FROM; }

<LEX_VIEW>WHERE			{ ZSRC; return ODB_WHERE; }

<LEX_VIEW>UNIQUE[ \t\n]*BY |
<LEX_VIEW>DISTINCT[ \t\n]*BY	{ ZSRC; return ODB_UNIQUEBY; }

<LEX_VIEW>ORDER[ \t\n]*BY |
<LEX_VIEW>SORT[ \t\n]*BY	{ ZSRC; return ODB_ORDERBY; }

<LEX_VIEW>GROUP[ \t\n]*BY	{ ZSRC; return ODB_GROUPBY; }
<LEX_VIEW>HAVING		{ ZSRC; return ODB_HAVING; }

<LEX_VIEW>AND | 
<LEX_VIEW>"&&"		{ ZSRC; return ODB_AND; }

<LEX_VIEW>OR | 
<LEX_VIEW>"||"		{ ZSRC; return ODB_OR; }

<LEX_VIEW>BETWEEN	{ ZSRC; return ODB_BETWEEN; }

<LEX_VIEW>NOT[ \t\n]*LIKE	{ ZSRC; return ODB_NOTLIKE; }
<LEX_VIEW>LIKE			{ ZSRC; return ODB_LIKE; }

<LEX_VIEW>"<>" | 
<LEX_VIEW>"!=" |
<LEX_VIEW>"/="		{ ZSRC; return ODB_NE; }

<LEX_VIEW>"=" |
<LEX_VIEW>"=="		{ ZSRC; return ODB_EQ; }

<LEX_VIEW>">"		{ ZSRC; return ODB_GT; }
<LEX_VIEW>"<"		{ ZSRC; return ODB_LT; }
<LEX_VIEW>">="		{ ZSRC; return ODB_GE; }
<LEX_VIEW>"<="		{ ZSRC; return ODB_LE; }

<LEX_VIEW>NOT[ \t\n]*IN |
<LEX_VIEW>"!"[ \t\n]*IN	{ ZSRC; return ODB_NOTIN; }

<LEX_VIEW>IN		{ ZSRC; return ODB_IN; }

<LEX_VIEW>"!" |
<LEX_VIEW>NOT	{ ZSRC; return ODB_NOT; }

<LEX_VIEW>ASC	{ ZSRC; return ODB_ASC; }
<LEX_VIEW>DESC	{ ZSRC; return ODB_DESC; }

AS  { ZSRC; return ODB_AS; }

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

"*" { ZSRC; return ODB_STAR; }
"/" { ZSRC; return ODB_DIV; }
"%" { ZSRC; return ODB_MODULO; }

{String}	{ /* Either "string" or 'string' */
		  ZSRC; 
		  yylval.str = STRDUP(yytext+1); /* skip open quote */
		  if (  (yytext[0] == '"' && yytext[yyleng-1] != '"') ||
			(yytext[0] == '\'' && yytext[yyleng-1] != '\'') ) {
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

{Number}	{
		  ZSRC; 
		  yylval.dval = atof(yytext);
		  return ODB_NUMBER; 
		}

.		{ ZSRC; return yytext[0]; }

%%


