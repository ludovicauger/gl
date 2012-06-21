#
# A makefile to build the new BLACKLIST software
#
# Author: Sami Saarinen,  2-SEP-1996
# Modified:  -"-         25-OCT-2001
#

#ARCH=FUJITSU
ARCH=VPP

CPP=/lib/cpp -P
CPPFLAGS=-D$(ARCH)

#-- Cross compilation ?
#CC=vccpx
#-- Native
CC=vcc
CCOPTS=-K novp -D$(ARCH)

#-- Cross compilation ?
#FC=frtpx
#-- Native
FC=frt
FCOPTS=-Ad -X9 -Sw
FEXT=f

YACC=yacc -d
YACCLIB=-ly

#-- Does produce a possible int (32-bit) to ptr (64-bit) clash
#LEX=lex
#-- No clashes with flex
LEX=flex
LEXLIB=-ll

CMATHLIB=-lm

LD=vcc
LDFLAGS=
#-- Needed for VPP700-series
#LIBS=-L/usr/lang/lib -lcvp
#-- Not needed for VPP5000-series
LIBS=

AR=ar cr
RANLIB=ar tv

SHELL=/bin/ksh


default: all
lib:	libbl95.a
all:	bl_old2new.x yacc lex libbl95.a bl95.x verify

bl_old2new.x:
	@echo "Compiling the old-to-new conversion package ..."
	cd old2new; \
	$(CC) -c $(CCOPTS) -I. -I../include bl_old2new.c
	$(LD) $(LDFLAGS) -o $@ old2new/*.o $(LIBS)

bl95.x:
	@echo "Compiling the compiler itself ..."
	cd compiler; \
	$(CC) -c $(CCOPTS) -I. -I../include bl95.c; \
	$(CC) -c $(CCOPTS) -I. -I../include compile.c; \
	$(CC) -c $(CCOPTS) -I. -I../include eval.c; \
	$(CC) -c $(CCOPTS) -I. -I../include fail.c; \
	$(CC) -c $(CCOPTS) -I. -I../include funcs.c; \
	$(CC) -c $(CCOPTS) -I. -I../include generate.c; \
	$(CC) -c $(CCOPTS) -I. -I../include longjmp.c; \
	$(CC) -c $(CCOPTS) -I. -I../include tree.c
	$(LD) $(LDFLAGS) -o $@ compiler/*.o libbl95.a \
	      $(YACCLIB) $(LEXLIB) $(CMATHLIB) $(LIBS)

yacc:	compiler/yacc.o

compiler/yacc.o:
	@echo "Running Yet Another Compiler Compiler (yacc) ..."
	cd compiler; \
	$(YACC) yacc.y; \
	mv y.tab.c yacc.c; \
	$(CC) -c $(CCOPTS) -I. -I../include yacc.c

lex:	compiler/lex.o

compiler/lex.o:
	@echo "Running LEXical analyzer (lex) ..."
	cd compiler; \
	$(LEX) lex.l; \
	mv lex.yy.c lex.c; \
	$(CC) -c $(CCOPTS) -I. -I../include lex.c

libbl95.a:
	@echo "Making external library $@ ..."
	cd library; \
	$(CPP) $(CPPFLAGS) -I. -I../include blackbox.F  blackbox.$(FEXT); \
	$(FC) -c $(FCOPTS) blackbox.$(FEXT); \
	$(CPP) $(CPPFLAGS) -I. -I../include blackbox_init.F  blackbox_init.$(FEXT); \
	$(FC) -c $(FCOPTS) blackbox_init.$(FEXT)
	cd library; \
	$(CC) -c $(CCOPTS) -I. -I../include blacklist.c; \
	$(CC) -c $(CCOPTS) -I. -I../include numarg_error.c; \
	$(CC) -c $(CCOPTS) -I. -I../include wildcard_strcmp.c; \
	$(CC) -c $(CCOPTS) -I. -I../include funcs_varargs.c; \
	$(CC) -c $(CCOPTS) -I. -I../include -I../compiler fail_nodefsh.c; \
	$(CC) -c $(CCOPTS) -I. -I../include dynamic_symbols.c; \
	$(CC) -c $(CCOPTS) -I. -I../include dynamic_linking.c
	-rm -f libbl95.a
	$(AR)     libbl95.a library/*.o
	$(RANLIB) libbl95.a

verify:	old new

old:
	@echo "Creating new blacklist from old one ..."
	env BL_OLD2NEW=./bl_old2new.x \
	scripts/blcomp -i \
	-x "./bl95.x" \
	-o old_blacklist \
	new_blacklist.b

new:
	@echo "Compiling new blacklist and generating the 'C_code.o' ..."
	scripts/blcomp -i -c \
	-S "$(ARCH)" \
	-x "./bl95.x" \
	-C "$(CC)" \
	-f "$(CCOPTS)" \
	new_blacklist.b
	-rm -f C_*.h
	-rm -f C_*.c
	diff new_blacklist.b verify_blacklist.b
	-ls -lL C_code.o

tidy:
	-rm -f compiler/yacc.c
	-rm -f compiler/lex.c
	-rm -f compiler/y.tab.h
	-rm -f */*.o
	-rm -f *.o
	-rm -f */*.f
	-rm -f new_blacklist.b

clean:	tidy
	-rm -f *.x
	-rm -f *.a
	-rm -f C_code.o
