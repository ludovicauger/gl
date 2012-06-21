#
# Makefile to build ODB/SQL compiler
#

include $(ROOT)/build/config.$(ARCH)

#LIBS	=-L $(LIBDIR) -lifsaux $(YACCLIB) $(LEXLIB) -lm -lgen
LIBS	=$(YACCLIB) $(LEXLIB) -lm -lgen

OBJS	=\
	yacc.o \
	lex.o \
	odb98.o \
	tree.o \
	cmd.o \
	genc.o \
	list.o \
	defines.o \
	regex.o

AUXOBJS	=\
	cma_open.o \
	cma_close.o \
	cma_detach.o \
	cma_filesize.o \
	cma_stat.o \
	iostrdup.o \
	ioconcat.o \
	iogetattr.o \
	iosetbuf.o \
	iostuff_init.o \
	iogetsize.o \
	iotimes.o \
	ioknowncmd.o \
	ioassign_read.o \
	ioprealloc.o

EXE	=$(ODBSQL)

.SUFFIXES: .c .h .y .l

all:	$(EXE)

$(EXE): $(OBJS) $(AUXOBJS)
	$(LDCC) $(LDCCFLAGS) -o $@ $(OBJS) $(AUXOBJS) $(LIBS)
	ls -l $@

.c.o:
	$(CCSQL) -c $(CCINCL) $(CCSQLFLAGS) $<

y.tab.h: yacc.y

yacc.c: yacc.y
	$(YACC) yacc.y
	mv y.tab.c yacc.c

yacc.o: yacc.c $(INCL)/defs.h y.tab.h

lex.c:	lex.l
	$(LEX) lex.l
	mv lex.yy.c lex.c

lex.o:  lex.c $(INCL)/defs.h y.tab.h
odb98.o: odb98.c $(INCL)/defs.h y.tab.h
tree.o:  tree.c $(INCL)/defs.h y.tab.h
cmd.o:	 cmd.c $(INCL)/defs.h y.tab.h
genc.o:  genc.c $(INCL)/defs.h y.tab.h
list.o:	list.c $(INCL)/defs.h
defines.o: defines.c $(INCL)/defs.h
regex.o: regex.c $(INCL)/defs.h

# Auxiliary objects borrowed from aux/ directory

cma_open.o:	cma_open.c $(INCL)/cmaio.h $(INCL)/iostuff.h $(INCL)/pcma_extern.h
cma_close.o:	cma_close.c $(INCL)/cmaio.h $(INCL)/iostuff.h $(INCL)/pcma_extern.h
cma_detach.o:	cma_detach.c $(INCL)/cmaio.h $(INCL)/iostuff.h $(INCL)/pcma_extern.h
cma_filesize.o: cma_filesize.c $(INCL)/cmaio.h $(INCL)/iostuff.h $(INCL)/pcma_extern.h
cma_stat.o:	cma_stat.c $(INCL)/cmaio.h $(INCL)/iostuff.h $(INCL)/pcma_extern.h
iostrdup.o:	iostrdup.c $(INCL)/iostuff.h
ioconcat.o:	ioconcat.c $(INCL)/iostuff.h
iogetattr.o:	iogetattr.c $(INCL)/iostuff.h
iosetbuf.o:	iosetbuf.c $(INCL)/iostuff.h
iostuff_init.o:	iostuff_init.c $(INCL)/iostuff.h
iotimes.o:	iotimes.c $(INCL)/iostuff.h
iogetsize.o:	iogetsize.c $(INCL)/iostuff.h
ioknowncmd.o:	ioknowncmd.c $(INCL)/iostuff.h
ioassign_read.o: ioassign_read.c $(INCL)/iostuff.h
ioprealloc.o:	ioprealloc.c $(INCL)/iostuff.h

clean:
	-rm -f $(EXE)
	-rm -f *.o
	-rm -f *~
	-rm -f yacc.c
	-rm -f lex.c
	-rm -f y.tab.h
