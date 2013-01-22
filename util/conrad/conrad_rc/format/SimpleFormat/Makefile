
INCDIR=


#-----------------------------------------------------------------------------

CPP=g++

CC=gcc

INCL=-I.  ${INCDIR}

CFLAGS= -fno-stack-protector -g -O0 $(INCL)
AR         =   ar
ARFLAGS    =   rv

#-----------------------------------------------------------------------------

LIB_simpleF=libsimpleformat.a

.PHONY :simpleformat iris

simpleF: $(LIB_simpleF)

$(LIB_simpleF):  clssSimpleFormat.o
	@echo updating $@ 
	@echo "   " since $? has changed 
	@$(AR) $(ARFLAGS) $@ $?
	@chmod a+rw $@


clssSimpleFormat.o: clssSimpleFormat.cpp clssSimpleFormat.h
	g++ -c clssSimpleFormat.cpp

# IRIS
IRIS_DIR=/home/kovacic/yyy/radar/rd_format/IRIS_rdf/
IRIS=$(IRIS_DIR)libiris.a

LIBS= $(IRIS) libsimpleformat.a 

IRISRAW2simpleF: IRISRAW2simpleF.cpp libsimpleformat.a
	g++ IRISRAW2simpleF.cpp -I$(IRIS_DIR) $(LIBS) -o IRISRAW2simpleF

#-----------------------------------------------------------------------------
