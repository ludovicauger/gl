# Config file for Linux + gfortran
#
#
 LIBS= $(AUXLIBS)/libbufr.a
#
# Compiler (F90)
 COMPILER90 = ftn
# Compiler (F77)
 COMPILER77 = ftn
# Compilation flags 
 OPTIONS90 = -O3 -g -fbacktrace -fdefault-real-8 -fdefault-double-8
 OPTIONS77 = -O3 -g -fbacktrace -fdefault-real-8 -fdefault-double-8
#
