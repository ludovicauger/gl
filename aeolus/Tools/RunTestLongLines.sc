#!/usr/bin/env csh

# this script executes a simple little program that writes some
# very long lines to stdout, but using the default * format
# and using the "(a)" format.
# This is needed because some computers (especially the SUN) 
# show line breaking at the 81st character, but ONLY when writing
# to stdout, and NOT when writing to a file .....
#
# Some compilers (or most) allow this linelength to be specified
# by the user. For example the ifort compiler uses the environment
# setting FORT_FMT_RECL to control this.
# Different defaults seem used on different locations (i.e. Meteo France
# has a value of 80, but Christophe Payan manually increased it to 3072,
# while at KNMI the default of 132 seems to be used).
# 
# The purpose of this script is to produce the file testfile_longlines2.txt
# which is interpreted by the difftool, and allows it to do the right thing:
# it should be able to adapt itself to these different user defined
# line lengths.
# Therefore it is not usefull to compare the output of this 
# testfile_longlines2.txt to any expected value, and the cat statement
# below has therefore been disabled.

\rm -f testfile_longlines2.txt
echo "dummy line for csplit on Meteo-France NEC platform"
echo "executing: ./TestLongLines > testfile_longlines2.txt"
./TestLongLines > testfile_longlines2.txt

echo "-----------------------------------"
echo "generated testfile_longlines2.txt"
echo "but not displaying its content ..."
echo "-----------------------------------"
# cat testfile_longlines2.txt
