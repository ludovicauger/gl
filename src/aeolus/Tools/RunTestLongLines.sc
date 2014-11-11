#!/usr/bin/env csh

# this script executes a simple little program that writes some
# very long lines to stdout, but using the default * format
# and using the "(a)" format.
# This is needed because some computers (especially the SUN) 
# show line breaking at the 81st character, but ONLY when writing
# to stdout, and NOT when writing to a file .....

\rm -f testfile_longlines2.txt
echo "dummy line for csplit on Meteo-France NEC platform"
echo "executing: ./TestLongLines > testfile_longlines2.txt"
./TestLongLines > testfile_longlines2.txt

echo "-----------------------------------"
echo "content of testfile_longlines2.txt:"
echo "-----------------------------------"
cat testfile_longlines2.txt
