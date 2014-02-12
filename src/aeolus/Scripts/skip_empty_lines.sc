#!/usr/bin/env csh

# a simple script that read from stdin and only
# writes non-blank lines to stdout
# usage:
#    skip_empty_lines.sc inputfile > resultfile

# written by: J. de Kloe, KNMI, 01-Apr-2009

#-----------------------------------------------------------
# this trick found on: 
# http://forums.macosxhints.com/archive/index.php/t-75730.html
#-----------------------------------------------------------

set input_file = $1
set lc = `wc -l $input_file`
set i = 1
while($i <= $lc[1])
set out = `head -${i} ${input_file} | tail -1`
if ("$out" != "") then
  echo $out
endif
@ i++
end



#-----------------------------------------------------------
# This doesn't work! It prints each word on a separate line
# and does not keep the whole lines in the line variable
#-----------------------------------------------------------

#foreach line (`cat $1`)
#  #set line = $<
#  if ("$line" != "") then
#    echo $line
#  endif
#end
