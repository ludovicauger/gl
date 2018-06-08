#!/usr/bin/perl -w

require("$ENV{HM_LIB}/scr/utils.pm");

exit 1 if ( $ARGV[0] eq '-1' ) ;

my @output = split(':',&gen_list($ARGV[0]));
if ( $ENV{TFLAG} eq 'min' ) {
 $_ *= 60 for @output ; 
 $_ /= $ENV{TSTEP} for @output ; 
 $_  = sprintf("%.3i",$_) for @output ;
} ;

exit 1 unless ( grep /\b$ARGV[1]\b/,@output);

