#!/usr/bin/perl

require($ENV{HM_LIB}.'/scr/utils.pm');

# A simple utility script to handle the ENSemble related environment
# variables in Harmonie
# Ole Vignes, met.no, June 2011

use strict;

my $var = shift || die "Usage: $0 ENSVAR [value]\n";
my $value = shift;   #empty allowed

if ($var eq 'ENSMSEL') {

  my $tmp = &gen_list($ENV{ENSMSEL});

  if ( length $tmp > 0 ) {
    print "$tmp";
  } else {
    print "-1";
  }
  exit 0;
}

my $ENSMSEL = $value || $ENV{ENSMSELX} || '-1';
my $emslen = length($ENSMSEL);
my $ENSSIZE = int( ($emslen + 1)/4 );

if ($var eq 'ENSSIZE') {

   print "$ENSSIZE";
   exit 0;

} elsif ($var eq 'ENSMFIRST') {

   print ( $ENSSIZE > 0 ? substr($ENSMSEL,0,3) : '-1' );
   exit 0;

} elsif ($var eq 'ENSMLAST') {

   print ( $ENSSIZE > 0 ? substr($ENSMSEL,$emslen-3,3) : '-1' );
   exit 0;

} elsif ($var eq 'ENSCTL') {

   if ( $value =~ /^\d+$/ ) {
      if ( exists $ENV{ENSMFIRST} and $value < $ENV{ENSMFIRST}
         or exists $ENV{ENSMLAST} and $value > $ENV{ENSMLAST} ) {
	 die "$0: ENSCTL=$value is invalid!\n";
      } else {
	 printf "%03d", $value;
	 exit 0;
      }
   } elsif ( $value ne '' ) {
      die "$0: ENSCTL=$value is invalid!\n";
   }

} else {

   die "$0: Unrecognized variable '$var'\n";

}
