#!/usr/bin/perl

# A simple utility script to handle the ENSemble related environment
# variables in Harmonie
# Ole Vignes, met.no, June 2011

use strict;

my $var = shift || die "Usage: $0 ENSVAR [value]\n";
my $value = shift;   #empty allowed

if ($var eq 'ENSMSEL' or $var eq 'ENSMDA') {

   # sort, remove duplicates, and convert to 3-digit colon separated list 
   my %Mbrs = ();
   for my $item ( split(',',$value) ) {
      if ( $item =~ /^(\d+)\-(\d+)$/ ) {
	 for my $mbr ( $1 .. $2 ) {
	    $Mbrs{$mbr} = 1;
	 }
      } elsif ( $item =~ /^(\d+)\((\d+)\)(\d+)$/ ) {
	 for (my $mbr=$1; $mbr<=$3; $mbr+=$2) {
	    $Mbrs{$mbr} = 1;
	 }
      } elsif ( $item =~ /^(\d+)$/ ) {
	 $Mbrs{$1} = 1;
      } else {
	 die "$0: '$var' is in error: bad syntax: '$item'\n";
      }
   }
   my @list = ();
   for my $item ( sort { $a <=> $b } keys %Mbrs ) {
      push @list, sprintf("%03d",$item);
   }
   print ':' . join(':',@list) . ':';
   exit 0;
}

my $ENSMSEL = $value || $ENV{ENSMSELX} || '';
my $emslen = length($ENSMSEL);
my $ENSSIZE = int( ($emslen - 1)/4 );

if ($var eq 'ENSSIZE') {

   print "$ENSSIZE";
   exit 0;

} elsif ($var eq 'ENSMFIRST') {

   print ( $ENSSIZE > 0 ? substr($ENSMSEL,1,3) : '-1' );
   exit 0;

} elsif ($var eq 'ENSMLAST') {

   print ( $ENSSIZE > 0 ? substr($ENSMSEL,$emslen-4,3) : '-1' );
   exit 0;

} else {

   die "$0: Unrecognized variable '$var'\n";

}
