#!/usr/bin/perl -w 

# 
# Parse a mars request/stage file and remove duplicated requests
#

use Storable qw(dclone);


my @mars_commands=('RETRIEVE,','STAGE,') ;

my $i=0 ;
my %ret = () ;
my $mc = "";

#
# Scan the input file and build the dictionary
# Every new request is a copy of the previous one
# plus the new definitions, just like MARS ...
#

SCAN_FILE : while (<STDIN>) {

 chomp ;
 $line = $_ ;
  
 if ( grep /$line/, @mars_commands ) {

   $i++ ;
 
   $ii = $i - 1 ;
   if ( exists ( $ret{$ii}) ) {
     $ret{$i} = dclone($ret{$ii}) ;
   } ;
   $ret{mc} = $line ;

   next SCAN_FILE ;
 }

 ($key,$txt) = split('=',$line ) ;
 $txt =~ s/,//;
 $txt =~ s/ //g;
 $key =~ s/ //g;
 $ret{$i}{$key} = $txt ;

} ;

#
# Match different requests and delete duplicates
#

if ( 1 == 1 ) {

JL : for ( $j = 1 ; $j <= $i ; $j++ ) {

 unless ( exists( $ret{$j} ) ) { next JL ; } 

 for ( $k = $j+1 ; $k <= $i ; $k++ ) {

   $jj = 0 ;
   $kk = 0 ;
   for my $val ( sort keys %{ $ret{$j} } ) {
     $jj++ ;
     unless ( exists ( $ret{$j}{$val})) { &printme($j) ; die "Missing $val for $j \n"; }
     unless ( exists ( $ret{$k}{$val})) { &printme($j) ; die "Missing $val for $k \n"; }
     if ( $ret{$j}{$val} eq $ret{$k}{$val} ) { 
       $kk++ ;
      } 
   } 

   if ( $jj == $kk ) { delete($ret{$j}) ; next JL ; } ;

 }
}

} ;

#
# Print the final request
#

for ( $j = 1 ; $j <= $i ; $j++ ) {
 if ( exists( $ret{$j} ) ) {
  print "$ret{mc}\n";
  for my $val ( sort keys %{ $ret{$j} } ) {
   if ( $val eq "TYPE" ) {
     print "  $val = $ret{$j}{$val}\n";
   } else {
     print "  $val = $ret{$j}{$val},\n";
   }
  } 
 } ;
} 
