#!/usr/bin/env perl

# Extract time series from gp file

use warnings;

$gp  = $ARGV[0];
$var = $ARGV[1];
if ( ! $gp  ) {die "Usage: getgp.pl point_number [ variable ]  \n"; } ;
if ( ! $var ) { $var = 0 ; } ;
 opendir MYDIR, "." ;
 @files = grep !/^\.\.?/, readdir MYDIR ;
 close MYDIR ;

 @files = grep /gp2/, @files ;
 @files = sort @files ;

 foreach $FILE ( @files ) {
   open FILE, "< $FILE" or die " Could not open file $FILE \n" ;
   $npar = <FILE> ;
   chomp $npar;
   if ( $var > $npar ) { die "No such variable in file $FILE  $npar \n" ; } ;
   for ( $j = 1 ; $j <= $npar ; $j++ ) { $line = <FILE> ;} ;
   $ngp = <FILE> ;
   chomp $ngp;

   if ( $gp > $ngp ) { die "No such point in file $FILE  $ngp \n" ; } ;

   for ( $j = 1 ; $j < $gp ; $j++ ) { $line = <FILE> ; $line = <FILE> ; } ;
   $line = <FILE> ;
   $data = <FILE> ;
   chomp $data;
   if ( $var > 0 ) {
      $data =~ s/  / / ;
      @DATA = split(' ',$data) ;
      $data = $DATA[$var -1 ] ;
      #print "   $data \n ";
   } ;

   $date = substr($FILE,2,14) ;
   $date =~ s/\+/ /g ;
   print "$date $data \n" ;
   close FILE ;
 };

