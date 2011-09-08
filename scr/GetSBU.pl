#!/usr/bin/perl
use List::Util qw(sum);


foreach $file (@ARGV) {

 @SBU = () ;
 ($dum,$type,$dtg) = split('_',$file) ;
 $dtg =substr($dtg,0,10);

 open FILE,"<$file" or die "Could not read $file \n";

 while (<FILE>) {
  chomp ;
  if ( $_ =~ /Billing/ ) {
    @TMP = split('=',$_) ; 
    @SBU = (@SBU,$TMP[1]);
  };
 }  ;

 close FILE ;
 $total = sum(0, @SBU);
 print "Total SBU for $type $dtg: $total \n";

};
