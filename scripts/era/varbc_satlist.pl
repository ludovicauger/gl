#!/usr/bin/env perl
#!/usr/bin/perl -w
#

use warnings;

$in_satgrp_table= 0 ;
while ( <STDIN> ) {
  chomp ;
  @ITEMS = split(' ',$_) ;
  $_ = $ITEMS[0] ;
  if (/JOT-sname:/ && $ITEMS[4]) {
    $satname = join('-',($ITEMS[1],$ITEMS[2])) ;
    @ITEMS = split('=',$ITEMS[4]) ;
    $sensorname = $ITEMS[1] ;
  } ;
  if (/SATGRP_TABLE/) {
     $in_satgrp_table= 1 ;
  }
  if (/%bufrid/) {
    $bufrid = $ITEMS[1] ;
  } ;
  if (/%sensor/ && $in_satgrp_table == 1) {
    $sensor = $ITEMS[1] ;
    printf ("%6s%6s%12s%12s\n",$bufrid,$sensor,$satname,$sensorname) ;
    $in_satgrp_table= 0;
  } ;
} ;
