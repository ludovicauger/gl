#!/usr/bin/env perl
#!/usr/local/lib/metops/perl -w -I .

use warnings;

my $EXPVER  = $ENV{EXPVER};
my $PERIOD  = $ENV{MONPERIOD};
my $PWD     = $ENV{PWD};

$parent= $ARGV[0] or die "$0:  Specify product parent \n";
$folder= $ARGV[1] or die "$0:  Specify product folder \n";

($obstype=$PWD) =~ s/.*\/// ;
$obstype=~ s/obtime_// ;

print "obstype $obstype \n";

if ( $obstype eq 'SATOB' ) {
  $area = "N_Midlat,Tropics,S_Midlat,Arctic,Antarctic";
} elsif ( $obstype eq 'USAGE' ) {
  $area = "Globe";
} else {
  $area = "N_Hemis,Tropics,S_Hemis" ;
}

($greparea=$area) =~  s/,/|/g ;
($area_text=$area) =~  s/_/ /g ;


opendir MYDIR, $PWD;
@ofiles = grep !/^\.\.?/, readdir MYDIR ;
@ofiles = sort bystring @ofiles;
close MYDIR ;
@ofiles = grep /_($greparea)(_sat|_web|_num).ps/, @ofiles ;

@instrument =  @ofiles ;
@instrument = grep s/_($greparea)(_sat|_web|_num).ps//, @instrument ;
foreach $item (@instrument) {
  push(@atu, $item) unless $seen{$item}++;
}
@atu = sort bystring @atu;
  
$atu="";
$apu="";
for (@atu) {
  $atu=$atu.$_.",";
  s/-/_/g ;
  $apu=$apu.$_.",";
}
$atu=~s/,$//;
$apu=~s/,$//;

open FOLDER, ">> $folder" ;

print FOLDER <<EOF;

product:
parent      =    $parent
name        =    obtime_${obstype}_$PERIOD
long_title  =    Expver $EXPVER: Obtime $obstype data timeseries. 
title       =    Expver $EXPVER: Obtime $obstype data timeseries.
content = obtime($apu)_area($area)
obtime_text = $atu
area_text = $area_text
description = Time series of obstat $obstype data statistics
help        = <p>To be completed.</p>
access = public

EOF
  
for (@ofiles) {

  /(.*)_($greparea)(_sat|_web|_num).ps/;
  $this_ap=$1;
  $this_bp=$2;
  $this_ap=~ s/-/_/g ;
  $this_bp=~ s/-/_/g ;
  
  print FOLDER <<EOF;

input:
path        =        $PWD/$_
content     =        obtime($this_ap)_area($this_bp)
scale       =        85
rotate 	    =        90
  
EOF
  
} ;
  
close FOLDER;


sub bystring { 
   ($name_a=$a)=~s/_(\d+)//;
   ($name_b=$b)=~s/_(\d+)//;
   ($channel_a=$a)=~s/.*_(\d+)(.*)*/$1/;
   ($channel_b=$b)=~s/.*_(\d+)(.*)*/$1/;

   $name_a cmp $name_b
         ||
   $channel_a <=> $channel_b
}
