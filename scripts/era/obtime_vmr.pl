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

%flagnames = ("_"  =>"Used data",
              "_2_"=>"All data" ,
              "_9_"=>"Passed first-guess check");
              
%plotnames = ("sat"=>"Departures",
              "obs"=>"Observed values",
              "web"=>"Departures",
              "num"=>"Data counts");


opendir MYDIR, $PWD;
@ofiles = grep !/^\.\.?/, readdir MYDIR ;
close MYDIR ;

$areas = "GLOBE|Globe|N_Hemis|Tropics|S_Hemis|N_Midlat|S_Midlat|Arctic|Antarctic" ;
$plots = "sat|web|num|obs" ;
$grepstr = "(.*)_($areas)(.*)($plots).ps*" ;
@ofiles = grep /$grepstr/, @ofiles ;

for (@ofiles) {
  /$grepstr/;
  $parm=$1;
  $area=$2;
  $flag=$3;
  $plot=$4;
  if ( ! ( grep /\b$parm\b/, @ap1) ) { @ap1=(@ap1,$parm) };
  if ( ! ( grep /\b$parm\b/, @ap1u) && ( $flag eq "_" ) ) { @ap1u=(@ap1u,$parm) }; 
  if ( ! ( grep /\b$area\b/, @ap2) ) { @ap2=(@ap2,$area) };
  if ( ! ( grep /\b$flag\b/, @ap3) ) { @ap3=(@ap3,$flag) };
  if ( ! ( grep /\b$plot\b/, @ap4) ) { @ap4=(@ap4,$plot) };
}

@ap1u = sort bystring @ap1u ;      # used channels first
$grepstr = join('|',@ap1u);
@ap1f = grep !/$grepstr/, @ap1 ;
@ap1f = sort bystring @ap1f ;      # blacklisted channels last
@ap1 = (@ap1u, @ap1f);
$parmlist = join(',',@ap1);
$parmtext = $parmlist;
($parmlist_nodash=$parmlist)=~s/-/_/g;  # avoid webplots problem with dashes

@ap2 = sort @ap2 ;
$arealist = join(',',@ap2);
$areatext = $arealist;

@ap3 = sort @ap3 ;
foreach $flag(@ap3) { @ap3t=(@ap3t,$flagnames{$flag}) };
$flaglist = join(',',@ap3);
$flagtext = join(',',@ap3t);

@ap4 = reverse sort @ap4 ;
foreach $plot(@ap4) { @ap4t=(@ap4t,$plotnames{$plot}) };
$plotlist = join(',',@ap4);
$plottext = join(',',@ap4t);


open FOLDER, ">> $folder" ;

# ------------------------------------------  
# create the 'product' entry of the vmr file  
# ------------------------------------------ 
  
print FOLDER <<EOF;
  
product:
parent         = $parent
name           = obtime_${obstype}_${PERIOD}
long_title     = Expver $EXPVER: Obtime $obstype data timeseries. 
title          = Expver $EXPVER: Obtime $obstype data timeseries. 
content        = select($parmlist_nodash)_area($arealist)_screening($flaglist)_which($plotlist)
select_text    = $parmtext
area_text      = $areatext
screening_text = $flagtext
which_text     = $plottext
select_kind    = popup_axis
area_kind      = popup_axis
description    = Time series of obstat $obstype data statistics
help           = <p>To be completed.</p>
access         = public
EOF

# -----------------------------------------  
# create the 'input' entries of the vmr file  
# ------------------------------------------
  
foreach $parm ( @ap1 ) { 
  ($parm_nodash=$parm)=~s/-/_/g;  # avoid webplots problem with dashes
  foreach $area ( @ap2 ) {
    foreach $flag ( @ap3 ) {
      foreach $plot ( @ap4 ) {
        @file = grep /\b${parm}_${area}${flag}${plot}.ps/, @ofiles ;
        $file = "${PWD}/@file" ;
        if ( -f $file ) {    
          print FOLDER <<EOF;

input:
path    = $file
content = select($parm_nodash)_area($area)_screening($flag)_which($plot)
scale   = 85
rotate 	= 90
EOF
        }
      }
    }
  }
}
close FOLDER;

sub bystring { 
   ($name_a=$a)=~s/_(\d+)$//;
   ($name_b=$b)=~s/_(\d+)$//;
   ($channel_a=$a)=~s/.*_(\d+)(.*)*/$1/;
   ($channel_b=$b)=~s/.*_(\d+)(.*)*/$1/;

   $name_a cmp $name_b
         ||
   $channel_a <=> $channel_b
}

