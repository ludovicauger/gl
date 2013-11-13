#!/usr/bin/env perl
#!/usr/local/lib/metops/perl -w -I .

use warnings;

my $EXPVER  = $ENV{EXPVER};
my $PERIOD  = $ENV{MONPERIOD};
my $PIXDIR  = $ENV{PIXDIR};

$parent= $ARGV[0] or die "$0:  Specify product parent \n";
$folder= $ARGV[1] or die "$0:  Specify product folder \n";

$_ = $folder;
if ( /increments_2D/ ) { $case = "increments_2D" };
if ( /increments_3D/ ) { $case = "increments_3D" };
if ( /ainc_tz/       ) { $case = "ainc_tz" };
   
%paramnames = ( 
   "039" => "Volumetric soil water"    ,
   "137" => "Total column water vapour",
   "139" => "Soil temperature"         ,
   "141" => "Snow depth"               ,
   "151" => "Mean sea level pressure"  ,
   "167" => "2m temperature"           ,
   "168" => "2m dewpoint"              ,
   "206" => "Total column ozone"       ,
   "207" => "10m wind speed"           ,
   "307" => "10m wind direction"       ,
   "129" => "Geopotential"             ,
   "130" => "Temperature"              ,
   "157" => "Relative humidity"        ,
   "203" => "Ozone mixing ratio"       ,
   "331" => "Wind direction"           ,
   "332" => "Wind speed"               ,
  "PV"   => "Potential vorticity",  
  "Z"    => "Geopotential"       , 
  "T"    => "Temperature"        , 
  "U"    => "Zonal wind"         , 
  "V"    => "Meridional wind"    , 
  "Q"    => "Specific humidity"  , 
  "W"    => "Vertical velocity"  , 
  "VO"   => "Relative vorticity" , 
  "D"    => "Divergence"         , 
  "R"    => "Relative humidity"  , 
  "O3"   => "Ozone mixing ratio" , 
  "GO3"  => "GEMS Ozone mixing ratio" , 
  "CO"   => "Carbon Monoxide mixing ratio" , 
  "NOX"   =>"Nitrogen Oxides mixing ratio" , 
  "CO2"  => "Carbon Dioxide mixing ratio" , 
  "CH4"  => "Methane mixing ratio" , 
  "AERLG"=> "Aerosol large mode mixing ratio" , 
  "CLWC" => "Cloud liquid water content", 
  "CIWC" => "Cloud ice water content"   , 
  "CC"   => "Cloud cover"               ); 

   
%levelnames = ("001"=>"  1hPa",
               "003"=>"  3hPa",
               "005"=>"  5hPa",
               "010"=>" 10hPa",
               "020"=>" 20hPa",
               "030"=>" 30hPa",
               "050"=>" 50hPa",
               "070"=>" 70hPa",
               "100"=>"100hPa",
               "150"=>"150hPa",
               "250"=>"250hPa",
               "300"=>"300hPa",
               "500"=>"500hPa",
               "850"=>"850hPa",
               "925"=>"925hPa");
   
# -------------------------------------------------------------
if ( $case eq "increments_2D" ) {
   
  opendir MYDIR, $PIXDIR ;
  @ofiles = grep !/^\.\.?/, readdir MYDIR ;
  close MYDIR ;
  $grepstr = "([^_]+)_000.ps" ;
  @ofiles = grep /$grepstr/, @ofiles ;
   
  for (@ofiles) {
    /$grepstr/;
    $param=$1;
    if ( ! ( grep /$param/, @ap ) ) { 
      @ap=(@ap,$param) ;
      @apt=(@apt,$paramnames{$param}) ;
    }
  }

  $paramlist = join(',',@ap);
  $paramtext = join(',',@apt);
  @areas  = (
    "Globe","90S-60S","60S-20S","20S-20N","20N-60N","60N-90N",
    "Oceans","Land","N Atlantic","N Pacific","Trop Ocean",
    "Sou Oceans","Europe","Africa","Asia","Australia",
    "N America","S America","Arctic","Antarctica");
  $arealist = join(',',@areas);  
   
  # ------------------------------------------  
  # create the 'product' entry of the vmr file  
  # ------------------------------------------ 
   
 
  open FOLDER, ">> $folder" ;

  print FOLDER <<EOF;
  
product:
parent         = $parent
name           = ${case}_$PERIOD
long_title     = Expver $EXPVER: Analysis increment statistics for 2D fields
title          = Expver $EXPVER: Analysis increment statistics.
content        = parameter($paramlist)_area($arealist)
parameter_text = $paramtext
parameter_kind = popup_axis
description    = <p>Time series of global and regional statistics of analysis 
                    increments, for various surface fields and vertically 
		    integrated parameters.</p> 
help           = <p>To be completed.</p>
access         = public
EOF
   
  # ------------------------------------------  
  # create the 'input' entries of the vmr file  
  # ------------------------------------------
  
  foreach $param ( @ap ) { 
    $file = "$PIXDIR/${param}_000.ps" ;
    if ( -e $file ) {    
       print FOLDER <<EOF;

input:
path    = $file
content = parameter($param)_area($arealist)
scale   = 85
rotate 	= 90
EOF
    }
  }
  close FOLDER;
  
}
 
# -------------------------------------------------------------
if ( $case eq "increments_3D" ) {
   
  opendir MYDIR, $PIXDIR ;
  @ofiles = grep !/^\.\.?/, readdir MYDIR ;
  close MYDIR ;
  @ofiles = grep !/_000/, @ofiles ;
  $grepstr = "([^_]+)_([^_]+).ps" ;
  @ofiles = grep /$grepstr/, @ofiles ;
   
  for (@ofiles) {
    /$grepstr/;
    $param=$1;
    $level=$2;
    if ( ! ( grep /$param/, @ap ) ) { 
      @ap=(@ap,$param) ;
      @apt=(@apt,$paramnames{$param}) ;
    }
    if ( ! ( grep /$level/, @al ) ) { 
      @al=(@al,$level) ;
    }
  }
  
  @al = reverse sort @al ;
  foreach $level (@al) { @alt=(@alt,$levelnames{$level}) };

  $levellist = join(',',@al);
  $leveltext = join(',',@alt);  
  $paramlist = join(',',@ap);
  $paramtext = join(',',@apt);
  @areas = ("Globe","90S-60S","60S-20S","20S-20N","20N-60N","60N-90N");
  $arealist = join(',',@areas);  
   
  # ------------------------------------------  
  # create the 'product' entry of the vmr file  
  # ------------------------------------------ 
   
 
  open FOLDER, ">> $folder" ;

  print FOLDER <<EOF;
  
product:
parent         = $parent
name           = ${case}_$PERIOD
long_title     = Expver $EXPVER: Analysis increment statistics for 3D fields.
title          = Expver $EXPVER: Analysis increment statistics.
content        = parameter($paramlist)_area($arealist)_level($levellist)
parameter_text = $paramtext
level_text     = $leveltext
parameter_kind = popup_axis
level_kind     = popup_axis
description    = <p>Time series of global and regional statistics of analysis 
                    increments, for various three-dimesnional fields.</p> 
help           = <p>To be completed.</p>
access         = public
EOF
   
  # ------------------------------------------  
  # create the 'input' entries of the vmr file  
  # ------------------------------------------
 
  
  foreach $param ( @ap ) { 
    foreach $level ( @al ) { 
      $file = "$PIXDIR/${param}_${level}.ps" ;
      if ( -e $file ) {    
        print FOLDER <<EOF;

input:
path    = $file
content = parameter($param)_area($arealist)_level($level)
scale   = 85
rotate 	= 90
EOF
      }
    }
  }
  close FOLDER;
  
}

# -------------------------------------------------------------
if ( $case eq "ainc_tz" ) {

  sub by_number { $a <=> $b }

  opendir MYDIR, $PIXDIR ;
  @ofiles = grep !/^\.\.?/, readdir MYDIR ;
  close MYDIR ;
  $grepstr = "ainc_tz_${EXPVER}_([^_]+)_(tropo|strato)_([^_]+).ps*" ;
  @ofiles = grep /$grepstr/, @ofiles ;
 
  for (@ofiles) {
    /$grepstr/;
    $par=$1;
    $days=$3;
    if ( ! ( grep /^$par$/, @ap) ) { @ap=(@ap,$par) };
    if ( ! ( grep /^$days$/, @ad) ) { @ad=(@ad,$days) };
  }

  @ad = sort by_number @ad;
  foreach $days (@ad) { @adt=(@adt,"$days days") };
  $dayslist = join(',',@ad);
  $daystext = join(',',@adt);
  
  @ap = ("T","U","V","Q","O3","GO3","CO","NOX","CO2","CH4","AERLG") ;
  foreach $par (@ap) { @apt=(@apt,$paramnames{$par}) };
  $parlist = join(',',@ap);
  $partext = join(',',@apt);

  @areas  = ("Global","90S-60S","60S-20S","20S-20N","20N-60N","60N-90N",
             "Oceans","Land","N_Atlantic","N_Pacific","Trop_Ocean",
             "Sou_Oceans","Europe","Africa","Asia","Australia",
             "N_America","S_America","Arctic","Antarctica");

  $arealist = join(',',@areas);
    
  # ------------------------------------------  
  # create the 'product' entry of the vmr file  
  # ------------------------------------------ 
 

  open FOLDER, ">> $folder" ;

  print FOLDER <<EOF;

product:
parent         = $parent
name           = ainc_tz_$PERIOD
long_title     = Expver ${EXPVER}: Timeseries of 4D-Var analysis increments.
title          = ${EXPVER} analysis increments
content        = parameter($parlist)_area($arealist)_zextent(tropo,strato)_textent($dayslist)
parameter_text = $partext
parameter_kind = popup_axis
area_kind      = popup_axis
zextent_text   = Troposphere,Stratosphere
textent_text   = $daystext
description    = Timeseries of regional mean and rms analysis increments produced by 4D-Var, plotted on model levels
help           = <p>Later.</p>
access         = public
EOF
 
  # ------------------------------------------  
  # create the 'input' entries of the vmr file  
  # ------------------------------------------
  
  foreach $par ( @ap ) {
    foreach $zext ( "tropo","strato" ) {
      foreach $days ( @ad ) {
        @file = grep /ainc_tz_${EXPVER}_${par}_${zext}_${days}.ps/, @ofiles ;
        $file = "${PIXDIR}/@file" ;
        if ( -f $file ) {    
          print FOLDER <<EOF;

input:
path    = $file
content = parameter($par)_area($arealist)_zextent($zext)_textent($days)
scale   = 85
rotate 	= 90
EOF

        }
      }
    }
  }

  close FOLDER;

}
