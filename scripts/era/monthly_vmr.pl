#!/usr/bin/env perl
#!/usr/local/lib/metops/perl -w -I .

use warnings;

my $EXPVER  = $ENV{EXPVER};
my $PERIOD  = $ENV{MONPERIOD};
my $PIXDIR  = $ENV{PIXDIR};

$parent= $ARGV[0] or die "$0:  Specify product parent \n";
$folder= $ARGV[1] or die "$0:  Specify product folder \n";

$_ = $folder;
if ( /map_flx_2D/ ) { $case = "map_flx_2D" };
if ( /map_ana_2D/ ) { $case = "map_ana_2D" };
if ( /map_ana_3D/ ) { $case = "map_ana_3D" };
if ( /map_inc_2D/ ) { $case = "map_inc_2D" };
if ( /map_inc_3D/ ) { $case = "map_inc_3D" };
if ( /zmn_ana/    ) { $case = "zmn_ana"    };
if ( /zmn_inc/    ) { $case = "zmn_inc"    };
   
%paramnames = (
  "BLD"    => "Boundary layer dissipation"          ,
  "CP"     => "Convective precipitation"            ,
  "E"      => "Evaporation"                         ,
  "GWD"    => "Gravity wave dissipation"            ,
  "LSP"    => "Stratiform precipitation"            ,
  "NetS"   => "Net surface energy exchange"         ,
  "NetT"   => "Top of atm. radiative energy balance",
  "OLR"    => "Top of atm. thermal radiation (net)" ,
  "P-E"    => "Precipitation minus evaporation"     ,
  "RO"     => "Residual runoff"                     ,  
  "SF"     => "Snowfall"                            ,
  "SLHF"   => "Latent heat turbulent flux"          ,
  "SSHF"   => "Sensible heat turbulent flux"        ,
  "SSR"    => "Surface solar radiation (net)"       ,
  "STR"    => "Surface thermal radiation (net)"     ,
  "Stress" => "Surface turbulent stress"            ,
  "MAGSS"  => "Magnitude of surface stress"         ,
  "TP"     => "Total precipitation"                 ,
  "TSR"    => "Top of atm. solar radiation (net)"   ,
  "10SI"   => "Screen level wind speed"             ,
  "10DI"   => "Screen level wind direction"         ,
  "10UV"   => "Screen level wind"                   ,
  "2D"     => "Screen level dewpoint temperature"   ,
  "2T"     => "Screen level temperature"            ,
  "CI"     => "Sea ice cover"                       ,
  "CC"     => "Cloud cover"                         ,
  "CLWC"   => "Cloud liquid water content"          ,
  "CIWC"   => "Cloud ice water content"             ,
  "HCC"    => "High clouds"                         ,
  "MCC"    => "Middle clouds"                       ,
  "LCC"    => "Low clouds"                          ,
  "MSL"    => "Mean sealevel pressure"              ,
  "SD"     => "Snow depth"                          ,
  "SKT"    => "Skin temperature"                    ,
  "SRC"    => "Skin reservoir content"              ,
  "STL1"   => "Soil temperature level 1"            ,
  "SWL1"   => "Soil water content level 1"          ,
  "TCC"    => "Total cloud cover"                   ,
  "TCO3"   => "Total column ozone"                  ,
  "TCWV"   => "Total column water vapour"           ,
  "DivW"   => "Divergent wind"                      ,
  "Geop"   => "Geopotential"                        ,
  "Omeg"   => "Vertical motion"                     ,
  "Ozon"   => "Ozone concentration"                 ,
  "RHum"   => "Relative humidity"                   ,
  "SHum"   => "Specific humidity"                   ,
  "Temp"   => "Temperature"                         ,
  "Wind"   => "Horizontal wind"                     ,
  "Dire"   => "Horizontal wind direction"           ,
  "Sped"   => "Horizontal wind speed"               ,
  "O3"     => "Ozone"                               ,
  "QS"     => "Specific humidity (stratosphere)"    ,
  "QT"     => "Specific humidity (troposphere)"     ,
  "Q"      => "Specific humidity"                   ,
  "T"      => "Temperature"                         ,
  "U"      => "Zonal wind"                          ,
  "V"      => "Meridional wind"                     ,
  "W"      => "Vertical velocity"                   );

%monthnames = ("01"=>"Jan","02"=>"Feb","03"=>"Mar",
               "04"=>"Apr","05"=>"May","06"=>"Jun",
               "07"=>"Jul","08"=>"Aug","09"=>"Sep",
               "10"=>"Oct","11"=>"Nov","12"=>"Dec");
               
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
if ( $case eq "map_flx_2D" or $case eq "map_ana_2D" ) {

  opendir MYDIR, $PIXDIR ;
  @ofiles = grep !/^\.\.?/, readdir MYDIR ;
  close MYDIR ;
  $grepstr = "(.*)_([^_]+)_(AI|PS).ps*" ;
  @ofiles = grep /$grepstr/, @ofiles ;

  for (@ofiles) {
    /$grepstr/;
    $param=$1;
    $month=$2;
    $param=~s/\_diff//;
    if ( ! ( grep /^$param$/, @ap) ) { @ap=(@ap,$param) };
    if ( ! ( grep /^$month$/, @am) ) { @am=(@am,$month) };
  }

  @ap = reverse sort @ap ;
  foreach $param (@ap) { @apt=(@apt,$paramnames{$param}) };
  $paramlist = join(',',@ap);
  $paramtext = join(',',@apt);
  
  @am = reverse sort @am ;
  foreach $month (@am) { 
    $yyyy=substr($month,0,4);
    $mm  =substr($month,4,2); 
    @amt=(@amt,"$monthnames{$mm} $yyyy") };
  $monthlist = join(',',@am);
  $monthtext = join(',',@amt);

  open FOLDER, ">> $folder" ;
    
  # ------------------------------------------  
  # create the 'product' entry of the vmr file  
  # ------------------------------------------ 
  
  if ( $case eq "map_flx_2D" ) {
    $ltitle = "Expver $EXPVER: Maps of monthly mean 2D fluxes" ;
    $title  = "Expver $EXPVER: Monthly mean 2D fluxes" ;
    $descr  = "<p>Various monthly mean model-integrated fluxes and their differences with respect to ERA40 " ;
    $descr .= "(if available)" ; 
    $descr .= "Plotted in global (Aithoff) and polar (stereographic) projections. </p>" ; 
  } elsif ( $case eq "map_ana_2D" ) {
    $ltitle = "Expver $EXPVER: Maps of monthly mean 2D analysis fields" ;
    $title  = "Expver $EXPVER: Monthly mean 2D analysis fields" ;
    $descr  = "<p>Various monthly mean 2D analysed parameters and their differences with respect to ERA40 " ;
    $descr .= "(if available)" ; 
    $descr .= "Plotted in global (Aithoff) and polar (stereographic) projections. </p>" ; 
  }  
  print FOLDER <<EOF;
  
product:
parent         = $parent
name           = ${case}_$PERIOD
long_title     = $ltitle
title          = $title 
content        = month($monthlist)_parameter($paramlist)_which(0,1)_view(AI,PS)
month_text     = $monthtext
parameter_text = $paramtext
which_text     = $EXPVER, $EXPVER minus ERA40
view_text      = Global (Aithoff), Polar stereographic
parameter_kind = popup_axis
description    = $descr
help           = <p>To be completed.</p>
access         = public
EOF

  # ------------------------------------------  
  # create the 'input' entries of the vmr file  
  # ------------------------------------------
  
  foreach $param ( @ap ) { 
    foreach $month ( @am ) {
      foreach $which ( 0,1 ) {
        foreach $view ( AI,PS ) {
          if ( $which eq 0 ) { 
            @file = grep /^${param}_${month}_${view}.ps/, @ofiles ;
          } else { 
            @file = grep /^${param}_diff_${month}_${view}.ps/, @ofiles ;
          };
          $file = "${PIXDIR}/@file" ;
          if ( -f $file ) {    
            print FOLDER <<EOF;

input:
path    = $file
content = month($month)_parameter($param)_which($which)_view($view)
scale   = 85
rotate 	= 90
EOF
          }
        }
      }
    }
  }
  close FOLDER;

}

# -------------------------------------------------------------
if ( $case eq "map_ana_3D" ) {

  opendir MYDIR, $PIXDIR ;
  @ofiles = grep !/^\.\.?/, readdir MYDIR ;
  close MYDIR ;
  $grepstr = "([^_]+)_(.*)_([^_]+)_(AI|PS).ps*" ;
  @ofiles = grep /$grepstr/, @ofiles ;

  for (@ofiles) {
    /$grepstr/;
    $param=$1;
    $level=$2;
    $month=$3;
    $level=~s/\_diff//;
    if ( ! ( grep /^$param$/, @ap) ) { @ap=(@ap,$param) };
    if ( ! ( grep /^$level$/, @al) ) { @al=(@al,$level) };
    if ( ! ( grep /^$month$/, @am) ) { @am=(@am,$month) };
  }

  @ap = reverse sort @ap ;
  foreach $param (@ap) { @apt=(@apt,$paramnames{$param}) };
  $paramlist = join(',',@ap);
  $paramtext = join(',',@apt);
  
  @am = reverse sort @am ;
  foreach $month (@am) { 
    $yyyy=substr($month,0,4);
    $mm  =substr($month,4,2); 
    @amt=(@amt,"$monthnames{$mm} $yyyy") };
  $monthlist = join(',',@am);
  $monthtext = join(',',@amt);
  
  @al = reverse sort @al ;
  foreach $level (@al) { @alt=(@alt,$levelnames{$level}) };  
  $levellist = join(',',@al);
  $leveltext = join(',',@alt);

  open FOLDER, ">> $folder" ;
    
  # ------------------------------------------  
  # create the 'product' entry of the vmr file  
  # ------------------------------------------ 

  print FOLDER <<EOF;
  
product:
parent         = $parent
name           = ${case}_$PERIOD
long_title     = Expver $EXPVER: Maps of monthly mean 3D analysis fields at selected levels
title          = Expver $EXPVER: Monthly mean 3D analysis fields.
content        = month($monthlist)_parameter($paramlist)_level($levellist)_which(0,1)_view(AI,PS)
month_text     = $monthtext
parameter_text = $paramtext
level_text     = $leveltext
view_text      = Global (Aithoff), Polar stereographic
which_text     = $EXPVER, $EXPVER minus ERA40
parameter_kind = popup_axis
level_kind     = popup_axis
description    = <p>Various monthly mean 3D analysis fields.
                 Plotted in global (Aithoff) and polar (stereographic) projections. </p> 
help           = <p>To be completed.</p>
access         = public
EOF
   
  # ------------------------------------------  
  # create the 'input' entries of the vmr file  
  # ------------------------------------------
  
  foreach $param ( @ap ) { 
    foreach $month ( @am ) {
      foreach $level ( @al ) {
        foreach $which ( 0,1 ) {
          foreach $view ( AI,PS ) {
            if ( $which eq 0 ) { 
              @file = grep /^${param}_${level}_${month}_${view}.ps/, @ofiles 
            } else { 
              @file = grep /^${param}_${level}_diff_${month}_${view}.ps/, @ofiles 
            };
            $file = "${PIXDIR}/@file" ;
            if ( -f $file ) {    
              print FOLDER <<EOF;

input:
path    = $file
content = month($month)_parameter($param)_level($level)_which($which)_view($view)
scale   = 85
rotate 	= 90
EOF
            }
          }
        }
      }
    }
  }
  close FOLDER;

}


# -------------------------------------------------------------
if ( $case eq "map_inc_3D" ) {

  opendir MYDIR, $PIXDIR ;
  @ofiles = grep !/^\.\.?/, readdir MYDIR ;
  close MYDIR ;
  $grepstr = "(bias|sdev)_([^_]+)_([^_]+)_([^_]+).ps*" ;
  @ofiles = grep /$grepstr/, @ofiles ;

  for (@ofiles) {
    /$grepstr/;
    $param=$2;
    $level=$3;
    $month=$4;
    if ( ! ( grep /^$param$/, @ap) ) { @ap=(@ap,$param) };
    if ( ! ( grep /^$level$/, @al) ) { @al=(@al,$level) };
    if ( ! ( grep /^$month$/, @am) ) { @am=(@am,$month) };
  }

  @ap = reverse sort @ap ;
  foreach $param (@ap) { @apt=(@apt,$paramnames{$param}) };
  $paramlist = join(',',@ap);
  $paramtext = join(',',@apt);
  
  @am = reverse sort @am ;
  foreach $month (@am) { 
    $yyyy=substr($month,0,4);
    $mm  =substr($month,4,2); 
    @amt=(@amt,"$monthnames{$mm} $yyyy") };
  $monthlist = join(',',@am);
  $monthtext = join(',',@amt);
  
  @al = reverse sort @al ;
  foreach $level (@al) { @alt=(@alt,$levelnames{$level}) };  
  $levellist = join(',',@al);
  $leveltext = join(',',@alt);
 
  open FOLDER, ">> $folder" ;
    
  # ------------------------------------------  
  # create the 'product' entry of the vmr file  
  # ------------------------------------------ 

  print FOLDER <<EOF;
  
product:
parent         = $parent
name           = ${case}_$PERIOD
long_title     = Expver $EXPVER: Maps of monthly mean 3D analysis increments at selected levels
title          = Expver $EXPVER: Monthly mean 3D analysis increments.
content        = month($monthlist)_parameter($paramlist)_level($levellist)_which(bias,sdev)
month_text     = $monthtext
parameter_text = $paramtext
level_text     = $leveltext
which_text     = mean, standard deviation
parameter_kind = popup_axis
level_kind     = popup_axis
description    = <p>Monthly means and standard deviations of analysis increments 
                 for various 3D fields. </p> 
help           = <p>To be completed.</p>
access         = public
EOF
   
  # ------------------------------------------  
  # create the 'input' entries of the vmr file  
  # ------------------------------------------
  
  foreach $param ( @ap ) { 
    foreach $month ( @am ) {
      foreach $level ( @al ) {
        foreach $which ( "bias","sdev" ) {
          @file = grep /^${which}_${param}_${level}_${month}.ps/, @ofiles ;
          $file = "${PIXDIR}/@file" ;
          if ( -f $file ) {    
            print FOLDER <<EOF;

input:
path    = $file
content = month($month)_parameter($param)_level($level)_which($which)
scale   = 85
rotate 	= 90
EOF
          }
        }
      }
    }
  }
  close FOLDER;

}

# -------------------------------------------------------------
if ( $case eq "map_inc_2D" ) {

  opendir MYDIR, $PIXDIR ;
  @ofiles = grep !/^\.\.?/, readdir MYDIR ;
  close MYDIR ;
  @ofiles = grep /(bias|sdev)_([^_]+)_([^_]+).ps*/, @ofiles ;

  for (@ofiles) {
    /(.*)_(.*)_(.*).ps/;
    $param=$2;
    $month=$3;
    if ( ! ( grep /^$param$/, @ap) ) { @ap=(@ap,$param) };
    if ( ! ( grep /^$month$/, @am) ) { @am=(@am,$month) };
  }

  @ap = reverse sort @ap ;
  foreach $param (@ap) { @apt=(@apt,$paramnames{$param}) };
  $paramlist = join(',',@ap);
  $paramtext = join(',',@apt);
  
  @am = reverse sort @am ;
  foreach $month (@am) { 
    $yyyy=substr($month,0,4);
    $mm  =substr($month,4,2); 
    @amt=(@amt,"$monthnames{$mm} $yyyy") };
  $monthlist = join(',',@am);
  $monthtext = join(',',@amt);
  
  open FOLDER, ">> $folder" ;
    
  # ------------------------------------------  
  # create the 'product' entry of the vmr file  
  # ------------------------------------------ 

  print FOLDER <<EOF;
  
product:
parent         = $parent
name           = ${case}_$PERIOD
long_title     = Expver $EXPVER: Maps of monthly mean 2D analysis increments
title          = Expver $EXPVER: Monthly mean 2D analysis increments.
content        = month($monthlist)_parameter($paramlist)_which(bias,sdev)
month_text     = $monthtext
parameter_text = $paramtext
which_text     = mean, standard deviation
parameter_kind = popup_axis
description    = <p>Monthly means and standard deviations of analysis increments 
                 for various 2D fields. </p> 
help           = <p>To be completed.</p>
access         = public
EOF
   
  # ------------------------------------------  
  # create the 'input' entries of the vmr file  
  # ------------------------------------------
  
  foreach $param ( @ap ) { 
    foreach $month ( @am ) {
      foreach $which ( "bias","sdev" ) {
        @file = grep /^${which}_${param}_${month}.ps/, @ofiles ;
        $file = "${PIXDIR}/@file" ;
        if ( -f $file ) {    
          print FOLDER <<EOF;

input:
path    = $file
content = month($month)_parameter($param)_which($which)
scale   = 85
rotate 	= 90
EOF
        }
      }
    }
  }
  close FOLDER;

}

# -------------------------------------------------------------
if ( $case eq "zmn_ana" ) {

  opendir MYDIR, $PIXDIR ;
  @ofiles = grep !/^\.\.?/, readdir MYDIR ;
  close MYDIR ;
  $grepstr = "([^_]+)_(strato|tropo)_${EXPVER}_([^_]+).ps*" ;
  @ofiles = grep /$grepstr/, @ofiles ;

  for (@ofiles) {
    /$grepstr/;
    $param=$1;
    $month=$3;
    if ( ! ( grep /^$param$/, @ap) ) { @ap=(@ap,$param) };
    if ( ! ( grep /^$month$/, @am) ) { @am=(@am,$month) };
  }

  @ap = reverse sort @ap ;
  foreach $param (@ap) { @apt=(@apt,$paramnames{$param}) };
  $paramlist = join(',',@ap);
  $paramtext = join(',',@apt);
  
  @am = reverse sort @am ;
  foreach $month (@am) { 
    $yyyy=substr($month,0,4);
    $mm  =substr($month,4,2); 
    @amt=(@amt,"$monthnames{$mm} $yyyy") };
  $monthlist = join(',',@am);
  $monthtext = join(',',@amt);

  open FOLDER, ">> $folder" ;
    
  # ------------------------------------------  
  # create the 'product' entry of the vmr file  
  # ------------------------------------------
   
  print FOLDER <<EOF;
  
product:
parent         = $parent
name           = ${case}_$PERIOD
long_title     = Expver $EXPVER: Zonal means of monthly mean analysis fields
title          = Expver $EXPVER: Zonal mean analysis fields.
content        = month($monthlist)_parameter($paramlist)_view(strato,tropo)
month_text     = $monthtext
parameter_text = $paramtext
parameter_kind = popup_axis
view_text      = Stratosphere, Troposphere
description    = <p>Zonal means (cross-sections) of monthly mean analysis fields. </p> 
help           = <p>To be completed.</p>
access         = public
EOF
   
  # ------------------------------------------  
  # create the 'input' entries of the vmr file  
  # ------------------------------------------
  
  foreach $param ( @ap ) { 
    foreach $month ( @am ) {
      foreach $view ( "strato", "tropo" ) {
        @file = grep /^${param}_${view}_${EXPVER}_${month}.ps/, @ofiles ;
        $file = "${PIXDIR}/@file" ;
        if ( -f $file ) {    
          print FOLDER <<EOF;

input:
path    = $file
content = month($month)_parameter($param)_view($view)
scale   = 85
rotate 	= 0
EOF
        }
      }
    }
  }
  close FOLDER;

}

# -------------------------------------------------------------
if ( $case eq "zmn_inc" ) {

  opendir MYDIR, $PIXDIR ;
  @ofiles = grep !/^\.\.?/, readdir MYDIR ;
  close MYDIR ;
  $grepstr = "([^_]+)_incr_${EXPVER}_([^_]+).ps*" ;
  @ofiles = grep /$grepstr/, @ofiles ;

  for (@ofiles) {
    /$grepstr/;
    $param=$1;
    $month=$2;
    if ( ! ( grep /^$param$/, @ap) ) { @ap=(@ap,$param) };
    if ( ! ( grep /^$month$/, @am) ) { @am=(@am,$month) };
  }

  @ap = reverse sort @ap ;
  foreach $param (@ap) { @apt=(@apt,$paramnames{$param}) };
  $paramlist = join(',',@ap);
  $paramtext = join(',',@apt);
  
  @am = reverse sort @am ;
  foreach $month (@am) { 
    $yyyy=substr($month,0,4);
    $mm  =substr($month,4,2); 
    @amt=(@amt,"$monthnames{$mm} $yyyy") };
  $monthlist = join(',',@am);
  $monthtext = join(',',@amt);

  open FOLDER, ">> $folder" ;
    
  # ------------------------------------------  
  # create the 'product' entry of the vmr file  
  # ------------------------------------------ 

  print FOLDER <<EOF;
  
product:
parent         = $parent
name           = ${case}_$PERIOD
long_title     = Expver $EXPVER: Zonal means of monthly mean analysis increments
title          = Expver $EXPVER: Zonal mean analysis increments.
content        = month($monthlist)_parameter($paramlist)
month_text     = $monthtext
parameter_text = $paramtext
parameter_kind = popup_axis
description    = <p>Zonal means (cross-sections) of monthly mean analysis increments. </p> 
help           = <p>To be completed.</p>
access         = public
EOF
   
  # ------------------------------------------  
  # create the 'input' entries of the vmr file  
  # ------------------------------------------
  
  foreach $param ( @ap ) { 
    foreach $month ( @am ) {
      @file = grep /^${param}_incr_${EXPVER}_${month}.ps/, @ofiles ;
      $file = "${PIXDIR}/@file" ;
      if ( -f $file ) { 
        print FOLDER <<EOF;

input:
path    = $file
content = month($month)_parameter($param)
scale   = 85
rotate 	= 0
EOF
      }
    }
  }
  close FOLDER;

}
