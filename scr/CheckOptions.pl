use POSIX ;
#
# Check consistency of choices in config_exp.h
# The method is coped from hirlam/scripts/
#

# Get the required environment variables
# -----------------------------------------
foreach $var ( qw/ HOST_MODEL HM_LIB 
                   PHYSICS DYNAMICS SURFACE DFI
                   ANAATMO ANASURF 
                   FCINT NOUTERLOOP DOMAIN
                   NLON NLAT LAT0 TSTEP TFLAG OUTINT
                   NSMAX_LINE NMSMAX_LINE
                   NSMAX_QUAD NMSMAX_QUAD
                   f_JBCV f_JBBAL
                   VERIFY OBSEXTR VOBSDIR
                   / ) {
   $$var=$ENV{$var} || push @lackenv, $var;
}

# Some required environment variables missing?
# ------------------------------------------------

if ( @lackenv ) {
   print STDERR "The following environment variables are needed but missing:\n\t";
   print STDERR join("\n\t", @lackenv);
   die "\n$0 failed\n";
}

#
# Define config file to append to
#

$config_updated=$HM_LIB.'/sms/config_updated.h' ;
open CU, "> $config_updated" or die "cannot open $config_updated \n";


# 3.  check options
# -----------------


#
# Define physics options
#
 %trgt_model = (

    'arome'  => {
       'surfex'       => 'yes',
       'nh'           => 'yes',
    },

    'aladin'  => {
       'surfex'       => 'yes',
       'old_surface'  => 'yes',
       'nh'           => 'yes',
       'h'            => 'yes',
    },

    'alaro'  => {
       'surfex'       => 'yes',
       'old_surface'  => 'yes',
       'nh'           => 'yes',
       'h'            => 'yes',
    },

    'hirald'  => {
       'surfex'       => 'yes',
       'old_surface'  => 'yes',
       'nh'           => 'yes',
       'h'            => 'yes',
    },

 );

 # Check PHYSICS
 unless ( exists( ${trgt_model}{$PHYSICS}) ) {
  $error .= " Cannot handle physics option PHYSICS=$PHYSICS \n";
 } ;

 # Check DYNAMICS
 unless ( exists( ${trgt_model}{$PHYSICS}{$DYNAMICS}) ) {
  $error .= " Cannot handle dynamics option DYNAMICS=$DYNAMICS for PHYSICS=$PHYSICS \n";
 } ;

 # Check SURFACE
 unless ( exists( ${trgt_model}{$PHYSICS}{$SURFACE}) ) {
  $error .= " Cannot handle dynamics option SURFACE=$SURFACE for PHYSICS=$PHYSICS \n";
 } ;

 # Check DFI
 if ( $ANAATMO eq none && $DFI eq idfi ) {
    $error .= "IDFI is not meaningful with ANAATMO=none \n";
 }

 if ( $PHYSICS eq AROME && $DFI ne none ) {
    $error .= "DFI does not work properly yet together with PHYSICS=AROME \n";
 };

 if ( 3600 % $TSTEP != 0 ) {
   $error .= "The time step TSTEP should be a factor of one hour (3600 seconds) \n";
 };

 if (( $TFLAG eq "min" ) && ( $OUTINT > 0 ) && ( ( $OUTINT * 60 ) % $TSTEP  != 0 )) {
   $error .= "If minutly output with regular intervall is activated the time step TSTEP should be a factor of OUTINT * 60\n";
 } 
#
# Check assimilation options
#

if ( $ANAATMO =~ /VAR/ ) {

   if  ( $f_JBBAL eq 'undefined' || $f_JBCV eq 'undefined' ) {
      $error .= " No JB statistis for this DOMAIN=$DOMAIN \n";
   } ;

} ;

#
# Check surface assimilation options
#

if ( $ANASURF =~ /CANARI/ ) {

   if ( ( $ANASURF eq 'CANARI_OI_MAIN' || $ANASURF eq 'CANARI_EKF_SURFEX' ) && $SURFACE eq 'old_surface' ) {
      $error .= " ANASURF=CANARI_OI_MAIN has do be run together with SURFACE=surfex \n";
   } ;

   if ( $ANASURF eq 'CANARI' && $SURFACE eq 'surfex' ) {
      $error .= " ANASURF=CANARI has do be run together with SURFACE=old_surface \n";
   } ;

} ;

# Check 4D-Var
if ( $ANAATMO eq '4DVAR' ) {
   if ( $FCINT != 6 ) {
      $error .= " 4D-Var only works for 6-hourly assimilation cycle (FCINT=6) at the moment \n";
   }
}

if ( $ANAATMO eq '3DVAR' and $ANASURF_MODE eq 'both' and $ANASURF ne "none" ) {
  $error .= "ANASURF_MODE=both is not allowed for 3D-Var \n";  
}
if ( $ANAATMO eq '3DVAR' and $ANASURF_MODE eq 'after' and $ANASURF ne "none" ) {
  $error .= "Sorry CANARI does not work yet for an analysis having no forecast length :-( \n";
}


if ( $ANAATMO eq '3DVAR'  or $ANAATMO eq '4DVAR' or 
     $ANASURF eq 'CANARI_OI_MAIN' or  $ANASURF eq 'CANARI_EKF_SURFEX' ) {
  $ASSIM_FIRST_CYCLE="no" ;
} else {
  $ASSIM_FIRST_CYCLE="yes";
} ;
#
# Check verification options
#

if ( $VERIFY eq yes ) {

 if ( $OBSEXTR eq none ) { 
      $error .= " OBSEXTR should not be none when VERIFY is $VERIFY \n";
 } ;

 if ( $OBSEXTR eq vobs and $VOBSDIR eq none) { 
      $error .= " VOBSDIR should not be none when OBSEXTR is $OBSEXTR \n";
 } ;

};



#
# Defining the truncation and C+I zone
#
if ( $ENV{EZONE} ) { $EZONE=$ENV{EZONE} } else { $EZONE=11 } ;
$NDLUXG=$NLON - $EZONE ;
$NDGUXG=$NLAT - $EZONE ;

# Surfex settings
my $pi = 3.14159265358979;
$SINLAT0=sin($LAT0 * $pi/180. ) ;

# Truncation of grid if not given by user
if ( $NMSMAX_LINE eq -1 ) { $NMSMAX_LINE=floor(( $NLON -2 ) / 2) ; } ;
if ( $NSMAX_LINE  eq -1 ) {  $NSMAX_LINE=floor(( $NLAT -2 ) / 2) ; } ;

if ( $NMSMAX_QUAD eq -1 ) { $NMSMAX_QUAD=floor(( $NLON -2 ) / 3) ; } ;
if ( $NSMAX_QUAD  eq -1 ) {  $NSMAX_QUAD=floor(( $NLAT -2 ) / 3) ; } ;

# Check LMPOFF
unless ( $ENV{LMPOFF} ) { print CU "export LMPOFF=.FALSE. \n" ; } ;

#
# Update the sms/config_update.h file
#
foreach $var ( ('NDLUXG','NDGUXG','EZONE',
                'NMSMAX_LINE','NSMAX_LINE',
                'NSMAX_QUAD','NMSMAX_QUAD',
                'SINLAT0','ASSIM_FIRST_CYCLE') ) {

  print CU "export $var=$$var\n" ;

}

close CU;
# 9.Error exit
# ------------
die $error if $error;
