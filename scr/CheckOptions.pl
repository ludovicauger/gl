use POSIX ;
#
# Check consistency of choices in config_exp.h
# The method is coped from hirlam/scripts/
#

# Get the required environment variables
# -----------------------------------------
foreach $var ( qw/ HM_LIB 
                   PHYSICS DYNAMICS SURFACE DFI
                   ANAATMO ANASURF 
                   FCINT NOUTERLOOP ILRES DOMAIN
                   NLON NLAT LAT0 TSTEP TFLAG OUTINT
                   NSMAX_LINE NMSMAX_LINE
                   f_JBCV f_JBBAL
                   VERIFY OBSEXTR VOBSDIR
                   COMPCENTRE VLEV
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

# Scan the arguments
$dry = 0 ;

$n = 0 ;
while ( <@ARGV> ) {

  if ( /-d/) { $dry = 1 ; } ;
  $n++ ;

} ;

#
# Define config file to append to
#

if ( $dry eq 0 ) {
  $config_updated=$HM_LIB.'/sms/config_updated.h' ;
  open CU, "> $config_updated" or die "cannot open $config_updated \n";
} ;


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

);


#
# Check PHYSICS
#
unless ( exists( ${trgt_model}{$PHYSICS}) ) {
  $error .= " Cannot handle physics option PHYSICS=$PHYSICS \n";
} ;


#
# Check DYNAMICS
#

unless ( exists( ${trgt_model}{$PHYSICS}{$DYNAMICS}) ) {
  $error .= " Cannot handle dynamics option DYNAMICS=$DYNAMICS for PHYSICS=$PHYSICS \n";
} ;


#
# Check SURFACE
#

unless ( exists( ${trgt_model}{$PHYSICS}{$SURFACE}) ) {
  $error .= " Cannot handle dynamics option SURFACE=$SURFACE for PHYSICS=$PHYSICS \n";
} ;


#
# Check DFI
#
if ( $ANAATMO eq none && $DFI eq idfi ) {
  $error .= " IDFI is not meaningful with ANAATMO=none \n";
}

if ( $PHYSICS eq AROME && $DFI ne none ) {
  $error .= " DFI does not work properly yet together with PHYSICS=AROME \n";
};


#
# Check output options
#

if ( 3600 % $TSTEP != 0 ) {
  $error .= " The time step TSTEP should be a factor of one hour (3600 seconds) \n";
};

if (( $TFLAG eq "min" ) && ( $OUTINT > 0 ) && ( ( $OUTINT * 60 ) % $TSTEP  != 0 )) {
   $error .= " If minutly output with regular intervall is activated the time step TSTEP should be a factor of OUTINT * 60\n";
} 

#
# Check upper air assimilation options
#

if ( $ANAATMO =~ /VAR/ ) {

   if  ( $f_JBBAL eq 'undefined' || $f_JBCV eq 'undefined' ) {
      $error .= " No JB statistis for this DOMAIN=$DOMAIN \n";
   } ;

} ;

if ( $ANAATMO eq '4DVAR' ) {
   if ( $FCINT != 6 ) {
      $error .= " 4D-Var only works for 6-hourly assimilation cycle (FCINT=6) at the moment \n";
   }
}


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

if ( $ANAATMO eq '3DVAR' and $ANASURF_MODE eq 'both' and $ANASURF ne "none" ) {
  $error .= " ANASURF_MODE=both is not allowed for 3D-Var \n";  
}
if ( $ANAATMO eq '3DVAR' and $ANASURF_MODE eq 'after' and $ANASURF ne "none" ) {
  $error .= " Sorry CANARI does not work yet for an analysis having forecast length equal zero :-( \n";
}


#
# Check assimilation combionations options
#

if ( $ANAATMO eq 'none' and $ANASURF ne "none" ) {
  $error .= " ANAATMO=$ANAATMO and ANASURF=$ANASURF is not a healthy combination\n";
}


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


# Check the vertical level definition

 $msg =`Vertical_levels.pl $VLEV TEST `;
 if ($? != 0) { $error .= $msg ; } ; 
 $NLEV =`Vertical_levels.pl $VLEV NLEV `;
 chomp $NLEV ;

# Check grid truncation if it is a linear grid (needed for spectrally smoothed orography)
my $nfac=qx(factor $NLON);
my $lfac=qx(factor $NLAT);
chomp $nfac;
chomp $lfac;
my @nfac=split(" ",$nfac);
my @lfac=split(" ",$lfac);
# Remove first value (same as input)
shift @nfac;
shift @lfac;

my $facstr="";
my $facerror=0;
foreach my $fac (@nfac){
  $facstr.=" $fac";
  if ( $fac > 5 ) { $facerror=1;} 
}
if ( $facerror ) { $error .= "NLON $NLON has factor(s) that are greater than 5. Factors: 1$facstr.\n";}

$facstr="";
$facerror=0;
foreach my $fac (@lfac){
  $facstr.=" $fac";
  if ( $fac > 5 ) { $facerror=1;}
}
if ( $facerror ) { $error .= "NLAT $NLAT has factor(s) that are greater than 5. Factors: 1$facstr.\n";}

#
# Check grid truncation. Linear grid needed for spectral smoothed orography
if ( ( $NLON - 2 )% 2 != 0 ){
  $error .= "NLON $NLON is not divisible by 2\n";
}
if ( ( $NLAT - 2 )% 2 != 0 ){
  $error .= "NLAT $NLAT is not divisible by 2\n";
}
if ( $ANAATMO eq "4DVAR" ){
  foreach my $res (split(',',$ILRES))  {
    if ( $res != 0 ) {
      my $nlon=$NLON / $res;
      my $nlat=$NLAT / $res;
      if ( ( $nlon - 2 )% 2 != 0 ){
        $error .= "nlon $nlon is not divisible by 2 for ilres $res\n";
      }
      if ( ( $nlat - 2 )% 2 != 0 ){
        $error .= "nlat $nlat is not divisible by 2 for ilres $res\n";
      }
    }else{
      $error .= "res = 0. Check that ILRES is properly set!\n";
    }
  }
}

#
# Host specific checks
#

&ECMWF if ( $COMPCENTRE eq "ECMWF" ) ;


#
# 9.Error exit
# ------------

die "\n$error\n Check hirlam.org for further information. \n\n" if $error;


if ( $dry eq 0 ) {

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

  # Check LMPOFF
  unless ( $ENV{LMPOFF} ) { print CU "export LMPOFF=.FALSE. \n" ; } ;

  #
  # Update the sms/config_update.h file
  #
  foreach $var ( ('NLEV','NDLUXG','NDGUXG','EZONE',
                  'NMSMAX_LINE','NSMAX_LINE',
                  'SINLAT0',) ) {

    print CU "export $var=$$var\n" ;

  }

  close CU;

} ;

#
sub ECMWF {

 # Check the quota on perm
 my $limit = 0.8;
 print " Checking disc quota...\n";
 $quota = `rsh c1a /usr/local/bin/quota | grep perm `;
 @tmp = split(' ',$quota)  ;
 if ( $tmp[4] > 0 ) {
   $q = $tmp[3]/$tmp[4] ;
 }else{
   $q=0;
 }
 if ( $q > $limit ) {
   $quotf = ` rsh c1a /usr/local/bin/quota `;
   $error .= " Clean logfiles from $ENV{JOBOUTDIR}: ($q/$limit) \n $quotf \n";
 } ;

}
