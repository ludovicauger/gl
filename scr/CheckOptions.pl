use POSIX ;
#
# Check consistency of choices in config_exp.h
# The method is coped from hirlam/scripts/
#

# Get the required environment variables
# -----------------------------------------
foreach $var ( qw/ HOST_MODEL HM_LIB 
                   PHYSICS DYNAMICS SURFACE DFI
                   ANAATMO DOMAIN
                   NLON NLAT LAT0
                   NSMAX_LINE NMSMAX_LINE
                   NSMAX_QUAD NMSMAX_QUAD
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


#
# Define model domain properites
#
 
 %domain_checks = (

    'SCANDINAVIA' => {
      'JB' => '1',
    },
    'SCANDINAVIA_5.5' => {
      'JB' => '1',
    },
    'NORWAY' => {
      'JB' => '1',
    },
    'RCR_POLAR' => {
      'JB' => '1',
    },

 ) ;


# 3.  check options
# -----------------


#
# Define physics options
#
 %trgt_model = (

    'arome'  => {
       'target_model' => 'aro',
       'surfex'       => 'yes',
       'nh'           => 'yes',
    },

    'aladin'  => {
       'target_model' => 'ald',
       'surfex'       => 'yes',
       'old_surface'  => 'yes',
       'nh'           => 'yes',
       'h'            => 'yes',
    },

    'alaro'  => {
       'target_model' => 'ald',
       'surfex'       => 'yes',
       'old_surface'  => 'yes',
       'nh'           => 'yes',
       'h'            => 'yes',
    },

    'hirald'  => {
       'target_model' => 'ald',
       'surfex'       => 'yes',
       'old_surface'  => 'yes',
       'nh'           => 'yes',
       'h'            => 'yes',
    },

 );

 # Check PHYSICS
 if ( exists( ${trgt_model}{$PHYSICS}) ) {
  print CU "export TRGT_MODEL=$trgt_model{$PHYSICS}{'target_model'}\n" ;
 } else {
  $error = $error." Cannot handle physics option PHYSICS=$PHYSICS \n";
 } ;

 # Check DYNAMICS
 unless ( exists( ${trgt_model}{$PHYSICS}{$DYNAMICS}) ) {
  $error = $error." Cannot handle dynamics option DYNAMICS=$DYNAMICS for PHYSICS=$PHYSICS \n";
 } ;

 # Check SURFACE
 unless ( exists( ${trgt_model}{$PHYSICS}{$SURFACE}) ) {
  $error = $error." Cannot handle dynamics option SURFACE=$SURFACE for PHYSICS=$PHYSICS \n";
 } ;


 # Check DFI
if ( $DFI eq yes ) { $NEINI=2 ; } else { $NEINI=0 } ;

#
# Check assimilation options
#
if ( $ANAATMO =~ /VAR/ ) {

   if ( $PHYSICS =~ /arome/ ) {
      $error = $error." No assimilation for this physics option PHYSICS=$PHYSICS \n";
   } ;

   unless ( exists($domain_checks{$DOMAIN}{'JB'} ) ) {

      $error = $error." No JB statistis for this DOMAIN=$DOMAIN \n";
      $error = $error." Available are:\n";

      for $key ( sort keys %domain_checks ) {
        if ( exists($domain_checks{$key}{'JB'} ) ) {
            print " $key \n";
        } ;
      } ;
   } ;

} ;

#
# Defining the truncation and C+I zone
$EZONE=11;
$NDLUXG=$NLON - $EZONE ;
$NDGUXG=$NLAT - $EZONE ;

# Surfex settings
my $pi = 3.14159265358979;
$SINLAT0=sin($LAT0 * 180./$pi ) ;

# Truncation of grid if not given by user
if ( $NMSMAX_LINE eq -1 ) { $NMSMAX_LINE=floor(( $NLON -2 ) / 2) ; } ;
if ( $NSMAX_LINE  eq -1 ) {  $NSMAX_LINE=floor(( $NLAT -2 ) / 2) ; } ;

if ( $NSMAX_QUAD  eq -1 ) {  $NSMAX_QUAD=floor(( $NLAT -2 ) / 3) ; } ;
if ( $NMSMAX_QUAD eq -1 ) { $NMSMAX_QUAD=floor(( $NLAT -2 ) / 3) ; } ;


foreach $var ( ('NDLUXG','NDGUXG','EZONE',
                'NMSMAX_LINE','NSMAX_LINE',
                'NSMAX_QUAD','NMSMAX_QUAD',
                'SINLAT0','NEINI') ) {

  print CU "export $var=$$var\n" ;

}

close CU;
# 9.Error exit
# ------------
die $error if $error;
