#!/usr/bin/perl -w

#
# Definitions for HARMONIE standard tests
#
# - Create your experiment and run Harmonie setup
# - Run Test_cases.pl from your experiment directory, 
#   sms/config_exp.h will be overwritten
# - Run the suggested start command
#
#
#
#

#
# Define standard test date and forecast length
#

$dtg   =2008100100;
$dtgend=2008100100;
$ll=06;

#
# Find host
#

$host=`hostname` or $host="default";
chomp $host; 

#
# Define host specific settings
# These will be added to any chosen configuration
#

%host_defs = (

 'default' => {
   'LL'         => $ll,
   'BINDIR'     => '$HM_DATA/../'.$ENV{EXP}.'/bin',
   'BUILD'      => 'no',
   'MAKEGRIB'   => 'yes',
   'POSTP'      => 'yes',
   'PPTYPE'     => "\'pp md zz\'",
 },
 
 'ecgate' => {
   'LL'         => $ll,
   'BINDIR'     => '$HM_COMDAT/'.$ENV{EXP}.'/bin',
   'BUILD'      => 'no',
   'MAKEGRIB'   => 'yes',
   'POSTP'      => 'yes',
   'PPTYPE'     => "\'pp md zz\'",
   'BDDIR'      => '$HM_DATA/../'.$ENV{EXP}.'/ECMWF/',
   'OBDIR'      => '$HM_DATA/../'.$ENV{EXP}.'/observations/',
 },

 'gimle' => {
   'DTG'        => '2008101212',
   'DTGEND'     => '2008101212',
   'LL'         => '06',
   'BUILD'      => 'no',
   'BINDIR'     => '$HM_DATA/../'.$ENV{EXP}.'/bin',
   'BDLIB'      => 'C22',
   'BDDIR'      => '/nobackup/smhid0/sm_uandr/data/C22',
   'OBDIR'      => '/nobackup/smhid0/sm_uandr/data/obs',
   'HOST_MODEL' => 'hir',
   'MAKEGRIB'   => 'yes',
   'POSTP'      => 'yes',
   'PPTYPE'     => "\'pp md zz\'",
 },

);

unless ( exists $host_defs{$host} ) { $host="default"; } ;
unless ( exists $host_defs{$host}{'DTG'} ) { $host_defs{$host}{'DTG'} = $dtg ; } ;
unless ( exists $host_defs{$host}{'DTGEND'} ) { $host_defs{$host}{'DTGEND'} = $dtgend ; } ;

print " Host  $host\n";

#
# Define different test cases
#


%test_defs = (

    # Standard 3DVAR
    'ALADIN_3DVAR' => {
      'description' => 'Standard Harmonie settings',
      'CLIMDIR'     => '$HM_DATA/../'.$ENV{EXP}.'/climate/default',
    },

    # ALADIN
    'ALADIN' => {
      'description' => 'Standard Harmonie settings without 3DVAR',
      'ANAATMO' => 'none',
      'ANASURF' => 'none',
      'CLIMDIR'     => '$HM_DATA/../'.$ENV{EXP}.'/climate/default',
    },

    # ALADIN with SURFEX
    'ALADIN_SURFEX' => {
      'description' => 'Standard Harmonie settings without 3DVAR',
      'ANAATMO' => 'none',
      'ANASURF' => 'none',
      'SURFACE' => 'surfex',
      'CLIMDIR'     => '$HM_DATA/../'.$ENV{EXP}.'/climate/default',
    },

    # ALADIN NH
    'ALADIN_NH' => {
      'description' => 'Standard Harmonie settings without 3DVAR',
      'ANAATMO'     => 'none',
      'ANASURF'     => 'none',
      'DYNAMICS'    => 'nh',
      'CLIMDIR'     => '$HM_DATA/../'.$ENV{EXP}.'/climate/default',
    },

    # ALADIN_RCR
    'ALADIN_RCR' => {
      'description' => 'Standard Harmonie settings without 3DVAR, with RCR boundaries',
      'ANAATMO'     => 'none',
      'ANASURF'     => 'none',
      'CLIMDIR'     => '$HM_DATA/../'.$ENV{EXP}.'/climate/default',
      'BDLIB'       => 'RCRa',
      'BDDIR'       => '$HM_DATA/../'.$ENV{EXP}.'/RCRa/',
      'HOST_MODEL'  => 'hir',
    },

    # ALADIN_NH from ALADIN
    'ALADIN_NH_BD_ALD' => {
      'description' => 'Standard Harmonie settings without 3DVAR\n Boundaries from ALADIN',
      'ANAATMO'     => 'none',
      'ANASURF'     => 'none',
      'DYNAMICS'    => 'nh',
      'CLIMDIR'     => '$HM_DATA/../'.$ENV{EXP}.'/climate/arome_domain',
      'BDCLIM'      => '$HM_DATA/../'.$ENV{EXP}.'/climate/default',
      'DOMAIN'      => 'SWEDEN_SOUTH',
      'HOST_MODEL'  => 'ald',
      'BDDIR'       => '$HM_DATA/../'.$ENV{REVISION}.'_'.$ENV{BRANCH}.'_ALADIN/archive/@YYYY@/@MM@/@DD@/@HH@/ICMSHHARM+0@LLL@',
      'BDLIB'       => $ENV{REVISION}.'_'.$ENV{BRANCH}.'_ALADIN',
      'DFI'         => 'no',
    },

    # HIRALD
    'HIRALD' => {
      'ANAATMO' => 'none',
      'ANASURF' => 'none',
      'PHYSICS' => 'hirald',
      'SURFACE' => 'old_surface',
      'CLIMDIR'     => '$HM_DATA/../'.$ENV{EXP}.'/climate/default',
    },

    # HIRALD with SURFEX
    'HIRALD_SURFEX' => {
      'ANAATMO' => 'none',
      'ANASURF' => 'none',
      'PHYSICS' => 'hirald',
      'SURFACE' => 'surfex',
      'CLIMDIR'     => '$HM_DATA/../'.$ENV{EXP}.'/climate/default',
    },

    # AROME no 3DVAR
    'AROME' => {
      'ANAATMO'  => 'none',
      'ANASURF'  => 'none',
      'PHYSICS'  => 'arome',
      'SURFACE'  => 'surfex',
      'DYNAMICS' => 'nh',
      'DOMAIN'   => 'SWEDEN_SOUTH',
      'CLIMDIR'  => '$HM_DATA/../'.$ENV{EXP}.'/climate/arome_domain',
    },

    # AROME no 3DVAR with RCR boundaries
    'AROME_RCR' => {
      'ANAATMO'  => 'none',
      'ANASURF'  => 'none',
      'PHYSICS'  => 'arome',
      'SURFACE'  => 'surfex',
      'DYNAMICS' => 'nh',
      'DOMAIN'   => 'SWEDEN_SOUTH',
      'CLIMDIR'  => '$HM_DATA/../'.$ENV{EXP}.'/climate/arome_domain',
      'BDLIB'    => 'RCRa',
      'BDDIR'    => '$HM_DATA/../'.$ENV{EXP}.'/RCRa/',
    },

    # ALARO no 3DVAR
    'ALARO' => {
      'ANAATMO'  => 'none',
      'ANASURF'  => 'none',
      'PHYSICS'  => 'alaro',
      'SURFACE'  => 'old_surface',
      'DYNAMICS' => 'h',
      'DOMAIN'   => 'SWEDEN_5.5',
      'CLIMDIR'  => '$HM_DATA/../'.$ENV{EXP}.'/climate/SWEDEN_5.5'
    },

    # ALARO no 3DVAR with SURFEX
    'ALARO_SURFEX' => {
      'ANAATMO'  => 'none',
      'ANASURF'  => 'none',
      'PHYSICS'  => 'alaro',
      'SURFACE'  => 'surfex',
      'DYNAMICS' => 'h',
      'DOMAIN'   => 'SWEDEN_5.5',
      'CLIMDIR'  => '$HM_DATA/../'.$ENV{EXP}.'/climate/SWEDEN_5.5',
      'BDCLIM'   => '$HM_DATA/../'.$ENV{EXP}.'/climate/BD_SWEDEN_5.5',
    },


    # ALARO no 3DVAR non hydrostatic
    'ALARO_NH' => {
      'ANAATMO'  => 'none',
      'ANASURF'  => 'none',
      'PHYSICS'  => 'alaro',
      'SURFACE'  => 'old_surface',
      'DYNAMICS' => 'nh',
      'DOMAIN'   => 'SWEDEN_5.5',
      'CLIMDIR'  => '$HM_DATA/../'.$ENV{EXP}.'/climate/SWEDEN_5.5'
    },


) ;

# Add  


$config = $ARGV[0] or $config="not defined";

#
# List available configurations if the requested is not available
#

unless ( exists $test_defs{$config} ) {

   print "Could not find test:$config \n";
   print "Available tests are:\n\n";

   for $key ( sort keys %test_defs ) {
          print "  $key\n";
          if ( exists $test_defs{$key}{'description'} ) {
            print "   $test_defs{$key}{'description'}\n";
            delete $test_defs{$key}{'description'} ;
          };
          for $role ( sort keys %{ $test_defs{$key} } ) {
            print "     $role=$test_defs{$key}{$role}\n";
          } ;
          print "\n";
   } ;

   exit 1 ;

};


#
# Get current revision
#

 
 open HM, "< config-sh/hm_rev" or die "cannot open config-sh/hm_rev \n";
 $hm_rev=<HM>;
 close HM;
 chomp $hm_rev;

 # Copy the host experiment config_exp.h
 $HM_WD=$ENV{HM_WD} ; 
 $config_input=$HM_WD."/sms/config_exp.h";
 $config_output="sms/config_exp.h";
 
 open CI, "< $config_input" or die "cannot open $config_input \n";
 open CO, "> $config_output" or die "cannot open $config_output \n";

 print " Input $config_input \n";
 print " Output $config_output \n\n";

 #
 # Read the input file and change requested variables
 #

 #
 # Merge host specific settings to the chosen configuration
 #
 for $role ( sort keys %{ $host_defs{$host} } ) {
     unless ( exists  $test_defs{$config}{$role} ) {
        $test_defs{$config}{$role}=$host_defs{$host}{$role} ;
     } ;
 } ;

 while ( <CI> ) {
   chomp ;
   for $role ( sort keys %{ $test_defs{$config} } ) {
      if ( $_ =~ /$role=/ ) {
         @tmp = split(' #',$_) ;
         @subcheck = split('=',$tmp[0]);
         if ( $role eq $subcheck[0] ) {
            print CO "#OLD: $_\n";
            print " Change $tmp[0] to $role=$test_defs{$config}{$role} \n";
            $tmp[0]="$role=$test_defs{$config}{$role}";
            $_=$tmp[0];
         } ;
      } ;
   };
   print CO "$_\n";
 };
 close CI ;
 close CO ;

 #
 # Update hm_CMODS in the target experiment
 #

 open EO, ">> Env_system" or die "cannot open Env_system";
 print EO "hm_CMODS=$HM_WD\n";
 close EO ;

 #
 # Print the suggested start command
 # First we unset several environment variables to make sure they are not inherited in the 
 # child experiment
 #

 $starter =          "unset EXP; unset HM_CLA ; unset SMSMETER ; unset HM_LIB1 ; ";
 $starter = $starter."unset HM_LIB0 ; unset CDP ; unset Env_system ; " ;
 $starter = $starter."$hm_rev/config-sh/Harmonie start ";
 $starter = $starter."DTG=$test_defs{$config}{'DTG'} DTGEND=$test_defs{$config}{'DTGEND'} ";
 $starter = $starter."PLAYFILE=harmonie AUTOEXIT=1";

 print"\nStarting new experiment with:\n  $starter\n";
 system($starter);
