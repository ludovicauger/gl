#!/usr/bin/perl -w

#
# Definitions for HARMONIE standard test configurations
#
# Argument : CONFIGURATION_NAME
# 
# Each configuration defines the departure from the default sms/config_exp.h
# A new experiment will be created and launched 
#

# Scan the arguments
$config  = "not defined";
$get_val = "undefined";

$n = 0 ;
while ( <@ARGV> ) {

   if ( /-c/) { $config  = $ARGV[($n + 1)] ;} ;
   if ( /-g/) { $get_val = $ARGV[($n + 1)] ;} ;

   $n++ ;

} ;


#
# Define standard test date and forecast length
# Verification dates and settings are defined further down
#

$dtg       = 2008093018;
$dtgend    = 2008100100;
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
   'BUILD_ROOTPACK' => 'no',
   'MAKEGRIB'   => 'yes',
   'POSTP'      => 'yes',
   'PPTYPE'     => "\'pp md zz\'",
 },
 
 'ecgate' => {
   'LL'         => $ll,
   'BINDIR'     => '$HM_COMDAT/'.$ENV{EXP}.'/bin',
   'BUILD'      => 'no',
   'BUILD_ROOTPACK' => 'no',
   'MAKEGRIB'   => 'yes',
   'POSTP'      => 'yes',
   'PPTYPE'     => "\'pp md zz\'",
   'BDDIR'      => '$HM_DATA/../'.$ENV{EXP}.'/ECMWF/',
   'OBDIR'      => '$HM_DATA/../'.$ENV{EXP}.'/observations/',
 },

 'gimle' => {
   'BUILD'      => 'no',
   'BUILD_ROOTPACK' => 'no',
   'BINDIR'     => '$HM_DATA/../'.$ENV{EXP}.'/bin',
   'BDDIR'      => '/nobackup/smhid6/sm_uandr/data/ECMWF/@YYYY@/@MM@/@DD@/@HH@',
   'OBDIR'      => '/nobackup/smhid6/sm_uandr/data/obs',
   'MAKEGRIB'   => 'yes',
   'POSTP'      => 'yes',
   'PPTYPE'     => "\'pp md zz\'",
   'ARCHIVE_MARS' => 'no',
 },

 'nrlx019.dyn.smhi.se' => {
   'BUILD'      => 'no',
   'BUILD_ROOTPACK' => 'no',
   'BINDIR'     => '$HM_DATA/../'.$ENV{EXP}.'/bin',
   'BDDIR'      => '/local_disk/local/data/ECMWF/',
   'OBDIR'      => '/local_disk/local/data/obs/',
   'MAKEGRIB'   => 'yes',
   'POSTP'      => 'yes',
   'PPTYPE'     => "\'pp md zz\'",
   'DOMAIN'     => 'TEST_2.5',
 },

);

unless ( exists $host_defs{$host} ) { $host="default"; } ;
unless ( exists $host_defs{$host}{'DTG'} ) { $host_defs{$host}{'DTG'} = $dtg ; } ;
unless ( exists $host_defs{$host}{'DTGEND'} ) { $host_defs{$host}{'DTGEND'} = $dtgend ; } ;


#
# Define different test cases
# Simpler deviations are defined after the main definition
#


%test_defs = (

    # Standard 3DVAR
    'ALADIN_3DVAR' => {
      'description' => 'Standard Harmonie settings',
      'CLIMDIR'     => '$HM_DATA/../'.$ENV{EXP}.'/climate/default',
      'INT_BDFILE'  => '$HM_DATA/../'.$ENV{EXP}.'/boundaries/default/@YYYY@/@MM@/@DD@/@HH@/ELSCFHARMALBC@NNN@',
    },

    # 4DVAR
    'ALADIN_4DVAR' => {
      'description' => 'Harmonie 4DVAR',
      'CLIMDIR'     => '$HM_DATA/../'.$ENV{EXP}.'/climate/default',
      'INT_BDFILE'  => '$HM_DATA/../'.$ENV{EXP}.'/boundaries/default/@YYYY@/@MM@/@DD@/@HH@/ELSCFHARMALBC@NNN@',
      'ANAATMO'     => '4DVAR',
      'DFI'         => 'none',
    },

    # ALADIN with CANARI
    'ALADIN_CANARI' => {
      'description' => 'Standard Harmonie settings with CANARI butwithout 3DVAR',
      'ANAATMO'     => 'none',
      'CLIMDIR'     => '$HM_DATA/../'.$ENV{EXP}.'/climate/default',
      'INT_BDFILE'  => '$HM_DATA/../'.$ENV{EXP}.'/boundaries/default/@YYYY@/@MM@/@DD@/@HH@/ELSCFHARMALBC@NNN@',
      'DFI'         => 'fdfi',
    },

    'ALADIN_OI_MAIN' => {
      'description' => 'Standard Harmonie settings with CANARI_OI_MAIN',
      'ANASURF'     => 'CANARI_OI_MAIN',
      'SURFACE'     => 'surfex',
      'BD_METHOD'   => 'gl_only',
      'CLIMDIR'     => '$HM_DATA/../'.$ENV{EXP}.'/climate/default',
      'INT_BDFILE'  => '$HM_DATA/../'.$ENV{EXP}.'/boundaries/default/@YYYY@/@MM@/@DD@/@HH@/ELSCFHARMALBC@NNN@',
      'DFI'         => 'idfi',
    },

    # ALADIN
    'ALADIN' => {
      'description' => 'Standard Harmonie settings without DA',
      'ANAATMO'     => 'none',
      'ANASURF'     => 'none',
      'CLIMDIR'     => '$HM_DATA/../'.$ENV{EXP}.'/climate/default',
      'INT_BDFILE'  => '$HM_DATA/../'.$ENV{EXP}.'/boundaries/default/@YYYY@/@MM@/@DD@/@HH@/ELSCFHARMALBC@NNN@',
      'DFI'         => 'fdfi',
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
      'INT_BDFILE'  => '$HM_DATA/../'.$ENV{EXP}.'/boundaries/default/@YYYY@/@MM@/@DD@/@HH@/ELSCFHARMALBC@NNN@',
      'DFI'         => 'fdfi',
    },

    # ALADIN_NH from ALADIN
    'ALADIN_NH_BD_ALD' => {
      'description' => 'Standard Harmonie settings without 3DVAR\n Boundaries from ALADIN',
      'ANAATMO'     => 'none',
      'ANASURF'     => 'none',
      'DYNAMICS'    => 'nh',
      'CLIMDIR'     => '$HM_DATA/../'.$ENV{EXP}.'/climate/arome_domain',
      'DFI'         => 'fdfi',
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
      'INT_BDFILE'  => '$HM_DATA/../'.$ENV{EXP}.'/boundaries/default/@YYYY@/@MM@/@DD@/@HH@/ELSCFHARMALBC@NNN@',
      'DFI'         => 'fdfi',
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
      'DFI'         => 'none',
      'BDSTRATEGY'  => 'available', 
      'BDSTRATEGY'  => 'available',
    },

    # AROME no 3DVAR
    'AROME' => {
      'DFI'      => 'none',
      'ANAATMO'  => 'none',
      'ANASURF'  => 'none',
      'PHYSICS'  => 'arome',
      'SURFACE'  => 'surfex',
      'DYNAMICS' => 'nh',
      'BD_METHOD' => 'gl_only',
      'DOMAIN'   => 'SWEDEN_SOUTH',
      'CLIMDIR'  => '$HM_DATA/../'.$ENV{EXP}.'/climate/arome_domain',
      'INT_BDFILE' => '$HM_DATA/../'.$ENV{EXP}.'/boundaries/AROME/@YYYY@/@MM@/@DD@/@HH@/ELSCFHARMALBC@NNN@',
      'INT_SINI_FILE' => '$HM_DATA/../'.$ENV{EXP}.'/boundaries/AROME/@YYYY@/@MM@/@DD@/@HH@/SURFXINI.lfi',
    },

    # AROME_TEST no 3DVAR
    'AROME_TEST' => {
      'DFI'      => 'none',
      'ANAATMO'  => 'none',
      'ANASURF'  => 'none',
      'PHYSICS'  => 'arome',
      'SURFACE'  => 'surfex',
      'BD_METHOD' => 'gl_only',
      'DYNAMICS' => 'nh',
      'DOMAIN'   => 'TEST_2.5',
      'CLIMDIR'  => '$HM_DATA/../'.$ENV{EXP}.'/climate/TEST_2.5',
      'BDCLIM'   => '$HM_DATA/../'.$ENV{EXP}.'/climate/default',
    },

    # AROME no 3DVAR with RCR boundaries
    'AROME_RCR' => {
      'DFI'      => 'none',
      'ANAATMO'  => 'none',
      'ANASURF'  => 'none',
      'PHYSICS'  => 'arome',
      'SURFACE'  => 'surfex',
      'BD_METHOD' => 'gl_only',
      'DYNAMICS' => 'nh',
      'DOMAIN'   => 'SWEDEN_SOUTH',
      'CLIMDIR'  => '$HM_DATA/../'.$ENV{EXP}.'/climate/arome_domain',
      'BDLIB'    => 'RCRa',
      'BDDIR'    => '$HM_DATA/../'.$ENV{EXP}.'/RCRa/',
    },

    # ALARO  with 3DVAR
    'ALARO_3DVAR' => {
      'PHYSICS'     => 'alaro',
      'CLIMDIR'     => '$HM_DATA/../'.$ENV{EXP}.'/climate/default',
      'INT_BDFILE'  => '$HM_DATA/../'.$ENV{EXP}.'/boundaries/default/@YYYY@/@MM@/@DD@/@HH@/ELSCFHARMALBC@NNN@',
    },

) ;

#
# Configuration deviations
#
# ALADIN_RCR_POLAR_3DVAR
 &copy_conf('ALADIN_3DVAR','ALADIN_RCR_POLAR_3DVAR');
 $test_defs{'ALADIN_RCR_POLAR_3DVAR'}{'DOMAIN'}     = 'RCR_POLAR' ;
 $test_defs{'ALADIN_RCR_POLAR_3DVAR'}{'CLIMDIR'}    = '$HM_DATA/../'.$ENV{EXP}.'/climate/RCR_POLAR',
 $test_defs{'ALADIN_RCR_POLAR_3DVAR'}{'INT_BDFILE'} = '$HM_DATA/../'.$ENV{EXP}.'/boundaries/RCR_POLAR/@YYYY@/@MM@/@DD@/@HH@/ELSCFHARMALBC@NNN@',

# ALADIN
 &copy_conf('ALADIN','ALADIN_SURFEX');
 $test_defs{'ALADIN_SURFEX'}{'SURFACE'}    = 'surfex' ;
 $test_defs{'ALADIN_SURFEX'}{'DFI'}        = 'none' ;
 $test_defs{'ALADIN_SURFEX'}{'BD_METHOD'}  = 'gl_only' ;
 $test_defs{'ALADIN_SURFEX'}{'CLIMDIR'}    = '$HM_DATA/../'.$ENV{EXP}.'/climate/default',
 $test_defs{'ALADIN_SURFEX'}{'INT_BDFILE'} = '$HM_DATA/../'.$ENV{EXP}.'/boundaries/default/@YYYY@/@MM@/@DD@/@HH@/ELSCFHARMALBC@NNN@',

 &copy_conf('ALADIN','ALADIN_NH');
 $test_defs{'ALADIN_NH'}{'DYNAMICS'}   = 'nh' ;
 $test_defs{'ALADIN_NH'}{'INT_BDFILE'} = '$HM_DATA/../'.$ENV{EXP}.'/boundaries/default_nh/@YYYY@/@MM@/@DD@/@HH@/ELSCFHARMALBC@NNN@' ;

 &copy_conf('ALADIN','ALADIN_PPONLY');
 $test_defs{'ALADIN_PPONLY'}{'PLAYFILE'} = 'pponly' ;
 $test_defs{'ALADIN_PPONLY'}{'ARCHIVE'}  = '$HM_DATA/../'.$ENV{REVISION}.'_'.$ENV{BRANCH}.'_ALADIN/archive/$YY/$MM/$DD/$HH' ;
 $test_defs{'ALADIN_PPONLY'}{'OBSEXTR'}  = 'bufr' ;
 $test_defs{'ALADIN_PPONLY'}{'VERIFY'}   = 'yes' ;

# AROME
 &copy_conf('AROME','AROME_EDMFM');
 $test_defs{'AROME_EDMFM'}{'MASS_FLUX_SCHEME'} = 'edmfm' ;

 &copy_conf('AROME','AROME_OI_MAIN');
 $test_defs{'AROME_OI_MAIN'}{'ANASURF'} = 'CANARI_OI_MAIN' ;

# HIRALD
 &copy_conf('ALADIN','HIRALD');
 $test_defs{'HIRALD'}{'PHYSICS'} = 'hirald' ;

 &copy_conf('HIRALD','HIRALD_SURFEX');
 $test_defs{'HIRALD_SURFEX'}{'SURFACE'}   = 'surfex' ;
 $test_defs{'HIRALD_SURFEX'}{'BD_METHOD'} = 'gl_only' ;

 &copy_conf('HIRALD','HIRALD_NH');
 $test_defs{'HIRALD_NH'}{'DYNAMICS'}   = 'nh' ;
 $test_defs{'HIRALD_NH'}{'INT_BDFILE'} = '$HM_DATA/../'.$ENV{EXP}.'/boundaries/default_nh/@YYYY@/@MM@/@DD@/@HH@/ELSCFHARMALBC@NNN@' ;

# ALARO
 &copy_conf('ALARO_3DVAR','ALARO');
 $test_defs{'ALARO'}{'ANAATMO'}   = 'none' ;
 $test_defs{'ALARO'}{'ANASURF'}   = 'none' ;
 $test_defs{'ALARO'}{'DFI'}       = 'fdfi' ;

 &copy_conf('ALARO','ALARO_NH');
 $test_defs{'ALARO_NH'}{'DYNAMICS'}   = 'nh' ;
 $test_defs{'ALARO_NH'}{'INT_BDFILE'} = '$HM_DATA/../'.$ENV{EXP}.'/boundaries/default_nh/@YYYY@/@MM@/@DD@/@HH@/ELSCFHARMALBC@NNN@' ;

 &copy_conf('ALARO','ALARO_SURFEX');
 $test_defs{'ALARO_SURFEX'}{'SURFACE'}    = 'surfex' ;
 $test_defs{'ALARO_SURFEX'}{'BD_METHOD'}  = 'gl_only' ;

#
# Add additional verification configurations
# These are copies of the above defined ones 
#

    $dtg_verif = 2007010100 ;
 $dtgend_verif = 2007011518 ;

 &copy_conf('ALADIN_RCR_POLAR_3DVAR','ALADIN_VERIF');

 $test_defs{'ALADIN_VERIF'}{'ECMWF_SST'} = 'yes' ;
 $test_defs{'ALADIN_VERIF'}{'VERIFY'}    = 'yes' ;
 $test_defs{'ALADIN_VERIF'}{'OBSEXTR'}   = 'bufr' ;
 $test_defs{'ALADIN_VERIF'}{'DTGD'}      = $dtg_verif;
 $test_defs{'ALADIN_VERIF'}{'DTGEND'}    = $dtgend_verif;
 $test_defs{'ALADIN_VERIF'}{'LL'}        = 48;
 $test_defs{'ALADIN_VERIF'}{'MAKEGRIB'}  = 'no';
 $test_defs{'ALADIN_VERIF'}{'POSTP'}     = 'no';

 &copy_conf('ALARO','ALARO_VERIF');

 $test_defs{'ALARO_VERIF'}{'VERIFY'}  = 'yes' ;
 $test_defs{'ALARO_VERIF'}{'OBSEXTR'} = 'bufr' ;
 $test_defs{'ALARO_VERIF'}{'DTGD'}    = $dtg_verif;
 $test_defs{'ALARO_VERIF'}{'DTGEND'}  = $dtgend_verif;
 $test_defs{'ALARO_VERIF'}{'LL'}      = 30;
 $test_defs{'ALARO_VERIF'}{'MAKEGRIB'}  = 'no';
 $test_defs{'ALARO_VERIF'}{'POSTP'}     = 'no';

 &copy_conf('AROME','AROME_VERIF');

 $test_defs{'AROME_VERIF'}{'VERIFY'}  = 'yes' ;
 $test_defs{'AROME_VERIF'}{'OBSEXTR'} = 'bufr' ;
 $test_defs{'AROME_VERIF'}{'DTGD'}    = $dtg_verif;
 $test_defs{'AROME_VERIF'}{'DTGEND'}  = $dtgend_verif;
 $test_defs{'AROME_VERIF'}{'LL'}      = 30;
 $test_defs{'ALARO_VERIF'}{'MAKEGRIB'}  = 'no';
 $test_defs{'ALARO_VERIF'}{'POSTP'}     = 'no';

#
# List available configurations if the requested is not recognized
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
 # Merge host specific settings to the chosen configuration
 #

 for $role ( sort keys %{ $host_defs{$host} } ) {
     unless ( exists  $test_defs{$config}{$role} ) {
        $test_defs{$config}{$role}=$host_defs{$host}{$role} ;
     } ;
 } ;

 unless ( exists  $test_defs{$config}{'PLAYFILE'} ) { $test_defs{$config}{'PLAYFILE'}='harmonie' ; } ;


#
# Return the requested value
#

unless ( $get_val eq "undefined" ) {
   unless ( exists  $test_defs{$config}{$get_val} ) { die "Value $get_val not defined for $config \n"; } ;
   print "$test_defs{$config}{$get_val}";
   exit 0 ;
} ;

#
# Get current revision
#

 print " Host  $host\n";
 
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
 $starter = $starter."PLAYFILE=$test_defs{$config}{'PLAYFILE'} AUTOEXIT=1";

 print"\nStarting new experiment with:\n  $starter\n";
 system($starter);

#####################################################
sub copy_conf{

    $in_conf = shift @_ ;
   $out_conf = shift @_ ;

      for $role ( sort keys %{ $test_defs{$in_conf} } ) {
          $test_defs{$out_conf}{$role}=$test_defs{$in_conf}{$role};
      } ;

 } ;
