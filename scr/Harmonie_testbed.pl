#!/usr/bin/perl -w

#
# Definitions for HARMONIE standard test configurations
#
# Arguments : [ -c CONFIGURATION_NAME ] [ -g GET_VALUE ] [ -s ] [ -v ]
# 
# Each configuration defines the departure from the default sms/config_exp.h
# A new experiment will be created and launched 
#

# Scan the arguments
$config  = "not defined";
$get_val = "undefined";
$start   = 0 ;
$verbose = 0 ;

$n = 0 ;
while ( <@ARGV> ) {

   if ( /-c/) { $config  = $ARGV[($n + 1)] ;} ;
   if ( /-g/) { $get_val = $ARGV[($n + 1)] ;} ;
   if ( /-s/) { $start   = 1 ;              } ;
   if ( /-v/) { $verbose = 1 ;              } ;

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
# Login nodes on njord are f02n07l & f05n07l
if ( ($host eq "f02n07l") || ($host eq "f05n07l") ) { $host="njord"; }
# Force ecgaNN hostname to ecgate
if ( $host =~ /ecga/ ) { $host="ecgate"; }

# Set experiment name 
$EXP = $ENV{EXP} or $EXP = 'EXP';

#
# Define host specific settings
# These will be added to any chosen configuration
#

$AROME_DOMAIN = 'DENMARK';
$AROME_VLEV  = '65';
$ALADIN_DOMAIN = 'SCANDINAVIA_5.5';
$ALADIN_VLEV  = 'HIRLAM_60';
$ALARO_DOMAIN = 'SCANDINAVIA_5.5';
$ALARO_VLEV  = 'HIRLAM_60';
$NESTED_HIGHRES_DOMAIN  = 'TEST_2.5';

%host_defs = (

 'default' => {
   'LL'         => $ll,
   'BINDIR'     => '$HM_DATA/../'.$EXP.'/bin',
   'BUILD'      => 'no',
   'BUILD_ROOTPACK' => 'no',
   'MAKEGRIB'   => 'yes',
   'POSTP'      => 'yes',
   'PPTYPE'     => "\'pp md zz\'",
 },
 
 'ecgate' => {
   'LL'         => $ll,
   'BINDIR'     => '$HM_COMDAT/'.$EXP.'/bin',
   'BUILD'      => 'no',
   'BUILD_ROOTPACK' => 'no',
   'MAKEGRIB'   => 'yes',
   'POSTP'      => 'yes',
   'PPTYPE'     => "\'pp md zz\'",
   'BDDIR'      => '$HM_DATA/../'.$EXP.'/$BDLIB/',
   'OBDIR'      => '$HM_DATA/../'.$EXP.'/observations/',
   'AROME_DOMAIN' => 'DENMARK',
   'AROME_VLEV' => '65',
   'ALADIN_DOMAIN' => 'SCANDINAVIA_5.5',
   'ALADIN_VLEV' => 'HIRLAM_60',
   'ALARO_DOMAIN' => 'SCANDINAVIA_5.5',
   'ALARO_VLEV' => 'HIRLAM_60',
   'DOMAIN' => 'DENMARK',
   'VLEV' => '65',
   'LARGE_EC_BD' => 'yes',
 },

 'gimle' => {
   'BUILD'      => 'no',
   'BUILD_ROOTPACK' => 'no',
   'BINDIR'     => '$HM_DATA/../'.$EXP.'/bin',
   'BDDIR'      => '/nobackup/smhid6/sm_uandr/data/$BDLIB/@YYYY@/@MM@/@DD@/@HH@',
   'OBDIR'      => '/nobackup/smhid6/sm_uandr/data/obs',
   'MAKEGRIB'   => 'yes',
   'POSTP'      => 'yes',
   'PPTYPE'     => "\'pp md zz\'",
   'ARCHIVE_MARS' => 'no',
   'AROME_DOMAIN' => 'SWEDEN_2.5',
   'AROME_VLEV' => 'HIRLAM_60',
   'ALADIN_DOMAIN' => 'SCANDINAVIA_5.5',
   'ALADIN_VLEV' => 'HIRLAM_60',
   'ALARO_DOMAIN' => 'SCANDINAVIA_5.5',
   'ALARO_VLEV' => 'HIRLAM_60',
 },

 'njord' => {
   'BUILD'          => 'no',
   'BUILD_ROOTPACK' => 'no',
   'OBSMONITOR'     => 'no',
   'BINDIR'         => '$HM_DATA/../'.$EXP.'/bin',
   'BDDIR'          => '/home/ntnu/forecast/TESTDATA/HARMONIE/TESTBED_DATA/$BDLIB/@YYYY@/@MM@/@DD@/@HH@',
   'OBDIR'          => '/home/ntnu/forecast/TESTDATA/HARMONIE/TESTBED_DATA/obs',
   'MAKEGRIB'       => 'yes',
   'POSTP'          => 'yes',
   'PPTYPE'         => "\'pp md zz\'",
   'ARCHIVE_MARS'   => 'no',
   'DOMAIN'         => "TEST_11",
   'ALADIN_DOMAIN'  => "TEST_11",
   'AROME_DOMAIN'   => "TEST_8",
   'VLEV'           => "$ALARO_VLEV",
   'NESTED_HIGHRES_DOMAIN'  => "TEST_2.5",
   'ILRES'          => "1,1",
 },

 'nrlx019.dyn.smhi.se' => {
   'BUILD'      => 'no',
   'BUILD_ROOTPACK' => 'no',
   'BINDIR'     => '$HM_DATA/../'.$EXP.'/bin',
   'BDDIR'      => '/local_disk/local/data/$BDLIB/',
   'OBDIR'      => '/local_disk/local/data/obs/',
   'MAKEGRIB'   => 'yes',
   'POSTP'      => 'yes',
   'PPTYPE'     => "\'pp md zz\'",
   'DOMAIN'     => 'TEST_11',
   'VLEV'       => "$ALARO_VLEV",
 },

);

unless ( exists $host_defs{$host} ) { $host="default"; } ;
unless ( exists $host_defs{$host}{'DTG'} ) { $host_defs{$host}{'DTG'} = $dtg ; } ;
unless ( exists $host_defs{$host}{'DTGEND'} ) { $host_defs{$host}{'DTGEND'} = $dtgend ; } ;
unless ( exists $host_defs{$host}{'ALADIN_DOMAIN'} ) { $host_defs{$host}{'ALADIN_DOMAIN'} = $ALADIN_DOMAIN ; } ;
unless ( exists $host_defs{$host}{'ALARO_DOMAIN'} ) { $host_defs{$host}{'ALARO_DOMAIN'} = $ALARO_DOMAIN ; } ;
unless ( exists $host_defs{$host}{'AROME_DOMAIN'} ) { $host_defs{$host}{'AROME_DOMAIN'} = $AROME_DOMAIN ; } ;
unless ( exists $host_defs{$host}{'ALADIN_VLEV'} ) { $host_defs{$host}{'ALADIN_VLEV'} = $ALADIN_VLEV ; } ;
unless ( exists $host_defs{$host}{'ALARO_VLEV'} ) { $host_defs{$host}{'ALARO_VLEV'} = $ALARO_VLEV ; } ;
unless ( exists $host_defs{$host}{'AROME_VLEV'} ) { $host_defs{$host}{'AROME_VLEV'} = $AROME_VLEV ; } ;
unless ( exists $host_defs{$host}{'NESTED_HIGHRES_DOMAIN'} ) { $host_defs{$host}{'NESTED_HIGHRES_DOMAIN'} = $NESTED_HIGHRES_DOMAIN ; } ;

#
# Define different test cases
# Simpler deviations are defined after the main definition
#

$CLIMDIR       = '$HM_DATA/../'.$EXP.'/climate/$DOMAIN';
$INT_BDFILE    = '$HM_DATA/../'.$EXP.'/boundaries/$DOMAIN/@YYYY@/@MM@/@DD@/@HH@/ELSCFHARMALBC@NNN@';
$INT_SINI_FILE = '$HM_DATA/../'.$EXP.'/boundaries/$DOMAIN/@YYYY@/@MM@/@DD@/@HH@/SURFXINI.lfi';

%test_defs = (

    # Standard 3DVAR
    'ALADIN_3DVAR' => {
      'description' => 'Standard Harmonie settings',
      'CLIMDIR'     => "$CLIMDIR",
      'INT_BDFILE'  => "$INT_BDFILE",
      'ANAATMO'     => '3DVAR',
      'ANASURF'     => 'CANARI',
      'DFI'         => 'idfi',
      'ANASURF'     => 'CANARI',
      'PHYSICS'     => 'aladin',
      'SURFACE'     => 'old_surface',
      'DYNAMICS'    => 'h',
      'DOMAIN'      => $host_defs{$host}{'ALADIN_DOMAIN'},
      'VLEV'        => $host_defs{$host}{'ALADIN_VLEV'},
    },


    # 4DVAR
    'ALADIN_4DVAR' => {
      'description' => 'Harmonie 4DVAR',
      'CLIMDIR'     => "$CLIMDIR",
      'INT_BDFILE'  => "$INT_BDFILE",
      'ANAATMO'     => '4DVAR',
      'ANASURF'     => 'CANARI',
      'PHYSICS'     => 'aladin',
      'SURFACE'     => 'old_surface',
      'DYNAMICS'    => 'h',
      'DOMAIN'      => 'SCANDINAVIA',
      'VLEV'        => $host_defs{$host}{'ALADIN_VLEV'},
      'DFI'         => 'idfi',
      'ANASURF_MODE'=> 'after',
    },

    # ALADIN with CANARI only
    'ALADIN_CANARI' => {
      'description' => 'Standard Harmonie settings with CANARI but without 3DVAR',
      'ANAATMO'     => 'none',
      'ANASURF'     => 'CANARI',
      'CLIMDIR'     => "$CLIMDIR",
      'PHYSICS'     => 'aladin',
      'SURFACE'     => 'old_surface',
      'DYNAMICS'    => 'h',
      'INT_BDFILE'  => "$INT_BDFILE",
      'DOMAIN'      => $host_defs{$host}{'ALADIN_DOMAIN'},
      'VLEV'        => $host_defs{$host}{'ALADIN_VLEV'},
      'DFI'         => 'fdfi',
    },

    'ALADIN_OI_MAIN' => {
      'description' => 'Standard Harmonie settings with CANARI_OI_MAIN',
      'ANASURF'     => 'CANARI_OI_MAIN',
      'SURFACE'     => 'surfex',
      'ANAATMO'     => '3DVAR',
      'PHYSICS'     => 'aladin',
      'SURFACE'     => 'old_surface',
      'DYNAMICS'    => 'h',
      'BD_METHOD'   => 'gl_only',
      'CLIMDIR'     => "$CLIMDIR",
      'DFI'         => 'fdfi',
      'DOMAIN'   => $host_defs{$host}{'ALADIN_DOMAIN'},
      'VLEV'   => $host_defs{$host}{'ALADIN_VLEV'},
      'INT_BDFILE'  => "$INT_BDFILE",
    },

    # ALADIN
    'ALADIN' => {
      'description' => 'Standard Harmonie ALADIN settings with surface DA',
      'ANAATMO'     => 'blending',
      'ANASURF'     => 'CANARI',
      'PHYSICS'     => 'aladin',
      'SURFACE'     => 'old_surface',
      'DYNAMICS'    => 'h',
      'CLIMDIR'     => "$CLIMDIR",
      'INT_BDFILE'  => "$INT_BDFILE",
      'DFI'         => 'fdfi',
      'DTGEND'      => $host_defs{$host}{'DTG'},
      'DOMAIN'      => $host_defs{$host}{'ALADIN_DOMAIN'},
      'VLEV'        => $host_defs{$host}{'ALADIN_VLEV'},
    },

    # AROME with 3D-VAR
    'AROME_3DVAR' => {
      'description' => 'Standard AROME settings with DA',
      'DFI'      => 'none',
      'ANAATMO'  => '3DVAR',
      'ANASURF'  => 'CANARI_OI_MAIN',
      'PHYSICS'  => 'arome',
      'SURFACE'  => 'surfex',
      'DYNAMICS' => 'nh',
      'HOST_MODEL' => 'ifs',
      'BDLIB' => 'ECMWF',
      'BD_METHOD' => 'gl_only',
      'DOMAIN'   => $host_defs{$host}{'AROME_DOMAIN'},
      'VLEV'   => $AROME_VLEV,
      'CLIMDIR'  => "$CLIMDIR" ,
      'INT_BDFILE' => "$INT_BDFILE" ,
      'INT_SINI_FILE' => "$INT_SINI_FILE",
    },

    # AROME no 3D-VAR but default blending of upper air from boundaries
    'AROME' => {
      'description' => 'Standard AROME settings without upper air DA',
      'DFI'      => 'none',
      'ANAATMO'  => 'blending',
      'ANASURF'  => 'CANARI_OI_MAIN',
      'PHYSICS'  => 'arome',
      'SURFACE'  => 'surfex',
      'DYNAMICS' => 'nh',
      'HOST_MODEL' => 'ifs',
      'BDLIB' => 'ECMWF',
      'BD_METHOD' => 'gl_only',
      'DOMAIN'   => $host_defs{$host}{'AROME_DOMAIN'},
      'VLEV'   => $AROME_VLEV,
      'CLIMDIR'  => "$CLIMDIR" ,
      'INT_BDFILE' => "$INT_BDFILE" ,
      'INT_SINI_FILE' => "$INT_SINI_FILE",
      'DTGEND'     => $host_defs{$host}{'DTG'},
    },

    # Default ALARO with blending
    'ALARO' => { 
      'description' => 'Standard ALARO settings without upper air DA',
      'ANAATMO'     => 'blending',
      'ANASURF'     => 'CANARI_OI_MAIN',
      'PHYSICS'     => 'alaro',
      'SURFACE'     => 'surfex',
      'DYNAMICS'    => 'h',
      'CLIMDIR'     => "$CLIMDIR",
      'INT_BDFILE'  => "$INT_BDFILE",
      'DOMAIN'      => $host_defs{$host}{'ALARO_DOMAIN'},
      'VLEV'        => "$ALARO_VLEV",
      'DFI'         => 'fdfi',
      'DTGEND'      => $host_defs{$host}{'DTG'},
    },

    # ALARO with 3DVAR
    'ALARO_3DVAR' => {
      'PHYSICS'     => 'alaro',
      'ANAATMO'     => '3DVAR',
      'ANASURF'     => 'CANARI_OI_MAIN',
      'SURFACE'     => 'surfex',
      'DYNAMICS'    => 'h',
      'CLIMDIR'     => "$CLIMDIR" ,
      'DOMAIN'      => $host_defs{$host}{'ALARO_DOMAIN'},
      'VLEV'        => "$ALARO_VLEV",
      'DFI'         => 'idfi',
      'INT_BDFILE'  => "$INT_BDFILE" ,
    },

) ;

#
# Configuration deviations

 &copy_conf('ALARO','ALARO_MF_60');
 $test_defs{'ALARO_MF_60'}{'VLEV'}     = 'MF_60' ;

 &copy_conf('AROME','AROME_MF_60');
 $test_defs{'AROME_MF_60'}{'VLEV'}     = 'MF_60' ;

 &copy_conf('AROME','AROME_HIRLAM_60');
 $test_defs{'AROME_HIRLAM_60'}{'VLEV'}     = 'HIRLAM_60' ;
#
# ALADIN_RCR_POLAR_3DVAR
 &copy_conf('ALADIN_3DVAR','ALADIN_RCR_POLAR_3DVAR');
 $test_defs{'ALADIN_RCR_POLAR_3DVAR'}{'DOMAIN'}     = 'RCR_POLAR' ;
 $test_defs{'ALADIN_RCR_POLAR_3DVAR'}{'CLIMDIR'}    = "$CLIMDIR" ;
 $test_defs{'ALADIN_RCR_POLAR_3DVAR'}{'INT_BDFILE'} = "$INT_BDFILE";

# ALADIN
 &copy_conf('ALADIN','ALADIN_NONE');
 $test_defs{'ALADIN_NONE'}{'ANAATMO'} = 'none' ;
 $test_defs{'ALADIN_NONE'}{'ANASURF'} = 'none' ;

 &copy_conf('ALADIN','ALADIN_SURFEX');
 $test_defs{'ALADIN_SURFEX'}{'SURFACE'}    = 'surfex' ;
 $test_defs{'ALADIN_SURFEX'}{'DFI'}        = 'none' ;
 $test_defs{'ALADIN_SURFEX'}{'BD_METHOD'}  = 'gl_only' ;
 $test_defs{'ALADIN_SURFEX'}{'CLIMDIR'}    = "$CLIMDIR";
 $test_defs{'ALADIN_SURFEX'}{'INT_BDFILE'} = "$INT_BDFILE";

 &copy_conf('ALADIN','ALADIN_NH');
 $test_defs{'ALADIN_NH'}{'DYNAMICS'}   = 'nh' ;
 $test_defs{'ALADIN_NH'}{'INT_BDFILE'} = '$HM_DATA/../'.$EXP.'/boundaries/$DOMAIN/nh/@YYYY@/@MM@/@DD@/@HH@/ELSCFHARMALBC@NNN@' ;

 &copy_conf('ALADIN','ALADIN_PPONLY');
 $test_defs{'ALADIN_PPONLY'}{'PLAYFILE'} = 'pponly' ;
 $test_defs{'ALADIN_PPONLY'}{'ARCHIVE'}  = '$HM_DATA/../'.$EXP.'_ALADIN_3DVAR/archive/$YY/$MM/$DD/$HH' ;
 $test_defs{'ALADIN_PPONLY'}{'OBSEXTR'}  = 'bufr' ;
 $test_defs{'ALADIN_PPONLY'}{'VERIFY'}   = 'yes' ;

 &copy_conf('ALADIN','ALADIN_NH_SURFEX_1D');
 $test_defs{'ALADIN_NH_SURFEX_1D'}{'DYNAMICS'}   = 'nh' ;
 $test_defs{'ALADIN_NH_SURFEX_1D'}{'SURFACE'} = 'surfex';
 $test_defs{'ALADIN_NH_SURFEX_1D'}{'Env_submit'}{'nprocx'} =  &submission_host_defs($host,'ALADIN_NH_SURFEX_1D','nprocx');
 $test_defs{'ALADIN_NH_SURFEX_1D'}{'Env_submit'}{'nprocy'} =  &submission_host_defs($host,'ALADIN_NH_SURFEX_1D','nprocy');

 &copy_conf('ALADIN','ALADIN_NH_SURFEX_2D');
 $test_defs{'ALADIN_NH_SURFEX_2D'}{'DYNAMICS'}   = 'nh' ;
 $test_defs{'ALADIN_NH_SURFEX_2D'}{'SURFACE'} = 'surfex';
 $test_defs{'ALADIN_NH_SURFEX_2D'}{'Env_submit'}{'nprocx'} =  &submission_host_defs($host,'ALADIN_NH_SURFEX_2D','nprocx');
 $test_defs{'ALADIN_NH_SURFEX_2D'}{'Env_submit'}{'nprocy'} =  &submission_host_defs($host,'ALADIN_NH_SURFEX_2D','nprocy');

 &copy_conf('ALADIN','ALADIN_2D');
 $test_defs{'ALADIN_2D'}{'Env_submit'}{'nprocx'} =  &submission_host_defs($host,'ALADIN_2D','nprocx');
 $test_defs{'ALADIN_2D'}{'Env_submit'}{'nprocy'} =  &submission_host_defs($host,'ALADIN_2D','nprocy');


# AROME
 &copy_conf('AROME_3DVAR','AROME_BD_ALD');
 $test_defs{'AROME_BD_ALD'}{'BDLIB'}      = $EXP.'_ALADIN_3DVAR' ;
 $test_defs{'AROME_BD_ALD'}{'HOST_MODEL'} = 'ald' ;
 $test_defs{'AROME_BD_ALD'}{'BDINT'}      = '1' ;
 $test_defs{'AROME_BD_ALD'}{'BDSTRATEGY'} = 'available' ;
 $test_defs{'AROME_BD_ALD'}{'BDCLIM'}     = '$HM_DATA/../'.$EXP.'/climate/'.$host_defs{$host}{'ALADIN_DOMAIN'}.'/' ;
 $test_defs{'AROME_BD_ALD'}{'BDDIR'}      = '$HM_DATA/../'.$EXP.'_ALADIN_3DVAR/archive/@YYYY@/@MM@/@DD@/@HH@/';
 # Do not reuse already interpolated boundaries
 delete $test_defs{'AROME_BD_ALD'}{'INT_BDFILE'} ;
 delete $test_defs{'AROME_BD_ALD'}{'INI_SINI_FILE'} ;

 &copy_conf('AROME_BD_ALD','AROME_BD_AROME');
 $test_defs{'AROME_BD_AROME'}{'BDLIB'}      = $EXP.'_AROME_BD_ALD' ;
 $test_defs{'AROME_BD_AROME'}{'HOST_MODEL'} = 'aro' ; 
 $test_defs{'AROME_BD_AROME'}{'BDINT'}      = '1' ; 
 $test_defs{'AROME_BD_AROME'}{'BDSTRATEGY'} = 'available' ;
 $test_defs{'AROME_BD_AROME'}{'BDCLIM'}     = '$HM_DATA/../'.$EXP.'/climate/archive/'.$host_defs{$host}{'AROME_DOMAIN'}.'/' ;
 $test_defs{'AROME_BD_AROME'}{'BDDIR'}      = '$HM_DATA/../'.$EXP.'_AROME_BD_ALD/archive/@YYYY@/@MM@/@DD@/@HH@/';
 # Do not reuse already interpolated boundaries
 delete $test_defs{'AROME_BD_AROME'}{'INT_BDFILE'} ;
 delete $test_defs{'AROME_BD_AROME'}{'INI_SINI_FILE'} ;

 &copy_conf('AROME','AROME_1D');
 $test_defs{'AROME_1D'}{'Env_submit'}{'nprocx'} =  &submission_host_defs($host,'AROME_1D','nprocx');
 $test_defs{'AROME_1D'}{'Env_submit'}{'nprocy'} =  &submission_host_defs($host,'AROME_1D','nprocy');

 &copy_conf('AROME','AROME_2D');
 $test_defs{'AROME_2D'}{'Env_submit'}{'nprocx'} =  &submission_host_defs($host,'AROME_2D','nprocx');
 $test_defs{'AROME_2D'}{'Env_submit'}{'nprocy'} =  &submission_host_defs($host,'AROME_2D','nprocy');

 &copy_conf('AROME','AROME_EDMFM');
 $test_defs{'AROME_EDMFM'}{'MASS_FLUX_SCHEME'} = 'edmfm' ;

 &copy_conf('AROME','AROME_NONE_EDMFM');
 $test_defs{'AROME_NONE_EDMFM'}{'MASS_FLUX_SCHEME'} = 'edmfm' ;
 $test_defs{'AROME_NONE_EDMFM'}{'ANAATMO'} = 'none' ;
 $test_defs{'AROME_NONE_EDMFM'}{'ANASURF'} = 'none' ;

 &copy_conf('AROME','AROME_NONE');
 $test_defs{'AROME_NONE'}{'ANAATMO'} = 'none' ;
 $test_defs{'AROME_NONE'}{'ANASURF'} = 'none' ;

 # ALARO
 &copy_conf('ALARO','ALARO_BD_ALD');
 $test_defs{'ALARO_BD_ALD'}{'BDLIB'}      = $EXP.'_ALADIN_3DVAR' ;
 $test_defs{'ALARO_BD_ALD'}{'HOST_MODEL'} = 'ald' ;
 $test_defs{'ALARO_BD_ALD'}{'BDINT'}      = '1' ;
 $test_defs{'ALARO_BD_ALD'}{'DOMAIN'}     = 'TEST_11' ;
 $test_defs{'ALARO_BD_ALD'}{'BDSTRATEGY'} = 'available' ;
 $test_defs{'ALARO_BD_ALD'}{'BDCLIM'}     = '$HM_DATA/../'.$EXP.'/climate/archive/'.$host_defs{$host}{'ALADIN_DOMAIN'}.'/' ;
 $test_defs{'ALARO_BD_ALD'}{'BDDIR'}      = '$HM_DATA/../'.$EXP.'_ALADIN_3DVAR/archive/@YYYY@/@MM@/@DD@/@HH@/';
 # Do not reuse already interpolated boundaries
 delete $test_defs{'ALARO_BD_ALADIN'}{'INT_BDFILE'} ;
 delete $test_defs{'ALARO_BD_ALADIN'}{'INI_SINI_FILE'} ;

 &copy_conf('ALARO','ALARO_OI_MAIN');
 &copy_conf('ALARO','ALARO_OLD');
 $test_defs{'ALARO_OLD'}{'SURFACE'} = 'old_surface';
 $test_defs{'ALARO_OLD'}{'ANASURF'} = 'CANARI';

 &copy_conf('ALARO_3DVAR','ALARO_3DVAR_OLD');
 $test_defs{'ALARO_3DVAR_OLD'}{'SURFACE'} = 'old_surface';
 $test_defs{'ALARO_3DVAR_OLD'}{'ANASURF'} = 'CANARI';

 &copy_conf('ALARO','ALARO_NH_SURFEX_1D');
 $test_defs{'ALARO_NH_SURFEX_1D'}{'DYNAMICS'}   = 'nh' ;
 $test_defs{'ALARO_NH_SURFEX_1D'}{'SURFACE'} = 'surfex';
 $test_defs{'ALARO_NH_SURFEX_1D'}{'Env_submit'}{'nprocx'} =  &submission_host_defs($host,'ALARO_NH_SURFEX_1D','nprocx');
 $test_defs{'ALARO_NH_SURFEX_1D'}{'Env_submit'}{'nprocy'} =  &submission_host_defs($host,'ALARO_NH_SURFEX_1D','nprocy');

 &copy_conf('ALARO','ALARO_NH_SURFEX_2D');
 $test_defs{'ALARO_NH_SURFEX_2D'}{'DYNAMICS'}   = 'nh' ;
 $test_defs{'ALARO_NH_SURFEX_2D'}{'SURFACE'} = 'surfex';
 $test_defs{'ALARO_NH_SURFEX_2D'}{'Env_submit'}{'nprocx'} =  &submission_host_defs($host,'ALARO_NH_SURFEX_2D','nprocx');
 $test_defs{'ALARO_NH_SURFEX_2D'}{'Env_submit'}{'nprocy'} =  &submission_host_defs($host,'ALARO_NH_SURFEX_2D','nprocy');

 &copy_conf('ALARO','ALARO_2D');
 $test_defs{'ALARO_2D'}{'Env_submit'}{'nprocx'} =  &submission_host_defs($host,'ALARO_2D','nprocx');
 $test_defs{'ALARO_2D'}{'Env_submit'}{'nprocy'} =  &submission_host_defs($host,'ALARO_2D','nprocy');

 &copy_conf('ALARO','ALARO_NONE');
 $test_defs{'ALARO_NONE'}{'ANAATMO'} = 'none' ;
 $test_defs{'ALARO_NONE'}{'ANASURF'} = 'none' ;

 &copy_conf('ALARO','ALARO_NH');
 $test_defs{'ALARO_NH'}{'DYNAMICS'}   = 'nh' ;
 $test_defs{'ALARO_NH'}{'INT_BDFILE'} = '$HM_DATA/../'.$EXP.'/boundaries/$DOMAIN/nh/@YYYY@/@MM@/@DD@/@HH@/ELSCFHARMALBC@NNN@' ;

 &copy_conf('ALARO_NH','ALARO_NH_BD_HIRLAM');
 $test_defs{'ALARO_NH_BD_HIRLAM'}{'HOST_MODEL'} = 'hir';
 $test_defs{'ALARO_NH_BD_HIRLAM'}{'BDLIB'} = 'RCRa';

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

   print "\nCould not find configuration:$config \n";
   print "Available are:\n\n";

   for $key ( sort keys %test_defs ) {
          print "  $key\n";
          if ( exists $test_defs{$key}{'description'} ) {
            print "   $test_defs{$key}{'description'}\n";
            delete $test_defs{$key}{'description'} ;
          };
          if ( $verbose == 1 )  {
          for $role ( sort keys %{ $test_defs{$key} } ) {
            print "     $role=$test_defs{$key}{$role}\n";
          } ;
          print "\n";
          } ;
   } ;

   print "Rerun with -v to view the settings for each configuration\n\n";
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
# Return the requested value if -g is given
#

unless ( $get_val eq "undefined" ) {
   unless ( exists  $test_defs{$config}{$get_val} ) { die "Value $get_val not defined for $config \n"; } ;
   print "$test_defs{$config}{$get_val}\n";
   exit 0 ;
} ;

 #
 # Get current revision
 #

 open HM, "< config-sh/hm_rev" or die "cannot open config-sh/hm_rev \n";
 $hm_rev=<HM>;
 close HM;
 chomp $hm_rev;


 #
 # Copy the host experiment config_exp.h
 #

 if ( $start eq 1 ) {
    $HM_WD=$ENV{HM_WD} ; 
    $config_input=$HM_WD."/sms/config_exp.h";

 } else {
    $config_input=$hm_rev."/sms/config_exp.h";

    @TO_DELETE=('CLIMDIR','BDDIR','BINDIR','LL',
                'PPTYPE','POSTP','MAKEGRIB',
                'BUILD','BUILD_ROOTPACK','OBDIR',
                'INT_BDFILE','INT_SINI_FILE') ;
    for $key ( @TO_DELETE ) {
     if ( exists $test_defs{$config}{$key} ) {
        delete $test_defs{$config}{$key} ;
     } ;
   } ;

 } ;

 $config_output="sms/config_exp.h";
 
 open CI, "< $config_input" or die "cannot open $config_input \n";
 open CO, "> $config_output" or die "cannot open $config_output \n";

 print "\n";
 print " Input $config_input \n";
 print " Output $config_output \n\n";


 #
 # Read the input file and change requested variables
 #

 delete $test_defs{$config}{'description'} ;
 while ( <CI> ) {
   chomp ;
   for $role ( sort keys %{ $test_defs{$config} } ) {
      if ( $_ =~ /$role=/ ) {
         @tmp = split(' #',$_) ;
         @subcheck = split('=',$tmp[0]);
         $subcheck[0] =~ s/^\s+//;
         if ( $role eq $subcheck[0] ) {
            print CO "#OLD: $_\n";
            print " Change $tmp[0] to $role=$test_defs{$config}{$role} \n";
            $tmp[0]="$role=$test_defs{$config}{$role}";
            $_=$tmp[0];
            delete $test_defs{$config}{$role} ;
         } ;
      } ;
   };
   print CO "$_\n";
 };

 # Print extra settings

 for $role ( sort keys %{ $test_defs{$config} } ) {
   unless ( $role eq DTG || $role eq DTGEND ) {
    print " Add new settings $role=$test_defs{$config}{$role} \n";
    print CO "export $role=$test_defs{$config}{$role}\n";
   } ;
 } ;
 
 close CI ;
 close CO ;

 #
 # Copy the host job submission details in Env_submit if any information has been given and was well defined
 #

 if (( exists($test_defs{$config}{'Env_submit'}) ) && ( $test_defs{$config}{'Env_submit'} > 0 ) ){
   for $var ( sort keys %{ $test_defs{$config}{'Env_submit'} } ) {
     if ( $test_defs{$config}{'Env_submit'}{$var} eq 'submission_details_undefined'){
       @submit_not_defined="HOST=$host CONFIG=$config VAR=$var";
     }
   }
   if ( @submit_not_defined > 0 ){
     print "Env_submit can not be altered because the following undefined values were found:\n";
     for $undef_line ( @submit_not_defined  ){
       print "$undef_line\n";
     }
     exit 1;
   } else {
     if ( $start eq 1 ) {
       $HM_WD=$ENV{HM_WD} ;
       $submit_input=$HM_WD."/Env_submit";
     } else {
       $submit_input=$hm_rev."/Env_submit";
     } ;

     $submit_output="Env_submit";

     open SI, "< $submit_input" or die "cannot open $submit_input \n";
     open SO, "> $submit_output" or die "cannot open $submit_output \n";

     print "\n\n";
     print " Input $submit_input \n";
     print " Output $submit_output \n\n";


     #
     # Read the input file and change requested variables
     #

     while ( <SI> ) {
       chomp ;
       for $role ( sort keys %{ $test_defs{$config}{'Env_submit'} } ) {
         if ( $_ =~ /\$$role\s*=/ ) {
           @tmp = split(' #',$_) ;
           $tmp[0]=~s/\s+//g;                     # Remove possible blanks in string
           @subcheck = split('=',$tmp[0]);
           if ( "\$$role" eq "$subcheck[0]" ) {
              print SO "#OLD: $_\n";
              print " Change $tmp[0] to \$$role=$test_defs{$config}{'Env_submit'}{$role} \n";
              $tmp[0]="\$$role=$test_defs{$config}{'Env_submit'}{$role};";
              $_=$tmp[0];
           };
         };
       };
       print SO "$_\n";
     };
     close SI ;
     close SO
   }
 } else {
   print "Using default Env_submit\n";
 }


 if ( $start eq 0 ) { exit 0 } ;
 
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
 $iret=system($starter);
 if ( $ENV{TESTBED_CONT_ON_FAILURE} && $iret != 0 ) {
   print"\nExperiment was not started, but continues because TESTBED_CONT_ON_FAILURE is not 0\n";
   $iret=0; 
 }elsif ( $iret == 0 ) {
   system("touch $ENV{HM_DATA}/.${config}_has_started");
 }
 exit $iret/256;

#####################################################
sub copy_conf{

    $in_conf = shift @_ ;
   $out_conf = shift @_ ;

      for $role ( sort keys %{ $test_defs{$in_conf} } ) {
          $test_defs{$out_conf}{$role}=$test_defs{$in_conf}{$role};
      } ;

 } ;

######### SUBMISSION DETAILS (Env_submit) #################
sub submission_host_defs{
  $sub_host   = shift @_ ;
  $sub_config = shift @_ ;
  $sub_var    = shift @_ ;

  %submission_test_defs = (

    'njord' => {
       'AROME_1D' => {
         'nprocx' =>  '1',
         'nprocy' => '64',
       },
       'AROME_2D' => {
         'nprocx' =>  '8',
         'nprocy' =>  '8',
       },
       'ALADIN_NH_SURFEX_1D' => {
         'nprocx' =>  '1',
         'nprocy' => '64',
       },
       'ALADIN_NH_SURFEX_2D' => {
         'nprocx' =>  '8',
         'nprocy' =>  '8',
       },
       'ALARO_NH_SURFEX_1D' => {
         'nprocx' =>  '1',
         'nprocy' => '64',
       },
       'ALARO_NH_SURFEX_2D' => {
         'nprocx' =>  '8',
         'nprocy' =>  '8',
       },
       'ALADIN_2D' => {
         'nprocx' =>  '8',
         'nprocy' =>  '8',
       },
       'ALARO_2D' => {
         'nprocx' =>  '8',
         'nprocy' =>  '8',
       },
     },
     'ecgate' => {
       'AROME_1D' => {
         'nprocx' =>  '1',
         'nprocy' => '40',
       },
       'AROME_2D' => {
         'nprocx' =>  '5',
         'nprocy' =>  '8',
       },
       'ALADIN_NH_SURFEX_1D' => {
         'nprocx' =>  '1',
         'nprocy' => '40',
       },
       'ALADIN_NH_SURFEX_2D' => {
         'nprocx' =>  '5',
         'nprocy' =>  '8',
       },
       'ALARO_NH_SURFEX_1D' => {
         'nprocx' =>  '1',
         'nprocy' => '40',
       },
       'ALARO_NH_SURFEX_2D' => {
         'nprocx' =>  '5',
         'nprocy' =>  '8',
       },
       'ALADIN_2D' => {
         'nprocx' =>  '5',
         'nprocy' =>  '8',
       },
       'ALARO_2D' => {
         'nprocx' =>  '5',
         'nprocy' =>  '8',
       },
     },
  );

  #
  # List available configurations if the requested is not recognized
  #
  unless ( exists $submission_test_defs{$sub_host}{$sub_config}{$sub_var} ) {
     return "submission_details_undefined";
  };

  return "$submission_test_defs{$sub_host}{$sub_config}{$sub_var}";
}

