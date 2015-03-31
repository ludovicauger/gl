#!/usr/bin/perl -w

my $HM_LIB=$ENV{'HM_LIB'};
my $HM_DATA=$ENV{'HM_DATA'};
require("$HM_LIB/scr/Harmonie_configurations.pm");
use strict;

#
# Definitions for HARMONIE standard test configurations
#
# Arguments : [ -c CONFIGURATION_NAME ] [ -g get_val ] [ -s ]
# 
# Each configuration defines the departure from the default sms/config_exp.h
# A new experiment will be created and launched 
#

# Scan the arguments
my $config  = "undefined";
my $get_val = "undefined";
my $mode=2;
my $default_submit=0;

my $n = 0 ;
while ( <@ARGV> ) {
   if ( /-c/) { $config  = $ARGV[($n + 1)] ;} ;
   if ( /-g/) { $get_val = $ARGV[($n + 1)] ;} ;
   if ( /-s/) { $default_submit = 1 ;} ;
   $n++ ;
} ;

if (!defined($config)) { $config  = "undefined";}
if ( $config eq "undefined" ) { 
  print "Usage: Harmonie_testbed.pl -c config [ -g get_val ] [ -s ]\n";
  print "-s runs with default Env_submit\n";
  exit;
}

#
# Define standard test date and forecast length
# Verification dates and settings are defined further down
#

my $dtg       = 2008093018;
my $dtgend    = 2008100100;
my $ll        =06;

#
# Find host
#

my $host;
$host=`hostname` or $host="default";
chomp $host; 
# Login nodes on njord are f02n07l & f05n07l
if ( ($host eq "f02n07l") || ($host eq "f05n07l") ) { $host="njord"; }
# Login nodes on fionn are ....
if ( $host =~ /fionn/ ) { $host="fionn"; }
# Met Éireann PCs
if ( $host =~ /realin/ ) { $host="realin"; }
if ( $host =~ /eddy/ ) { $host="realin"; }
if ( $host =~ /power/ ) { $host="realin"; }
if ( $host =~ /rcampc/ ) { $host="realin"; }
# Force ecgaNN hostname to ecgate
if ( $host =~ /ecga/ ) { $host="ecgate"; }
# Force ecgbNN hostname to ecgb
if ( $host =~ /ecgb/ ) { $host="ecgb"; }
# Force svcs1 and svcs2 hostname to ve
if ( $host =~ /svcs/ ) { $host="ve"; }
# Force service1 and service2 hostname to vilje
if ( $host =~ /service/ ) { $host="vilje"; }

# Set experiment name
my $EXP; 
$EXP = $ENV{EXP} or $EXP = 'EXP';

#
# Default settings for domains, physics etc.
#

 my $NESTED_3WAY  = 'TEST_2.5';
 my $NESTED_2WAY  = 'TEST_8';
 my $NESTED_1WAY  = 'TEST_11';
 my $VAR4D_DOMAIN = 'SCANDINAVIA';
         my $VLEV = 'HIRLAM_60';
      my $CLIMDIR = '$HM_DATA/../'.$EXP.'/climate/$DOMAIN/$PHYSICS';
my $DECOMPOSITION = '2D';

#
# Define host specific settings
# These will be added to any chosen configuration
#

 my %host_defs = (

  'default' => {
   'LL'             => $ll,
   'BINDIR'         => '$HM_DATA/../'.$EXP.'/bin',
   'BUILD'          => 'no',
   'BUILD_ROOTPACK' => 'no',
   'MAKEGRIB'       => 'yes',
   'POSTP'          => 'inline',
   'ARCHIVE_ECMWF'  => 'no',
   'INT_SINI_FILE'  => '$ARCHIVE_ROOT/$YY/$MM/$DD/$HH/SURFXINI.$SURFEX_OUTPUT_FORMAT',
   'INT_BDFILE'     => '$ARCHIVE_ROOT/$YY/$MM/$DD/$HH/ELSCF${CNMEXP}ALBC@NNN@',
   'BDDIR'          => '$HM_REV/testbed_data/$BDLIB/',
   'OBDIR'          => '$HM_REV/testbed_data/observations/',
   'CLIMDIR'        => '$HM_DATA/../'.$EXP.'/climate/$DOMAIN/$PHYSICS',
   'JBDIR'          => '$HM_REV/testbed_data/jb_data',
   'SMSTASKMAX'     => '-1',
  },

  'uv2' => {
   'BDDIR'          => '/mestap/home/shthm/hm_home/testbed_data/$BDLIB/',
   'OBDIR'          => '/mestap/home/shthm/hm_home/testbed_data/observations/',
   'CLIMDIR'        => '/mestap/home/shthm/hm_home/testbed_data/climate/$DOMAIN/$PHYSICS',
   'JBDIR'          => '/mestap/home/shthm/hm_home/testbed_data/jb_data',
  }, 

  'ecgate' => {
   'BINDIR'     => '$HM_COMDAT/'.$EXP.'/bin',
   'BDDIR'      => '$HM_DATA/../'.$EXP.'/$BDLIB',
   'OBDIR'      => '$HM_DATA/../'.$EXP.'/observations/',
   'LARGE_EC_BD' => 'no',
   'CLIMDIR'    => '$HM_DATA/../'.$EXP.'/climate/$DOMAIN/$PHYSICS',
  },

  'ecgb' => {
   'BINDIR'     => '$HM_COMDAT/'.$EXP.'/bin',
   'BDDIR'      => '$HM_DATA/../'.$EXP.'/$BDLIB',
   'OBDIR'      => '$HM_DATA/../'.$EXP.'/observations/',
   'LARGE_EC_BD' => 'no',
   'CLIMDIR'    => '$HM_DATA/../'.$EXP.'/climate/$DOMAIN/$PHYSICS',
  },

  'blade12.met.hu' => {
   'BDDIR'          => '/vol2/roger/HARMONIE/testbed_data/ECMWF',
   'OBDIR'          => '/vol2/roger/HARMONIE/testbed_data/observations',
   'CLIMDIR'        => '/vol2/roger/HARMONIE/testbed_data/climate/$DOMAIN/$PHYSICS',
  },

  'realin' => {
   'BDDIR'      => '/opt/metdata/harmonie_testbed/$BDLIB',
   'OBDIR'      => '/opt/metdata/harmonie_testbed/observations',
   'JBDIR'      => '/opt/metdata/harmonie_testbed/jb_data',
   'CLIMDIR'    => '$HM_DATA/../'.$EXP.'/climate/$DOMAIN/$PHYSICS',
  },

  'reaserve' => {
   'BDDIR'      => '/data/nwp/harmonie_testbed/$BDLIB',
   'OBDIR'      => '/data/nwp/harmonie_testbed/observations',
   'JBDIR'      => '/data/nwp/harmonie_testbed/jb_data',
   'CLIMDIR'    => '$HM_DATA/../'.$EXP.'/climate/$DOMAIN/$PHYSICS',
   'MAKEGRIB'   => 'no',
   'FLDEXTR'    => 'no',
   'OBSEXTR'    => 'none',
   'OBSMONITOR' => 'no',
  },

  'armoin' => {
   'BDDIR'      => '/users/library/data/harmonie_testbed/$BDLIB',
   'OBDIR'      => '/users/library/data/harmonie_testbed/observations',
   'JBDIR'      => '/users/library/data/harmonie_testbed/jb_data',
   'CLIMDIR'    => '$HM_DATA/../'.$EXP.'/climate/$DOMAIN/$PHYSICS',
  },

  'fionn' => {
   'BDDIR'      => '/ichec/work/hirlam/ewhelan/data/harmonie_testbed/$BDLIB',
   'OBDIR'      => '/ichec/work/hirlam/ewhelan/data/harmonie_testbed/observations',
   'JBDIR'      => '/ichec/work/hirlam/ewhelan/data/harmonie_testbed/jb_data',
   'CLIMDIR'    => '$HM_DATA/../'.$EXP.'/climate/$DOMAIN/$PHYSICS',
   'OBSMONITOR' => 'no',
  },

  'vilje' => {
   'BDDIR'      => '/prod/forecast/atmos/harmonie/testdata/testbed_data/38h1/$BDLIB/',
   'OBDIR'      => '/prod/forecast/atmos/harmonie/testdata/testbed_data/38h1/observations/',
   'CLIMDIR'    => '$HM_DATA/../'.$EXP.'/climate/$DOMAIN/$PHYSICS',
   'JBDIR'      => '/prod/forecast/atmos/harmonie/testdata/testbed_data/38h1/jbdata',
  },
  'godset' => {
   'BDDIR'      => '$HOME/testdata/testbed_data/38h1/$BDLIB/',
   'OBDIR'      => '$HOME/testdata/testbed_data/38h1/observations/',
   'CLIMDIR'    => '$HM_DATA/../'.$EXP.'/climate/$DOMAIN/$PHYSICS',
   'JBDIR'      => '$HOME/testdata/testbed_data/38h1/jbdata',
  },
  'pc4384' => {
   'BDDIR'      => '/disk1/HARMONIE/TESTBED_DATA/38h1/$BDLIB/',
   'OBDIR'      => '/disk1/HARMONIE/TESTBED_DATA/38h1/observations/',
   'CLIMDIR'    => '$HM_DATA/../'.$EXP.'/climate/$DOMAIN/$PHYSICS',
   'JBDIR'      => '/disk1/HARMONIE/TESTBED_DATA/38h1/jbdata',
  },
  'pc4495' => {
   'BDDIR'      => '/disk1/testbed_data/38h1/$BDLIB/',
   'OBDIR'      => '/disk1/testbed_data/38h1/observations/',
   'CLIMDIR'    => '$HM_DATA/../'.$EXP.'/climate/$DOMAIN/$PHYSICS',
   'JBDIR'      => '/disk1/testbed_data/38h1/jbdata',
   'SMSTASKMAX'=> '2',
  },
 );

unless ( exists $host_defs{$host} ) { $host_defs{$host}=$host_defs{default}; } ;
 # Merge host definitions with default
 if ( $host ne "default" ){
   for my $role ( sort keys %{ $host_defs{'default'} } ) {
     unless ( exists  $host_defs{$host}{$role} ) {
        $host_defs{$host}{$role}=$host_defs{'default'}{$role} ;
      } ;
   } ;
 }

 # Default settings
 unless ( exists $host_defs{$host}{'DTG'} )           { $host_defs{$host}{'DTG'}           = $dtg ; } ;
 unless ( exists $host_defs{$host}{'DTGEND'} )        { $host_defs{$host}{'DTGEND'}        = $dtgend ; } ;
 unless ( exists $host_defs{$host}{'DOMAIN'} )        { $host_defs{$host}{'DOMAIN'}        = $NESTED_1WAY ; } ;
 unless ( exists $host_defs{$host}{'VLEV'} )          { $host_defs{$host}{'VLEV'}          = $VLEV ; } ;
 unless ( exists $host_defs{$host}{'DOMAIN'} )        { $host_defs{$host}{'DOMAIN'}        = $NESTED_1WAY ; } ;
 unless ( exists $host_defs{$host}{'CLIMDIR'} )       { $host_defs{$host}{'CLIMDIR'}       = $CLIMDIR ; } ;
 unless ( exists $host_defs{$host}{'DECOMPOSITION'} ) { $host_defs{$host}{'DECOMPOSITION'} = $DECOMPOSITION ; } ;


 my %test_defs;
 # Merge host specific settings to the chosen configuration
 for my $role ( sort keys %{ $host_defs{$host} } ) {
     unless ( exists  $test_defs{$config}{$role} ) {
        $test_defs{$config}{$role}=$host_defs{$host}{$role} ;
     } ;
 } ;

 # Possibe configuration deviations
 ###########################################################################################################################
 # AROME deviations                                                                                                        #
 ###########################################################################################################################
 $test_defs{'AROME_CLIMSIM'}{'DTG'}     = '2012053100',
 $test_defs{'AROME_CLIMSIM'}{'DTGEND'}  = '2012060200',

 $test_defs{'AROME_MUSC'}{'config'}     = 'AROME';
 $test_defs{'AROME_MUSC'}{'ANAATMO'}    = 'none' ;
 $test_defs{'AROME_MUSC'}{'ANASURF'}    = 'none' ;
 $test_defs{'AROME_MUSC'}{'PLAYFILE'}   = 'musc' ;
 $test_defs{'AROME_MUSC'}{'HOST_MODEL'} = 'aro'  ;
 $test_defs{'AROME_MUSC'}{'HOST_SURFEX'}= 'yes'  ;
 $test_defs{'AROME_MUSC'}{'DOMAIN'}     = 'MUSC' ;
 $test_defs{'AROME_MUSC'}{'BDSTRATEGY'} = 'available' ;
 $test_defs{'AROME_MUSC'}{'BDDIR'}      = '$HM_DATA/../'.$EXP.'/archive_AROME/@YYYY@/@MM@/@DD@/@HH@/';
 $test_defs{'AROME_MUSC'}{'BDCLIM'}     = $host_defs{$host}{'CLIMDIR'} ;
 $test_defs{'AROME_MUSC'}{'BDCLIM'}     =~ s/\$DOMAIN/$NESTED_1WAY/;
 $test_defs{'AROME_MUSC'}{'SURFEX_INPUT_FORMAT'} = 'fa' ;
 $test_defs{'AROME_MUSC'}{'SURFEX_OUTPUT_FORMAT'} = 'lfi' ;

 $test_defs{'AROME_EPS'}{'config'}     = 'AROME' ;
 $test_defs{'AROME_EPS'}{'description'}= 'Basic HARMONIE EPS forecast' ;
 $test_defs{'AROME_EPS'}{'ENSMSEL'}    = '0-3' ;
 $test_defs{'AROME_EPS'}{'ENSINIPERT'} = 'bnd' ;
 $test_defs{'AROME_EPS'}{'DFI'}        = 'none' ;
 $test_defs{'AROME_EPS'}{'LL'}         = '12' ;
 $test_defs{'AROME_EPS'}{'FCINT'}      = '12' ;
 $test_defs{'AROME_EPS'}{'OBSMONITOR'} = '' ;
 $test_defs{'AROME_EPS'}{'SWRITUPTIMES'} = '"06,12"' ;
 $test_defs{'AROME_EPS'}{'HWRITUPTIMES'} = '"06,12"' ;
 $test_defs{'AROME_EPS'}{'HOST_MODEL'} = 'ifs' ;
 $test_defs{'AROME_EPS'}{'BDSTRATEGY'} = 'eps_ec' ;
 $test_defs{'AROME_EPS'}{'PLAYFILE'}   = 'harmonie' ;
 $test_defs{'AROME_EPS'}{'DTG'}        = '2012061000' ;
 $test_defs{'AROME_EPS'}{'DTGEND'}     = '2012061012' ;
 $test_defs{'AROME_EPS'}{'CLIMDIR'}    = '$HM_DATA/../'.$EXP.'/climate/$DOMAIN/EPS';
 $test_defs{'AROME_EPS'}{'INT_SINI_FILE'} = '$WRK/SURFXINI.$SURFEX_OUTPUT_FORMAT';
 $test_defs{'AROME_EPS'}{'INT_BDFILE'}    = '$WRK/ELSCF${CNMEXP}ALBC@NNN@';
 $test_defs{'AROME_EPS'}{'USE_SMSTASKMAX'} =  $host_defs{$host}{'SMSTASKMAX'};
 
 my $bddir=$host_defs{$host}{'BDDIR'}.'/mbr000';
 my $obdir=$host_defs{$host}{'OBDIR'}.'/mbr000';
 $test_defs{'AROME_EPS_COMP'}{'config'}     = 'AROME_3DVAR' ;
 $test_defs{'AROME_EPS_COMP'}{'description'}= 'AROME EPS control comparison' ;
 $test_defs{'AROME_EPS_COMP'}{'DFI'}        = 'none' ;
 $test_defs{'AROME_EPS_COMP'}{'LL'}         = '06' ;
 $test_defs{'AROME_EPS_COMP'}{'FCINT'}      = '06' ;
 $test_defs{'AROME_EPS_COMP'}{'HOST_MODEL'} = 'ifs' ;
 $test_defs{'AROME_EPS_COMP'}{'BDSTRATEGY'} = 'eps_ec' ;
 $test_defs{'AROME_EPS_COMP'}{'SWRITUPTIMES'} = '"06,12"' ;
 $test_defs{'AROME_EPS_COMP'}{'HWRITUPTIMES'} = '"06,12"' ;
 $test_defs{'AROME_EPS_COMP'}{'DTG'}        = '2012061000' ;
 $test_defs{'AROME_EPS_COMP'}{'DTGEND'}     = '2012061006' ;
 $test_defs{'AROME_EPS_COMP'}{'TSTEP'}     = '60' ;
 $test_defs{'AROME_EPS_COMP'}{'BDDIR'}      = $bddir ;
 $test_defs{'AROME_EPS_COMP'}{'OBDIR'}      = $obdir ;

 $bddir=$host_defs{$host}{'BDDIR'}.'/mbr001';
 $obdir=$host_defs{$host}{'OBDIR'}.'/mbr001';
 $test_defs{'ALARO_EPS_COMP'}{'config'}     = 'ALARO_3DVAR' ;
 $test_defs{'ALARO_EPS_COMP'}{'description'}= 'ALARO EPS control comparison' ;
 $test_defs{'ALARO_EPS_COMP'}{'DFI'}        = 'none' ;
 $test_defs{'ALARO_EPS_COMP'}{'LL'}         = '06' ;
 $test_defs{'ALARO_EPS_COMP'}{'FCINT'}      = '06' ;
 $test_defs{'ALARO_EPS_COMP'}{'HOST_MODEL'} = 'ifs' ;
 $test_defs{'ALARO_EPS_COMP'}{'BDSTRATEGY'} = 'eps_ec' ;
 $test_defs{'ALARO_EPS_COMP'}{'SWRITUPTIMES'} = '"06,12"' ;
 $test_defs{'ALARO_EPS_COMP'}{'HWRITUPTIMES'} = '"06,12"' ;
 $test_defs{'ALARO_EPS_COMP'}{'DTG'}        = '2012061000' ;
 $test_defs{'ALARO_EPS_COMP'}{'DTGEND'}     = '2012061006' ;
 $test_defs{'ALARO_EPS_COMP'}{'BDDIR'}      = $bddir ;
 $test_defs{'ALARO_EPS_COMP'}{'OBDIR'}      = $obdir ;

 $test_defs{'AROME_MF_60'}{'config'}  = 'AROME' ;
 $test_defs{'AROME_MF_60'}{'VLEV'}    = 'MF_60' ;

 $test_defs{'AROME_HIRLAM_60'}{'config'}  = 'AROME' ;
 $test_defs{'AROME_HIRLAM_60'}{'VLEV'}    = 'HIRLAM_60' ;

 # AROME -> AROME_BD_ARO 
 $test_defs{'AROME_BD_ARO'}{'config'}     = 'AROME' ;
 $test_defs{'AROME_BD_ARO'}{'DOMAIN'}     = $NESTED_2WAY;
 $test_defs{'AROME_BD_ARO'}{'BDLIB'}      = 'AROME' ;
 $test_defs{'AROME_BD_ARO'}{'HOST_MODEL'} = 'aro' ;
 $test_defs{'AROME_BD_ARO'}{'HOST_SURFEX'}= 'yes' ;
 $test_defs{'AROME_BD_ARO'}{'SURFEX_PREP'}= 'yes' ;
 $test_defs{'AROME_BD_ARO'}{'SURFEX_INPUT_FORMAT'}= 'fa' ;
 $test_defs{'AROME_BD_ARO'}{'BDINT'}      = '3' ;
 $test_defs{'AROME_BD_ARO'}{'BDCYCLE'}    = '3' ;
 $test_defs{'AROME_BD_ARO'}{'BDSTRATEGY'} = 'same_forecast' ;
 $test_defs{'AROME_BD_ARO'}{'ANAATMO'}    = 'none' ;
 $test_defs{'AROME_BD_ARO'}{'ANASURF'}    = 'none' ;
 $test_defs{'AROME_BD_ARO'}{'BDCLIM'}     = '$HM_DATA/../'.$EXP.'/climate/'.$NESTED_1WAY.'/arome/' ;
 $test_defs{'AROME_BD_ARO'}{'BDDIR'}      = '$HM_DATA/../'.$EXP.'/archive_AROME/@YYYY@/@MM@/@DD@/@HH@/';

 # ALARO_NONE -> AROME_NONE_BD_ALA_NONE
 $test_defs{'AROME_NONE_BD_ALA_NONE'}{'config'}     = 'AROME' ;
 $test_defs{'AROME_NONE_BD_ALA_NONE'}{'ANAATMO'}    = 'none' ;
 $test_defs{'AROME_NONE_BD_ALA_NONE'}{'ANASURF'}    = 'none' ;
 $test_defs{'AROME_NONE_BD_ALA_NONE'}{'DOMAIN'}     = $NESTED_2WAY;
 $test_defs{'AROME_NONE_BD_ALA_NONE'}{'BDLIB'}      = 'ALARO_NONE' ;
 $test_defs{'AROME_NONE_BD_ALA_NONE'}{'HOST_MODEL'} = 'ala' ;
 $test_defs{'AROME_NONE_BD_ALA_NONE'}{'HOST_SURFEX'}= 'yes' ;
 $test_defs{'AROME_NONE_BD_ALA_NONE'}{'BDINT'}      = '1' ;
 $test_defs{'AROME_NONE_BD_ALA_NONE'}{'BDSTRATEGY'} = 'available' ;
 $test_defs{'AROME_NONE_BD_ALA_NONE'}{'BDCLIM'}     = '$HM_DATA/../'.$EXP.'/climate/'.$NESTED_1WAY ;
 $test_defs{'AROME_NONE_BD_ALA_NONE'}{'BDDIR'}      = '$HM_DATA/../'.$EXP.'/archive_ALARO_NONE/@YYYY@/@MM@/@DD@/@HH@/';

 # AROME_NONE -> AROME_NONE_BD_IFS_ARO_NONE
 $test_defs{'AROME_NONE_BD_ARO_NONE'}{'config'}     = 'AROME' ;
 $test_defs{'AROME_NONE_BD_ARO_NONE'}{'ANAATMO'}    = 'none' ;
 $test_defs{'AROME_NONE_BD_ARO_NONE'}{'ANASURF'}    = 'none' ;
 $test_defs{'AROME_NONE_BD_ARO_NONE'}{'DOMAIN'}     = $NESTED_2WAY;
 $test_defs{'AROME_NONE_BD_ARO_NONE'}{'BDLIB'}      = 'AROME_NONE' ;
 $test_defs{'AROME_NONE_BD_ARO_NONE'}{'HOST_MODEL'} = 'aro' ;
 $test_defs{'AROME_NONE_BD_ARO_NONE'}{'HOST_SURFEX'}= 'yes' ;
 $test_defs{'AROME_NONE_BD_ARO_NONE'}{'BDINT'}      = '1' ;
 $test_defs{'AROME_NONE_BD_ARO_NONE'}{'BDSTRATEGY'} = 'available' ;
 $test_defs{'AROME_NONE_BD_ARO_NONE'}{'BDCLIM'}     = '$HM_DATA/../'.$EXP.'/climate/'.$NESTED_1WAY ;
 $test_defs{'AROME_NONE_BD_ARO_NONE'}{'BDDIR'}      = '$HM_DATA/../'.$EXP.'/archive_AROME_NONE/@YYYY@/@MM@/@DD@/@HH@/';

 # ALARO_3DVAR -> AROME_BD_ALA
 $test_defs{'AROME_BD_ALA'}{'config'}     = 'AROME' ;
 $test_defs{'AROME_BD_ALA'}{'DOMAIN'}     = $NESTED_2WAY;
 $test_defs{'AROME_BD_ALA'}{'BDLIB'}      = 'ALARO_3DVAR' ;
 $test_defs{'AROME_BD_ALA'}{'HOST_MODEL'} = 'ala' ;
 $test_defs{'AROME_BD_ALA'}{'HOST_SURFEX'}= 'yes' ;
 $test_defs{'AROME_BD_ALA'}{'SURFEX_PREP'}= 'yes' ;
 $test_defs{'AROME_BD_ALA'}{'SURFEX_INPUT_FORMAT'}= 'fa' ;
 $test_defs{'AROME_BD_ALA'}{'BDINT'}      = '3' ;
 $test_defs{'AROME_BD_ALA'}{'BDCYCLE'}    = '3' ;
 $test_defs{'AROME_BD_ALA'}{'BDSTRATEGY'} = 'same_forecast' ;
 $test_defs{'AROME_BD_ALA'}{'ANAATMO'}    = 'none' ;
 $test_defs{'AROME_BD_ALA'}{'ANASURF'}    = 'none' ;
 $test_defs{'AROME_BD_ALA'}{'BDCLIM'}     = '$HM_DATA/../'.$EXP.'/climate/'.$NESTED_1WAY.'/alaro/' ;
 $test_defs{'AROME_BD_ALA'}{'BDDIR'}      = '$HM_DATA/../'.$EXP.'/archive_ALARO_3DVAR/@YYYY@/@MM@/@DD@/@HH@/';

 # ALARO_3DVAR -> AROME_BD_ALA -> AROME_BD_AROME_ALA
 $test_defs{'AROME_BD_ALA_ARO'}{'config'}     = 'AROME' ;
 $test_defs{'AROME_BD_ALA_ARO'}{'DOMAIN'}     = $NESTED_3WAY;
 $test_defs{'AROME_BD_ALA_ARO'}{'BDLIB'}      = 'AROME_BD_ALA' ;
 $test_defs{'AROME_BD_ALA_ARO'}{'HOST_MODEL'} = 'aro' ;
 $test_defs{'AROME_BD_ALA_ARO'}{'HOST_SURFEX'}= 'yes' ;
 $test_defs{'AROME_BD_ALA_ARO'}{'BDINT'}      = '1' ;
 $test_defs{'AROME_BD_ALA_ARO'}{'BDSTRATEGY'} = 'available' ;
 $test_defs{'AROME_BD_ALA_ARO'}{'BDCLIM'}     = '$HM_DATA/../'.$EXP.'/climate/'.$NESTED_2WAY ;
 $test_defs{'AROME_BD_ALA_ARO'}{'BDDIR'}      = '$HM_DATA/../'.$EXP.'/archive_AROME_BD_ALA/@YYYY@/@MM@/@DD@/@HH@/';

 # AROME_3DVAR_FA (AROME_3DVAR + SURFEX FA-FORMAT)
 $test_defs{'AROME_3DVAR_FA'}{'config'}                           = 'AROME_3DVAR' ;
 $test_defs{'AROME_3DVAR_FA'}{'SURFEX_OUTPUT_FORMAT'}             = 'fa' ;

 # AROME_3DVAR_FA (AROME_3DVAR + SURFEX FA-FORMAT + IO SERVER)
 $test_defs{'AROME_3DVAR_FA_IO_SERVER'}{'config'}                 = 'AROME_3DVAR' ;
 $test_defs{'AROME_3DVAR_FA_IO_SERVER'}{'SURFEX_OUTPUT_FORMAT'}   = 'fa' ;
 $test_defs{'AROME_3DVAR_FA_IO_SERVER'}{'IO_SERVER'}              = 'yes' ;

 # AROME_OI_MAIN_FA_INLINE
 $test_defs{'AROME_OI_MAIN_FA_INLINE'}{'config'}                  = 'AROME' ;
 $test_defs{'AROME_OI_MAIN_FA_INLINE'}{'ANAATMO'}                 = 'blending' ;
 $test_defs{'AROME_OI_MAIN_FA_INLINE'}{'ANASURF'}                 = 'CANARI_OI_MAIN' ;
 $test_defs{'AROME_OI_MAIN_FA_INLINE'}{'ANASURF_INLINE'}          = 'yes' ;

 # AROME_OI_MAIN_LFI_OFFLINE
 $test_defs{'AROME_OI_MAIN_LFI_OFFLINE'}{'config'}                = 'AROME' ;
 $test_defs{'AROME_OI_MAIN_LFI_OFFLINE'}{'ANAATMO'}               = 'blending' ;
 $test_defs{'AROME_OI_MAIN_LFI_OFFLINE'}{'ANASURF'}               = 'CANARI_OI_MAIN' ;
 $test_defs{'AROME_OI_MAIN_LFI_OFFLINE'}{'SURFEX_OUTPUT_FORMAT'}  = 'lfi' ;

 # AROME_OI_MAIN_LFI_INLINE
 $test_defs{'AROME_OI_MAIN_LFI_INLINE'}{'config'}                 = 'AROME' ;
 $test_defs{'AROME_OI_MAIN_LFI_INLINE'}{'ANAATMO'}                = 'blending' ;
 $test_defs{'AROME_OI_MAIN_LFI_INLINE'}{'ANASURF'}                = 'CANARI_OI_MAIN' ;
 $test_defs{'AROME_OI_MAIN_LFI_INLINE'}{'SURFEX_OUTPUT_FORMAT'}   = 'lfi' ;
 $test_defs{'AROME_OI_MAIN_LFI_INLINE'}{'ANASURF_INLINE'}         = 'yes' ;

 # AROME_EKF
 $test_defs{'AROME_EKF'}{'config'}                                = 'AROME' ;
 $test_defs{'AROME_EKF'}{'ANAATMO'}                               = 'blending' ;
 $test_defs{'AROME_EKF'}{'ANASURF'}                               = 'CANARI_EKF_SURFEX' ;
 $test_defs{'AROME_EKF'}{'HWRITUPTIMES'}                             = '0-12:1' ;

 # AROME_EKF_FA_INLINE
 $test_defs{'AROME_EKF_FA_INLINE'}{'config'}                      = 'AROME' ;
 $test_defs{'AROME_EKF_FA_INLINE'}{'ANAATMO'}                     = 'blending' ;
 $test_defs{'AROME_EKF_FA_INLINE'}{'ANASURF'}                     = 'CANARI_EKF_SURFEX' ;
 $test_defs{'AROME_EKF_FA_INLINE'}{'HWRITUPTIMES'}                = '0-12:1' ;
 $test_defs{'AROME_EKF_FA_INLINE'}{'ANASURF_INLINE'}              = 'yes' ;

 # AROME_EKF_LFI_OFFLINE
 $test_defs{'AROME_EKF_LFI_OFFLINE'}{'config'}                    = 'AROME' ;
 $test_defs{'AROME_EKF_LFI_OFFLINE'}{'ANAATMO'}                   = 'blending' ;
 $test_defs{'AROME_EKF_LFI_OFFLINE'}{'ANASURF'}                   = 'CANARI_EKF_SURFEX' ;
 $test_defs{'AROME_EKF_LFI_OFFLINE'}{'HWRITUPTIMES'}              = '0-12:1' ;
 $test_defs{'AROME_EKF_LFI_OFFLINE'}{'SURFEX_OUTPUT_FORMAT'}      = 'lfi' ;

 # AROME_EKF_LFI_INLINE
 $test_defs{'AROME_EKF_LFI_INLINE'}{'config'}                     = 'AROME' ;
 $test_defs{'AROME_EKF_LFI_INLINE'}{'ANAATMO'}                    = 'blending' ;
 $test_defs{'AROME_EKF_LFI_INLINE'}{'ANASURF'}                    = 'CANARI_EKF_SURFEX' ;
 $test_defs{'AROME_EKF_LFI_INLINE'}{'HWRITUPTIMES'}               = '0-12:1' ;
 $test_defs{'AROME_EKF_LFI_INLINE'}{'SURFEX_OUTPUT_FORMAT'}       = 'lfi' ;
 $test_defs{'AROME_EKF_LFI_INLINE'}{'ANASURF_INLINE'}             = 'yes' ;

 $test_defs{'AROME_1D'}{'config'}         = 'AROME' ;
 $test_defs{'AROME_1D'}{'DECOMPOSITION'}  = '1D' ;

 $test_defs{'AROME_2D'}{'config'}         = 'AROME' ;
 $test_defs{'AROME_2D'}{'DECOMPOSITION'}  = '2D' ;

 $test_defs{'AROME_NONE'}{'config'}  = 'AROME' ;
 $test_defs{'AROME_NONE'}{'ANAATMO'} = 'none' ;
 $test_defs{'AROME_NONE'}{'ANASURF'} = 'none' ;

 $test_defs{'AROME_NONE_2D'}{'config'}        = 'AROME' ;
 $test_defs{'AROME_NONE_2D'}{'DECOMPOSITION'} = '2D' ;
 $test_defs{'AROME_NONE_2D'}{'ANAATMO'}       = 'none' ;
 $test_defs{'AROME_NONE_2D'}{'ANASURF'}       = 'none' ;

 ###########################################################################################################################
 # ALARO deviations                                                                                                        #
 ###########################################################################################################################
 $test_defs{'ALARO_MUSC'}{'config'}     = 'ALARO' ;
 $test_defs{'ALARO_MUSC'}{'ANAATMO'}    = 'none' ;
 $test_defs{'ALARO_MUSC'}{'ANASURF'}    = 'none' ;
 $test_defs{'ALARO_MUSC'}{'PLAYFILE'}   = 'musc' ;
 $test_defs{'ALARO_MUSC'}{'HOST_MODEL'} = 'ala' ;
 $test_defs{'ALARO_MUSC'}{'HOST_SURFEX'}= 'yes' ;
 $test_defs{'ALARO_MUSC'}{'DOMAIN'}     = 'MUSC' ;
 $test_defs{'ALARO_MUSC'}{'BDSTRATEGY'} = 'available' ;
 $test_defs{'ALARO_MUSC'}{'BDDIR'}      = '$HM_DATA/../'.$EXP.'/archive_ALARO/@YYYY@/@MM@/@DD@/@HH@/';
 $test_defs{'ALARO_MUSC'}{'BDCLIM'}     = $host_defs{$host}{'CLIMDIR'} ;
 $test_defs{'ALARO_MUSC'}{'BDCLIM'}     =~ s/\$DOMAIN/$NESTED_1WAY/;
 $test_defs{'ALARO_MUSC'}{'SURFEX_INPUT_FORMAT'} = 'fa' ;
 $test_defs{'ALARO_MUSC'}{'SURFEX_OUTPUT_FORMAT'} = 'lfi' ;

 $test_defs{'ALARO_1D'}{'config'}         = 'ALARO' ;
 $test_defs{'ALARO_1D'}{'DECOMPOSITION'}  = '1D' ;

 $test_defs{'ALARO_MF_60'}{'config'}  = 'ALARO' ;
 $test_defs{'ALARO_MF_60'}{'VLEV'}    = 'MF_60' ;

 $test_defs{'ALARO_OLD'}{'config'}  = 'ALARO' ;
 $test_defs{'ALARO_OLD'}{'SURFACE'} = 'old_surface';
 $test_defs{'ALARO_OLD'}{'ANASURF'} = 'CANARI';
 $test_defs{'ALARO_OLD'}{'ANASURF_INLINE'} = 'no';

 $test_defs{'ALARO_3DVAR_OLD'}{'config'}  = 'ALARO_3DVAR' ;
 $test_defs{'ALARO_3DVAR_OLD'}{'SURFACE'} = 'old_surface';
 $test_defs{'ALARO_3DVAR_OLD'}{'ANASURF'} = 'CANARI';
 $test_defs{'ALARO_3DVAR_OLD'}{'ANASURF_INLINE'} = 'no';

 $test_defs{'ALARO_OLD_MUSC'}{'config'}     = 'ALARO_3DVAR' ;
 $test_defs{'ALARO_OLD_MUSC'}{'SURFACE'}    = 'old_surface';
 $test_defs{'ALARO_OLD_MUSC'}{'ANAATMO'}    = 'none' ;
 $test_defs{'ALARO_OLD_MUSC'}{'ANASURF'}    = 'none' ;
 $test_defs{'ALARO_OLD_MUSC'}{'PLAYFILE'}   = 'musc' ;
 $test_defs{'ALARO_OLD_MUSC'}{'HOST_MODEL'} = 'ala' ;
 $test_defs{'ALARO_OLD_MUSC'}{'HOST_SURFEX'}= 'yes' ;
 $test_defs{'ALARO_OLD_MUSC'}{'DOMAIN'}     = 'MUSC' ;
 $test_defs{'ALARO_OLD_MUSC'}{'BDSTRATEGY'} = 'available' ;
 $test_defs{'ALARO_OLD_MUSC'}{'BDDIR'}      = '$HM_DATA/../'.$EXP.'/archive_ALARO_3DVAR_OLD/@YYYY@/@MM@/@DD@/@HH@/';
 $test_defs{'ALARO_OLD_MUSC'}{'BDCLIM'}     = $host_defs{$host}{'CLIMDIR'} ;
 $test_defs{'ALARO_OLD_MUSC'}{'BDCLIM'}     =~ s/\$DOMAIN/$NESTED_1WAY/;
 $test_defs{'ALARO_OLD_MUSC'}{'SURFEX_INPUT_FORMAT'} = 'fa' ;
 $test_defs{'ALARO_OLD_MUSC'}{'SURFEX_OUTPUT_FORMAT'} = 'lfi' ;

 # ALARO_EKF
 $test_defs{'ALARO_EKF'}{'config'}        = 'ALARO' ;
 $test_defs{'ALARO_EKF'}{'ANAATMO'}       = 'blending' ;
 $test_defs{'ALARO_EKF'}{'ANASURF'}       = 'CANARI_EKF_SURFEX' ;

 $test_defs{'ALARO_NH_1D'}{'config'}               = 'ALARO' ;
 $test_defs{'ALARO_NH_1D'}{'DYNAMICS'}             = 'nh' ;
 $test_defs{'ALARO_NH_1D'}{'SURFACE'}              = 'surfex';
 $test_defs{'ALARO_NH_1D'}{'DECOMPOSITON'}         = '1D';

 $test_defs{'ALARO_NH_2D'}{'config'}               = 'ALARO' ;
 $test_defs{'ALARO_NH_2D'}{'DYNAMICS'}             = 'nh' ;
 $test_defs{'ALARO_NH_2D'}{'DECOMPOSITON'}         = '2D';

 $test_defs{'ALARO_2D'}{'config'}                  = 'ALARO' ;
 $test_defs{'ALARO_2D'}{'DECOMPOSITON'}            = '2D';

 $test_defs{'ALARO_NONE'}{'config'}  = 'ALARO' ;
 $test_defs{'ALARO_NONE'}{'ANAATMO'} = 'none' ;
 $test_defs{'ALARO_NONE'}{'ANASURF'} = 'none' ;

 $test_defs{'ALARO_NH'}{'config'}     = 'ALARO' ;
 $test_defs{'ALARO_NH'}{'DYNAMICS'}   = 'nh' ;

 $test_defs{'ALARO_NH_BD_HIRLAM'}{'config'}     = 'ALARO' ;
 $test_defs{'ALARO_NH_BD_HIRLAM'}{'DOMAIN'}     = $NESTED_2WAY;
 $test_defs{'ALARO_NH_BD_HIRLAM'}{'DYNAMICS'}   = 'nh' ;
 $test_defs{'ALARO_NH_BD_HIRLAM'}{'HOST_MODEL'} = 'hir';
 $test_defs{'ALARO_NH_BD_HIRLAM'}{'BDLIB'}      = 'RCRa';

 #
 # Set the configuration
 # List available configurations if the requested is not recognized
 my ($domain,$vertlev);
 if ( defined($test_defs{$config}{'DOMAIN'})) {
   $domain=$test_defs{$config}{'DOMAIN'};
 }else{
   $domain="undefined";
 }
 if ( defined($test_defs{$config}{'VLEV'})) {
   $vertlev=$test_defs{$config}{'VLEV'};
 }else{
   $vertlev="undefined";
 }

 my %config_defs;
 my $standard_conf;
 my $mitproc;
 # If a default config is defined, we need to find and merge this
 if ( defined($test_defs{$config}{'config'})) {
   $standard_conf=$test_defs{$config}{'config'};
 }else{
   $standard_conf=$config;
 }
 if ( $get_val eq "undefined" ) { print " Using the configuration $config\n\n";}
 %config_defs=&Harmonie_configurations($standard_conf,$domain,$vertlev,$mode);
 # Merge the test definition and default configuration
 for my $role ( sort keys %{ $config_defs{$standard_conf} } ) {
   unless ( exists  $test_defs{$config}{$role} ) {
      $test_defs{$config}{$role}=$config_defs{$standard_conf}{$role} ;
   } ;
 } ;

 unless ( exists  $test_defs{$config}{'PLAYFILE'} ) { $test_defs{$config}{'PLAYFILE'}='harmonie' ; } ;

 #
 # Return the requested value if -g is given
 unless ( $get_val eq "undefined" ) {
   unless ( exists  $test_defs{$config}{$get_val} ) { die "Value $get_val not defined for $config \n"; } ;
   print "$test_defs{$config}{$get_val}\n";
   exit 0 ;
 } ;

 #
 # Get current revision
 #
 open HM, "< config-sh/hm_rev" or die "cannot open config-sh/hm_rev \n";
 my $hm_rev=<HM>;
 close HM;
 chomp $hm_rev;

 #
 # Copy the host experiment config_exp.h
 #
 my $HM_WD=$ENV{HM_WD} ;
 if ( !defined($HM_WD)) {
   print "ERROR: HM_WD is not defined!\n";
   exit;
 }
 my $config_input=$HM_WD."/sms/config_exp.h";
 my $config_output="sms/config_exp.h";
 
 open CI, "< $config_input" or die "cannot open $config_input \n";
 open CO, "> $config_output" or die "cannot open $config_output \n";

 print "\n";
 print " Input $config_input \n";
 print " Output $config_output \n\n";

 #
 # Read the input file and change requested variables
 #

 my %changed_settings;
 while ( <CI> ) {
   chomp ;
   for my $role ( sort keys %{ $test_defs{$config} } ) {
      if ( $_ =~ /$role=/ ) {
         my @tmp = split(' #',$_) ;
         my @subcheck = split('=',$tmp[0]);
         $subcheck[0] =~ s/^\s+//;
         if ( $role eq $subcheck[0] ) {
            print CO "#OLD: $_\n";
            print " Change $tmp[0] to $role=$test_defs{$config}{$role} \n";
            $changed_settings{$config}{$role}=$test_defs{$config}{$role};
            $tmp[0]="$role=$test_defs{$config}{$role}";
            $_=$tmp[0];
         }
      } ;
   };
   print CO "$_\n";
 };

 # Print extra settings
 for my $role ( sort keys %{ $test_defs{$config} } ) {
   if (!defined($changed_settings{$config}{$role}) ) {
     unless ( $role eq "DTG" || $role eq "DTGEND" || $role eq "DECOMPOSITION" || $role eq "description" || $role eq "SMSTASKMAX" ) {
       print " Add new settings $role=$test_defs{$config}{$role} \n";
       print CO "export $role=$test_defs{$config}{$role}\n";
     } ;
   } ;
 } ;

 close CI ;
 close CO ;

 #
 # Change the information in harmonie.pm
 #
 $config_input=$HM_WD."/msms/harmonie.pm";
 $config_output="msms/harmonie.pm";
 
 open CI, "< $config_input" or die "cannot open $config_input \n";
 open CO, "> $config_output" or die "cannot open $config_output \n";

 print "\n";
 print " Input $config_input \n";
 print " Output $config_output \n\n";

 while ( <CI> ) {
   chomp ;
      if ( $_ =~ /TSTEP/ ) {
         print CO "# $_\n";
      } else {
        print CO "$_\n";
      }
 } ;

 close CI ;
 close CO ;

 #
 # Copy the host job submission details in Env_submit if any information has been given and was well defined
 #

 unless ( $default_submit ) {
   my @submit_not_defined;
   if (( exists($test_defs{$config}{'DECOMPOSITION'}) ) ){
       unless ( $test_defs{$config}{'Env_submit'}{'nprocx'} ){
     $test_defs{$config}{'Env_submit'}{'nprocx'}=&submission_host_defs($host,$test_defs{$config}{'DOMAIN'},$test_defs{$config}{'DECOMPOSITION'},'nprocx');
       }
       unless ( $test_defs{$config}{'Env_submit'}{'nprocy'} ){
     $test_defs{$config}{'Env_submit'}{'nprocy'}=&submission_host_defs($host,$test_defs{$config}{'DOMAIN'},$test_defs{$config}{'DECOMPOSITION'},'nprocy');
       }

     if ( exists($test_defs{$config}{'IO_SERVER'}) ) {
      if ( $test_defs{$config}{'IO_SERVER'} eq "yes" ) {
        unless ( $test_defs{$config}{'Env_submit'}{'nproc_io'} ){
         $test_defs{$config}{'Env_submit'}{'nproc_io'}=&submission_host_defs($host,$test_defs{$config}{'DOMAIN'},$test_defs{$config}{'DECOMPOSITION'},'nproc_io');
        }
      }
     }
     for my $var ( sort keys %{ $test_defs{$config}{'Env_submit'} } ) {
       if ( $test_defs{$config}{'Env_submit'}{$var} eq 'submission_details_undefined'){
         @submit_not_defined="HOST=$host CONFIG=$config VAR=$var";
       }
   }
     if ( @submit_not_defined > 0 ){
       print "Env_submit can not be altered because the following undefined values were found:\n";
       for my $undef_line ( @submit_not_defined  ){
         print "$undef_line\n";
       }
       exit 1;
     } else {
       my $submit_input=$HM_WD."/Env_submit";
       my $submit_output="Env_submit";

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
         for my $role ( sort keys %{ $test_defs{$config}{'Env_submit'} } ) {
           if ( $_ =~ /\$$role\s*=/ ) {
             my @tmp = split(' #',$_) ;
             $tmp[0]=~s/\s+//g;                     # Remove possible blanks in string
             my @subcheck = split('=',$tmp[0]);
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
   }
 } else {
   print "\n Using default Env_submit\n";
 }
 #
 # Update hm_CMODS and possibly HM_EXP in the target experiment
 #

 open EO, ">> Env_system" or die "cannot open Env_system";
 print EO "hm_CMODS=$HM_WD\n";
 if ( $ENV{HM_ARC} ) { print EO "HM_EXP=$ENV{HM_ARC}/$ENV{EXP}_$config\n" ; };
 close EO ;

 #
 # Print the suggested start command
 # First we unset several environment variables to make sure they are not inherited in the 
 # child experiment
 #

 my $starter = "unset EXP HM_CLA SMSMETER HM_LIB0 CDP Env_system HM_LIB1 f_JBBAL f_JBCV JBDIR ; ";
 if ( -s "config-sh/Harmonie" ){
   $starter .= "config-sh/Harmonie start HM_REV=$HM_LIB ";
 }else{
   $starter .= "$HM_LIB/config-sh/Harmonie start HM_REV=$HM_LIB ";
 }
 $starter .= "DTG=$test_defs{$config}{'DTG'} DTGEND=$test_defs{$config}{'DTGEND'} ";
 $starter .= "PLAYFILE=$test_defs{$config}{'PLAYFILE'} "; 
 $starter .= "AUTOEXIT=1 " ;
 # Set SMSTASKMAX if wanted
 if ( defined($test_defs{$config}{'USE_SMSTASKMAX'}) ){
   if ( $test_defs{$config}{'USE_SMSTASKMAX'} > 0 ) {
     $starter .= "SMSTASKMAX=$test_defs{$config}{'SMSTASKMAX'} ";
   }
 }

 if ( $ENV{CONT_ON_FAILURE} ) { $starter .= "AUTOABORT=1 mSMS_WEBPORT=2 "; } ;

 print"\nStarting new experiment with:\n  $starter\n";
 my $iret=system($starter);
 exit $iret/256;

#####################################################
######### SUBMISSION DETAILS (Env_submit) #################
sub submission_host_defs{
  my $sub_host   = shift @_ ;
  my $sub_domain = shift @_ ;
  my $sub_decomp = shift @_ ;
  my $sub_var    = shift @_ ;

  my $mod_size;
  my $mod_host;
  # Default size
  $mod_size="BIG";
  if ( $sub_domain eq "TEST_11"  || $sub_domain eq "TEST_8"      || 
       $sub_domain eq "TEST_2.5" || $sub_domain eq "TEST_11_BIG" || 
       $sub_domain eq "IRELAND150" || $sub_domain eq "MUSC" ) {
    $mod_size="SMALL";
  }
  # Modify if host is similar to others
  $mod_host=$sub_host;

  # Set PEs depending on domain and if 1D or 2D decomposition
  my %submission_test_defs = (

    'default' => {
       # Set PEs depending on domain
       'SMALL' => {
         '1D' => {
           'nprocx' =>  '1',
           'nprocy' =>  '4',
           'nproc_io' =>  '2',
         },
         '2D' => {
           'nprocx' =>  '2',
           'nprocy' =>  '2',
           'nproc_io' =>  '2',
         },
       },
    },
    'ecgate' => {
       'SMALL' => {
         '1D' => {
           'nprocx' =>  '1',
           'nprocy' =>  '4',
           'nproc_io' =>  '2',
         },
         '2D' => {
           'nprocx' =>  '2',
           'nprocy' =>  '2',
           'nproc_io' =>  '2',
         },
       },
       'BIG' => {
         '1D' => {
           'nprocx' =>  '1',
           'nprocy' => '40',
         },
         '2D' => {
           'nprocx' =>  '5',
           'nprocy' =>  '8',
         },
       },
    },
    'realin' => {
       # Set PEs depending on domain
       'SMALL' => {
         '1D' => {
           'nprocx' =>  '1',
           'nprocy' =>  '2',
           'nproc_io' =>  '1',
         },
         '2D' => {
           'nprocx' =>  '1',
           'nprocy' =>  '2',
           'nproc_io' =>  '1',
         },
       },
       'BIG' => {
         '1D' => {
           'nprocx' =>  '1',
           'nprocy' =>  '2',
         },
         '2D' => {
           'nprocx' =>  '1',
           'nprocy' =>  '2',
         },
       },
    },
    'reaserve' => {
       # Set PEs depending on domain
       'SMALL' => {
         '1D' => {
           'nprocx' =>  '1',
           'nprocy' =>  '8',
           'nproc_io' =>  '1',
         },
         '2D' => {
           'nprocx' =>  '2',
           'nprocy' =>  '4',
           'nproc_io' =>  '1',
         },
       },
       'BIG' => {
         '1D' => {
           'nprocx' =>  '1',
           'nprocy' =>  '24',
         },
         '2D' => {
           'nprocx' =>  '4',
           'nprocy' =>  '6',
         },
       },
    },
    'armoin' => {
       # Set PEs depending on domain
       'SMALL' => {
         '1D' => {
           'nprocx' =>  '1',
           'nprocy' =>  '4',
           'nproc_io' =>  '2',
         },
         '2D' => {
           'nprocx' =>  '2',
           'nprocy' =>  '2',
           'nproc_io' =>  '2',
         },
       },
       'BIG' => {
         '1D' => {
           'nprocx' =>  '1',
           'nprocy' =>  '4',
         },
         '2D' => {
           'nprocx' =>  '2',
           'nprocy' =>  '2',
         },
       },
    },
    'fionn' => {
       # Set PEs depending on domain
       'SMALL' => {
         '1D' => {
           'nprocx' =>  '1',
           'nprocy' =>  '4',
         },  
         '2D' => {
           'nprocx' =>  '2',
           'nprocy' =>  '2',
         },  
       },  
       'BIG' => {
         '1D' => {
           'nprocx' =>  '1',
           'nprocy' =>  '96',
         },  
         '2D' => {
           'nprocx' =>  '8',
           'nprocy' =>  '12',
         },  
       },  
    },
    'vilje' => {
       # Set PEs depending on domain
       'SMALL' => {
         '1D' => {
           'nprocx'   =>  '1',
           'nprocy'   =>  '4',
           'nproc_io' =>  '2',
         },
         '2D' => {
           'nprocx'   =>  '2',
           'nprocy'   =>  '2',
           'nproc_io' =>  '2',
         },
       },
       'BIG' => {
         '1D' => {
           'nprocx'   =>  '1',
           'nprocy'   =>  '64',
           'nproc_io' =>  '2',
         },
         '2D' => {
           'nprocx'   =>  '8',
           'nprocy'   =>  '8',
           'nproc_io' =>  '2',
         },
       },
    },
    'godset' => {
       # Set PEs depending on domain
       'SMALL' => {
         '1D' => {
           'nprocx'   =>  '1',
           'nprocy'   =>  '4',
           'nproc_io' =>  '2',
         },
         '2D' => {
           'nprocx'   =>  '2',
           'nprocy'   =>  '2',
           'nproc_io' =>  '2',
         },
       },
       'BIG' => {
         '1D' => {
           'nprocx'   =>  '1',
           'nprocy'   =>  '64',
           'nproc_io' =>  '2',
         },
         '2D' => {
           'nprocx'   =>  '8',
           'nprocy'   =>  '8',
           'nproc_io' =>  '2',
         },
       },
    },
    'pc4384' => {
       # Set PEs depending on domain
       'SMALL' => {
         '1D' => {
           'nprocx'   =>  '1',
           'nprocy'   =>  '4',
           'nproc_io' =>  '2',
         },
         '2D' => {
           'nprocx'   =>  '2',
           'nprocy'   =>  '2',
           'nproc_io' =>  '2',
         },
       },
       'BIG' => {
         '1D' => {
           'nprocx'   =>  '1',
           'nprocy'   =>  '64',
           'nproc_io' =>  '2',
         },
         '2D' => {
           'nprocx'   =>  '8',
           'nprocy'   =>  '8',
           'nproc_io' =>  '2',
         },
       },
    },
    'pc4495' => {
       # Set PEs depending on domain
       'SMALL' => {
         '1D' => {
           'nprocx'   =>  '1',
           'nprocy'   =>  '4',
           'nproc_io' =>  '2',
         },
         '2D' => {
           'nprocx'   =>  '2',
           'nprocy'   =>  '2',
           'nproc_io' =>  '2',
         },
       },
       'BIG' => {
         '1D' => {
           'nprocx'   =>  '1',
           'nprocy'   =>  '64',
           'nproc_io' =>  '2',
         },
         '2D' => {
           'nprocx'   =>  '8',
           'nprocy'   =>  '8',
           'nproc_io' =>  '2',
         },
       },
    },
  );  

  #
  # List available configurations if the requested is not recognized
  #
  unless ( exists $submission_test_defs{$mod_host}{$mod_size}{$sub_decomp}{$sub_var} ) {
    $mod_host = 'default' ;
  };
  unless ( exists $submission_test_defs{$mod_host}{$mod_size}{$sub_decomp}{$sub_var} ) {
    return "submission_details_undefined";
  };

  return "$submission_test_defs{$mod_host}{$mod_size}{$sub_decomp}{$sub_var}";

}

