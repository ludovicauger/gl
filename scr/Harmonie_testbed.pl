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

$dtg=2008100100;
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
   'LL'  => $ll,
   'BINDIR' => '$HM_DATA/../'.$ENV{EXP}.'/bin',
   'BUILD'  => 'no',
 },
 
 'ecgate' => {
   'LL'  => $ll,
   'BINDIR' => '$HM_COMDAT/'.$ENV{EXP}.'/bin',
   'BUILD'  => 'no',
 },

 'gimle' => {
   'DTG'  => '2008090800',
   'LL'  => '06',
   'BUILD'  => 'no',
   'BINDIR' => '/nobackup/smhid0/sm_uandr/hm_home/trunk/bin',
   'BDLIB'  => 'C22',
   'BDDIR'  => '/nobackup/smhid0/sm_uandr/data/C22',
   'HOST_MODEL' => 'hir',
   'MAKEGRIB' => 'yes',
 },

);

unless ( exists $host_defs{$host} ) { $host="default"; } ;
unless ( exists $host_defs{$host}{'DTG'} ) { $host_defs{$host}{'DTG'} = $dtg ; } ;

print " Host  $host\n";

#
# Define different test cases
#


%test_defs = (

    # Standard 3DVAR
    'ALADIN_3DVAR' => {
      'description' => 'Standard Harmonie settings',
    },

    # ALADIN
    'ALADIN' => {
      'description' => 'Standard Harmonie settings without 3DVAR',
      'ANAATMO' => 'none',
      'ANASURF' => 'none',
    },

    # HIRALD
    'HIRALD' => {
      'ANAATMO' => 'none',
      'ANASURF' => 'none',
      'FLAG'    => 'ald_h',
      'PHFLAG'  => 'hlm',
    },

    # AROME no 3DVAR
    'AROME' => {
      'ANAATMO' => 'none',
      'ANASURF' => 'none',
      'FLAG'    => 'arome',
    },

    # ALARO no 3DVAR
    'ALARO' => {
      'ANAATMO' => 'none',
      'ANASURF' => 'none',
      'FLAG'    => 'alaro_h',
    },

) ;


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

   exit ;

};


#
# Get current revision
#
 
 open HM, "< config-sh/hm_rev" or die "cannot open config-sh/hm_rev \n";
 $hm_rev=<HM>;
 close HM;
 chomp $hm_rev;

 $config_input=$hm_rev."/sms/config_exp.h";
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
            $test_defs{$config}{$role}=$host_defs{$host}{$role} ;
 } ;

 while ( <CI> ) {
   chomp ;
   for $role ( sort keys %{ $test_defs{$config} } ) {
      if ( $_ =~ /$role=/ ) {
         @tmp = split(' #',$_) ;
         @subcheck = split('=',$tmp[0]);
         if ( $role eq $subcheck[0] ) {
            print CO "#$_\n";
            print " Change $tmp[0] to $role=$test_defs{$config}{$role} \n";
            $tmp[0]="$role=$test_defs{$config}{$role}";
            #$_=join('      #',@tmp);
            $_=$tmp[0];
         } ;
      } ;
   };
   print CO "$_\n";
 };
 close CI ;
 close CO ;

 #
 # Print the suggested start command
 #

 print"\nStarting with:Harmonie start DTG=$test_defs{$config}{'DTG'} \n";
 
 $starter="unset EXP; $hm_rev/config-sh/Harmonie start DTG=$test_defs{$config}{'DTG'} PLAYFILE=harmonie";

 system($starter);
