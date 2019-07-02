#!/usr/bin/perl -w

#
# Check for outdated setup (pruning of mSMS)
# Ulf Andrae, SMHI, 2019
#

my %moved = (
     'sms' => 'ecf',
     'msms' => 'suites',
     'sms/config_exp.h' => 'ecf/config_exp.h',
   );

my $hm_wd = $ENV{HM_WD} or die "HM_WD not defined in $0\n";

my $url = "https://hirlam.org/trac/wiki/HarmonieSystemDocumentation/PruningOfmSMS" ;

my $error ;
for $key ( keys %moved ) {
 if ( -s "$hm_wd/$key" ) {
  $add = ( -d "$hm_wd/$key" ? "Directory" : "File" ) ;
  $error .= " $add $key is deprecated and is renamed to $moved{$key}\n"
 } 
}

if ( $error ) {
  print "\n$0:Your setup is outdated. Please clean and restart\n\n" ;
  $error .= "\nCheck $url for further instructions\n";
  die "$error\n" ;
}

