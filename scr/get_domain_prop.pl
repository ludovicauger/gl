#!/usr/bin/perl
#
use POSIX ;
#
#
require($ENV{'HM_LIB'}."/scr/Harmonie_domains.pm");
#
#

$var = $ARGV[0] ;


# Get domain
$DOMAIN=$ENV{'DOMAIN'} || die "\nERROR: DOMAIN is not set!\n";
#
# # Get the domain properties
my %domain_props=&Harmonie_domains($DOMAIN);
#
#
print "$domain_props{$var}\n";

