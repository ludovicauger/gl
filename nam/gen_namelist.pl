#!/usr/bin/perl -w 
#
# Create harmonie namelists
#

require   "empty.pm" or die " Please give a file \n";
require   "harmonie_namelists.pm" or die " Please give a file \n";

$default   = "empty";

( @ARGV ) or die "Usage gen_namelist.pl namelist_name[1] ... namelist_name[N] \n";

foreach ( @ARGV ) {

 $testop  = $_ ;

 for $key ( sort keys %${testop} ) {
      for $role ( sort keys %{ ${$testop}{$key} } ) {
          ${$default}{$key}{$role}=${$testop}{$key}{$role};
      } ;
 } ;

} ;

# Print the final list

for $key ( sort keys %${default} ) {
     print "\&$key\n";
     for $role ( sort keys %{ ${$default}{$key} } ) {
         print "   $role=${$default}{$key}{$role}\n";
     } ;
     print "\/\n";
} ;

exit
