#!/usr/bin/perl -w 
#
# Create Harmonie namelists
#
# -a will add a configuration to working hash
# -r will remove a namelist from the working hash
#
# The result is dependent on the order of the arguments
#

require "empty.pm" or die " Could not find the empty list \n";
require "harmonie_namelists.pm" or die " Could not find harmonie_namelist.pm \n";


# Init
$default = "empty";
$mode    = "add";

( @ARGV ) or die "Usage gen_namelist.pl [-a] config(s) [-r] namelists(s) \n";

LOOP : foreach ( @ARGV ) {

 $testop  = $_ ;

 if ( $testop eq '-r' ) { $mode = 'remove' ; next LOOP ; } ;
 if ( $testop eq '-a' ) { $mode = 'add'    ; next LOOP ; } ;

 if ( $mode eq 'add' ) {

    # Add namelists options

    for $key ( sort keys %${testop} ) {
         for $role ( sort keys %{ ${$testop}{$key} } ) {
             ${$default}{$key}{$role}=${$testop}{$key}{$role};
         } ;
    } ;
 
 } ;

 if ( $mode eq 'remove' ) { 

    # Remove the specified namelist
 
    delete ${$default}{$testop} ; 

 } ;


} ;

# Print the final list

for $key ( sort keys %${default} ) {
     print "\&$key\n";
     for $role ( sort keys %{ ${$default}{$key} } ) {
         ${$default}{$key}{$role} =~ s/,$//;
         print "   $role=${$default}{$key}{$role},\n";
     } ;
     print "\/\n";
} ;

exit
