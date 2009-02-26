#!/usr/bin/perl -w 

# Read experiment name and mSMS checkfile to follow. 
# Scan the file and use abort/complete flag to trigger
# same action on the listener

$EXP=$ARGV[0];
$CKPFILE=$ARGV[1] ;
if ( $ENV{CONT_ON_FAILURE} ) { $CONT_ON_FAILURE=$ENV{CONT_ON_FAILURE} ; } 
                        else { $CONT_ON_FAILURE=0 ; } ;

local ($path, $status, $rep);

SWEEP: 
  while (1) {

        if ( ! open(CKPFILE,"<$CKPFILE") ) {
           print STDERR "couldn't open $CKPFILE; wait a while\n";
           sleep 10;
           next SWEEP;
        }

        while ( <CKPFILE> ) {
           next if /^\s*eval\s+/;
           ($path, $status, $rep) = split(/\s+/);
           $VAR_V{$path} = $status;
        };

        close(CKPFILE) ;

        $error = "";
        for $path ( sort keys %VAR_V ) {
           if ( $VAR_V{$path} =~ /6/ && ! ($path =~ /:HH/) && ! ($path =~/YMD/) ) {
             $error = "ABORTED IN $path \n";

             # Fail gracefully if that is requested
             if ( $CONT_ON_FAILURE eq 1 ) {
                print "$error";
                print "Submit next testbed configuration \n";
                exit 0 ;
             } ;

           } ;
           if ( $path eq "/$EXP" && $VAR_V{$path} =~ /1/ ) {
             print "COMPLETED IN $path \n";
             exit 0 ;
           } ;
        } ;

        if ( $error ) { die $error ; } ;
        sleep 10;

};
