#!/usr/bin/perl -w 

$EXP=$ARGV[0];
$CKPFILE=$ARGV[1] ;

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
           } ;
           if ( $path eq "/$EXP" && $VAR_V{$path} =~ /1/ ) {
             print "COMPLETED IN $path \n";
             exit 0 ;
           } ;
        } ;

        if ( $error ) { die $error ; } ;

};
