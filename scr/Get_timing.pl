#!/usr/bin/perl -w 

use Time::Local;

unless (@ARGV) {
 die 
"\n Get_timing.pl
 Gather timing information from [hirlam|harmonie].log files
 Usage: Get_timig.pl [-d] [-e] file1.log [ file2.log ... fileN.log ]
        -e to exclude the job Archive_log
        -d for exact times of submitted/active/complete\n\n"; 

} ;

@FILES=();

$debug = 0;
$exclude = "";

local ($path, $status, $rep);

 while ( <@ARGV> ) {

     if ( /-d/) { $debug = 1 ; next ; } ;
     if ( /-e/) { $exclude = "Archive_log" ; next ; } ;

    $FILE=$_ ;
    @FILES=(@FILES,$FILE);

    $file_mtime = (stat($FILE))[9];

       open FILE,"<$FILE"  or die "could not open $FILE\n";

       SCAN_FILE : while ( <FILE> ) {

           # Clean and skip if not a valid string
           chomp ;

           last SCAN_FILE if /COMPLETE/;
           next unless /LOG/;

           # Get time and status
           ($dtg, $rep)     = split(/\] /);
           ($status, $path) = split(/:/,$rep);

           next if ( $status eq "queued" ) ;

           $dtg = substr($dtg, 7,20);

           ($time,$date) = split(/ /,$dtg) ;
           ($d,$m,$y)    = split(/\./,$date) ;
           ($h,$mi,$s)   = split(/\:/,$time) ;

           $time = timegm($s,$mi,$h,$d,$m-1,$y);

           # Clean path and skip empty ones
           @path = split('/',$path); shift(@path) ; shift(@path) ; $path=join('/',@path);
           $path =~ s/\/Execute$//g ;

           next if $path eq "" ; 
           next if ( $path =~ /$exclude/ ) ;

           #${$FILE}{$path}{node_type} = "unknown";

           # Clean last if we've found a new execution loop
           # Only jobs are queued or submitted not families 

           if ( $status eq 'submitted' ) {
              foreach $test (('submitted','active','complete')) {
                 delete ${$FILE}{$path}{$test} if ( exists ${$FILE}{$path}{$test} ) ;
              } ;
              ${$FILE}{$path}{node_type} = "job";

              $status_dtg = $status."_DTG" ;
              ${$FILE}{$path}{$status_dtg}  = $dtg ;
              ${$FILE}{$path}{$status}      = $time ;
           } ;

           if ( $status eq 'active' || $status eq 'complete') {

              if ( exists(${$FILE}{$path}{node_type}) ) {
                 if ( ${$FILE}{$path}{node_type} eq "job" ) {
                    $status_dtg = $status."_DTG" ;
                    ${$FILE}{$path}{$status_dtg}  = $dtg ;
                    ${$FILE}{$path}{$status}      = $time ;
                 } ;
              } ;

           } ;

        }; # SCAN_FILE

        close(FILE) ;

        ADD_TIMES : foreach $key ( sort keys %${FILE} ) {

         # Add time to families
         if ( exists(${$FILE}{$key}{node_type}) ) {
         if ( ${$FILE}{$key}{node_type} eq "job" ) { 

           unless ( exists( ${$FILE}{$key}{complete} ) ) {
              ${$FILE}{$key}{complete} = $file_mtime ;
              ${$FILE}{$key}{running} = 1;
           } ;

           foreach $status (('submitted','active','complete')) {
                next unless ( exists ${$FILE}{$key}{$status} ) ;
                $running = 0 ;
                $running = 1 if ( exists( ${$FILE}{$key}{running} ) ) ;
                $path = $key ;
                $time = ${$FILE}{$key}{$status} ;
                &add_time ;
           } ;

         } ;
         } ;

        } ;

        CALC_TIMES : foreach $key ( sort keys %${FILE} ) {

         unless (exists (${$FILE}{$key}{node_type})) {
            ${$FILE}{$key}{node_type} = 'empty' ;
           (${$FILE}{$key}{'atime'},${$FILE}{$key}{'stime'} ) = (0,0);
           next CALC_TIMES ;
         } ;

         # Get family times
         if ( ${$FILE}{$key}{node_type} eq "family" ) { 
            ( ${$FILE}{$key}{'atime'},${$FILE}{$key}{'stime'},${$FILE}{$key}{'nmember'}) = &get_family_times ;
            #print "$key ${$FILE}{$key}{'atime'},${$FILE}{$key}{'stime'} \n";
            for $path ( sort keys %${key} ) {
              delete ${$key}{$path} ;
            } ;
            next CALC_TIMES ;
         } ;
     
         # Get job times
         if ( ${$FILE}{$key}{node_type} eq "job" ) { 

           unless ( exists( ${$FILE}{$key}{complete} ) ) {
              ${$FILE}{$key}{complete} = $file_mtime ;
              ${$FILE}{$key}{running} = 1;
              #print "Add running to $key \n";
           } ;

           my $diff_a = 0 ;
           my $diff_s = 0 ;

           $time_a=${$FILE}{$key}{active} ;
           $time_c=${$FILE}{$key}{complete};
           $time_s=${$FILE}{$key}{submitted};

           $diff_a = ( $time_c - $time_a ) ;
           $diff_s = ( $time_c - $time_s ) ;

           ( ${$FILE}{$key}{'atime'},${$FILE}{$key}{'stime'} ) = ($diff_a,$diff_s);

         } ;

    } ;

 } ;


  # Print the result
  $nfiles = scalar(@FILES) ;

  $file1=$FILES[0];

  print "Comparing times from: \n";
  foreach $FILE (@FILES) { print "$FILE\n"; } ;
  print "\n";

  print " Times are given as (job/job+queue) in seconds \n";
  print "\n";
   
  LOOP : for $key ( sort keys %${file1} ) {

        #print "$key ${$FILE}{$key}{node_type} \n";

        unless ( exists ${$FILE}{$key}{node_type} ) {
            print "Missing $key \n";
            ${$FILE}{$key}{node_type} = 'empty' ;
           (${$FILE}{$key}{'atime'},${$FILE}{$key}{'stime'} ) = (0,0);
        } ;

        $txt  = "";
        $info = "";
        if ( ${$FILE}{$key}{node_type} eq "job"    ) {
           $txt = "   Job $key:";
           ${$FILE}{$key}{'complete_DTG'} = 'Still running' unless ( exists(${$FILE}{$key}{'complete_DTG'}));
           if ( $nfiles == 1 && $debug == 1 ) { $info = "| ${$FILE}{$key}{'submitted_DTG'}/${$FILE}{$key}{'active_DTG'} - ${$FILE}{$key}{'complete_DTG'} "; } ;
        } ;

        if ( ${$FILE}{$key}{node_type} eq "family" ) { 
           $txt = "Family $key:";
           #if ( ${$FILE}{$key}{'nmember'} == 1 ) { next LOOP ; } ;
        } ;

        if ( ${$FILE}{$key}{node_type} eq "empty"  ) { $txt = " Empty $key:"; } ;

        foreach $FILE (@FILES) {
           if ( exists ${$FILE}{$key}{'atime'}) {
              $txt = $txt."  ${$FILE}{$key}{'atime'}/${$FILE}{$key}{'stime'} s";
           } else {
              $txt = $txt."   ----- s";
           } ;
           if ( exists ${$FILE}{$key}{running} && ! ( $debug == 1 && $nfiles == 1 )) {
              $txt = $txt." Still running";
           } ;
        } ;

        print " $txt $info\n";
  };


############################
sub get_family_times() {

  %submitted= ();
  %active   = ();

  for $path ( sort keys %${key} ) {
      $submitted{$path} = ${$key}{$path}{'submitted'};
      $active{   $path} = ${$key}{$path}{'active'};
  } ;

  $test='submitted';
  ($stime,$nmember)= &sumup;

  $test='active';
  ($atime,$nmember) = &sumup;

  return($atime,$stime,$nmember) ;
}

#----------------------------------------------------------------------#
##  FUNCTION:  hashValueAscendingNum                                    #
##                                                                      #
##  PURPOSE:   Help sort a hash by the hash 'value', not the 'key'.     #
##             Values are returned in ascending numeric order (lowest   #
##             to highest).                                             #
##----------------------------------------------------------------------#
#
sub hashValueAscendingNum {
  ${$test}{$a} <=> ${$test}{$b};
}
#
#
#   #----------------------------------------------------------------------#
#   #  FUNCTION:  hashValueDescendingNum                                   #
#   #                                                                      #
#   #  PURPOSE:   Help sort a hash by the hash 'value', not the 'key'.     #
#   #             Values are returned in descending numeric order          #
#   #             (highest to lowest).                                     #
#   #----------------------------------------------------------------------#
#
sub hashValueDescendingNum {
  ${$test}{$b} <=> ${$test}{$a};
}
#
#
sub sumup {

  local $ltime = 0;
  local @ORDER = ();

  # Create a sorted list 
  foreach $path ( sort hashValueAscendingNum(keys(%${test}))) {
     @ORDER=(@ORDER,$path);
  } ;

  $p1 = $ORDER[0] ;
  $si = scalar(@ORDER) ;

  #unless ( exists(${$key}{$p1}{'complete'}) ) { return(-1,$si) ; } ;
  ${$key}{$p1}{'complete'} = $file_mtime unless ( exists(${$key}{$p1}{'complete'}) ) ;

  #print "$si @ORDER  \n";
  $ts = ${$key}{$p1}{$test} ;
  $tc = ${$key}{$p1}{'complete'} ;
  #print "$si  $p1 $ts - $tc \n";

  LOOP_I : for ($i = 1 ; $i < $si ; $i++) {

        $p2 = $ORDER[$i] ;

  #      unless ( exists(${$key}{$p2}{'complete'}) ) { return(-1,$si) ; } ;
        ${$key}{$p2}{'complete'} = $file_mtime unless ( exists(${$key}{$p2}{'complete'}) ) ;
        unless ( exists(${$key}{$p2}{'complete'}) ) { next LOOP_I } ;

        #print "Check  #${$key}{$p2}{$test}# #${$key}{$p2}{'complete'}#  \n";
        #print "Check ts  #$ts# \n";
        #print "Check tc  #$tc# \n";

        if ( $ts le ${$key}{$p2}{$test} &&
             $tc ge ${$key}{$p2}{'complete'}   ) {
             # Current covers the next
        #print "No action $ts - $tc \n";
             next LOOP_I ;
        } ;

        if ( $tc ge ${$key}{$p2}{$test} ) {
             # Next starts before current ends
             $tc = ${$key}{$p2}{'complete'} ;
        #print "Update $ts - $tc \n";
             next LOOP_I ;
        } else {
             # Next starts after current ends
             $ltime =$tc - $ts + $ltime ;
             $ts = ${$key}{$p2}{$test} ;
             $tc = ${$key}{$p2}{'complete'} ;
        #print "Acc $ltime, $ts - $tc \n";
             next LOOP_I ;
        } ;
  } ;

  $ltime = $tc - $ts + $ltime ;
        #print "Final $ltime, $ts - $tc \n";

  return ($ltime,$si) ;

}
########################################################
sub add_time {

 # Get family and add/update
 @path = split('/',$path); 
 pop(@path);
 @cp = ();
 CP :foreach $cp (@path) { 

    @cp=(@cp,$cp);
    $ccp=join('/',@cp);

    if ( exists (${$FILE}{$ccp}{node_type})) {
       if (  ${$FILE}{$ccp}{node_type} eq "job" ) { 
          next CP ;
       } ;
    } ;

    ${$FILE}{$ccp}{node_type} = "family";
    ${$FILE}{$ccp}{$status}   = $time;
    ${$FILE}{$ccp}{running}   = 1 if ( $running eq 1 ) ; 
    ${$FILE}{$ccp}{$path}     = 1;
    ${$ccp}{$path}{$status}   = $time ;

 } ;

 # Update the total time
 ${$FILE}{'Total'}{$status}   = $time;
 ${$FILE}{'Total'}{node_type} = "family";
 ${$FILE}{'Total'}{$path}     = 1;
 ${$FILE}{'Total'}{running}   = 1 if ( $running eq 1 ) ; 
 ${'Total'}{$path}{$status}   = $time ;

} ;
