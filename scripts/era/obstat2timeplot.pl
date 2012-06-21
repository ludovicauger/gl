#!/usr/bin/perl -w

 #
 # Ulf Andrae, ECMWF, 2003
 #

 $usage  = " \n USAGE: obstat2timeplot -p PARAMETER[s] -a AREA[s] -l LEVELS[s] -t TIME[s] [other args] \n\n" ;
 $usage .=" -p PARAMETER[s] gives any obstat parameter e.g. TEMP-Uwind etc \n";
 $usage .=" -a AREA[s] gives any obstat area e.g. Tropics etc \n" ;
 $usage .=" -l LEVEL[s] gives any obstat level e.g. 500.0 etc \n" ;
 $usage .=" -t TIME[s] is cycle time YYYYMMDDHH \n" ;
 $usage .=" -e EXPVER has to be given or set and exported \n" ;
 $usage .=" -d PSDIR  (location of statfile) has to be given or set and exported \n" ;
 $usage .=" -s STATKIND = 0|1|2|3 where 0 means any (default) \n" ;
 $usage .=" -u used|total|number , gives statistics for used or all data for statkind 3 \n" ;
 $usage .="                        number gives the number of observations \n" ;
 $usage .=" -h all|sep , gives output with all hours in same or separate files. all default. \n";
 $usage .=" \n";
 $usage .=" Multiple arguments for -[p|a|l|t] is separated with :  as arg1:arg2:...:argN \n" ;
 $usage .=" \n";
 $usage .=" help displays this help \n" ;
 $usage .=" \n";


#
# Get input
#

$USED    = "total" ;
$HOUR    = "all"   ;
$PLEV    = "any"   ;
$STAT    = 0       ;
$TIME    = "any"   ;
$AREA    = "any"   ;
$PARM    = "any"   ;
$FLAG    = 5       ;

$n = 0 ;
while ( <@ARGV> ) {

   if ( /help/) { die $usage ; } ;
   if ( /-d/) { $PSDIR  = $ARGV[($n + 1)] ; } ;
   if ( /-e/) { $EXPVER = $ARGV[($n + 1)] ; } ;
   if ( /-u/) { $USED   = $ARGV[($n + 1)] ; } ;
   if ( /-p/) { $PARM   = $ARGV[($n + 1)] ; } ;
   if ( /-l/) { $PLEV   = $ARGV[($n + 1)] ; } ;
   if ( /-t/) { $TIME   = $ARGV[($n + 1)] ; } ;
   if ( /-a/) { $AREA   = $ARGV[($n + 1)] ; } ;
   if ( /-h/) { $HOUR   = $ARGV[($n + 1)] ; } ;
   if ( /-s/) { $STAT   = $ARGV[($n + 1)] ; } ;
   if ( /-f/) { $FLAG   = $ARGV[($n + 1)] ; } ;

   $n++ ;

} ;

#
# Check ENVIRONMENT variables if not given as input
#

if ( ! $EXPVER ) { $EXPVER=$ENV{EXPVER} or die "\n EXPVER not defined \n $usage" ; } ;
if ( ! $PSDIR  ) { $PSDIR=$ENV{PSDIR}   or die "\n PSDIR not defined \n $usage"  ; } ;
if ( $TIME =~ /-99/  ) { die "\n No time given \n $usage"  ; } ;


#
# Adjust and make arrays of input
#

$PARM =~ s/\//_/g ;
$AREA =~ s/\./_/g ;
$PLEV =~ s/\./_/g ;

@PARMS=split (':',$PARM);
@PLEVS=split (':',$PLEV);
@AREAS=split (':',$AREA);

if ( $TIME =~ /any/ ) {

 opendir MYDIR, "$PSDIR" ;
 @FILES = grep !/^\.\.?/, readdir MYDIR ;
 close MYDIR ;
 @FILES = grep /.txt/, @FILES ;
 @FILES = sort @FILES  ;


 for ( $j = 0 ; $j < scalar(@FILES) ; $j++ ) {

   $TIMES[$j] = substr($FILES[$j],4,10) ;
   $FILES[$j] = $PSDIR."/".$FILES[$j] ;

 } ;

} else {

   @TIMES=split (':',$TIME);
   foreach $TIME ( @TIMES ) {
      $FILE = "$PSDIR/$EXPVER".$TIME."DAobstat.txt" ;
      @FILES =(@FILES,$FILE) ;
      print "@FILES \n" ;
   } ;

} ;


#
# Define and scan through file
#

$tinc = -1 ;
TIME : foreach $FILE ( @FILES ) {
   $tinc++ ;
   $TIME =$TIMES[$tinc] ;

   if ( ! -e $FILE ) { print " Could not find $FILE \n" ; next TIME } ;
   open FILE, "< $FILE" ;

   print " Scanning $FILE \n" ;

   CLINE : while ( <FILE> ) {
      chomp ;
      if ( /STATDEF/ ) { 
         unless ( &STATDEF() ) { next CLINE ; } ;

        #print " FOUND $par $are $sta $flagfilter \n" ;

        if ( ( $STAT == 0 || $sta=~ /$STAT/ )
               && $FLAG == $flagfilter        ) {
           $typ = 'FG' ; &$sta() ;
           $typ = 'AN' ; &$sta() ;
        } ;

      };
   };

   close FILE ;

};

#
# Make a list of what we found
#

 if ( scalar(@FOUND_FILES) ) {
    open OFILE, "> found_list"  ;
    foreach ( @FOUND_FILES ) { 
       if ( /FG/ ) { print OFILE " $_ \n" ; } ;
    } ;
    close OFILE ;
 } ;

###############
###############
###############
sub STATDEF() {

 # Check statdef

 $par = 0 ;
 $are = 0 ;
 $sta = 0 ;

 ITEM : while ( <FILE> ) {

    chomp ;

    if ( /END STATDEF/ ) { last ITEM };

    if ( /comment/ ) {
       s/\//_/g ;

       if ( $PARM =~/any/ ) {

            s/comment= //g ;
            s/\(//g ;
            s/\)//g ;
            s/ /_/g ;
            s/\./_/g ;
            s/'//g ;
            $par = $_ ;
            next ITEM ;

       } else {

       foreach $PARM ( @PARMS ) {
            if ( /$PARM/ ) {
               s/comment= //g ;
               s/\(//g ;
               s/\)//g ;
               s/ /_/g ;
               s/\./_/g ;
               s/'//g ;
               $par = $_ ;
               next ITEM ;
             } ; 
          } ;
       } ;
       return 0 ;
    } ;
   
    if ( /flagfilter/ ) {
      s/flagfilter=// ;
      $flagfilter= $_ ;
      next ITEM ;
    } ;

    if ( /areaNSEW/ ) {
       s/\./_/g ;
       if ( $AREA =~/any/ ) {
          s/areaNSEW=// ;
          s/ //g ;
          $are = $_ ;
          next ITEM ;
       } else {
          foreach $AREA ( @AREAS ) {
            if ( /$AREA/ ) { 
               $are = $AREA ;
               $are =~ s/_//g;
               next ITEM ;
            } ; 
          } ;
       } ;
       return 0 ;
    } ;
   
    if ( /statkind/ ) { 
       s/= /_/ ; 
       $sta = $_ ;
    } ;

 } ;

 if ( $par && $are && $sta ) { return 1 } ;

 return 0 ;


} ;
###############
###############
sub OUT(){

  # Create filename
  if ( $HOUR =~ /all/ ) { @OFILE = ($par,$ple,$are,$typ) ;                   } ;
  if ( $HOUR =~ /sep/ ) { @OFILE = ($par,$ple,$are,$typ,substr($TIME,8,8)) ; } ;

  if ( $sta =~ /statkind_3/ && $USED =~/number/ ) { @OFILE = (@OFILE,number) } ;

  # Create List of found parameters
  $test = join(':',@OFILE) ;
  $test =~ s/::/:/g;
  $found = 0 ;
  foreach ( @FOUND_FILES ) { if ( /$test/ ) { $found = 1 ; last } ; } ;
  if ( ! $found ) { @FOUND_FILES = ( @FOUND_FILES,$test) ; };

  # Open file and write
  $OFILE = join('_',@OFILE) ;
  $OFILE =~ s/__/_/g;
  open OFILE, ">> $OFILE"  ;
  print OFILE  $output ;
  close OFILE ;

} ;
###############
###############
sub add_output() {
 

} ;
###############
###############
sub statkind_1() {

 while ( <FILE> ) {
     s/\./_/ ;

    if ( /item/         ) { next } ;
    if ( /Pressure/     ) { next } ;
    if ( /index/        ) { next } ;
    if ( /BEGIN/        ) { next } ;
    if ( /END STATITEM/ ) { last } ;

    foreach $PLEV ( @PLEVS ) {

       if ( /$PLEV/ || $PLEV =~/any/ ) {
          s/_0// ;
          $TLEV1 = $PLEV ;
          $TLEV1 =~ s/_0//;
          $TLEV2 = substr($_,0,5);
          if  ( $PLEV =~ /any/ ) { $TLEV1 = $TLEV2 ; } ;

          if ( $TLEV2 == $TLEV1 ) {
             $ple = $TLEV2 ;
             $ple =~ s/ //g ; 
             #$ple =~ s/_0//;
             $output = "$TIME $_" ;
             &OUT() ;
          } ;

       } ;

    } ;
 } ;

} ;
###############
###############
sub statkind_2() {

 $ple = "";

 while ( <FILE> ) {

    if ( /END STATITEM/ ) { last } ;

    if ( /rms/) {
       $line = <FILE> ;
       $output = "$TIME $line";
       &OUT() ;
       next ;
    } ;

 } ;

} ;
###############
###############
sub statkind_3() {

 $ple = "";

 while ( <FILE> ) {

    if ( /END STATITEM/ ) { last } ;

    if ( /total/ ) {
       $line = <FILE> ;
       chomp $line ;

       if ( $USED =~ /number/ ) {
          $output = "$TIME $line \n";
          &OUT() ;
          next ;
       } ;

       @TMP=split (' ',$line) ;
       next ;
    } ;

    if ( /used:/ && /min/ && $USED=~ /used/ ) {
       $line = <FILE> ;
       $output = "$TIME $TMP[4] $line";
       &OUT() ;
       next ;
    } ;

    if ( (! /used:/) && /min/ && ! $USED =~ /total/) {
       $line = <FILE> ;
       $output = "$TIME $TMP[0] $line";
       &OUT() ;
       next ;
    } ;

 } ;

} ;
