#!/usr/bin/env perl
#!/usr/bin/perl -w

use warnings;

 #
 # Ulf Andrae, ECMWF, 2003
 #

 $usage  = " \n USAGE: obstat2timeplot -p PARAMETER[s] -a AREA[s] -l LEVELS[s] -t TIME[s] [other args] \n\n" ;
 $usage .=" -p PARAMETER[s] gives any obstat parameter e.g. TEMP-Uwind etc \n";
 $usage .=" -a AREA[s] gives any obstat area e.g. Tropics etc \n" ;
 $usage .=" -l LEVEL[s] gives any obstat level e.g. 500.0 etc \n" ;
 $usage .=" -t TIME[s] is cycle time YYYYMMDDHH \n" ;
 $usage .=" -tfirst is first cycle time YYYYMMDDHH \n" ;
 $usage .=" -tlast  is last  cycle time YYYYMMDDHH \n" ;
 $usage .=" -e EXPVER has to be given or set and exported \n" ;
 $usage .=" -d PSDIR  (location of statfile) has to be given or set and exported \n" ;
 $usage .=" -c TYPEDIR (location of timeseries files) has to be given or set and exported \n" ;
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
$APPEND_FOUND_LIST= "no" ;

$n = 0 ;
while ( <@ARGV> ) {

   if ( /help/) { die $usage ; } ;
   if ( /-append\b/) { $APPEND_FOUND_LIST= "yes" ; } ;
   if ( /-c/) { $TYPEDIR  = $ARGV[($n + 1)] ; } ;
   if ( /-d/) { $PSDIR    = $ARGV[($n + 1)] ; } ;
   if ( /-e/) { $EXPVER   = $ARGV[($n + 1)] ; } ;
   if ( /-u/) { $USED     = $ARGV[($n + 1)] ; } ;
   if ( /-p/) { $PARM     = $ARGV[($n + 1)] ; } ;
   if ( /-l\b/) { $PLEV     = $ARGV[($n + 1)] ; } ;
   if ( /-lmin/) { $PLEVMIN     = $ARGV[($n + 1)] ; } ;
   if ( /-lmax/) { $PLEVMAX     = $ARGV[($n + 1)] ; } ;
   if ( /-t\b/) { $TIME     = $ARGV[($n + 1)] ; } ;
   if ( /-tfirst/) { $TFIRST    = $ARGV[($n + 1)] ; } ;
   if ( /-tlast/) { $TLAST      = $ARGV[($n + 1)] ; } ;
   if ( /-a\b/) { $AREA     = $ARGV[($n + 1)] ; } ;
   if ( /-h/) { $HOUR     = $ARGV[($n + 1)] ; } ;
   if ( /-s/) { $STAT     = $ARGV[($n + 1)] ; } ;
   if ( /-f/) { $FLAG     = $ARGV[($n + 1)] ; } ;

   $n++ ;

} ;

#
# Check ENVIRONMENT variables if not given as input
#

if ( ! $EXPVER  ) { $EXPVER=$ENV{EXPVER} or die "\n EXPVER not defined \n $usage" ; } ;
if ( ! $PSDIR   ) { $PSDIR=$ENV{PSDIR}   or die "\n PSDIR not defined \n $usage"  ; } ;
if ( ! $AIRSCH  ) { $AIRSCH=$ENV{AIRSCH}   or die "\n AIRSCH not defined \n $usage" ; } ;
if ( ! $TYPEDIR ) { $TYPEDIR=$ENV{TYPEDIR} or $TYPEDIR="." ; } ;

if ( $TIME =~ /-99/  ) { die "\n No time given \n $usage"  ; } ;

#
# Adjust and make arrays of input
#

$PARM =~ s/\//_/g ;
$AREA =~ s/\./_/g ;
$PLEV =~ s/\./_/g ;
$FLAG =~ s/\./_/g ;

@PARMS=split (':',$PARM);
@PLEVS=split (':',$PLEV);
@AREAS=split (':',$AREA);


if ( ($PLEVMIN && ! $PLEVMAX) || ( $PLEVMIN && ! $PLEVMAX) ) { 
  die "\n Either none or both minimum and maximum pressure/channel/frequency range limiters (-lmin -lmax) must be specified \n";}

if ( ! $PLEVMIN && ! $PLEVMAX ) { 
  $PLEVMIN=0.;  
  $PLEVMAX=0.; }

if ( ! $TFIRST ) { $TFIRST=1801013100 ; }
if ( ! $TLAST ) { $TLAST = 3001013100 ; }

if ( $PARM =~/any/ || $PARM =~/AIRS/ && $HOUR ne 'hov' ) {

  $airschan = "$AIRSCH/airs_channels" ;

  if ( ! -e $airschan ) { die "\n Could not find $airschan \n" } ;

  open AIRSCHAN, "< $airschan" ;
  while ( <AIRSCHAN> ) {
    chomp ;
    @ITEMS = split(' ',$_) ;
    $channel = $ITEMS[1] ;
    $frequency = $ITEMS[3] ;
    if ( $frequency < 10 ) {
      $frequency = sprintf("%.3f",$ITEMS[3]);
    }
    $airsch{$frequency}=$channel;
  } ;
  $airsch{6.606}=1740;  # Dirty fix to handle rounding error problems
  $airsch{4.189}=2108;  # Dirty fix to handle rounding error problems
  close AIRSCHAN ;
}

if ( $TIME =~ /any/ ) {

 opendir MYDIR, "$PSDIR" ;
 @FILES = grep !/^\.\.?/, readdir MYDIR ;
 close MYDIR ;
 @FILES = grep /${EXPVER}[0-9]*.*txt$/, @FILES ;
 @FILES = sort @FILES  ;


 for ( $j = 0 ; $j < scalar(@FILES) ; $j++ ) {

   $TIMES[$j] = substr($FILES[$j],4,10) ;
   $FILES[$j] = $PSDIR."/".$FILES[$j] ;

 } ;

} else {

   @TIMES=split (':',$TIME);
   foreach $TIME ( @TIMES ) {
      $FILE = "$PSDIR/stat".$EXPVER.$TIME ;
      @FILES =(@FILES,$FILE) ;
#      print "@FILES \n" ;
   } ;

} ;


#
# Define and scan through file
#

$tinc = -1 ;
TIME : foreach $FILE ( @FILES ) {
   $tinc++ ;
   $TIME =$TIMES[$tinc] ;

   if ( $TIME < $TFIRST || $TIME > $TLAST ) { next TIME } ;

   if ( ! -e $FILE ) { print " Could not find $FILE \n" ; next TIME } ;
   open FILE, "< $FILE" ;

  ##print "obstat2timeplot: Scanning $FILE \n" ;

   CLINE : while ( <FILE> ) {
      chomp ;
      if ( /STATDEF/ ) { 
         unless ( &STATDEF() ) { next CLINE ; } ;

        unless (grep /\b$flagfilter\b/, @FLAGS) {next CLINE ;} 
        ##print " FOUND param $par area $are kind $sta flag $flagfilter items $items \n" ;

        if ( $STAT == 0 || $sta=~ /$STAT/ ) {
           ##print "STAT=$STAT sta=$sta FLAG=$flagfilter \n" ;
           @ITEMS=split (' ',$items);
           foreach $item ( @ITEMS ) {
#            print " item=$item  \n" ;
             if    ( $sta =~ /statkind_3/ ) {
               if ( $item ==  9 ) { $typ = 'FG';  &$sta() ;} }
             else {
               if    ( $item ==  8 ) { $typ = 'OBS';  &$sta() ;} 
               elsif ( $item ==  9 ) { $typ = 'FG';  &$sta() ;} 
               elsif ( $item == 10 ) { $typ = 'AN';  &$sta() ;}
               elsif ( $item == 18 ) { $typ = 'BCOR';  &$sta() ;}
               elsif ( $item == 21 ) { $typ = 'VARBC';  &$sta() ;}
               elsif ( $item == 32 ) { $typ = 'AN';  &$sta() ;}
               elsif ( $item == 35 ) { $typ = 'FG';  &$sta() ;} 
               else                  {  print " item $item not known \n";
                                        $typ=$item ; }
             }
            
           }
        } ;

      };
   };

   close FILE ;

};

#
# Make a list of what we found
#

 if ( scalar(@FOUND_FILES) ) {
      print "APPEND_FOUND_LIST  \n";
    if ( $APPEND_FOUND_LIST eq "yes" ) {
      open OFILE, ">> $TYPEDIR/found_list"  ;
      print "APPEND_FOUND_LIST two $APPEND_FOUND_LIST \n";
    } else {
      open OFILE, "> $TYPEDIR/found_list"  ; 
      print "APPEND_FOUND_LIST one $APPEND_FOUND_LIST \n"; }
    foreach ( @FOUND_FILES ) { 
       if ( /FG|number/ ) { print OFILE " $_ \n" ; } ;
    } ;
    close OFILE ;
 } ;


 if ( scalar(@FOUND_FILES) ) {
    foreach ( @FOUND_FILES ) { 
      print "found_files  $_ \n";
    } ;
 } ;



###############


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
       $comment=$_ ;
       my $newstatb = index($comment, "NEWSTATB");
       if ( $newstatb > 0 ) { next ITEM ;}  #Only for 37r3

       if ( $PARM =~/any/ ) {

            s/comment= //g ;
            s/\s*\(Pa\)//g;
            s/\s*\(kg\.m-2\)//g;
            s/\s*\(kg\/m2\)//g;
            s/\s*\(m\)//g;
            s/\(//g ;
            s/\)//g ;
            s/ /_/g ;
            s/\./_/g ;
            s/'//g ;
            s/__/_/g ;
            $par = $_ ;
            next ITEM ;

       } else {

       foreach $PARM ( @PARMS ) {
            if ( /\b$PARM\b/i ) {
               s/comment= //g ;
               s/\s*\(Pa\)//g;
               s/\s*\(kg\.m-2\)//g;
               s/\s*\(kg\/m2\)//g;
               s/\s*\(m\)//g;
               s/\s*\(m2\.m-2\)//g;
               s/\(//g ;
               s/\)//g ;
               s/ /_/g ;
               s/\./_/g ;
               s/'//g ;
               s/__/_/g ;
               $par = $_ ;
               next ITEM ;
             } ; 
          } ;
       } ;
       return 0 ;
    } ;
   
    if ( /flagfilter/ ) {
      @FLAGS=split (':',$FLAG);
      ##print "FLAGS= @FLAGS \n" ;
      foreach $FLAG ( @FLAGS ) {
          ##print "FLAG= $FLAG \n" ;
          s/flagfilter=// ;
          s/ //g ; 
          $flagfilter= $_ ;
          ##print "flagfilter= $flagfilter \n" ;
          next ITEM ;
      } ;
      return 0 ;
    } ;

    if ( /instrument/ ) {
      s/instrument=// ;
      s/ //g ; 
      $instrument= $_ ;
      $instrument=substr("0" x 9 . $instrument, -9) ;
      next ITEM ;
    } ;

    if ( /items/ ) {
      s/items=// ;
      $items= $_ ;
      next ITEM ;
    } ;

    if ( /areaNSEW/ ) {
       s/\./_/g ;
       if ( $AREA =~/any/ ) {
          s/areaNSEW=// ;
          s/(\b\w+\b)// ;
          $are = $1 ;
          if ( /(\d+)_(\d+)\s+(\d+)_(\d+)/ ) {
            if ($2>=5) {
              $minchannel=$1+1;
            } else {
              $minchannel=$1;
            }
            if ($4>=5) {
              $maxchannel=$3+1;
            } else {
              $maxchannel=$3;
            }
#            print "VCB minchannel $minchannel maxchannel $maxchannel \n" ;
            if ( $minchannel == $maxchannel ) {
              $channelrange=$minchannel;
              if ( ($par =~ /AMSU/i) || ($par =~ /AIRS/i) ) {    #VCB
                    $channelrange=$minchannel."_".$maxchannel;   #VCB
              }                                                  #VCB
            } else {
               if ( $par =~ /SCIAMACHY/i || $par =~ /GOMOS/i || $par =~ /MIPAS/i ) {
             	    $channelrange=$minchannel."_".$maxchannel;
               } else {
             	  $channelrange=$minchannel."to".$maxchannel;
               }
                  print " FOUND param $par area $are kind $sta flag $flagfilter items $items \n" ;
            } 
          } else {
              undef($minchannel);
              undef($maxchannel);
              undef($channelrange);
          }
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

  if ( $channelrange ) {
    $ple=$channelrange;
  }
  # Create filename
  if ( $sta =~ /statkind_3/ && $USED =~/number/ ) {
    if ( $HOUR =~ /all/ ) { @OFILE = ($EXPVER,$par,$ple,$are,'number') };
    if ( $HOUR =~ /sep/ ) { @OFILE = ($EXPVER,$par,$ple,$are,substr($TIME,8,8),'number') };
  } elsif ( $flagfilter == 5 ) {
    if ( $HOUR =~ /all/ ) { @OFILE = ($EXPVER,$par,$ple,$are,$typ) };
    if ( $HOUR =~ /sep/ ) { @OFILE = ($EXPVER,$par,$ple,$are,$typ,substr($TIME,8,8)) };
  } else {
    if ( $HOUR =~ /all/ ) { @OFILE = ($EXPVER,$par,$ple,$are,$typ,$flagfilter) };
    if ( $HOUR =~ /sep/ ) { @OFILE = ($EXPVER,$par,$ple,$are,$typ,$flagfilter,substr($TIME,8,8)) };
  }

  if ( $HOUR =~ /hov/ ) { @OFILE = ($EXPVER,$par,$instrument,$flagfilter,$ple,$are,$typ) };


  # Create List of found parameters
  $test = join(':',@OFILE) ;
  $test =~ s/::/:/g;
  $test =~ s/U10m_V10m/10m_speed/;
  $test =~ s/_m2_s-2//;
  $found = 0 ;
  foreach ( @FOUND_FILES ) { if ( /$test$/ ) { $found = 1 ; last } ; } ;
  if ( ! $found ) { @FOUND_FILES = ( @FOUND_FILES,$test) ; };

  # Open file and write
  $OFILE = join('_',@OFILE) ;
  $OFILE =~ s/__/_/g;
  $OFILE =~ s/U10m_V10m/10m_speed/;
  $OFILE =~ s/_m2_s-2//;
  $OFILE = "$TYPEDIR/$OFILE";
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
          $TLEV1 = $PLEV ;
          if ( ($PARM eq AIRS) && ($HOUR ne 'hov') ) {s/_/./;
                                $TLEV1 =~ s/_/./; 
                                $TLEV2 = substr($_,0,7);
                                if ( $TLEV2 < 10 ) {
                                  $TLEV2 = sprintf("%.3f",$TLEV2);
                                  }
                                $TLEV2=$airsch{$TLEV2} ;}
          else { s/_0// ; 
                 $TLEV1 =~ s/_0//;
                 $TLEV2 = substr($_,0,5); }

          if ( ! $PLEVMIN || ! $PLEVMAX ) { 
            $PLEVMIN=0.;  
            $PLEVMAX=0.;  
            if  ( $PLEV =~ /any/ ) { $TLEV1 = $TLEV2 ; } }
          else  
            { $TLEV1 = -99. ;} 
          

          if ( $TLEV2 == $TLEV1 || ($TLEV2 >= $PLEVMIN && $TLEV2 <= $PLEVMAX )) {
             $ple = $TLEV2 ;
             $ple =~ s/ //g ; 
             @TMP=split (' ',$_) ;
             if ( $HOUR ne 'hov' ) {
               $output = "$TIME $_" ;}
             else {
               $output = "$TIME $TMP[0] $TMP[1] $TMP[4] \n";
             }
             if ( index($TMP[0], "#") ge 0 ) {$TMP[1] = 0};
             if ( $TMP[1] gt 0 ) {&OUT()} ;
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
       if ( $minchannel ) {
         $output = "$TIME $minchannel $line";
       } else {
         $output = "$TIME $line";
       }
       &OUT() ;
       next ;
    } ;

 } ;

} ;
###############
###############
sub statkind_3() {

 while ( <FILE> ) {

    $ple = "";
    if ( /END STATITEM/ ) { last } ;

    if ( /total/ ) {
       $line = <FILE> ;
       chomp $line ;

       if ( $USED =~ /number/ ) {
          $output = "$TIME $line \n";
          unless ($line =~ /^\s*\b0\b/ ) { &OUT() } ;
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
