#!/usr/bin/env perl
#!/usr/bin/perl -w

use warnings;

$usage  = " \n USAGE: varbc_merge -e EXPVER -d WDIR \n\n" ;
$usage .=" -e EXPVER has to be given or set and exported \n" ;
$usage .=" -d WDIR (location of input files) has to be given or set and exported \n" ;
$usage .=" \n";

#
# Get input
#

$n = 0 ;
while ( <@ARGV> ) {
   if ( /help/) { die $usage ; } ;
   if ( /-d/) { $WDIR     = $ARGV[($n + 1)] ; } ;
   if ( /-e/) { $EXPVER   = $ARGV[($n + 1)] ; } ;
   $n++ ;
} ;

#
# Check ENVIRONMENT variables if not given as input
#

if ( ! $EXPVER ) { $EXPVER=$ENV{EXPVER} or die "\n EXPVER not defined \n $usage" ; } ;
if ( ! $WDIR  ) { $WDIR=$ENV{WDIR}   or die "\n WDIR not defined \n $usage" ; } ;


opendir MYDIR, "$WDIR" ;
@FILES = grep !/^\.\.?/, readdir MYDIR ;
close MYDIR ;
@FILES = grep /varbc${EXPVER}[0-9]*$/, @FILES ;
@FILES = sort @FILES ;

for ( $j = 0 ; $j < scalar(@FILES) ; $j++ ) {
  $TIMES[$j] = substr($FILES[$j],9,14) ;
  $FILES[$j] = $WDIR."/".$FILES[$j] ;
} ;

$ICFILE = $WDIR."/varbc${EXPVER}_initial" ;
if ( -e $ICFILE ) {
  unshift(@TIMES,'0000000000') ;
  unshift(@FILES,$ICFILE) ;
} ;


#
# Scan through files
#

$tinc = 0 ;
TIME : foreach $FILE ( @FILES ) {
  $TIME = $TIMES[$tinc] ;

  if ( ! -e $FILE ) { print " Could not find $FILE \n" ; next TIME } ;
  open FILE, "< $FILE" ;

  print "Scanning $FILE \n" ;

  CLINE : while ( <FILE> ) {
    chomp ;
    unless ( /NaN/ || /RMDI/ || /varbc table/ ) {
      @ITEMS = split(' ',$_) ;
      $bufrid = $ITEMS[1] ;
      $sensor = $ITEMS[2] ;
      $channl = $ITEMS[3] ;
      @OFILE = ('varbc',$EXPVER,$bufrid,$sensor,$channl) ;
      $OFILE = join('_',@OFILE) ;
      open OFILE, ">> $OFILE" ;
      print OFILE "$TIME $_ \n" ;
      close OFILE ;
    } ;
  };

  close FILE ;
  $tinc++ ;

 };

