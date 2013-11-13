#!/usr/bin/env perl
#!/usr/bin/perl -w

use warnings;

$usage  = " \n USAGE: varbc_sort -e EXPVER -d WDIR \n\n" ;
$usage .=" -e EXPVER has to be given or set and exported \n" ;
$usage .=" -d WDIR (location of input files) has to be given or set and exported \n" ;
$usage .=" -z Include channels with no used data (default is to delete them) \n" ;
$usage .=" \n";


# Get input
#

$DZERO = 1 ;
$n = 0 ;
while ( <@ARGV> ) {
   if ( /help/) { die $usage ; } ;
   if ( /-d/) { $WDIR     = $ARGV[($n + 1)] ; } ;
   if ( /-e/) { $EXPVER   = $ARGV[($n + 1)] ; } ;
   if ( /-z/) { $DZERO    = 0 ; } ;
   $n++ ;
} ;

#
# Check ENVIRONMENT variables if not given as input
#

if ( ! $EXPVER ) { $EXPVER=$ENV{EXPVER} or die "\n EXPVER not defined \n $usage" ; } ;
if ( ! $WDIR   ) { $WDIR=$ENV{WDIR}     or die "\n WDIR not defined \n $usage" ; } ;
if ( ! $AIRSCH ) { $AIRSCH=$ENV{AIRSCH} or die "\n AIRSCH not defined \n $usage" ; } ;


$airschan = "$AIRSCH/airs_channels" ;
$satlist = "$WDIR/varbc${EXPVER}_satlist" ;

#
# First change AIRS channel numbers to frequencies
#

if ( ! -e $airschan ) { die "\n Could not find $airschan \n" } ;

opendir MYDIR, "$WDIR" ;
@FILES = grep !/^\.\.?/, readdir MYDIR ;
close MYDIR ;

open AIRSCHAN, "< $airschan" ;
while ( <AIRSCHAN> ) {
  chomp ;
  @ITEMS = split(' ',$_) ;
  $channel = $ITEMS[0] ;
  ##$frequency = $ITEMS[1] ;
  @FILE = grep /varbc_${EXPVER}_784_11_${channel}$/, @FILES ;
  $n = @FILE ;
  if ( $n > 1 ) { die "\n Multiple files for channel $channel \n" } ;
  if ( $n == 1 ) { 
       $newname = $FILE[0] ;
       ##$newname =~ s/${channel}$/${frequency}/ ;
       rename($FILE[0],$newname) ;
  } ;
} ;
close AIRSCHAN ;

opendir MYDIR, "$WDIR" ;
@FILES = grep !/^\.\.?/, readdir MYDIR ;
close MYDIR ;

#
# Remove files with zero data counts
#

if ( $DZERO==1 ) {
  @FILE = grep /varbc_${EXPVER}_/, @FILES ;
  foreach (@FILE) {
    $filename = $_ ;
    $delete = 1 ;
    open FILE, "< $filename" ;
    while ( <FILE> ) {
      chomp ;
      @ITEMS = split(' ',$_) ;
      if ( $ITEMS[5]!='0' ) { $delete = 0 } ;
    } ;
    close FILE ;
    if ( $delete==1 ) { 
      print "Zero data counts - deleting $filename \n" ;
      unlink("$WDIR/$filename") ;
    } ;
  } ;
} ;

#
# Organize and rename time series files by satellite
#

open SATLIST, "< $satlist" ;
while ( <SATLIST> ) {
  chomp ;
  ($bufrid,$sensor,$satname,$sensorname) = split(' ',$_) ;
  $dirname = $satname ;
  if ( -e "$WDIR/$dirname/found_list" ) { unlink("$WDIR/$dirname/found_list") } ;
} ;
close SATLIST ;

opendir MYDIR, "$WDIR" ;
@FILES = grep !/^\.\.?/, readdir MYDIR ;
close MYDIR ;

open SATLIST, "< $satlist" ;
while ( <SATLIST> ) {
  chomp ;
  ($bufrid,$sensor,$satname,$sensorname) = split(' ',$_) ;
  $dirname = $satname ;
  @FILE = grep /varbc_${EXPVER}_${bufrid}_${sensor}_/, @FILES ;
  foreach (@FILE) {
    $filename = $_ ;
    $filename =~ s/_${bufrid}_${sensor}_/_${satname}_${sensorname}_/ ;
    if ( ! -d $dirname ) { mkdir($dirname,0777) } ;
    rename($_,"$dirname/$filename") ;
    open FLIST, ">> $dirname/found_list" ;
    print FLIST ($filename,"\n") ;
    close FLIST ;
  } ;
} ;
close SATLIST ; 

