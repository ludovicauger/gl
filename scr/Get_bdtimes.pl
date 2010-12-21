#!/usr/bin/perl -w 

#
# Check if interpolated boundary file, $int_bdfile, or 
# original ECMWF file, $bdfile, is available.
# Else add the date and forecast length to the stage list
#
# Ulf Andrae, SMHI, 2010
#

$file = $ARGV[0] or die "Please give a file\n" ;

open FILE, "< $file" or die "Could not open $file\n";

%dates = () ;
%oper_hours = () ;
%scda_hours = () ;

while ( <FILE> ) {
 
 if ( /^[0-9]{3}\|/  ) {

    @TMP = split(' ') ;

    #
    # Extract file names and check for existance
    #

    $int_bdfile = $TMP[1] ;
    $bdfile     = $TMP[2] ;

#   Extract everything to make it more robust
#   next if ( -s $int_bdfile ) ;
#   next if ( -s $bdfile ) ;

    #
    # Extract date/time information and add to stage list
    #

    $date = $TMP[-6] ;
    $hh   = sprintf("%.2i",$TMP[-4]) ;
    $ll   = sprintf("%.3i",$TMP[-2]) ;

    unless ( grep /$ll/,@{ $dates{$date} }) { push @{ $dates{$date} }, $ll ; } ;


    # Separate 00/12 and 06/18 following ECMWFs STREAM convention

    if ( ( $hh == 06 || $hh == 18 ) && $ENV{HOST_MODEL} eq "ifs" )  {
       unless ( grep /$hh/,@{ $scda_hours{$date} }) { push @{ $scda_hours{$date} }, $hh ; } ;
    } else {
       unless ( grep /$hh/,@{ $oper_hours{$date} }) { push @{ $oper_hours{$date} }, $hh ; } ;
    } ;

 } ;

};

#
# Build the MARS request
#

for $date ( sort keys %{dates} ) {
     $ll = join("/", @{ $dates{$date} } );
     if ( exists ( $oper_hours{$date} ) ) {
        $hh = join("/", @{ $oper_hours{$date} } );
        system("MARS_get_bd -c STAGE -d $date -h $hh -l $ll -s OPER -f $ENV{WRK}/marsstage");
        system("MARS_get_bd -c PREFETCH -d $date -h $hh -l $ll -s OPER -f $ENV{WRK}/marsprefetch");
     } ;
     if ( exists ( $scda_hours{$date} ) ) {
        $hh = join("/", @{ $scda_hours{$date} } );
        system("MARS_get_bd -c STAGE -d $date -h $hh -l $ll -s SCDA -f $ENV{WRK}/marsstage");
        system("MARS_get_bd -c PREFETCH -d $date -h $hh -l $ll -s SCDA -f $ENV{WRK}/marsprefetch");
     } ;
} ;
