#!/usr/bin/perl -w 

#
# Scan a bdstrategy file and
# check if interpolated boundary file, $int_bdfile, or 
# original ECMWF file, $bdfile, is available.
# If not we add the date and forecast length to the stage list
# Since the analysis should be requested with TYPE=an it is 
# treated in a separate MARS stage request.
#
# Ulf Andrae, SMHI, 2010
#

# Input/output files
$ifile = $ARGV[0] or die "Please give an input  file\n";
$ofile = $ARGV[1] or die "Please give an output file\n";

open FILE, "< $ifile" or die "Could not open $ifile\n";

# Initialis working variables
%dates = ();
%dates_00 = ();
%oper_hours = ();
%scda_hours = ();

@ensmbr = ();
$ensctrl = -1;

@non_scda_strategies = ('jb_ensemble','enda','eps_ec');
$do_scda = 1;
$is_ensemble = 0;

# Scan the bdstrategy file
while ( <FILE> ) {
 
 #
 # Only parse the boundary definition lines
 #
 if ( /STRATEGY:/  ) {
    
    # Extract the strategy
    @TMP = split(' ');
    $TMP[1] =~ s/ //g;

    if ( grep /$TMP[1]/,@non_scda_strategies) { $do_scda = 0 ; }
  
 } elsif ( /ENSMBR:/  ) {
    
    # Extract the ensemble member
    # the control member is handled separately
    @TMP = split(' ');
    $TMP[1] =~ s/ //g;
    $TMP[1] = $TMP[1]*1;
    if ( $TMP[1] > 0 ) { 
      unless ( grep /$TMP[1]/,@ensmbr) { push @ensmbr , $TMP[1] ; }
      $is_ensemble = 1;
    } elsif ( $TMP[1] eq 0 ) {
      $ensctrl = 0;
      $is_ensemble = 1;
    } ;
  
 } elsif ( /^[0-9]{3}\|/  ) {

    @TMP = split(' ');

    #
    # Extract file names and check for existance
    #

    $int_bdfile = $TMP[1];
    $bdfile     = $TMP[2];

#   Extract everything to make it more robust
    next if ( -s $int_bdfile );
    next if ( -s $bdfile );

    #
    # Extract date/time information and add to stage list
    #

    $date = $TMP[-6];
    $hh   = sprintf("%.2i",$TMP[-4]);
    $ll   = sprintf("%.3i",$TMP[-2]);

    # Treat forcecast length = 00 differently
    if ( $ll == 0 && ! $is_ensemble) {
      unless ( grep /$ll/,@{ $dates_00{$date} }) { push @{ $dates_00{$date} }, $ll; }
    } else {
      unless ( grep /$ll/,@{ $dates{$date} }) { push @{ $dates{$date} }, $ll; }
    }

    # Separate 00/12 and 06/18 following ECMWFs STREAM convention

    if ( ( $hh == 06 || $hh == 18 ) && $ENV{HOST_MODEL} eq "ifs" && $do_scda )  {
       unless ( grep /$hh/,@{ $scda_hours{$date} }) { push @{ $scda_hours{$date} }, $hh; }
    } else {
       unless ( grep /$hh/,@{ $oper_hours{$date} }) { push @{ $oper_hours{$date} }, $hh; }
    }

 }

}

#
# Build the MARS request
# first for LL > 0
#

@ensmbr = sort @ensmbr ;
if (scalar(@ensmbr) > 0 ) { $ensmbr = join("/", @ensmbr ); } ;

for $date ( sort keys %{dates} ) {
   $ll = join("/", @{ $dates{$date} });

   if ( exists ( $oper_hours{$date} ) ) {
      $hh = join("/", @{ $oper_hours{$date} } );
      $syscall="MARS_get_bd -c STAGE -d $date -h $hh -l $ll -s OPER -f $ofile -m $ensmbr";
      system($syscall);
      print "$syscall \n";
      if ( $ensctrl == 0 ) { 
	 $hh = join("/", @{ $oper_hours{$date} } );
	 $syscall="MARS_get_bd -c STAGE -d $date -h $hh -l $ll -s OPER -f $ofile -m $ensctrl";
	 system($syscall);
	 print "$syscall \n";
      }
   }
   if ( exists ( $scda_hours{$date} ) ) {
      $hh = join("/", @{ $scda_hours{$date} } );
      $syscall="MARS_get_bd -c STAGE -d $date -h $hh -l $ll -s SCDA -f $ofile \n";
      system($syscall);
      print "$syscall \n";
   }
}

#
# and second for LL=0
#

for $date ( sort keys %{dates_00} ) {
   $ll = join("/", @{ $dates_00{$date} } );
   
   if ( exists ( $oper_hours{$date} ) ) {
      $hh = join("/", @{ $oper_hours{$date} } );
      $syscall="MARS_get_bd -c STAGE -d $date -h $hh -l $ll -s OPER -f $ofile \n";
      system($syscall);
      print "$syscall \n";
   }
   if ( exists ( $scda_hours{$date} ) ) {
      $hh = join("/", @{ $scda_hours{$date} } );
      $syscall="MARS_get_bd -c STAGE -d $date -h $hh -l $ll -s SCDA -f $ofile \n";
      system($syscall);
      print "$syscall \n";
   }
}
