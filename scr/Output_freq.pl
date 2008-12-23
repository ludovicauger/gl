#!/usr/bin/perl -w

# Return list of valid output time stepas according
# the following HARMONIE environment variables.
#
# TSTEP        = time step [s]
# LL           = forecast length [h]
# TFLAG        = output time described based on hours or minutes
# WRITUPTIMES  = output for history files
# SWRITUPTIMES = output for surfex files
# PWRITUPTIMES = output for postprocessed files
# VERITIMES    = output for verification
# OUTINT       = regular output interval (overrides WRITUPTIMES lists)
# SURFEXOUTPUT = surfex output type.
#
# Usage:
#
# Output_freq.pl NHISTS = builds namelist variable NHISTS
# Output_freq.pl NSHISTS = builds namelist variable NSHISTS
# Output_freq.pl VERITIMES = returns VERITIMES list ( hour based )
# Output_freq.pl OUTLIST = returns combined output list ( hour | time steps )
# Output_freq.pl SFXLIST = returns surfex output list ( hour | time steps )
# Output_freq.pl PP N = builds a list of valid output times 
#                       for individual Postpp call. N=hour
# Output_freq.pl MG N = builds a list of valid output times 
#                       for individual Makegrib call. N=hour


$type  ="" ;
$time ="" ;

if ( $ARGV[0] ) { $type  = $ARGV[0] ; } ;
if ( $ARGV[1] ) { $time = $ARGV[1] ; } ;

# Settings for hourly based and minute (time-step) based output
if ( $ENV{TFLAG} eq "min" ) {
  $sign="";
  $fcll=$ENV{LL}*3600/$ENV{TSTEP};     # time-step of LL 
  $fcll2=$ENV{LL}*60;                  # LL in minutes
  $step=$ENV{OUTINT}*60/$ENV{TSTEP};   # OUTINT in time-steps
} else {
  $sign="-";
  $fcll=$ENV{LL};
  $fcll2=$ENV{LL};
  $step=$ENV{OUTINT};                  # OUTINT in h
}

#
# Define OUTLIST and SFXLIST based on predefined lists or
# regular output interval
#

if ( $ENV{OUTINT} > 0 ) {

 # Build OUTLIST, SFXLIST based on the regular output given by OUTINT
 $outlist="";
 $sfxlist="";
 for ( $ii=0; $ii<$fcll; $ii=$ii+$step ) {
   $outlist="$outlist $ii";
   if ( $ii != 0 ) { $sfxlist=$sfxlist." ".$ii; }
 }
 $outlist="$outlist $fcll";
 $sfxlist="$sfxlist $fcll";
 @pplist = split(' ',$outlist);
 @vvlist = split(' ',$outlist);

 if ( $ENV{TFLAG} eq "min" ) { # pplist and vvlist from t-step to min
   foreach ( @pplist ) { $_=$_*$ENV{TSTEP}/60; }
   foreach ( @vvlist ) { $_=$_*$ENV{TSTEP}/60; }
 }

} else {

 # Merging WRITUPTIMES, PWRITUPTIMES & VERITIMES to OUTLIST.
 # $fcll is always included because the listener
 # listens to when history files are written.
 $outlist=$fcll;
 $highest=$fcll2;
 while ( $highest != -1 ) {
   $tmp_highest=-1;
   @fflist = split(' ',$ENV{WRITUPTIMES});
   for ( $ii=0; $ii<@fflist; $ii++ ) {
     $ff=$fflist[$ii];
     if ( $ff > $tmp_highest && $ff < $highest && $ff >= 0 ) {
       $tmp_highest=$ff;
     }
   }
   @pplist = split(' ',$ENV{PWRITUPTIMES});
   for ( $ii=0; $ii<@pplist; $ii++ ) {
     $pp=$pplist[$ii];
     if ( $pp > $tmp_highest && $pp < $highest && $pp >= 0 ) {
       $tmp_highest=$pp;
     }
   }
   @vvlist = split(' ',$ENV{VERITIMES});
   for ( $ii=0; $ii<@vvlist; $ii++ ) {
     $vv=$vvlist[$ii];
     if ( $vv > $tmp_highest && $vv < $highest && $vv >= 0 ) {
       $tmp_highest=$vv;
     }
   }

   if ( $tmp_highest == -1 ) {
     $highest=-1;
   } else {
       # remove leading zeros.
       if ( $tmp_highest != 0 ) { 
         $tmp_highest =~ s/^0+//;
       } else {
         $tmp_highest =~ s/^0+//;
         $tmp_highest =~ s/^$/0/;
       }
       $highest=$tmp_highest;
       if ( $ENV{TFLAG} eq "min" ) {
         $outlist=$tmp_highest*60/$ENV{TSTEP}." ".$outlist;
       } else {
         $outlist="$tmp_highest $outlist";
       }
   }
 }

# SURFEX output list based on SWRITUPTIMES 
 $sfxlist="";
 @sslist = split(' ',$ENV{SWRITUPTIMES});
 for ( $ii=0; $ii<@sslist; $ii++ ) {
   $ss=$sslist[$ii];
   if ( $ss != 0 && $ss <= $fcll2 ) {
   # remove leading zeros
   $ss =~ s/^0+//;
     if ( $ENV{TFLAG} eq "min" ) {
       $sfxlist=$sfxlist." ".$ss*60/$ENV{TSTEP}
     } else {
       $sfxlist=$sfxlist." ".$ss;
     }
   }
 }

}

#
# Print OUTLIST
#
if ( $type eq "OUTLIST" ) {
 print "$outlist\n";
}

#
# Print SFXLIST
#
if ( $type eq "SFXLIST" ) {
 print "$sfxlist\n";
}


#
# Define and print namelist variable NHISTS
#
if ( $type eq "NHISTS" ) {

  @tmp=split(' ',$outlist);
  $size=@tmp;
  $nhists="$sign"."$size".",";
  for ( $ii=0; $ii<$size; $ii++ ) { $nhists=$nhists.$sign.$tmp[$ii].","; }

  print "$nhists\n";

}

#
# Define and print namelist variable NSHISTS
#
if ( $type eq "NSHISTS" ) {

  if ( $ENV{SURFEXOUTPUT} eq "none" ) {
    $last=$fcll+1;
    $nshists=$sign."1,".$sign.$last;
  } else {

    @tmp=split(' ',$sfxlist);
    $size=@tmp;
    $nshists="$sign"."$size".",";
    for ( $ii=0; $ii<$size; $ii++ ) { $nshists=$nshists.$sign.$tmp[$ii].","; }

  }

  print "$nshists\n";

}

#
# Define hour based list VERITIMES
#
# If minute based output is requested then verification is
# done only on full hours.

if ( $type eq "VERITIMES" ) {

  if ( $ENV{TFLAG} eq "min" ) {

    $veritimes="";
    foreach ( @vvlist ) { 
      $vv=$_;
      # remove leading zeros.
      if ( $vv != 0 ) { 
          $vv =~ s/^0+//;

      } else {

          $vv = 0;
      }
      $vvhour=$vv/60.;
      $fullhour=int($vvhour);
      if ( $vvhour eq $fullhour ) { $veritimes=$veritimes.$vvhour." "; }

    }

  } else {

    $veritimes="";
    foreach ( @vvlist ) { 
      $vv=$_;
      # remove leading zeros.
      if ( $vv != 0 ) { 
          $vv =~ s/^0+//;
      } else {
          $vv = 0;
      }
      $veritimes=$veritimes.$vv." ";
    }


  }

  print "$veritimes\n";

}

#
# Define PP list containg all the times needed to be postprocessed
# between the time window N - N+1 h
#

if ( $type eq "PP" ) {

  # remove leading zeros.
  if ( $time != 0 ) { 
    $time =~ s/^0+//;
  } else {
    $time = 0;
  }

  if ( $ENV{TFLAG} eq "min" ) {
    $pp_start=$time*60;
    $pp_end=($time+1)*60;
  } else {
    $pp_start=$time;
    $pp_end=$time+1;
  }

  $pp="";
  foreach ( @pplist ) { 
    $p=$_;
    # remove leading zeros.
    if ( $p != 0 ) { 
      $p =~ s/^0+//;
    } else {
      $p = 0;
    }
    if ( $p >= $pp_start && $p < $pp_end ) { 
      if ( $ENV{TFLAG} eq "min" ) {
        $pp=$pp.$p*60/$ENV{TSTEP}." ";
      } else {
        $pp=$pp.$p." ";
      }
    }
  }

  print "$pp\n";

}

#
# Define MG list containg all the times between the time window N - N+1 h
# where grib conversion is needed
#

if ( $type eq "MG" ) {

  # remove leading zeros.
  if ( $time != 0 ) {
    $time =~ s/^0+//;
  } else {
    $time = 0;
  }

  @mglist = split(' ',$outlist);

  if ( $ENV{TFLAG} eq "min" ) { # mglist from t-step to min
    foreach ( @mglist ) { $_=$_*$ENV{TSTEP}/60; }
  }

  if ( $ENV{TFLAG} eq "min" ) {
    $mg_start=$time*60;
    $mg_end=($time+1)*60;
  } else {
    $mg_start=$time;
    $mg_end=$time+1;
  }

  $mg="";
  foreach ( @mglist ) { 
    $m=$_;
    if ( $m >= $mg_start && $m < $mg_end ) { 
      if ( $ENV{TFLAG} eq "min" ) {
        $mg=$mg.$m*60/$ENV{TSTEP}." ";
      } else {
        $mg=$mg.$m." ";
      }
    }
  }

  print "$mg\n";

}


