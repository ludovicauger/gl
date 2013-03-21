#!/usr/bin/perl -w

# Return list of valid output time steps according to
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
# Output_freq.pl NHISTS       = builds namelist variable NHISTS
# Output_freq.pl NSHISTS      = builds namelist variable NSHISTS
# Output_freq.pl NPOSTS       = builds namelist variable NPOSTS
# Output_freq.pl VERILIST     = returns VERITIMES list for full hours ( hour | time steps )
# Output_freq.pl TDF_VERILIST = returns VERITIMES list for full hours for tdf file ( hour based )
# Output_freq.pl OUTLIST      = returns combined output list ( hour | time steps )
# Output_freq.pl TDF_OUTLIST  = returns combined output list for tdf file ( hour based )
# Output_freq.pl POSTLIST     = returns post-processing list ( hour | time steps )
# Output_freq.pl TDF_POSTLIST = returns post-processing list for tdf file ( hour based )
# Output_freq.pl SFXLIST      = returns surfex output list   ( hour | time steps )
# Output_freq.pl PP N         = builds a list of valid output times 
#                               for individual Postpp call. N=hour. Returns ( hour | minutes )
# Output_freq.pl PP_TS N      = builds a list of valid output times 
#                               for individual Postpp call. N=hour. Returns ( hour | time steps )
# Output_freq.pl MG N         = builds a list of valid output times 
#                               for individual Makegrib call. N=hour. Returns ( hour | minutes )
# Output_freq.pl MG_TS N      = builds a list of valid output times 
#                               for individual Makegrib call. N=hour. Returns ( hour | time steps )
# Output_freq.pl VL N         = builds a list of valid verification times 
#                               for individual verification call. N=hour. Returns ( hour | minutes )
# Output_freq.pl VL_TS N      = builds a list of valid verification times 
#                               for individual verification call. N=hour. Returns ( hour | time steps )
#
# The routine prints out a list. If conditions can not be fullfilled the script returns blank
#  Explanation for N[XXX]TS:
#             1) if N[XXX]TS(0)=0 action if MOD(JSTEP,NFR[XXX])=0
#             2) if N[XXX]TS(0)>0 N[XXX]TS(0) significant numbers in
#                N[XXX]TS are then considered and:
#                action for JSTEP=N[XXX]TS(.)*NFR[XXX]
#             3) IF N[XXX]TS(0)<0
#                action for JSTEP=(N[XXX]TS(.)/DELTAT)*NFR[XXX]
#
# Method:
# The lists outlist, sfxlist, postlist and verilist are generated for the forecast scope and from the environment variables
# These list are processed for the user given options
#
# Return empty string if too few or many arguments
die("\n") if (( @ARGV == 0 ) || ( @ARGV > 2 ) );

$type="";
$time="";
$ll="";
if ( @ARGV > 0 ) { 
  $type  = $ARGV[0];
  # Return empty string if invalid option
  die("\n") unless ( ($type eq "NHISTS"   ) || ($type eq "NSHISTS"      ) || ($type eq "NPOSTS"      ) || 
                     ($type eq "VERILIST" ) || ($type eq "TDF_VERILIST" ) || ($type eq "OUTLIST"     ) ||
                     ($type eq "POSTLIST" ) || ($type eq "TDF_OUTLIST"  ) || ($type eq "TDF_POSTLIST") || 
                     ($type eq "SFXLIST"  ) || ($type eq "PP"           ) || ($type eq "MG"          ) || 
                     ($type eq "PP_TS"    ) || ($type eq "MG_TS"        ) || ($type eq "VL"          ) ||
                     ($type eq "VL_TS"    ) || ($type eq "MIN_VERI_DIFF"));
}

if ( ($type eq "TDF_OUTLIST" ) || ($type eq "TDF_POSTLIST" ) || ($type eq "TDF_VERILIST" ) ) {
  if ( @ARGV > 1 ) { $ll = $ARGV[1] ; } else { die "\n" ; } ;
} else {
   die("\n") unless ( $ENV{LL} );
   $ll = $ENV{LL} ;
   if ( @ARGV > 1 ) { $time = $ARGV[1]; }
} ;

# Check that necessary variables exist in environment
die("\n") unless ( $ENV{TFLAG} );
die("\n") unless ( $ENV{OUTINT} );
die("\n") unless ( $ENV{TSTEP});
die("\n") unless ( $ENV{SIMULATION_TYPE});
die("\n") unless ( $ENV{WRITUPTIMES});
die("\n") unless ( $ENV{SWRITUPTIMES});
die("\n") unless ( $ENV{PWRITUPTIMES});
die("\n") unless ( $ENV{VERITIMES});
die("\n") unless ( $ENV{VERIFY});
die("\n") if ( 3600 % $ENV{TSTEP} != 0 );
die("\n") if ( $ENV{TSTEP} <= 0 );

$SURFEXOUTPUT=$ENV{SURFEXOUTPUT};
$SURFEXOUTPUT="" unless ( $ENV{SURFEXOUTPUT} );

# Settings for hourly based and minute (time-step) based output
if ( $ENV{TFLAG} eq "min" ) {
  $sign="";
  $fcll=$ENV{LL}*3600/$ENV{TSTEP};                 # time-step of LL 
  $fcll2=$ENV{LL}*60;                              # LL in minutes
} else {
  $sign="-";
  $fcll=$ll ;
  $fcll2=$ll ;
}
# Remove leading zeros
$fcll =~ s/^0+$fcll//;
$fcll2 =~ s/^0+$fcll2//;

#
# CREATE LISTS BASED INDIVIDUALLY FROM WRITUPTIMES, SWRITUPTIMES, PWRITUPTIMES and VERITIMES
# OR FROM REGULAR OUTPUT INTERVAL
#

# Historic files
$histlist="";
if ( $ENV{OUTINT} > 0 ) {
  # Build HISTLIST based on the regular output given by OUTINT.
  $step=$ENV{OUTINT};
  if ( $ENV{TFLAG} eq "min" ) {
    # OUTINT * TSTEP  must be a whole minute otherwise it makes no sense to continue
    die("\n") if (( $ENV{OUTINT} * $ENV{TSTEP} ) % 60 != 0  );
    # TSTEP should be a factor of OUTINT*60 
    die("\n") if (( $ENV{OUTINT} * 60 ) % $ENV{TSTEP} != 0 );
    $step=($ENV{OUTINT}*60)/$ENV{TSTEP};
  } 
  $histlist="";
  for ( $ii=0; $ii<$fcll; $ii=$ii+$step ) {
    # If TFLAG=min can only write full minutes 
    if ( $ENV{TFLAG} eq "min" ) {
      if ( ($ii * 60 ) % 60 == 0 ) {
        # remove leading zeros
        $ii =~ s/^0+$ii//;
        $histlist="$histlist $ii";
      }
    } else {
      $histlist="$histlist $ii";
    }
  }
} else {
  # Create an uniqe list of times inside the forecast scope for historic files
  # histlist is based on WRITUPTIMES 
  $last_written=-99;
  @hhlist = split(' ',$ENV{WRITUPTIMES});
  $histlist="";
  for ( $ii=0; $ii<@hhlist; $ii++ ) {
    $hh=$hhlist[$ii];
    if ( $hh <= $fcll2 ) {
      # remove leading zeros
      $hh =~ s/^0+$hh//;
      # Can only write output for integers of time steps for minutely output. 
      if ( $ENV{TFLAG} eq "min" ) {
        # Only write output for whole minutes
        if ( ($hh*60) % $ENV{TSTEP} == 0 ) {
          $hh=$hh*60/$ENV{TSTEP};
          # remove leading zeros
          $hh =~ s/^0+$hh//;
        } else {
          # Setting tmp_highest to last_value means it will not be written
          $hh=$last_written;
        }
      }
      # Only write steps that are not written to outlist previously. Can happen with TFLAG=min if poor user input
      if ( $hh != $last_written ) {
        if ( $last_written == -99 ) {
          $histlist="$hh";
        } else {
          $histlist=$histlist." ".$hh;
        }
        $last_written=$hh;
      }
    }
  }
}

# Surfex files
$sfxlist="";
if ( $ENV{SFXOUTINT} > 0 ) {
  # Build SFXLIST based on the regular output given by SFXOUTINT.
  $sfxlist="";
  if ( $SURFEXOUTPUT ne "none" ) {
    $step=$ENV{SFXOUTINT};
    if ( $ENV{TFLAG} eq "min" ) {
      # SFXOUTINT * TSTEP  must be a whole minute otherwise it makes no sense to continue
      die("\n") if (( $ENV{SFXOUTINT} * $ENV{TSTEP} ) % 60 != 0  );
      # TSTEP should be a factor of SFXOUTINT*60 
      die("\n") if (( $ENV{SFXOUTINT} * 60 ) % $ENV{TSTEP} != 0 );
      $step=($ENV{SFXOUTINT}*60)/$ENV{TSTEP};
    } 
    $sfxlist="";
    for ( $ii=0; $ii<$fcll; $ii=$ii+$step ) {
      # If TFLAG=min can only write full minutes 
      if ( $ENV{TFLAG} eq "min" ) {
        if ( ($ii * 60 ) % 60 == 0 ) {
          # remove leading zeros
          $ii =~ s/^0+$ii//;
          $sfxlist="$sfxlist $ii";
        }
      } else {
        $sfxlist="$sfxlist $ii";
      }
    }
    # Make sure we write the last surfex file
    if ( $ENV{SIMULATION_TYPE} eq "climate" ) { $sfxlist=$sfxlist." ".$fcll ; }
  }
} else {
  # Create an uniqe list of surfex output times inside the forecast scope
  # SURFEX output list based on SWRITUPTIMES 
  $last_written=-99;
  @sslist = split(' ',$ENV{SWRITUPTIMES});
  $sfxlist="";

  if ( $SURFEXOUTPUT ne "none" ) {
    for ( $ii=0; $ii<@sslist; $ii++ ) {
      $ss=$sslist[$ii];
      # remove leading zeros
      $ss =~ s/^0+$ss//;
      if ( $ss >= 0 && $ss <= $fcll2 ) {
        # Can only write output for integers of time steps for minutely output. 
        if ( $ENV{TFLAG} eq "min" ) {
          # Only write output for whole minutes
          if ( ($ss*60) % $ENV{TSTEP} == 0 ) {
            $ss=$ss*60/$ENV{TSTEP};
            # remove leading zeros
            $ss =~ s/^0+$ss//;
          } else {
            # Setting tmp_highest to last_value means it will not be written
            $ss=$last_written;
          }
        }
        # Only write steps that are not written to outlist previously. Can happen with TFLAG=min if poor user input
        if ( $ss != $last_written ) {
          if ( $last_written == -99 ) {
            $sfxlist="$ss";
          } else {
            $sfxlist=$sfxlist." ".$ss;
          }
          $last_written=$ss;
        }
      }
    }  
    # Make sure we write the last surfex file
    if ( $ENV{SIMULATION_TYPE} eq "climate" ) { $sfxlist=$sfxlist." ".$fcll ; }
  }
}

# Post-processed files
$postlist="";
if ( $ENV{FPOUTINT} > 0 ) {
  # Build POSTLIST based on the regular output given by FPOUTINT.
  $step=$ENV{FPOUTINT};
  if ( $ENV{TFLAG} eq "min" ) {
    # SFXOUTINT * TSTEP  must be a whole minute otherwise it makes no sense to continue
    die("\n") if (( $ENV{FPOUTINT} * $ENV{TSTEP} ) % 60 != 0  );
    # TSTEP should be a factor of FPOUTINT*60 
    die("\n") if (( $ENV{FPOUTINT} * 60 ) % $ENV{TSTEP} != 0 );
    $step=($ENV{FPOUTINT}*60)/$ENV{TSTEP};
  } 
  $postlist="";
  for ( $ii=0; $ii<$fcll; $ii=$ii+$step ) {
    # If TFLAG=min can only write full minutes 
    if ( $ENV{TFLAG} eq "min" ) {
      if ( ($ii * 60 ) % 60 == 0 ) {
        # remove leading zeros
        $ii =~ s/^0+$ii//;
        $postlist="$postlist $ii";
      }
    } else {
      $postlist="$postlist $ii";
    }
  }
} else {
  # Create an uniqe list of post-processing times inside the forecast scope
  # postlist is based on PWRITUPTIMES 
  $last_written=-99;
  @pplist = split(' ',$ENV{PWRITUPTIMES});
  $postlist="";
  for ( $ii=0; $ii<@pplist; $ii++ ) {
    $pp=$pplist[$ii];
    # remove leading zeros
    $pp =~ s/^0+$pp//;
    if ( $pp >= 0 && $pp <= $fcll2 ) {
      # Can only write output for integers of time steps for minutely output.
      if ( $ENV{TFLAG} eq "min" ) {
        # Only write output for whole minutes
        if ( ($pp*60) % $ENV{TSTEP} == 0 ) {
          $pp=$pp*60/$ENV{TSTEP};
          # remove leading zeros
          $pp =~ s/^0+$pp//;
        } else {
          # Setting tmp_highest to last_value means it will not be written
          $pp=$last_written;
        }
      }
      # Only write steps that are not written to outlist previously. Can happen with TFLAG=min if poor user input
      if ( $pp != $last_written ) {
        if ( $last_written == -99 ) {
          $postlist="$pp";
        } else {
          $postlist=$postlist." ".$pp;
        }
        $last_written=$pp;
      }
    }
  }
}

$verilist="";
# Verification files
if ( $ENV{VVOUTINT} > 0 and $ENV{VERIFY} eq "yes" ) {
  # Build VERILIST based on the regular output given by VVOUTINT.
  $step=$ENV{VVOUTINT};
  if ( $ENV{TFLAG} eq "min" ) {
    # VFOUTINT * TSTEP  must be a whole minute otherwise it makes no sense to continue
    die("\n") if (( $ENV{VVOUTINT} * $ENV{TSTEP} ) % 60 != 0  );
    # TSTEP should be a factor of VVOUTINT*60 
    die("\n") if (( $ENV{VVOUTINT} * 60 ) % $ENV{TSTEP} != 0 );
    $step=($ENV{VVOUTINT}*60)/$ENV{TSTEP};
  } 
  $verilist="";
  for ( $ii=0; $ii<$fcll; $ii=$ii+$step ) {
    # If TFLAG=min can only write full minutes 
    if ( $ENV{TFLAG} eq "min" ) {
      if ( ($ii * 60 ) % 60 == 0 ) {
        # remove leading zeros
        $ii =~ s/^0+$ii//;
        $verilist="$verilist $ii";
      }
    } else {
      $verilist="$verilist $ii";
    }
  }
} elsif ( $ENV{VERIFY} eq "yes" ) {
  # Create an uniqe list of verification times inside the forecast scope
  # verilist is based on VERITIMES 
  $last_written=-99;
  @vvlist = split(' ',$ENV{VERITIMES});
  $verilist="";
  for ( $ii=0; $ii<@vvlist; $ii++ ) {
    $vv=$vvlist[$ii];
    # remove leading zeros
    $vv =~ s/^0+$vv//;
    if ( $vv <= $fcll2 ) {
      # Can only write output for integers of time steps for minutely output. 
      if ( $ENV{TFLAG} eq "min" ) {
        # Only write output for whole minutes
        if ( ($vv*60) % $ENV{TSTEP} == 0 ) {
          $vv=$vv*60/$ENV{TSTEP};
          # remove leading zeros
          $vv =~ s/^0+$vv//;
        } else {
          # Setting tmp_highest to last_value means it will not be written
          $vv=$last_written;
        }
      }
      # Only write steps that are not written to outlist previously. Can happen with TFLAG=min if poor user input
      if ( $vv != $last_written ) {
        if ( $last_written == -99 ) {
          $verilist="$vv";
        } else {
          $verilist=$verilist." ".$vv;
        }
        $last_written=$vv;
      }
    }
  }
}

# Merging WRITUPTIMES, PWRITUPTIMES & VERITIMES to $outlist
# $fcll is always included because the listener listens to when history files are written.
# PWRITUPTIMES is only added if offline fullpos is used
$WRITUPTIMES="";
$PWRITUPTIMES="";
$VERITIMES="";
$WRITUPTIMES=$histlist;
$PWRITUPTIMES=$postlist;
$VERITIMES=$verilist;

$outlist=$fcll;
$last_written=$outlist;
$highest=$fcll2;
while ( $highest != -1 ) {
  $tmp_highest=-1;
  @fflist = split(' ',$WRITUPTIMES);
  for ( $ii=0; $ii<@fflist; $ii++ ) {
    $ff=$fflist[$ii];
    if ( $ff > $tmp_highest && $ff < $highest && $ff >= 0 ) {
      $tmp_highest=$ff;
    }
  }
  # Don't need this file in $outlist if it written inline
  if (( $ENV{'POSTP'} eq "offline" ) or ( $ENV{'POSTP'} eq "both" )){
    @pplist = split(' ',$PWRITUPTIMES);
    for ( $ii=0; $ii<@pplist; $ii++ ) {
      $pp=$pplist[$ii];
      if ( $pp > $tmp_highest && $pp < $highest && $pp >= 0 ) {
        $tmp_highest=$pp;
      }
    }
  }
  # Only if we want to verify
  if ( $ENV{'VERIFY'} eq "yes" ) {
    @vvlist = split(' ',$VERITIMES);
    for ( $ii=0; $ii<@vvlist; $ii++ ) {
      $vv=$vvlist[$ii];
      if ( $vv > $tmp_highest && $vv < $highest && $vv >= 0 ) {
        $tmp_highest=$vv;
      }
    }
  }
  if ( $tmp_highest == -1 ) {
    $highest=-1;
  } else {
    # remove leading zeros.
    $tmp_highest =~ s/^0+$tmp_highest//;
    $highest=$tmp_highest;

    # Only write steps that are not written to outlist previously. 
    if ( $tmp_highest != $last_written ) {
      $outlist="$tmp_highest $outlist";
      $last_written=$tmp_highest;
    }
  }
}

###########################################################################################
###########################################################################################
#
#  HERE YOU CAN DEFINE NEW VARIABLES
#
###########################################################################################
###########################################################################################

#
# Print OUTLIST. The list of hours (time steps if TFLAG=min) that should be written
#
if (( $type eq "OUTLIST" ) || ( $type eq "TDF_OUTLIST" ) ){

 if ( $type eq "OUTLIST" ) {

   print "$outlist\n";

 } elsif ( $type eq "TDF_OUTLIST" ) {
   # The tdf file needs whole hours that should processed.
   # Must loop all values and generate a list for hours if TFLAG=min 
   if ( $ENV{TFLAG} eq "min" ) {
     $last_written=-99;
     $tdf_outlist="";
     @tmp=split(' ',$outlist);
     for ( $ii=0; $ii<@tmp; $ii++ ){
       $ww=$tmp[$ii];
       # This corresponds to the following hour if exact hour
       if ( (( $ww * $ENV{TSTEP} ) % 3600 ) == 0 ) {
         $ww=int(( $ww * $ENV{TSTEP} ) / 3600. );
       # hour + 1 if not exact
       } else {
         $ww=int(( $ww * $ENV{TSTEP} ) / 3600. );
         $ww++;
       }
       # If this hour is not already processed, add it to tdf_outlist
       if ( $ww != $last_written ) { 
         $ww = $ww * 1 ;
         $tdf_outlist=$tdf_outlist. $ww." ";
         $last_written=$ww;
       }
     }
     print "$tdf_outlist\n";
   } else {
     print "$outlist\n";
   }
 }
}

#
# Print SFXLIST. The list of hours ( time steps if TFLAG=min) that should be written
#
if ( $type eq "SFXLIST" ) {
 print "$sfxlist\n";
}

#
# Print POSTLIST. The list of hours ( time steps if TFLAG=min) that should be post-processed
#
if (( $type eq "POSTLIST" ) || ( $type eq "TDF_POSTLIST" )) {
  if ( $type eq "POSTLIST" ) {
    print "$postlist\n";
  } elsif ( $type eq "TDF_POSTLIST" ) {
    # The tdf file needs whole hours that should be processed.
    # Must loop all values and generate a list for hours if TFLAG=min 
    if ( $ENV{TFLAG} eq "min" ) {
      $last_written=-99;
      $tdf_postlist="";
      @tmp=split(' ',$postlist);
      for ( $ii=0; $ii<@tmp; $ii++ ){
        $pp=$tmp[$ii];
        # This corresponds to the following hour if not exact hour
        if ( (( $pp * $ENV{TSTEP} ) % 3600 ) == 0 ) {
          $pp=int(( $pp * $ENV{TSTEP} ) / 3600. );
          # hour + 1 if not exact
        } else {
          $pp=int(( $pp * $ENV{TSTEP} ) / 3600. );
          $pp++;
        }
        # If this hour is not already processed, add it to tdf_outlist
        if ( $pp != $last_written ) {
          $pp = $pp * 1 ;
          $tdf_postlist=$tdf_postlist. $pp." ";
          $last_written=$pp;
        }
      }
      print "$tdf_postlist\n";
    } else {
      print "$postlist\n";
    }
  }
}

#
# Define and print namelist variable NHISTS
#
if ( $type eq "NHISTS" ) {
  @tmp=split(' ',$outlist);
  $size=@tmp;
  $nhists="$sign"."$size".",";
  if ( @tmp > 0 ) {
    for ( $ii=0; $ii<$size-1; $ii++ ) { $nhists=$nhists.$sign.$tmp[$ii].","; }
    $nhists=$nhists.$sign.$tmp[$size-1];
  }
  print "$nhists\n";
}

#
# Define and print namelist variable NPOSTS
#
if ( $type eq "NPOSTS" ) {
  @tmp=split(' ',$postlist);
  $size=@tmp;
  $nposts="$sign"."$size".",";
  if ( @tmp > 0 ) {
    for ( $ii=0; $ii<$size-1; $ii++ ) { $nposts=$nposts.$sign.$tmp[$ii].","; }
    $nposts=$nposts.$sign.$tmp[$size-1];
  }
  print "$nposts\n";
}


#
# Define and print namelist variable NSHISTS
#
if ( $type eq "NSHISTS" ) {
  if ( $SURFEXOUTPUT eq "none" ) {
    $last=$fcll+1;
    $nshists=$sign."1,".$sign.$last;
  } else {
    @tmp = split(' ',$sfxlist);
    $size=@tmp;
    $nshists="$sign"."$size".",";
    if ( @tmp > 0 ) {
      for ( $ii=0; $ii<$size-1; $ii++ ) { $nshists=$nshists.$sign.$tmp[$ii].","; }
      $nshists=$nshists.$sign.$tmp[$size-1];
    }
  }
  print "$nshists\n";
}

#
# Define hour based list VERITIMES
#
# If minute based output is requested then verification is
# done only on full hours. 
# TDF_VERILIST is at the moment same as 
# VERILIST but with output in hours.

if ( ( $type eq "VERILIST" ) || ( $type eq "TDF_VERILIST" ) || ( $type eq "MIN_VERI_DIFF" ) ){

  $min_veri_diff=999 ;
  $veritimes="";
  @tmp=split(' ',$verilist);
  if ( $ENV{TFLAG} eq "min" ) {
    $i=0 ;
    foreach ( @tmp ) {
      # Convert from time step to minute 
      $vv=$_*$ENV{TSTEP}/60;
      # Only if full hour do verification
      if ( ( $vv % 60 ) == 0  ) {
        if ( $type eq "VERILIST" ) {
          $vv_hour=$vv*60/$ENV{TSTEP};
        } elsif ( ( $type eq "TDF_VERILIST" ) || ( $type eq "MIN_VERI_DIFF" ) ) {
          $vv_hour=$vv*60/3600;
          if ( $i == 0 ) {
             $vv_hour_last = $vv_hour ;
          } else {
             $tmp = $vv_hour - $vv_hour_last ;
             if ( ($tmp) < $min_veri_diff ) { $min_veri_diff = $tmp } ;
             $vv_hour_last = $vv_hour ;
          } ;
        }
        $veritimes=$veritimes.$vv_hour." ";
      }
      $i++ ;
    }
  } else {
    $i=0 ;
    foreach ( @tmp ) { 
      $vv=$_;
      if ( $type eq "TDF_VERILIST" ) { $vv = $vv * 1 ; } ;
      $veritimes=$veritimes.$vv." ";
      if ( $i == 0 ) {
         $vv_hour_last = $_ ;
      } else {
         $tmp = $_ - $vv_hour_last ;
         if ( ($tmp) < $min_veri_diff ) { $min_veri_diff = $tmp } ;
         $vv_hour_last = $_ ;
      } ;
      $i++ ;
    }
  }
  if ( $type eq "MIN_VERI_DIFF"  ){
     print "$min_veri_diff\n";
  } else {
     print "$veritimes\n";
  }
}

#
# Define PP list containg all the times needed to be postprocessed
# between the time window N-1 - N h. Returning output hour or number of time steps if TFLAG=min
#

if ( ( $type eq "PP" ) || ( $type eq "PP_TS") ) {

  if ( $time ne "" ){
    @pplist=split(' ',$postlist);
    if ( $ENV{TFLAG} eq "min" ) {
      foreach ( @pplist ) { $_=$_*$ENV{TSTEP}/60; }
      $pp_start=($time-1)*60; 
      $pp_end=($time)*60;
    } else {
      $pp_start=($time-1); 
      $pp_end=$time;
    }
    $pp="";
    foreach ( @pplist ) { 
      $p=$_;
      if ( $p > $pp_start && $p <= $pp_end ) {
        # If minutely output, check what the user wants back
        if ( $ENV{TFLAG} eq "min" ) {
          if ( $type eq "PP_TS" ) {
            $p=$p*60/$ENV{TSTEP};
            $pp=$pp.$p." ";
          } elsif ( $type eq "PP" ) {
            $pp=$pp.$p." ";
          } else {
            $pp="";
          }
        # Hourly output is always hour
        }else{
          $pp=$pp.$p." ";
        }
      }
    }
    print "$pp\n";

  } else {
    print "\n";
  }
}

#
# Define MG list containg all the times between the time window N-1 - N h
# where grib conversion is needed. 
# MG_TS: Returning output hour or number of time steps if TFLAG=min
#    MG: Returning output hour or minutes if TFLAG=min
#

if (( $type eq "MG" ) || ( $type eq "MG_TS" )) {

  if ( $time ne "" ) {

    @mglist = split(' ',$outlist);
    if ( $ENV{TFLAG} eq "min" ) { 
      # mglist from t-step to min
      foreach ( @mglist ) { $_=$_*$ENV{TSTEP}/60; }
      $mg_start=($time - 1 )*60; 
      $mg_end=($time)*60;
    } else {
      $mg_start=($time - 1); 
      $mg_end=$time;
    }
    $mg="";
    foreach ( @mglist ) { 
      $m=$_;
      if ( $m > $mg_start && $m <= $mg_end ) {
        # If minutely output, check what the user wants back
        if ( $ENV{TFLAG} eq "min" ) {
          if ( $type eq "MG_TS" ) {
            $m=$m*60/$ENV{TSTEP};
            $mg=$mg.$m." ";
          } elsif ( $type eq "MG" ) {
            $mg=$mg.$m." ";
          } else {
            $mg="";
          }
        # Hourly output is always hour
        }else{
          $mg=$mg.$m." ";
        }
      }
    }
    print "$mg\n";

  } else { 
    print "\n";
  }
}

#
# Define VL list containg all the times between the time window N-1 - N h
# where verification can be done is needed. 
# VL_TS: Returning output hour or number of time steps if TFLAG=min
#    VL: Returning output hour or minutes if TFLAG=min
#

if (( $type eq "VL" ) || ( $type eq "VL_TS" )) {

  if ( $time ne "" ) {

    @vvlist = split(' ',$verilist);
    if ( $ENV{TFLAG} eq "min" ) {
      # vvlist from t-step to min
      foreach ( @vvlist ) { $_=$_*$ENV{TSTEP}/60; }
      $vv_start=($time - 1 )*60;
      $vv_end=($time)*60;
    } else {
      $vv_start=($time - 1);
      $vv_end=$time;
    }
    $vv="";
    foreach ( @vvlist ) {
      $v=$_;
      if ( $v > $vv_start && $v <= $vv_end ) {
        # If minutely output, check what the user wants back
        if ( $ENV{TFLAG} eq "min" ) {
          if ( $type eq "VL_TS" ) {
            if ( ( $v % 60 ) == 0  ) {
              $v=$v*60/$ENV{TSTEP};
              $vv=$vv.$v." ";
            }
          } elsif ( $type eq "VL" ) {
            if ( ( $v % 60 ) == 0  ) { $vv=$vv.$v." "; }
          } else {
            $vv="";
          }
        # Hourly output is always hour
        }else{
          $vv=$vv.$v." ";
        }
      }
    }
    print "$vv\n";

  } else {
    print "\n";
  }
}

