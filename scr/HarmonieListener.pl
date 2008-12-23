#
# Listener for HARMONIE output
#
# HarmmonieListener.pl: `listens' to a signal file until the last time stamp (Format="XXXX") from an experiment is found.
# For every time step which is $WRITUPTIMES the history file is kept.
# For every time step which is $PWRITUPTIMES the history file is post-processed with the subroutine Postproc
# If $OUTINT>0 then regular output interval OUTINT is used instead of WRITUPTIMES
#
# The Listener must be called with a signal file (fc_signals) and a DTG. 
# With two optional arguments you can force the listener to listen to a range of the forecast times (possibly only one time)
# The time out time of the routine is set in the variable $patience
#
# author: Trygve Aspelien

die "Usage $0: SIGNALFILE DTG [FC_HOUR_START] [FC_HOUR_END]\n" if ( scalar @ARGV < 2 || scalar @ARGV > 4 );
$SIGNAL = shift @ARGV;
$DTG = shift @ARGV;
if (@ARGV > 0) { $FC_HOUR_START = shift @ARGV; print $FC_HOUR_START."\n";}
if (@ARGV > 0) { $FC_HOUR_STOP = shift @ARGV; print $FC_HOUR_STOP."\n";}


($Y,$M,$D,$H) = ($DTG =~ /^(\d{4})(\d\d)(\d\d)(\d\d)$/);
die "$0: FATAL ERROR, Bad DTG '$DTG'\n" unless ($Y and $M and $D);

############# USER DEFINED SETTINGS ###############################
# The patience in seconds before the listener times out
my $patience=3600;
# The time to sleep between each listening
my $sleep = 2;
my $ALAPREFIX="ICMSH";

###################################################################

# Sanity tests:
if (!defined($ENV{EXP})) {die("ERROR: No experiment is set");}
if (!defined($ENV{CYCLEDIR})) {die("ERROR: No cycle dir is set");}
if (!defined($ENV{LL})) {die("ERROR: No forecast length is set");}
if (!defined($ENV{CNMEXP})) {die("ERROR: No model name set");}
#if (!defined($ENV{WRITUPTIMES})) {print "WARNING: No history files are saved. WRITUPTIMES is not defined";}
#if (!defined($ENV{PWRITUPTIMES})) {print "WARNING: No history files are post-processed. PWRITUPTIMES is not defined";}

# Setting working variables from environment
my $WRITUPTIMES=$ENV{WRITUPTIMES};
my $PWRITUPTIMES=$ENV{PWRITUPTIMES};
my $outint       = $ENV{OUTINT};
my $tflag       = $ENV{TFLAG};
my $tstep       = $ENV{TSTEP};
my $exp          = $ENV{EXP};
my $cycledir     = $ENV{CYCLEDIR};
my $proglength   = $ENV{LL};
my @writuptimes  = split(/ /,$WRITUPTIMES);
my @pwrituptimes = split(/ /,$PWRITUPTIMES);

print "Listener has started at ".scalar(localtime())."\n";
print "Experiment: ".$exp."\n";
print "Listening for signal file: ".$SIGNAL."\n";
print "Cycle directory is: ".$cycledir."\n";

system("ls -l; pwd");

# Setting variables for listening to a range of forecasts (possibly one) or all forecast times
if (defined $FC_HOUR_START){
  if ($FC_HOUR_START > $proglength) {die("ERROR: \$FC_HOUR_START=".$FC_HOUR_START.", is larger than LL=".$proglength);}
  $fc_start=$FC_HOUR_START;
  if(defined $FC_HOUR_STOP) {
    if ($FC_HOUR_STOP < 0) {die("ERROR: \$FC_HOUR_STOP=".$FC_HOUR_STOP.", is negative!");}
    $fc_stop=$FC_HOUR_STOP;
  }else{
    $fc_stop=$proglength;
  }
  print "\nListening for forcast times: ".$fc_start." to ".$fc_stop."\n";
}else{
  $fc_start=0;
  $fc_stop=$proglength;
  print "\nListening for all forcast times\n";
}

if ( $tflag eq "min" ) { # fc_start and fc_stop in time-steps
  $fc_start=$fc_start*3600/$tstep;
  $fc_stop=$fc_stop*3600/$tstep;
  $title="time step";
} else {
  $title="hour";
}

# Create a list of files which should be listened to
%hisfiles=();
%ppfiles=();

print "\nFollowing history files should be saved:\n";
if ( $outint > 0 ) { # Regular output interval 

  if ( $tflag eq "min" ) {
     $step=$outint*60/$tstep;        # OUTINT in time-steps
  } else {
     $step=$outint;                  # OUTINT in hours
  }

  for ( $ii=0; $ii<=$fc_stop; $ii=$ii+$step ) {
    $hhhh = sprintf("%04d",$ii);
    $llll=sprintf("%04d",$fc_stop);
    # Check if inside forecast range
    if (($hhhh ge "0000") && ($hhhh le $llll)) {
      $hisfiles{$hhhh}="".${ALAPREFIX}.$ENV{CNMEXP}."+".$hhhh;
      print "".${ALAPREFIX}.$ENV{CNMEXP}."+".${hhhh}."\n";
    }
  }

} else {             # interval based on lists
  if (@writuptimes>0) {
    foreach (@writuptimes) {
      $time=$_;
      if ($time =~ /^(\d)/) {
        $hhhh = sprintf("%04d",$time);
        $llll=sprintf("%04d",$fc_stop);
        # Check if inside forecast range
        if (($hhhh ge "0000") && ($hhhh le $llll)) {
          $hisfiles{$hhhh}="".${ALAPREFIX}.$ENV{CNMEXP}."+".$hhhh;
          print "".${ALAPREFIX}.$ENV{CNMEXP}."+".${hhhh}."\n";
        }
      } else {
        print "Found a non-number in WRITUPTIMES: ".$time."\n"
      }
    } 
  }
}

if (keys(%hisfiles) == 0){
  print "None\n";
}

print "\nThe following files should be post-processed by the listener:\n";
if( $ENV{OPERATIONAL_POSTP} eq "yes"){

  if ( $outint > 0 ) { # Regular output interval 

    if ( $tflag eq "min" ) {
       $step=$outint*60/$tstep;        # OUTINT in time-steps
    } else {
       $step=$outint;                  # OUTINT in hours
    }

    for ( $ii=0; $ii<=$fc_stop; $ii=$ii+$step ) {
      $hhhh = sprintf("%04d",$ii);
      $llll=sprintf("%04d",$fc_stop);
      # Check if inside forecast range
      if (($hhhh ge "0000") && ($hhhh le $llll)) {
        $ppfiles{$hhhh}="".${ALAPREFIX}.$ENV{CNMEXP}."+".$hhhh;
        print "".${ALAPREFIX}.$ENV{CNMEXP}."+".${hhhh}."\n";
      }
    }

  } else {             # interval based on lists

    if (@pwrituptimes>0){
      foreach (@pwrituptimes){
        $time=$_;
        if ($time =~ /^(\d)/){
          $hhhh = sprintf("%04d",$time);
          $llll=sprintf("%04d",$fc_stop);
          # Check if inside forecast range
          if (($hhhh ge "0000") && ($hhhh le $llll)){
            $ppfiles{$hhhh}="".${ALAPREFIX}.$ENV{CNMEXP}."+".${hhhh};
            print "".${ALAPREFIX}.$ENV{CNMEXP}."+".${hhhh}."\n";
          }
        }else{
          print "Found a non-number in PWRITUPTIMES: ".$time."\n"
        }
      }
    }
  }
}
if (keys(%ppfiles) == 0){
  print "None\n";
}

# Starting the listener
print "\nStarting the listener at ".scalar(localtime()).":\n";
my %finished=();
my $started = time;
my $signalfile=$cycledir."/".$SIGNAL; 
while (time - $started < $patience) {
  if (-f $signalfile){
    open(LISTENER, $signalfile) || die("Could not open file!");
    chomp($read_time = <LISTENER>);
    close(LISTENER);

    # If this hour is not already processed, do processing 
    if (!exists($finished{$read_time})){

      # Test if the read hour is within the bounds we should listen to
      $from_time=sprintf("%04d",$fc_start);
      $to_time=sprintf("%04d",$fc_stop);
      if (($from_time le $read_time) && ($to_time ge $read_time)){

        # Always start from first output hour/time-step when listening to all files to be sure not to miss any files
        for ($hour=$fc_start;$hour<=$read_time;$hour++){
          $hhhh = sprintf("%04d",$hour);

          if (!exists($finished{$hhhh})){
            print "Forecast ".$title." ".$hhhh." is finished ".scalar(localtime())."\n";
          }
          # If forecast hour should be processed:
          $llll=sprintf("%04d",$fc_stop); 
          if ((exists($hisfiles{$hhhh}) || exists($ppfiles{$hhhh}) || $hhhh eq $llll) && (!exists($finished{$hhhh}))){ 

            $started = time ;
            # Set this forecast hour to finished to prevent other listening processes to repeat 
            # the actions which should be performed on the file
            $finished{$hhhh}=$hhhh;

            # If action should be taken on history file:
            if (exists($hisfiles{$hhhh})){
              if(($ENV{MAKEGRIB} eq "yes") && ($ENV{OPERATIONAL_POSTP} eq "yes")){
                if (system("Makegrib $hhhh") != 0) { exit 1; }
              }
            }

            # File should be post-processed:
            if (exists($ppfiles{$hhhh})){
              &Postproc($hour,$ppfiles{$hhhh});
            }

            # If file only should be post-processed we must delete the history file
            if (!exists($hisfiles{$hhhh})){
              if ($hhhh eq  $llll){
                $lastfile="".${ALAPREFIX}.$ENV{CNMEXP}."+".${hhhh};
                print "Deleting historyfile:".$lastfile."\n\n";
                unlink($cycledir."/".$lastfile); 
              }else{
                # As long as we can do post-processing also after the forecast, we must keep the file!
                if ( $ENV{POSTP} eq "yes" ){
                  print "Could have deleted the historyfile which is supposed to have been post-processed,";
                  print "but this will be needed after the forecast :-)\n";
                }else{
                  print "Deleting historyfile:".$ppfiles{$hhhh}."\n\n";
                  unlink($cycledir."/".$ppfiles{$hhhh});
                }
              }
            }
          }

          # Set this forecast hour to finished as no processing was needed
          $finished{$hhhh}=$hhhh;

          # Test if forecast is finished or the last forecast step to be listened to is reached:
          if ($hhhh eq  $llll){
            if (defined $FC_HOUR_START) { print "The listener was only listening for forecasts from time: ".$from_time." to ".$to_time."\n";}
            if($fc_stop == $proglength) {print "\nForecast finished ".scalar(localtime())."!\n";}
            exit;
          }
        }
      }
    }
  } 
} continue { sleep $sleep; }

die "$0: running out of patience, aborted";


sub Postproc{
   die "Usage $0: Forecast_hour Forecast_file\n" if ( scalar @_ != 2 );
   $fchour = shift;
   $fname  = shift;
   
   $hhhh=sprintf("%04d",$fchour);
   print "Postprocessing file: ".$fname."\n";
   if ( $ENV{POSTP} eq "yes" ){
     print "Fullpos post-processing is switched off as it needs to be submitted as an own parallell job.\n";
     print "It will instead be done after the cycle has finished. Other user dependent post-processing routines can be defined here.\n";
     #if (system("Postpp $hhhh") != 0) { exit 1; }
   }
   # MET.NO OPTIONS
   #$hhh=sprintf("%03d",$fchour);
   #$outfile="fc".$ymd."_".$hh."+".$hhh;
   #print "Postproc.sh ".$fname." ".$ENV{EXP}." ".$ENV{YMD}." ".$ENV{HH}." ".$hhh."\n";
   #if (system("Postproc.sh ".$fname." ".$ENV{EXP}." ".$ENV{YMD}." ".$ENV{HH}." ".$hhh) != 0){ exit 1; }
}

