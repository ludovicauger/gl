#!/usr/bin/perl -w

if ($#ARGV < 2 ) {
	print "usage: add_enda_to_sql.pl input_sql output_sql [nenda_start] nenda_end\n";
	exit;
} else {
   print "number of arguments : $#ARGV \n";
}
$inputfile=$ARGV[0];
$outputfile=$ARGV[1];
if ($#ARGV == 3) {
  $nenda_start=$ARGV[2];
  $nenda_end=$ARGV[3];
} else {
  $nenda_start=1;
  $nenda_end=$ARGV[2];
}

open (INPUTFILE, $inputfile) || die("This file will not open!");

open (OUTFILE, '>'.$outputfile ) || die("This file will not open!") ;

while (<INPUTFILE>) {
  my($line) = $_;
  chomp($line);
  if ($line =~ /report_status / )  {
      $line =~ s/report_status /report_status\@hdr /;
  } elsif  ($line =~ /report_event1 / )  {
      $line =~ s/report_event1 /report_event1\@hdr /;
  } elsif  ($line =~ /skintemp_1 / )  {
      $line =~ s/skintemp_1 /skintemp_1\@radiance /;
  } elsif  ($line =~ /skintemp_2 / )  {
      $line =~ s/skintemp_2 /skintemp_2\@radiance /;
  } elsif  ($line =~ /skintemp_3 / )  {
      $line =~ s/skintemp_3 /skintemp_3\@radiance /;
  } elsif  ($line =~ /obsvalue / )  {
      $line =~ s/obsvalue /obsvalue\@body /;
  } elsif  ($line =~ /datum_status / )  {
      $line =~ s/datum_status /datum_status\@body /;
  } elsif  ($line =~ /datum_anflag / )  {
      $line =~ s/datum_anflag /datum_anflag\@body /;
  } elsif  ($line =~ /datum_event1 / )  {
      $line =~ s/datum_event1 /datum_event1\@body /;
  } elsif  ( ($line =~ /biascorr / ) || ($line =~ /biascorr,/ ) )  {
      $line =~ s/biascorr/biascorr\@body /;
  } elsif  ( ($line =~ /biascorr_fg/) || ($line =~ /biascorr_fg,/) )  {
      $line =~ s/biascorr_fg/biascorr_fg\@body /;
  } elsif  ($line =~ /fg_depar / )  {
      $line =~ s/fg_depar /fg_depar\@body /;
  } elsif  ($line =~ /an_depar / )  {
      $line =~ s/an_depar /an_depar\@body /;
  } elsif  ( ($line =~ /qc_pge /) || ($line =~ /qc_pge,/) )  {
      $line =~ s/qc_pge/qc_pge\@body /;
  } elsif  ($line =~ /obs_error / )  {
      $line =~ s/obs_error /obs_error\@errstat /;
  } elsif  ($line =~ /final_obs_error / )  {
      $line =~ s/final_obs_error /final_obs_error\@errstat /;
  } elsif  ($line =~ /fg_error / )  {
      $line =~ s/fg_error /fg_error\@errstat /;
  } 
  if ( ($line =~ /FROM / ) || ($line =~ /from / ))  {
    for ($count = $nenda_start; $count <= $nenda_end; $count++) {
      print OUTFILE "  report_status\@enda_".$count."                 ,\n";
      print OUTFILE "  report_event1\@enda_".$count."                 ,\n";
      print OUTFILE "  obsvalue\@enda_".$count."                 ,\n";
      print OUTFILE "  datum_anflag\@enda_".$count."                 ,\n";
      print OUTFILE "  datum_status\@enda_".$count."                 ,\n";
      print OUTFILE "  datum_event1\@enda_".$count."                 ,\n";
      print OUTFILE "  biascorr\@enda_".$count."                 ,\n";
      print OUTFILE "  biascorr_fg\@enda_".$count."                 ,\n";
      print OUTFILE "  an_depar\@enda_".$count."                 ,\n";
      print OUTFILE "  fg_depar\@enda_".$count."                 ,\n";
      print OUTFILE "  qc_pge\@enda_".$count."                 ,\n";
      print OUTFILE "  obs_error\@enda_".$count."                 ,\n";
      print OUTFILE "  final_obs_error\@enda_".$count."                 ,\n";
      print OUTFILE "  fg_error\@enda_".$count."                 ,\n";
    }
    print OUTFILE "$line , \n";
    for ($count = $nenda_start; $count <= $nenda_end; $count++) {
    print OUTFILE "enda_".$count.",\n";
    }
   } else {
    if ($line =~ /nensemble/ && $nenda_start != 1) {
      print OUTFILE "\n";
    } else {
      print OUTFILE "$line\n";
    }
   }
}

  close (INPUTFILE);
  close (OUTFILE);
  
