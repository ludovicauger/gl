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
  if ( ($line =~ /FROM / ) || ($line =~ /from / ))  {
    if ( $nenda_start == 1) {
      print OUTFILE "  datum_status\@surfbody_feedback             ,\n";
      print OUTFILE "  datum_sfc_event\@surfbody_feedback          ,\n";
      print OUTFILE "  an_depar\@surfbody_feedback                 ,\n";
      print OUTFILE "  fg_depar\@surfbody_feedback                 ,\n";
    }
    for ($count = $nenda_start; $count <= $nenda_end; $count++) {
      print OUTFILE "  datum_status\@surfbody_feedback_".$count."                 ,\n";
      print OUTFILE "  datum_sfc_event\@surfbody_feedback_".$count."                 ,\n";
      print OUTFILE "  an_depar\@surfbody_feedback_".$count."                 ,\n";
      print OUTFILE "  fg_depar\@surfbody_feedback_".$count."                 ,\n";
    }
    print OUTFILE "$line , \n";
    if ( $nenda_start == 1) {
      print OUTFILE "surfbody_feedback,\n";
    }
    for ($count = $nenda_start; $count <= $nenda_end; $count++) {
      print OUTFILE "surfbody_feedback_".$count.",\n";
    }
  } else {
    print OUTFILE "$line\n";
  }
}

  close (INPUTFILE);
  close (OUTFILE);
  
