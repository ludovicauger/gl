#!/usr/bin/perl -w

if ($#ARGV != 2 ) {
	print "usage: add_fcdiagnostic_to_sql.pl input_sql output_sql ndiag\n";
	exit;
}
$inputfile=$ARGV[0];
$outputfile=$ARGV[1];
$ndiag=$ARGV[2];

open (INPUTFILE, $inputfile) || die("This file will not open!");

open (OUTFILE, '>'.$outputfile ) || die("This file will not open!") ;

while (<INPUTFILE>) {
  my($line) = $_;
  chomp($line);
  if ( ($line =~ /FROM / ) || ($line =~ /from / ))  {
    for ($count = 1; $count <= $ndiag; $count++) {
      print OUTFILE "  fc_depar\@fcdiagnostic_body_".$count."                 ,\n";
    }
    print OUTFILE "$line , \n";
    for ($count = 1; $count <= $ndiag; $count++) {
    print OUTFILE "fcdiagnostic_body_".$count.",\n";
    }
   } else {
    print OUTFILE "$line\n";
   }
}

  close (INPUTFILE);
  close (OUTFILE);
  
