#!/usr/bin/perl -w

$numArgs = $#ARGV + 1;

foreach $argnum (0 .. $#ARGV) {

   print "$ARGV[$argnum]\n";

}
$inputfile1=$ARGV[0];
$inputfile2=$ARGV[1];
$outputfile=">$ARGV[2]";

$myenkf=$ARGV[3];

$npools=$ARGV[4];

open (OUTFILE, $outputfile) || die("This file will not open!") ;

my(@myenkf_iomap);
my($write)=0;
my($count)=0;

open (INPUTFILE, $inputfile2) || die("This file will not open!");
while (<INPUTFILE>) {
  my($line) = $_;
  chomp($line);

  if ($line =~ / \@enkf_$myenkf$/) {
    $write=1;
    $count=1;
  }
  if ($write =~ 1 && $count <= $npools + 2) {
      push(@myenkf_iomap, $line);
      $count++;
  }
  
}

$write=0;
$count=0;
open (INPUTFILE, $inputfile1) || die("This file will not open!");
while (<INPUTFILE>) {
  my($line) = $_;
  chomp($line);

  if ($line !~ / \@enkf_$myenkf$/ && $write == 0 ) {
    printf OUTFILE ("%s\n",$line);
  }
  if ($line =~ / \@enkf_$myenkf$/) {
    $write=1;
    $count=1;
  }
  if ($write =~ 1 && $count <= $npools + 2) {
    printf OUTFILE ("%s\n",@myenkf_iomap[$count-1]);
    $count++;
  }

  if ( $count >=$npools + 2) {
      $write=0;
  }
}

