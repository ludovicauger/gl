#!/usr/bin/env perl
#!/usr/bin/perl -w

use warnings;

foreach $argnum (0 .. $#ARGV) {

   print "$ARGV[$argnum]\n";

}
$inputfile1=$ARGV[0];
$inputfile2=$ARGV[1];
$outputfile=">$ARGV[2]";

$mytable_count=$ARGV[3];

$mytable_name=$ARGV[4];

$npools=$ARGV[5];


open (OUTFILE, $outputfile) || die("This file will not open!") ;
my(@mytable_iomap);
my($write)=0;
my($count)=0;
open (INPUTFILE, $inputfile2) || die("This file will not open!");
my($oldline) = "";
my($counttot)=0;
while (<INPUTFILE>) {
  my($line) = $_;
  chomp($line);

  my($match_pattern) = "$mytable_name\_$mytable_count";
  if ($mytable_name =~ "surfbody_feedback") {
    $match_pattern = $mytable_name;
  }
  if ($line =~ "             -1             -1             -1             -1             -1" ) {
    $write=0;
  }
  if ($line =~ / \@$match_pattern$/ && $line !~ / \@$match_pattern\_$/) {
    $write=1;
    $count=1;
    $counttot=1;
    if ($mytable_name =~ "surfbody_feedback") {
      $line = $line . "_" . $mytable_count;
    }
  }
  if ($write =~ 1 && $count <= $npools + 2) {
        push(@mytable_iomap, $line);
        $count++;
  }
  $oldline=$line; 
}
$counttot=$count-1;
$write=0;
$count=0;
open (INPUTFILE, $inputfile1) || die("This file will not open!");
while (<INPUTFILE>) {
  my($line) = $_;
  chomp($line);

  if ($line !~ / \@$mytable_name\_$mytable_count$/ && $write == 0 ) {
    printf OUTFILE ("%%s\n",$line);

  }
  if ($line =~ / \@$mytable_name\_$mytable_count$/ ) {
    $write=1;
    $count=1;
    if ($mytable_name eq 'enda' || $mytable_name eq 'surfbody_feedback' ) {
      while ($count <= $counttot) {
        printf OUTFILE ("%%s\n",$mytable_iomap[$count-1]);
        $count++;
      }
    }
  }
  if ($mytable_name ne 'enda' && $mytable_name ne 'surfbody_feedback') {
    if ($write =~ 1 && $count <= $npools + 2) {
      printf OUTFILE ("%%s\n",$mytable_iomap[$count-1]);
      $count++;
    }
  }

  if ( $count >=$counttot) {
      $write=0;
  }
}
close (INPUTFILE);
close(OUTFILE);
