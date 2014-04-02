#!/usr/bin/perl -w
if ($#ARGV < 1  || $#ARGV >2 ) {
    print "usage: uniquecol.pl input_sql output_sql [reportype]\n";
    exit;
}
$inputfile=$ARGV[0];
$outputfile=$ARGV[1];
$max_count=$ARGV[2];
if ($#ARGV == 3 ) {
  $reportype=$ARGV[3];
} else {
  $reportype=0;
}
open (INPUTFILE, $inputfile) || die("This file will not open!");

open (OUTFILE, '>'.$outputfile ) || die("This file will not open!") ;

if ($max_count > 0) {
  print OUTFILE "SET __maxcount__=$max_count;\n";
}

my %%seen = ();
my $mfb=0;
my $varno_present=0;
 {
 while (<INPUTFILE>) {
  my($line) = $_;
  chomp($line);
  if ( $line =~ /reportype is not null AND varno=119/) {
    $varno_present=1;
    if ($reportype == 0) {
      $line=~ s/reportype is not null AND//;
    } else {
      $line=~ s/reportype is not null /reportype=$reportype/;
    }
    print OUTFILE "$line\n";
  } elsif ( $line =~ /AND datum_status.active\@body=1/) {
    $mfb=1;
    if ($varno_present == 0) {
      $line=~ s/AND //;
    }
    print OUTFILE "$line\n";
  } elsif ( $line =~ /AND datum_status.active=1/) {
    $mfb=1;
    if ($varno_present == 0) {
      $line=~ s/AND //;
    }
    print OUTFILE "$line\n";
  } elsif ( $line =~ /reportype is not null/) {
    if ($reportype == 0) {
      $line=~ s/reportype is not null//;
    } else {
      $line=~ s/reportype is not null/reportype=$reportype/;
    }
    print OUTFILE "$line\n";
  } elsif ( $line =~ /AND groupid=/ && $reportype == 0 && $mfb == 0 ) {
      $line=~ s/AND //;
      print OUTFILE "$line\n";
  } elsif ( $line !~ / as type / && $line !~ / as type,/ ) {
    $line =~ s/\s(as)\s .* //gx;
    $line=~ s/,//g;
    $line =~ s/^\s+//;
    $line =~ s/\s+$//;
    $seen{$line}++;
    next if $seen{$line} > 1;
    print OUTFILE $_;
  }
  }
  }
print "finished processing file.\n";


