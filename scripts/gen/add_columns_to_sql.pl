#!/usr/bin/perl -w

if ($#ARGV != 1 ) {
	print "usage: add_columns_to_sql.pl input_sql output_sql\n";
	exit;
}
$inputfile=$ARGV[0];
$outputfile=$ARGV[1];

open (INPUTFILE, $inputfile) || die("This file will not open!");

open (OUTFILE, '>'.$outputfile ) || die("This file will not open!") ;

while (<INPUTFILE>) {
  my($line) = $_;
  chomp($line);
  if ($line =~ /timeslot /) {
       $line=~ s/timeslot /timeslot\@timeslot_index/;
       print OUTFILE "$line\n";
  } elsif ( ($line =~ /FROM / ) || ($line =~ /from / ))  {
    $line=~ s/^FROM //;
    $line=~ s/^from //;
    my @cols = split(/,/,$ENV{'list_columns'});
    my $newval="";
    foreach my $val (@cols) {
     if ($val eq 'lat') { 
       print 'Cannot add lat as an additional column\n';
     } elsif ($val eq 'lon') {
       print 'Cannot add lon as an additional column\n';
     } elsif ($val eq 'timeslot') {
       $newval='timeslot@timeslot_index';
       print OUTFILE "$newval,\n";
     } elsif ($val ne 'none') {
      print OUTFILE "$val,\n";
     }
   }

    print OUTFILE "FROM \n";
    my @old_tables = split(/ /,$line);
    foreach my $val (@old_tables) {
      print OUTFILE "$val, \n";
   }
    my @tables = split(/ /,$ENV{'list_from'});
    foreach my $val (@tables) {
      $val =~ tr/A-Z/a-z/;
      if ( $val eq 'update' ) {
        print OUTFILE "update_1, \n";
        print OUTFILE "update_2, \n";
        print OUTFILE "update_3, \n";
      } else {
        print OUTFILE "$val, \n";
      }
   }
   } else {
    print OUTFILE "$line\n";
   }
}

close (INPUTFILE);
close (OUTFILE);
  
