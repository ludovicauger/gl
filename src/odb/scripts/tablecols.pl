use strict;
use Getopt::Long;

#--- Globals ---

my $debug = 0;
my $devnull = "/dev/null";
my $sedfile = 0;
my $verbose = 0;

#--- Argument list processing --

my $ddfile = $devnull;
my $reftable = "";

GetOptions( "ddfile=s" => \$ddfile,
	    "tablename=s" => \$reftable,
	    "debug!" => \$debug,
	    "sedfile!" => \$sedfile,
	    "verbose!" => \$verbose,
	    );

my @in;

if ( $ddfile eq $devnull ) {
    @in = <>;
}
else {
    open(IN, "< $ddfile") || die "Unable to open ODB dd-file '$ddfile' for reading";
    @in = <IN>;
    close(IN);
}

my @tablecols = ();

&read_table();
&print_table();

#--- Subroutines ---

sub read_table {
  use strict;
  my $in_table = 0;
  my $tbl = "";
  my $colnum = 0;
  for (@in) {
    if (m/^\s*\@(\w+)\s+(\d+)/i) {
      $in_table = 0;
      $tbl = $1; $tbl =~ tr/A-Z/a-z/;
      next if ($tbl ne $reftable);
      $colnum = 0;
      $in_table = 1;
    }
    elsif ($in_table && m/^\s*(\w+):(\S+)\b\s+(\d+)/i) {
      my $type = $1; $type =~ tr/A-Z/a-z/;
      my $col  = $2; $col  =~ tr/A-Z/a-z/; $col =~ s/\@.*//;
      $col =~ s/\blinkoffset\(/LINKOFFSET\(/;
      $col =~ s/\blinklen\(/LINKLEN\(/;
      $colnum++;
      push(@tablecols, "$colnum $col $type");
    }
  }
}

sub print_table() {
  use strict;
  for (@tablecols) {
      my ($colnum,$col,$type) = split;
      if ($sedfile) {
	  print "s/^$colnum UNDEF\@$reftable UNDEF /$colnum $col\@$reftable $type /;\n";
      }
      else {
	  print "$colnum $col\@$reftable $type\n";
      }
  }
}














