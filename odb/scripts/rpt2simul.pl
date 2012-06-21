use strict;

my $is_open = 0;
my $do_layout = 0;
my $hdrdone = 0;
my $getnext = 0;
my $curfile = "";
my $dbname = $ENV{'ODB_DBNAME'};
$dbname = "MYTMPDB" if ($dbname eq "");
my $table = "none";

print STDERR "Opening '$dbname.ddl' ...\n";
open(DB,"> $dbname.ddl") || die "Unable to create temporary data layout '$dbname.ddl'";

for (<>) {
  next if ($hdrdone && m/^:/);
  chomp;
  if ($getnext && m/^:/) {
    s/^://;
    $hdrdone = 1;
    $getnext = 0;
  } 
  elsif (!$hdrdone && m/^:/) {
    if (m/^: VIEW="(\w+)"\s+on/) {
      $table = $1;
    }
    if (m/^:\s+Pool\#\s*(\d+)\s*:/) {
      &close_file();
      my $poolno = $1 > 0 ? $1 : 1;
      $curfile = "$table.inp.$poolno";
      print STDERR "Opening '$curfile' ...\n";
      open(DATA,"> $curfile") || die "Unable to open '$curfile' for writing";
      $is_open = 1;
      print DATA "#$table\n";
      my $nrows = $_;
      my $ncols = $_;
      $nrows =~ s/^.*=\s*(\d+)\s*x.*/$1/;
      $ncols =~ s/^.*=\s*\d+\s*x\s*(\d+).*/$1/;
      print DATA "#/poolno=$poolno\n";
      print DATA "#/nrows=$nrows\n";
      print DATA "#/ncols=$ncols\n";
      $getnext = 1;
    }
    next;
  }

  s/^\s+//;
  s/\s+$//;
  my(@row) = split(/\s+/);
  for (@row) {
    s/\./_DOT_/g if ($hdrdone);
    print DATA " $_";
  }
  print DATA "\n";

  if ($hdrdone && !$do_layout) {
    print DB "CREATE TABLE $table (\n";
    for (@row) {
      print DB "  $_ pk9real,\n";
    }
    print DB ");\n"; 
    close(DB);
    $do_layout++;
  }

  $hdrdone = 0;
}

&close_file();

#--- subroutines ---

sub close_file {
  if ($is_open) {
    print STDOUT "$curfile\n"; # for filelist
    close(DATA);
    $is_open = 0;
    $curfile = "";
  }
}
