use strict;

my $is_open = 0;
my $do_layout = 0;
my $hdrdone = 0;
my $getnext = 0;
my $curfile = "";
my $dbname = $ENV{'ODB_DBNAME'};
$dbname = "MYTMPDB" if ($dbname eq "");
my $table = "none";
my @ddl = ();
my $typecheck_done = 0;
my @coltype = ();
my @bitfield = ();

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
    if (m/^:\s+Pool\#\s*([+-]?)(\d+)\s*:/) {
      my $number = defined($1) ? "$1$2" : "$2"; 
      &close_file();
      my $poolno = $number > 0 ? $number : 1;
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

  if (!$hdrdone) {
    s/'/"/g;
    s/"\s*(.*?)\s*"/"$1"/g;
  }

  my(@row) = split(/\s+/);

  if ($hdrdone) {
    for (@row) {
      s/\./_DOT_/g;
      print DATA " $_";
    }
    print DATA "\n";
  }

  if (!$hdrdone && !$typecheck_done) {
    my $cnt = 0;
    for (@row) {
      $bitfield[$cnt] = 0;
      if (m/\"/) { # the column has character string values
	$coltype[$cnt] = "string";
      }
      elsif (m/\b[0-1]{32,32}\b/) { # the columns has Bitfield values
	$coltype[$cnt] = "pk1int";
	$bitfield[$cnt] = 1;
      }
      else {
	$coltype[$cnt] = "pk9real";
      }
      $cnt++;
    }
    $typecheck_done = 1;
  }

  if (!$hdrdone) { # data rows
    my $cnt = 0;
    for (@row) {
      if ($bitfield[$cnt]) {
	$_ = &bit2number($_);
      }
      print DATA " $_";
      $cnt++;
    }
    print DATA "\n";
  }

  if (!$do_layout && $hdrdone) {
    push(@ddl,"RESET ALIGN;");
    push(@ddl,"RESET ONELOOPER;");
    push(@ddl,"CREATE TABLE $table (");
    my $cnt = 0;
    for (@row) {
      push(@ddl,"#type:$_:$cnt");
      $cnt++;
    }
    push(@ddl,");"); 
    $do_layout++;
  }
  
  $hdrdone = 0;
}

&close_file();

if ($do_layout) {
  print STDERR "Opening '$dbname.ddl' ...\n";
  open(DB,"> $dbname.ddl") || die "Unable to create temporary data layout '$dbname.ddl'";
  for (@ddl) {
    if (m/^#type:(\S+):(\d+)/) {
      my $name = $1;
      my $cnt  = $2;
      print DB "  $name $coltype[$cnt],\n";
    }
    else {
      print DB "$_\n";
    }
  }
  close(DB);
}

#--- subroutines ---

sub close_file {
  if ($is_open) {
    print STDOUT "$curfile\n"; # for filelist
    close(DATA);
    $is_open = 0;
    $curfile = "";
  }
}

sub bit2number {
  my ($n) = @_;
  $n =~ s/^[0]+//;
  my $len = length($n);
  my $number = 0;
  my $j;
#  print STDERR "bit2number: n=$n, len=$len";
  for ($j=$len-1; $j>=0; $j--) {
    $n =~ s/(\d{1,1})//;
#    print STDERR "($1)";
    $number += 2**$j if ($1 == 1);
  }
#  print STDERR " ==> number=$number\n";
  return $number;
}
