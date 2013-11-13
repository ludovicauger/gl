# create recursive dependencies for all files in one directory
# (C) Nils 2001

# read files

$/ = undef;

my @INCL = split(/\s+/,$ENV{INCL1});
my @PATH = split(/\s+/,$ENV{SPATH});
my $root = $ENV{CROOT}|| "";
my $dependroot = $ENV{DROOT}|| "/vol/rdx_dir/dependencies/28";

my $src = "";
foreach ( @PATH ) {
  next if ! /$root/;
#  s:^($root/([^/])+)\S+$:$1/bin:;
  s:^$root/([^/]+)\S*$:$dependroot/$1:;
  $base=$_;
#  opendir(DIR,$_) || die("Can't open $_");
  opendir(DIR,$_) || next;
  @bindirs=readdir(DIR);
  closedir(DIR);
  foreach my $bindir ( @bindirs ) {
    next if $bindir=~/^\.+$/;
    my $bin=$base.'/'.$bindir;
    next unless -d $bin;
    if ( !exists( $already{$bin} ) ) {
      $already{$bin} = [ "1" ];
      foreach $file ( @INCL ) {
	  my $ff = $bin . "/" . $file ;
#	  print "$ff\n";
	  if ( -f $ff ) {
	      open(IN,$ff);
	      $lines = <IN>;
	      close(IN);
	      print $lines;
	  }
      }
    }
  }
}
#print "$src";
