use strict;

# Usage : perl -w simulobs.pl [file_prefix]

my $prefix = "tmp";

for (;;) {
  last if (!defined($ARGV[0]));
  $_ = $ARGV[0];
  shift;
  $prefix = $_;
  last;
}

#print "$prefix\n";

my $extrafile = "$prefix.extra";
open(EXTRA,"> $extrafile") || die "Unable to write-open extra-file '$extrafile'\n";

my $outfile = "$prefix.out";
open(OUT,"> $outfile")     || die "Unable to write-open out-file '$outfile'\n";

my $errflg = 0;

my $table = "_undef_";

my $header_detected = 0;

my $poolno = 1;
my $nrows = 0;
my $ncols = 0;
my $width = 0;

# Handle continuation first lines 
# (i.e. lines ending with backslash (\) followed by 0 or more white-space
my $buf;
my $cont = 0;

my @extra = ();
my $truelinecount = 0;
my $linecount = 0;

# this puzzles me :
# if the very last line backslashed ... leave it out for now
#push(@in, $buf) if ($cont > 0);
# One (unelegant) solution is to include input-file plus an empty line as follows
# (cat $file; echo "" ; echo "") | perl -w this_script

for (<>) {
    chomp;
    $truelinecount++;
#    next if (m/^\s*$/);

    if (m/\\\s*$/) { # a continuation line
      s/\\\s*$//;
      $buf = "" if ($cont++ == 0);
      $buf .= $_;
    }
    else {
      if ($cont > 0) {
	$buf .= $_;
	$cont = 0;
      }
      else {
	$buf = $_;
      }
    }
#    print "${truelinecount}:BUF<$buf>BUF:cont=$cont\n";
    next if ($cont);

    $_ = $buf;
    next if (m/^\s*$/);
#    print "${truelinecount}:HERE<$_>\n";

    $linecount++;
    # print STDERR "${linecount}:ZZZ<$_>\n";
    if ($linecount == 1 && m/^\s*\#\s*(\w+)\s*$/) {
      $table = $1;
      $table =~ tr/A-Z/a-z/;
      $width = length($table) + 1;
      #      print STDERR "${linecount}:TABLE<$table>\n";
      next;
    }   
    my $saved = $_;
    s/^\s+//;
    if (m?^\#\s*/\s*(\w+)=\s*(\d+)\s*$?) {
      my $left = $1;
      $left =~ tr/A-Z/a-z/;
      my $x = "#/${left}=$2";
      push(@extra,$x);
      next;
    }
    next if (m?\#\s*/end\s*$?i);
    if (m/^(\!|\#)/) {
      $width = length($_) if ($width < length($_));
      # push(@out,$_);
      print OUT "$_\n";
      next;
    }
    s/\s+$//;
    while (m/,\s*,/) { s/,\s*,/,NULL,/g; }
    s/\s{1}/ /g;
    s/'/"/g;
    s/"(.*?)"/<$1>/g;
    while (m/<[^\s+>]*\s+.*?>/) { s/(<[^\s+>]*)\s{1}(.*?>)/$1~$2/g; }
    s/\s+/ /g;
    s/(\$mdi|\bnull)\b/NULL/ig;
    s/^(\S+)\s*=\s*(\S+)\s*$/${1}=${2}/;
    if (!$header_detected && m/(\S+)=(\S+)/) { 
      s/(\S+)=(\S+)/${1}\@${table}=${2}/ if (!m/.*\@.*=/); 
      if (m/^([^=].*?)=(.*)/) {
        my $left = $1;
        $left =~ tr/A-Z/a-z/;
        $left =~ s/(\w+)\.(length|len)\@/LINKLEN($1)\@/;
        $left =~ s/(\w+)\.(offset|off)\@/LINKOFFSET($1)\@/;
        s/^([^=].*?)=(.*)/${left}=$2/;
      }
    }
    s/(\!|\#).*$//;
    s/,/ /g;
    $header_detected = 1 if (!$header_detected && !m/^(\S+)\s*=/);
    if ($header_detected == 1) {
      tr/A-Z/a-z/;
      s/(\w+)\.(length|len)\b/linklen($1)/g;
      s/(\w+)\.(offset|off)\b/linkoffset($1)/g;
      s/\blinkoffset\b/LINKOFFSET/g;
      s/\blinklen\b/LINKLEN/g;
      my @cols = split;
      $ncols = $#cols + 1;
      my $x;
      #      print STDERR "header_detected:ZZZ<$table>\n";
      if ($table ne "_undef_") {
        $x = "";
        for (@cols) {
	  if (m/\@/) { $x .= "$_,"; } else { $x .= "$_\@$table,"; }
	  if ($x =~ m/^(.*)\[\s*(\d+)\s*\](.*)$/) { $x = "${1}_$2$3"; }
	  elsif ($x =~ m/^(.*)\[\s*-(\d+)\s*\](.*)$/) { $x = "${1}__$2$3"; }
        }
	$x =~ s/,\s*$//;
      } 
      else {
        $x = join(",",@cols);
      }
      $width = length($x) if ($width < length($x));
      # push(@out,"$x");
      print OUT "$x\n";
      $header_detected = 2;
      next;
    }
    s/\s+/,/g;
    if ($header_detected == 2) {
      my @cols = split(/,/);
      my $n = $#cols + 1;
      if ($n != $ncols) {
        print STDERR "Invalid number of entries in line $truelinecount (expected=$ncols, got=$n):\n";
	print STDERR "$saved\n";
	$errflg++;
        my $errline = "!! Error in line#$truelinecount ($n/$ncols) : $saved";
        $width = length($errline) if ($width < length($errline));
        # push(@out,$errline);
	print OUT "$errline\n";
	#next;	
      }
      else {
        $nrows++;
      }
    }
    $width = length($_) if ($width < length($_));
    s/[<>]/"/g;
    s/~/ /g;
    # push(@out,$_);
    print OUT "$_\n";
}
close(OUT);

# -- Write to extra-file
print EXTRA "#$table\n";
#      print "#/poolno=$poolno\n";
print EXTRA "#/nrows=$nrows\n";
print EXTRA "#/ncols=$ncols\n";
print EXTRA "#/width=$width\n";
foreach (@extra) {
  print EXTRA "$_\n";
}     
@extra = ();
print EXTRA "#/END\n";
close(EXTRA);

if ($errflg) {
  print STDERR "Error: Exiting with error status : $errflg error(s) detected\n";
}
exit($errflg);

# test data-set : change <> to <DATA>

__DATA__
#hdr

stalt = NULL 
ident = 0 ! zero ident

lat   lon    obstype	body.len statid body.offset
10    20     10		4	 NULL ! comment after this


10.5,20.4,10 2			 'ABC 12 3' 18
$mdi 11 , ,,NULL
   30.2,,,,,17

