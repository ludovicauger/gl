use strict;

my @in=<>;

my $hdrdone = 0;
my $getnext = 0;

&Start("body");
&Start("center");
&Start('table border "1" width="40%"');

for (@in) {
    next if ($hdrdone && m/^:/);
    chomp;
    my $lab = "td";
    if ($getnext && m/^:/) {
	s/^://;
	$lab = "th";
	$hdrdone = 1;
	$getnext = 0;
    } 
    elsif (!$hdrdone && m/^:/) {
	print STDERR "$_\n";
	$getnext = 1 if (m/^:\s+Pool\#/);
	print STDERR "getnext=$getnext";
	next;
    }
    s/^\s+//;
    s/\s+$//;
    my(@row) = split(/\s+/);
    &Start("tr");
    for (@row) {
	print "<$lab>$_</$lab>";
    }
    print "\n";
    &End("tr");
}

&End("table");
&End("center");
&End("body");

sub Start {
    my ($txt) = @_;
    print "<$txt>\n";
}

sub End {
    my ($txt) = @_;
    &Start("/$txt");
}
