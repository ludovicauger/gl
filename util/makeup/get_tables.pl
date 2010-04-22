#!/usr/bin/perl

use strict;

my %var = ();

for (<>) {
    if (m/^\s*create\s+table\s+(.*?)\s+as/i) {
	my $t = $1;
	$t =~ s/\s+//g;
	$t =~ tr/A-Z/a-z/;
	if ($t =~ m/(\[|\])/) {
	    my $base = $t;
	    $base =~ s/\[.*/_/;
	    my $args = $t;
	    $args =~ s/.*\[(\S+)\]/\1/;
	    my ($lo, $hi);
	    if ($args =~ m/(\S+):(\S+)/) {
		$lo = $1;
		$hi = $2;
		$lo = ($lo =~ m/^\$/) ? $var{$lo} : $lo;
		$hi = ($hi =~ m/^\$/) ? $var{$hi} : $hi;
	    }
	    else {
		$lo = ($args =~ m/^\$/) ? $var{$args} : $args;
		$hi = $lo;
	    }
	    my $i;
	    for ($i = $lo; $i <= $hi; $i++) {
		printf("%s%s%d\n",
		       "$base",
		       ($i < 0) ? "_" : "", 
		       ($i < 0) ? -$i : $i);
	    }
	}
	else {
	    printf("$t\n");
	}
    }
    elsif (m/^\s*set\s+(\S+)\s*=\s*(\S+)\s*;/i) {
	my $name = $1;
	my $value = $2;
	$name =~ tr/A-Z/a-z/;
	$name .= "\$" if ($name =~ !m/^\$/);
	$var{$name} = "$value";
    }
}
