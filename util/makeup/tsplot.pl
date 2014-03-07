#!/usr/bin/perl

use strict;
use warnings;

my @ts = ();
my @cumul = ();

my $mints = 0;
my $maxts = 0;
for (<>) { # ifs.stat
    chomp;
    if (m/^\s+\d+:/) {
	s/^\s+//;
	my @x = split(/\s+/);
	my $tstep = $x[3];
	if ($tstep >= $mints) {
	    my $delta = $x[6];
	    my $tim = $x[8];
	    my @tim = split(/:/,$tim);
	    my $wt = $tim[0] * 60 + $tim[1];
	    $ts[$tstep] = 0 if (!defined($ts[$tstep]));
	    $ts[$tstep] += $delta;
	    $cumul[$tstep] = $wt;
	    $maxts = $tstep if ($maxts < $tstep);
	}
    }
}

open(OUT,"| sed 's/,/\\t/g; s/\\./,/g;'");

printf(OUT "tstep,Tstime,Tcumul\n");
my $sum = 0;
for ($mints .. $maxts) {
    my $tstep = $_;
    printf(OUT "%d,%.3f,%d\n",$tstep,$ts[$tstep],$cumul[$tstep]);
    $sum += $ts[$tstep];
}
my $last = $cumul[$maxts];
printf(STDERR "check: %.3f %d\n",$sum,$last);
close(OUT);
