#!/usr/local/bin/perl5 -w
#
# A program to re-create calling tree from VPP dump & load map
#
# Author: Sami Saarinen, ECMWF, July'99
#
# Usage : dumptree loadmap_file < hex_address_file
#

$cmdname=$0;

if ( @ARGV != 1 ) {
    die "Usage: $cmdname loadmap_file < hex_address_file";
}

@hexaddr = <STDIN>;
@addr = ();
for (@hexaddr) {
    if (/^\s*address \= 0x/) {
	/^\s*address = (0x[0-9a-f]*)/;
	$x = hex("$1");
	push(@addr, $x);
    }
}

#foreach $x ( @addr ) { print STDERR "$x\n"; }

$loadmap = $ARGV[0];
print STDERR "$loadmap\n";

open(IN, "<$loadmap") || die "Can't loadmap file '$loadmap'" ;
@loadmap = <IN>;
close(IN);

#-open(OUT,">dec.$loadmap");

@mapsta = ();
@mapend = ();
$j = 0;
%sub = ();
for (@loadmap) {
    if (/^\s+\.text/) {
	s/^\s*//;
	@tmp = split('\s+');
	$s = hex("$tmp[1]");
	push(@mapsta, $s);
	$e = $s + hex("$tmp[2]");
	push(@mapend, $e);
	$sub{$s} = $tmp[3];
#-	print OUT "$sub{$s}\t$s\t$e\n";
	$j++;
    }
}
$mapsize = $j;

#-close(OUT);

print STDERR "=== Calling Tree from HEX-dump ===\n";

foreach $x ( @addr ) {
#-    print "'$x'\n";
    for ($j=0; $j<$mapsize; $j++)  {
	if ($mapsta[$j] <= $x && $x <= $mapend[$j]) {
            $s = $mapsta[$j];
	    print STDERR "\t$sub{$s}\n";
	}
    }
}






