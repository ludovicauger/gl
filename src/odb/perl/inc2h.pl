#!/usr/local/bin/perl5 -w
#
# A program to read view/inc-files to extract view-name
# and place the view into h-file
#
# Usage: inc2h.pl input_file(s)
#
# Author: Sami Saarinen, ECMWF, January'2000
#

$cmdname=$0;
$label = "Not_Given";
$suffix = "sql_";

if ( @ARGV > 0 ) {
    while ($_ = $ARGV[0], /^-/) { 
	shift; 
	last if /^--$/;
	if (/^-l(.*)$/) { $label = $1; }
	if (/^-s(.*)$/) { $suffix = $1; }
    }
}

if ( @ARGV != 1 ) {
    die "Usage: $cmdname [-llabel] [-ssuffix] viewfile";
}

if ( $label eq "" ) {
    $label = `basename @ARGV`;
    $label =~ s/(.*)[.].*/$1/;
    chop($label);
}

print STDERR "label=$label\n";
print STDERR "suffix=$suffix\n";

$updated = `date "+%d-%b-%Y"`;
@make = ();
@set = ();
$setindex = 0;
@var = ();
@value = ();
@ref = ();
@cache = ();
$inview = 0;

foreach $infile ( @ARGV ) {
    for_loop($infile);
    close_out();
}

#flush_make(); not a very good one ...

#-- subroutines

sub close_out() {
    if ($inview) {
	print OUT "\n";
	write_set_variables();
	print OUT "\n";
	for ( @cache ) { print OUT ; }
	close(OUT);
	$inview = 0;
	@cache = ();
    }
}

sub for_loop() {
    my($infile) = @_;

    print STDERR "Opening '$infile' for reading ...\n";
    open(IN,  "<$infile") || die("Can't open input file '$infile'") ;
    my(@in) = <IN>;
    close(IN);

    for ( @in ) {
	if (/^\s*CREATE\s*VIEW\s+(\w+)\s+AS/) {
	    $view = $1;
	    $outfile = $view . "." . $suffix;
	    push(@make, $view);
	    close_out();
	    print STDERR "===> Opening '$outfile' for writing ...\n";
	    open(OUT, ">$outfile") || die("Can't open output file '$outfile'") ;
	    $inview = 1;
	    @cache = ();
	    push(@cache, $_);
	    print OUT "//\n";
	    print OUT "//-- ODB/SQL file '$outfile'\n";
	    print OUT "//\n";
	    print OUT "//   Last updated:  $updated";
	    print OUT "//\n";
	}
	elsif (/^\s*;/) {
	    if ($inview) {  push(@cache, $_); }
	    close_out();
	}
	elsif (/^(\#include|INCLUDE)\s+["']([^"']*)["']/) { # '"
	    close_out();
	    for_loop($2);
	}
	elsif (/^\s*SET\s+\$(\w+)\s*=\s*([-]?\d+)\s*;/) {
	    push(@set, $setindex);
	    $var[$setindex] = lc($1);
	    $value[$setindex] = $2;
	    $ref[$setindex] = 0;
	    $setindex++;
	}
	elsif (/^\s*SET\s+\$(\w+)\s*;/) {
	    push(@set, $setindex);
	    $var[$setindex] = lc($1);
	    $value[$setindex] = 0;
	    $ref[$setindex] = 0;
	    $setindex++;
	}
	elsif (/^\s*EXIT/) {
	    last;
	}
	else {
	    if ($inview) { push(@cache, $_); }
	}
    }
}

sub write_set_variables() {
    if ($inview) {
	my($idx, $tmp, $x);
	foreach $idx ( @set ) {
	    $ref[$idx] = 0;
	    $tmp = "$var[$idx]";
	    if ( $tmp eq "pe" ) {
		$ref[$idx] = 1;
		next;
	    }
	    print STDERR "Grepping '\$$tmp'\n";
	    foreach $x ( @cache ) {
#		print STDERR "$_";
		if ($x =~ /\$$tmp/i) {
		    print STDERR "Found: $x";
		    $ref[$idx] = 1;
		    last;
		}
	    }
	}
	foreach $idx ( @set ) {
	    if ($ref[$idx]) {
		print OUT "SET \$$var[$idx] = $value[$idx];\n";
	    }
	    $ref[$idx] = 0;
	}
    }
}


sub flush_make() {
    my($outfile) = "_$label.dep";
    print STDERR "---> Opening '$outfile' for writing ...\n";
    open(OUT, ">$outfile") || die("Can't open output file '$outfile'") ;
    print OUT "#-- Last updated:  $updated";
    print OUT "${label}_Sstatic.o:";
    for ( @make ) {
	print OUT " \\\n\t${label}_$_.o";
    }
    print OUT "\n";
    print OUT "#-- .sql -> .o\n";
    for ( @make ) {
	print OUT "${label}_$_.o: $_.sql\n";
	print OUT "\t\$(COMPILE_VIEW) $_.sql\n";
    }
    close(OUT);
}
