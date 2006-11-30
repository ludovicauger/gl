#!/usr/local/bin/perl5 -w
#
# A program to search MDB-keys from a given routine downwards
#
# Author: Sami Saarinen, ECMWF, June'99
#

$cmdname=$0;

while ($_ = $ARGV[0], /^-/) { 
    shift; 
    last if /^--$/;
}

if ( @ARGV <= 0 ) {
    die "Usage: $cmdname routine(s)";
}

$dir = "/cc/rd/ifs";

$any = "([RM]OBHDR|[RM]OBODY|[RM]OBSU|SAT[SM]LEV|SATHDR|SATBODY|SATPRED)";

mdbmap();

foreach $routine ( @ARGV ) {
#    print "$routine\n";
    $lev = 0;
    %done = ();
    %ref = ();
    %count = ();
    %array = ();
    %arrref = ();
    %refarr = ();
    print "\nRoutine '$routine' :\n";
    scansub($routine);
    printref($routine);
}

#
#-- Scan routine
#

sub scansub() {
    my(@in, $tmp, $implicnone, $incall, $j);
    my($pre, $post, $this, $x);
    my($name) = @_;
    $name = lc($name);

    return if (defined($done{"$name"})); # Already done ?
    $done{"$name"} = 1;

    my($infile) = $dir . "/*/" . $name . ".F90";
    $tmp = $infile;
#    print "Trying '$infile' ... ";
    $infile = `(ls -C1tr $infile | tail -1) 2>/dev/null`; # Multiple files ? Take the latest version
#    $infile = `ls $infile 2>/dev/null`;

    if ( $infile eq "") {
#	print " NOT FOUND.\n";
	return;
    }

    if (!open(IN,  "<$infile")) { 
#	print " CAN'T OPEN.\n";
	warn("Can't open input file '$tmp'") ;
	return;
    }

#    print " OK.\n";
    $lev++;

    @in = <IN>;
    close(IN);

    $implicnone = 0;
    for (@in) {
#	next if (/^[\#!]/);

	if (/\s*IMPLICIT\s+NONE/i) {
	    $implicnone = 1;
	    next;
	}
	next if (!$implicnone);

	$incall = 0;
	if (/CALL\s+\w+/i) { $incall = 1; }

	if (/\bMDB\w+/) { 
	    $tmp = $_;

	    for ($j=1; $j<$lev; $j++) {
		print "  ";
	    }
	    print "[$lev] ${name}: $tmp"; 

            while ( /\b(MDB\w+)/ ) {
                $pre  = $`;
                $this = uc($&);
                $post = $';
		$count{$this}++;
		if (!defined($ref{$this})) { $ref{$this} = $incall ? "UPDATED" : ""; }
		if ($post =~ /[^\/]=/)     { $ref{$this} = "UPDATED"; }
		if ($pre =~ /\b($any)\b/) {
		    $x = $1;
		    if (!defined($arrref{$x})) { 
			$arrref{$x}  = " $this,"; 
		    }
		    elsif ($arrref{$x} =~ / $this,/) {
			;
		    }
		    else {
			$arrref{$x} .= " $this,"; 
		    }
		    if (!defined($refarr{$this})) {
			$refarr{$this} = " $x,";
		    }
		    elsif ($refarr{$this} =~ / $x,/) {
			;
		    }
		    else {
			$refarr{$this} .= " $x,";
		    }
		}
                $_ = $post;
            }
	    $_ = $tmp;

            while ( /\b(MDB\w+(?:\(NUPTRA[^\)]*\)))/ ) {
                $pre  = $`;
                $this = uc($&);
                $post = $';
		$count{$this}++;
		if (!defined($ref{$this})) { $ref{$this} = ""; }
		if ($post =~ /[^\/]=/)     { $ref{$this} = "UPDATED"; }
                $_ = $post;
            }
	    $_ = $tmp;

            while ( /\b($any)\b/ ) {
                $this = uc($&);
                $post = $';
		$array{$this}++;
                $_ = $post;
            }
	    $_ = $tmp;
	}

	if ($incall) {
	    $tmp = $_;
	    $tmp =~ s/CALL\s+(\w+)/$1/i;
	    scansub($1);	# Nested call
	}
    }

    $lev--;
}

#
#-- Print references
#

sub printref() {
    my($key, $tmp);
    my($name) = @_;
    $name = lc($name);

    print "=== The following 2D-array references found from '$name' downwards ===\n";
    foreach $key (sort keys %array) {
	print "\t$key";
	if (defined($arrref{$key})) {
	    print " : $arrref{$key}";
	}
	print "\n";
    }
    print "=== The following MDB-keys references found from '$name' ===\n";
    foreach $key (sort keys %ref) {
	$tmp = $key;
	$tmp =~ s/(MDB\w+).*/$1/;
	if (!defined($mdb{$tmp})) {
	    print "*** Not defined '$key' vs. '$tmp'\n";
	}
	print "\t$key : $mdb{$tmp} : $count{$key} : $ref{$key}";
	if (defined($refarr{$tmp})) {
	   print " : $refarr{$tmp}"; 
	}
	print "\n";
    }
}

#
#-- Get MDB-mapping from "yomdb.F90"
#

sub mdbmap() {
    my(@in, $type, $var, $table, $key);
    %mdb = ();
    my($infile) = $dir . "/module/yomdb.F90";

    open(IN,  "<$infile") || die("Can't open module '$infile'");
    @in = <IN>;
    close(IN);

    for (@in) {
	if (/^INTEGER_M ::\s+MDB_(\w+)_AT_(\w+)\s*=[^!]*!\s*(\w+):/) {
	    $var = $1;
	    $table = $2;
	    $type = $3;
	    /^INTEGER_M ::\s+(MDB_\w+)\s*=/;
	    $key = uc($1);
	    $mdb{$key} = "$type:$var\@$table";
#	    print STDERR "(1) '$key' for '$var\@$table'\n";
	}
	elsif (/^INTEGER_M ::\s+(MDB\w+)[^!]*!\s*(\w+:\w+)\@(\w+)/) {
	    $var = $2;
	    $table = $3;
	    $key = $1;
	    $mdb{$key} = "$var\@$table";
#	    print STDERR "(2) '$key' for '$var\@$table'\n";
	}
	elsif (/^INTEGER_M ::\s+(MDB\w+)[^!]*!\s*(\w+:\w+\[\$?\w+\])\@(\w+)/) {
	    $var = $2;
	    $table = $3;
	    $key = $1;
	    $mdb{$key} = "$var\@$table";
#	    print STDERR "(3) '$key' for '$var\@$table'\n";
	}
    }
}
