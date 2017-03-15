#!/usr/local/bin/perl5 -w
#
# A program to check that SUBROUTINE's argument list matches
# with that of in its CALL-statement
#
# Author: Sami Saarinen, ECMWF, October'99
#

$cmdname=$0;
$debug=0;
$scaninfo=1;

while ($_ = $ARGV[0], /^-/) { 
    shift; 
    last if /^--$/;
    if (/^-d/)    { $debug = 1; }
    elsif (/^-s/) { $scaninfo = 0; }
}

if ( @ARGV <= 0 ) {
    die "Usage: $cmdname routine(s)";
}

#--$dir = "/cc/rd/ifs";
$dir = ".";

$count = 0;

%done = ();
%argssub = ();
%detectmsg = ();
@call = ();
@argscall = ();
@callfrom = ();
@calllineno = ();

#-- In the following we know they have variable no. of args or are library routines
@known = qw(user_clock abort errtra);
for (@known) { $done{$_} = 1; }

#-- In the following we know the required no. of args in advance
@known = qw(MPE_BARRIER MPE_BROADCAST MPE_END MPE_INIT MPE_PROBE MPE_RECV MPE_SEND
            MPE_LOCK    MPE_UNLOCK
            PBOPEN      PBCLOSE       PBREAD  PBREAD2  PBWRITE   PBBUFR
            ABOR1       GRIBEX        COLLECT GLOBAL   FLUSH
            RTOI        RTOC          CTOR    ITOR
           );
@nargs =   (1,          9,            1,      2,       6,        12,      9,
            2,          2,
            4,          2,            4,      4,       4,        5,
            1,          14,           7,      5,       1,
            3,          3,            3,      3
           );

$jc = 0;
for (@known) {
	$done{lc($_)} = 1;
	$argssub{$_} = $nargs[$jc++];
}

$jc = 0;
foreach $routine ( @ARGV ) {
    $routine = uc($routine);
    print "Checking for argument mismatches starting from SUBROUTINE '$routine' downwards ...\n";
    scansub($routine);
    print STDERR "\n";
}

printf ("\tTotal %10d routines scanned\n",$count);

$nc = $jc;
for ($jc=0; $jc<$nc; $jc++) {
  $name = $call[$jc];
  $from = $callfrom[$jc];
  $lineno = $calllineno[$jc];
  if (defined($argssub{$name})) {
    if ($argssub{$name} != $argscall[$jc]) {
#-	print "*** Warning: Inconsistent no. of args found in the following CALL :\n";
	print "\tCALL $name (in ${from}:$lineno) : No. of args found $argscall[$jc]. ";
	print "Should be $argssub{$name}.\n";
    }
  }
  elsif (!defined($detectmsg{$name})) {
    if ($debug) {
	print "*** Warning: Interface to SUBROUTINE $name was not detected.\n";
    }
    $detectmsg{$name} = 1; # Do not repeat this msg. anymore
  }
}

#
#-- Scan routine
#

sub scansub() {
    my(@in, $tmp, $j, $cont, $save, $lineno, $contains);
    my($name) = @_;
    my(@out) = ();
    my(@linenum) = ();
    $name = lc($name);

    return if (defined($done{$name})); # Already done ?
    $done{$name} = 1;
#    $argssub{uc($name)} = -1;

    my($infile) = $dir . "/*/" . $name . ".F90";
    $tmp = $infile;
#    print "Trying '$infile' ... \n";
    $infile = `ls $infile 2>/dev/null`;
    chop($infile);
    $infile =~ s|^./||;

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

    @in = <IN>;
    close(IN);

#
#-- Pass#1: Get rid of continuation lines
#

    $j = 0;
    $lineno = 0;
    $cont = 0;
    $contains = 0;
    for (@in) {
	$lineno++;
	if (/^\s*CONTAINS/i) {
	  $contains = 1;
	  next;
	}
	next if (/^\s*[\#!]/);
	next if (/^\s*$/);
	next if (/^\s*(READ|WRITE)/i);
	s/(.*?)[!]/$1/;
	if ($cont) {
	    s/^\s*[\&]//;
	    if (/[\&]/) { s/(.*?)[\&]/$1/ } else { $cont = 0; }
	    s/\s//g;
	    $save .= $_;
	    if (!$cont) { push(@out,$save); }
	}
	elsif (/CALL\s+\w+/i) {
	    tr/[a-z]/[A-Z]/;
	    s/.*?(CALL)\s+(\w+)(.*?[\&]?)/${1}:$2$3/;
	    if (/[\&]/) { 
		$cont = 1;
		s/(.*?)[\&].*/$1/;
	    }
	    s/\s//g;
	    $cont ? $save = $_ : push(@out,$_);
	    $linenum[$j++] = $lineno;	# Remember the line number
	}
	elsif (!$contains && /^\s*SUBROUTINE\s+\w+/i) {
	    tr/[a-z]/[A-Z]/;
	    s/^\s*?(SUBROUTINE)\s+(\w+)(.*?[\&]?)/${1}:$2$3/;
	    if (/[\&]/) { 
		$cont = 1;
		s/(.*?)[\&].*/$1/;
	    }
	    s/\s//g;
	    $cont ? $save = $_ : push(@out,$_);
	}
    }

#
#-- Pass#2: Scan remaining records for CALL or SUBROUTINE statement and 
#           extract arguments. In case of CALL-statement, call scansub() 
#	    recursively for SUBROUTINE
#

    $j = 0;
    for (@out) {
#	print $_,"\n";
	if (/^CALL:(\w+)/) {
	   my($sub) = $1;
	   $argscall[$jc] = calcargs($_);
#--	   $callfrom[$jc] = uc($name);
	   $callfrom[$jc] = $infile;
	   $calllineno[$jc] = $linenum[$j++];
	   $call[$jc] = $sub;
#	   print "call --> $sub : $argscall[$jc]\n";
	   $jc++;
	   if (!defined($done{$sub})) { scansub($sub); }
	}
	elsif (/^SUBROUTINE:(\w+)/) {
	   my($sub) = $1;
#	   print "\tScanning SUBROUTINE $sub ...\n";
#..	   print STDERR ".";
	   $count++;
	   if ($scaninfo) {
		printf STDERR ("%10d routines scanned\r",$count);
	   }
	   $argssub{$sub} = calcargs($_);
#	   print "subroutine --> $sub : $argssub{$sub}\n";
	}
    }
}

#
#-- Calculate no. of args
#

sub calcargs()
{
	my($numargs) = 0;
	my($line) = @_;
	my($pre, $post, $postpost);
	$_ = $line;
	s/^(CALL|SUBROUTINE)//;
	if (/^:\w+\(/) { # Has arguments
#	   print "(%)> |$_|\n";
	   s/.*?\(//;
	   s/\)$//;
	   while (/['].+?[']/) { s/['].+?[']/##/; }
	   while (/["].+?["]/) { s/["].+?["]/##/; }
#	   my($k)=0;
#	   print "(B)> |$_|\n";
	   while (/(.*?)\(/) {
		$pre = $1;
		$post = "[" . $';
		$post =~ s/(.*?)\)/$1]/;
		$post =~ /.*\]/;
		$postpost = $';
		$post =~ s/(.*\]).*/$1/;
		$post =~ s/,/:/g;
		$_ = $pre . $post . $postpost;
#		$k++;
#		print "($k)> |$_|\n";
	   }
#		print "(E)> |$_|\n";
	   if (!/^\s+$/) {
		s/[^,]//g;
		$numargs = length($_);
		$numargs++;
	   }
	}
	return $numargs;
}