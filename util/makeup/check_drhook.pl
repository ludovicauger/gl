#!/usr/bin/perl
#
# DrHook-call validity checker for any Fortran files
# Written by Sami Saarinen (CSC/Finland), 21-Jun-2010 for Harmonie
#

use strict;
use File::Basename;
use Getopt::Long;
use Cwd;

my $verbose = 0;

GetOptions( "verbose!" => \$verbose )
    || die "check_drhook.pl: Invalid option(s)";

my $prog = 1;
my $modu = 2;
my $subr = 3;
my $func = 4;

for (@ARGV) {
    my $f = $_;
    my $dirname=&dirname($f);

    next unless ($f=~/\.(F90|f90|F|f)$/);

    my @lines = &readfile($f);
    
    chomp(@lines);

    my $has_use_yomhook = 0;
    for (@lines) {
	if (m/^\s*USE\s+YOMHOOK\b/i) {
	    $has_use_yomhook = 1;
	    last;
	}
    }
    next unless ($has_use_yomhook);

    my $has_call_dr_hook = 0;
    for (@lines) {
	if (m/\bCALL\s+DR_HOOK\b/i) {
	    $has_call_dr_hook = 1;
	    last;
	}
    }
    next unless ($has_call_dr_hook);

    my $fixed_fmt = ($f =~ m/\.(F|f)$/) ? 1 : 0;

    my $prevcontline = 0;
    my $contline = 0;
    my $br = 0;
    my $savestat = 0;
    my $prev = 0;
    my $in = 0;
    my $modname = "";
    my $unitname = "";
    my $hookname = "";
    my $contains = 0;
    my $hookstat = 0;
    my $block = 0;

#IF (LHOOK) CALL DR_HOOK('$hookname',1,ZHOOK_HANDLE)

    my %hook = ();
    my $ln = 0;

    for (@lines) {
	++$ln;

	$prevcontline = $contline;
	$contline = (m/^\s*[^\!]*&/) ? 1 : 0;

	if ($br == 1) {
	    ++$br if (m/^\s*[^\!]*\)/);
	    if ($br == 2 and $hookstat == 0) {
		$hookstat = 1;
	    }
	    next;
	}

	if ($fixed_fmt and m/^(C|\!|\*|\s*\#)/i) {
	    next;
	}
	elsif (!$fixed_fmt and m/^(\!|\s*\#)/i) {
	    next;
	}
	elsif (m/^\s*(\d+\s+)?\s*(IF|DO|SELECT|WHERE)\b/i) { # (100) IF, DO, SELECT, WHERE
	    ++$block;
	    next;
	}
	elsif (m/^\s*(\d+\s+)?END\s*(IF|DO|SELECT|WHERE)\b/i) { # (100) ENDIF, ENDDO, END SELECT, END WHERE
	    --$block;
	    next;
	}
	elsif ($in == $prog and 
	    (m/^\s*END\s+PROGRAM\s+$unitname/i or m/^\s*END\s*[!]?/i)) {
	    # check closing drhook
	    if ($hookstat++ == 2) { }
	    $prev = 0;
	    $in = 0;
	    $unitname = "";
	    $hookname = "";
	    $contains = 0;
	    $hookstat = 0;
	    $br = 0;
	    next;
	}
	elsif ($in == $modu and 
	    (m/^\s*END\s+MODULE\s+$modname/i)) {
	    # check closing drhook (only if within CONTAINS)
	    $savestat = 0;
	    $prev = 0;
	    $in = 0;
	    $modname = "";
	    $hookname = "";
	    $contains = 0;
	    $hookstat = 0;
	    $br = 0;
	    next;
	}
	elsif ($in == $subr and 
	    (m/^\s*END\s+SUBROUTINE\s+$unitname/i or m/^\s*END\s*[!]?/i)) {
	    # check closing drhook
	    if ($hookstat++ == 2) { }
	    $in = $prev;
	    $unitname = "";
	    $hookname = "";
	    $hookstat = $savestat;
	    $br = 0;
	    next;
	}
	elsif ($in == $func and 
	    (m/^\s*END\s+FUNCTION\s+$unitname/i or m/^\s*END\s*[!]?/i)) {
	    # check closing drhook
	    if ($hookstat++ == 2) { }
	    $in = $prev;
	    $unitname = "";
	    $hookname = "";
	    $hookstat = $savestat;
	    $br = 0;
	    next;
	}
	elsif ($in == $prog or $in == $subr or $in == $func) {
	    if (m/^\s*(\d+\s+)?(RETURN|CYCLE|EXIT)\b/i) { # f.ex. 100 RETURN
		# missing drhook
		if ($hookstat == 2) { }
	    }
	    elsif ($hookstat == 2 and m/(\)\s*)(RETURN|CYCLE|EXIT)\b(.*)/i) { # f.ex. IF (cond) RETURN
		# missing drhook
		next;
	    }
	    elsif ($hookstat == 1 and !$prevcontline and
		   !m/^\s*(IMPLICIT|PARAMETER|INTEGER|CHARACTER|REAL|LOGICAL|TYPE|END\s+TYPE|USE|INTERFACE|END\s+INTERFACE|SAVE|DATA)\b/i) {
		if (m/^\s*(\d+\s+)?(IF|DO|WHERE|CONTINUE|SELECT|READ|WRITE|PRINT|OPEN|CLOSE|INQUIRE|REWIND|(DE)?ALLOCATE)\b/i or
		    m/^\s*(\d+\s+)?(\w+.*=|CALL\s+|GO\s*TO\s+\d+)/i or
		    m/^\s*\w+\s*:\s*(IF|DO)\b/i) {
		    ++$hookstat;
		}
		if ($hookstat == 2 and m/(\)\s*)(RETURN|CYCLE|EXIT)\b(.*)/i) {
		    next;
		}
	    }
	    
	    if (!m/^\s*CONTAINS\b/i) {
		next;
	    }
	}

	if (m/^\s*CONTAINS\b/i) {
	    if ($in == $func or $in == $subr) {
		$modname = $unitname;
		if ($hookstat++ == 2) { }
		$in = $prev;
		$unitname = "";
		$hookname = "";
		$br = 0;
		$savestat = 1;
	    }
	    $contains = 1;
	    $prev = $in;
	    $hookstat = $savestat;
	}
	elsif (m/^\s*(PROGRAM|SUBROUTINE|(?:(?:REAL|INTEGER|LOGICAL).*)?FUNCTION)\s+(\w+)\s*(\()?/i) {
	    $hookstat = $savestat;
	    my $unitkind = "$1";
	    $unitname = uc("$2");
	    my $openbr = "$3";
	    $br = ($hookstat == 0 and $openbr eq '(') ? 1 : 2;
	    if ($unitkind =~ m/PROGRAM/i)       { $in = $prog; }
	    elsif ($unitkind =~ m/SUBROUTINE/i) { $in = $subr; }
	    elsif ($unitkind =~ m/FUNCTION/i)   { $in = $func; }
	    $hookname = ($modname eq '') ? uc("$unitname") : uc("$modname:$unitname");
	    ++$br if ($br == 1 and m/^\s*[^\!]*\)/);
	    if ($br == 2 and $hookstat == 0) {
		$hookstat = 1;
	    }
	    next;
	}
	elsif (m/^\s*MODULE\s+(\w+)/i and !m/^\s*MODULE\s+PROCEDURE\b/i) {
	    $modname = uc("$1");
	    $savestat = 1;
	    $prev = $modu;
	    $in = $modu;
	    $hookstat = 1;
	    next;
	}

    }

}

sub readfile 
{
    my ($f) = $_;
    my @lines = ();
    if (open(IN,"< $f")) {
	@lines = <IN>;
	close(IN);
    }
    (@lines);
}
