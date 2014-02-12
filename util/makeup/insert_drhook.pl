#!/usr/bin/perl
#
# Simplified DrHook-call inserter for any Fortran files
# Written by Sami Saarinen (CSC/Finland), 10-Nov-2009 for FMI
#

use strict;
use File::Basename;
use Getopt::Long;
use Cwd;

my $project = "UNKNOWN";
my $hook_projs = "";
my $force2create = 0;
my $verbose = 0;
my $sfx = "F90";

GetOptions( "project=s" => \$project,
            "hook=s" => \$hook_projs,
            "force!" => \$force2create,
            "verbose!" => \$verbose,
	    "suffix=s" => \$sfx ) 
    || die "insert_drhook.pl: Invalid option(s)";

$project =~ s/\s+//g;
$hook_projs =~ s/\s+//g;

my $carbon_copy = 1;

if (!$force2create) {
    for (split(/:/, $hook_projs)) {
	if ($_ eq $project) {
	    $carbon_copy = 0;
	    last;
	}
    }
}
else {
    $carbon_copy = 0;
}

my $blanks = "      ";
my $prog = 1;
my $modu = 2;
my $subr = 3;
my $func = 4;

for (@ARGV) {
    my $f = $_;
    my $dirname=&dirname($f);

    next unless ($f=~/\.(F90|f90|F|f)$/);

    my $fnew= &basename($f);
    $fnew =~ s/\.(f90|f)$/.$sfx/;
    $fnew = "$dirname/.$fnew"; # e.g. /path/file.F90 --> /path/.file.F90
    $fnew =~ s|^\./||;
    $dirname = getcwd;

    print STDERR "insert_drhook: $f => $fnew  (@ $dirname)\n" if ($verbose);

    my @lines = &readfile($f);
    
    chomp(@lines);

    my $has_use_yomhook = $carbon_copy;

    if (!$has_use_yomhook) {
	for (@lines) {
	    if (m/^\s*USE\s+YOMHOOK\b/i or m/^\!\@no_insert_drhook/i) {
		$has_use_yomhook = 1;
		last;
	    }
	}
    }

    if ($has_use_yomhook) {
	&writefile($fnew, \@lines);
	next;
    }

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
    my @out = ();

    for (@lines) {
	$prevcontline = $contline;
	$contline = (m/^\s*[^\!]*&/) ? 1 : 0;

	if ($br == 1) {
	    push(@out,$_);
	    ++$br if (m/^\s*[^\!]*\)/);
	    if ($br == 2 and $hookstat == 0) {
		push(@out,"${blanks}USE PARKIND1, ONLY : JPRB");
		push(@out,"${blanks}USE YOMHOOK , ONLY : LHOOK, DR_HOOK");
		$hookstat = 1;
	    }
	    next;
	}

	if ($fixed_fmt and m/^(C|\!|\*|\s*\#)/i) {
	    push(@out,$_);
	    next;
	}
	elsif (!$fixed_fmt and m/^(\!|\s*\#)/i) {
	    push(@out,$_);
	    next;
	}
	elsif (m/^\s*(\d+\s+)?END\s*(IF|DO|SELECT|WHERE)\b/i) {
	    push(@out,$_);
	    next;
	}
	elsif (m/^\s*INTEGER.*PARAMETER.*\bJPRB\b.*=/i) {
	    s/JPRB/JPRB_dummy/ig;
	    push(@out,$_);
	    next;
	}
	elsif ($in == $prog and 
	    (m/^\s*END\s+PROGRAM\s+$unitname/i or m/^\s*END\s*[!]?/i)) {
	    push(@out,"${blanks}IF (LHOOK) CALL DR_HOOK('$hookname',1,ZHOOK_HANDLE)") if ($hookstat++ == 2);
	    push(@out,$_);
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
	    push(@out,$_);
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
	    push(@out,"${blanks}IF (LHOOK) CALL DR_HOOK('$hookname',1,ZHOOK_HANDLE)") if ($hookstat++ == 2);
	    push(@out,$_);
	    $in = $prev;
	    $unitname = "";
	    $hookname = "";
	    $hookstat = $savestat;
	    $br = 0;
	    next;
	}
	elsif ($in == $func and 
	    (m/^\s*END\s+FUNCTION\s+$unitname/i or m/^\s*END\s*[!]?/i)) {
	    push(@out,"${blanks}IF (LHOOK) CALL DR_HOOK('$hookname',1,ZHOOK_HANDLE)") if ($hookstat++ == 2);
	    push(@out,$_);
	    $in = $prev;
	    $unitname = "";
	    $hookname = "";
	    $hookstat = $savestat;
	    $br = 0;
	    next;
	}
	elsif ($in == $prog or $in == $subr or $in == $func) {
	    if (m/^\s*(\d+\s+)?(RETURN)\b/i) {
		push(@out,"${blanks}IF (LHOOK) CALL DR_HOOK('$hookname',1,ZHOOK_HANDLE)") if ($hookstat == 2);
	    }
	    elsif ($hookstat == 2 and m/(\)\s*)RETURN\b(.*)/i) {
		s/(\)\s*)RETURN\b(.*)/$1 THEN $2/i;
		push(@out,$_);
		push(@out,"${blanks}  IF (LHOOK) CALL DR_HOOK('$hookname',1,ZHOOK_HANDLE)");
		push(@out,"${blanks}  RETURN");
		push(@out,"${blanks}ENDIF");
		next;
	    }
	    elsif ($hookstat == 1 and !$prevcontline and
		   !m/^\s*(IMPLICIT|PARAMETER|INTEGER|CHARACTER|REAL|LOGICAL|TYPE|END\s+TYPE|USE|INTERFACE|END\s+INTERFACE|SAVE|DATA)\b/i) {
		if (m/^\s*(\d+\s+)?(IF|DO|WHERE|CONTINUE|SELECT|READ|WRITE|PRINT|OPEN|CLOSE|INQUIRE|REWIND|(DE)?ALLOCATE)\b/i or
		    m/^\s*(\d+\s+)?(\w+.*=|CALL\s+|GO\s*TO\s+\d+)/i or
		    m/^\s*\w+\s*:\s*(IF|DO)\b/i) {
		    push(@out,"${blanks}REAL(KIND=JPRB) :: ZHOOK_HANDLE");
		    push(@out,"${blanks}IF (LHOOK) CALL DR_HOOK('$hookname',0,ZHOOK_HANDLE)");
		    ++$hookstat;
		}
		if ($hookstat == 2 and m/(\)\s*)RETURN\b(.*)/i) {
		    s/(\)\s*)RETURN\b(.*)/$1 THEN $2/i;
		    push(@out,$_);
		    push(@out,"${blanks}  IF (LHOOK) CALL DR_HOOK('$hookname',1,ZHOOK_HANDLE)");
		    push(@out,"${blanks}  RETURN");
		    push(@out,"${blanks}ENDIF");
		    next;
		}
	    }
	    
	    if (!m/^\s*CONTAINS\b/i) {
		push(@out,$_);
		next;
	    }
	}

	if (m/^\s*CONTAINS\b/i) {
	    if ($in == $func or $in == $subr) {
		$modname = $unitname;
		push(@out,"${blanks}IF (LHOOK) CALL DR_HOOK('$hookname',1,ZHOOK_HANDLE)") if ($hookstat++ == 2);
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
	    push(@out,$_);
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
		push(@out,"${blanks}USE PARKIND1, ONLY : JPRB");
		push(@out,"${blanks}USE YOMHOOK , ONLY : LHOOK, DR_HOOK");
		$hookstat = 1;
	    }
	    next;
	}
	elsif (m/^\s*MODULE\s+(\w+)/i and !m/^\s*MODULE\s+PROCEDURE\b/i) {
	    $modname = uc("$1");
	    $savestat = 1;
	    $prev = $modu;
	    $in = $modu;
	    push(@out,$_);
	    push(@out,"${blanks}USE PARKIND1, ONLY : JPRB");
	    push(@out,"${blanks}USE YOMHOOK , ONLY : LHOOK, DR_HOOK");
	    $hookstat = 1;
	    next;
	}

	push(@out,$_);
    }

    my $has_call_dr_hook = 0;
    for (@out) {
	if (m/\bCALL\s+DR_HOOK\b/i) {
	    $has_call_dr_hook = 1;
	    last;
	}
    }

    &writefile($fnew, $has_call_dr_hook ? \@out : \@lines);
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

sub writefile 
{
    my ($f,$lines) = @_;
    if (open(OUT,"> $f")) {
	for (@$lines) {
            s/\r//g;
 	    print OUT "$_\n";
	}
	close(OUT);
    }
}
