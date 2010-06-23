#!/usr/bin/perl
#
# DrHook-call validity checker for any Fortran files
# Written by Sami Saarinen (CSC/Finland), 21-Jun-2010 for Harmonie
#

use strict;
#use warnings;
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

    print STDERR "Checking DrHook for $f ...\n" if ($verbose);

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

    my %hook = ();
    my $ln = 0;
    my @list = ();
    my $listlen = 0;
    my $errcnt = 0;
    my $inloop = 0;
    my $donest = 0;

    for (@lines) {
	++$ln;
	#print STDERR "<$ln> ($_) in=$in (PROG=$prog, MODU=$modu SUBR=$subr, FUNC=$func)\n";

	$prevcontline = $contline;
	$contline = (m/^\s*[^\!]*&/) ? 1 : 0;

	if ($br == 1) {
	    ++$br if (m/^\s*[^\!]*\)/);
	    if ($br == 2 and $hookstat == 0) {
		$hookstat = 1;
	    }
	    next;
	}

	if (m/^\s*$/i) {
	    next;
	}
	elsif ($fixed_fmt and m/^(C|\s*\!|\*|\s*\#)/i) {
	    next;
	}
	elsif (!$fixed_fmt and m/^\s*(\!|\#)/i) {
	    next;
	}
	elsif (m/END\s+INTERFACE/i) {
	    next;
	}

	#print STDERR "<$ln> ($_) in=$in (PROG=$prog, MODU=$modu SUBR=$subr, FUNC=$func)\n";

	if (m!CALL\s+DR_HOOK\s*\(\s*(\'.*?\'|\S+|\'.*?\'//\S+)\s*,\s*(\d+)\s*,\s*\S+\s*\)!i) {
	    my $drname = "$1";
	    next if ($drname eq "myname"); # for now ...
	    my $num = $2;
	    #my $test = defined($hook{$drname});
	    #print STDERR "CALL DR_HOOK($drname, $num, ...) : defined test = $test\n";
	    if (defined($hook{$drname})) {
		my $curval = $hook{$drname};
		if ($num != 1) {
		    print STDERR "$f(line#$ln): Invalid DR_HOOK 2nd arg for $drname. Must be one (1) for the subsequent calls, was now $num.\n";
		    ++$errcnt;
		}
		else {
		    $hook{$drname} = 1;
		    --$donest if ($inloop);
		}
	    }
	    else {
		if ($num != 0) {
		    print STDERR "$f(line#$ln): Invalid DR_HOOK 2nd arg for $drname. Must be zero (0) for the first call, was now $num.\n";
		    ++$errcnt;
		}
		else {
		    $hook{$drname} = 0;
		    push(@list, $drname);
		    ++$listlen;
		    ++$donest if ($inloop);
		}
	    }
	    next;
	}
	elsif (m/^\s*(\d+\s+|\S+\s*:)?\s*(DO|WHERE)\b/i) { # (100|label:) DO, WHERE
	    ++$inloop;
	    next;
	}
	elsif (m/^\s*(\d+\s+)?END\s*(DO|WHERE)\b/i) { # (100) ENDDO, END WHERE
	    --$inloop;
	    next;
	}
#	elsif (m/^\s*(\d+\s+)?\s*(IF|SELECT)\b/i) { # (100) IF, SELECT
#	    next;
#	}
	elsif (m/^\s*(\d+\s+)?END\s*(IF|SELECT)\b/i) { # (100) ENDIF, END SELECT
	    next;
	}
	elsif ($in == $prog and 
	       (m/^\s*END\s+PROGRAM\s+$unitname/i)) {
	    # check closing drhook
#	    print STDERR ">>> ...(END PROGRAM)\n";
	    while ($listlen-- > 0) {
		my $drname = pop(@list);
#		print STDERR "... $drname ...(END PROGRAM)\n";
		if (defined($hook{$drname})) {
		    my $curval = $hook{$drname};
		    if ($curval == 0) {
			print STDERR "$f(line#$ln): A closing DR_HOOK is missing for $drname. Spotted near the END of the program.\n";
			++$errcnt;
		    }
		    #print STDERR "(1) Now undeffing $drname ...\n";
		    undef $hook{$drname};
		}
	    }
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
	    if ($contains) {
#	        print STDERR ">>> ...(END MODULE)\n";
		while ($listlen-- > 0) {
		    my $drname = pop(@list);
#		print STDERR "... $drname ...(END MODULE)\n";
		    if (defined($hook{$drname})) {
			my $curval = $hook{$drname};
			if ($curval == 0) {
			    print STDERR "$f(line#$ln): A closing DR_HOOK is missing for $drname. Spotted near the END MODULE $modname.\n";
			    ++$errcnt;
			}
			#print STDERR "(2) Now undeffing $drname ...\n";
			undef $hook{$drname};
		    }
		}
	    }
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
	       (m/^\s*END\s+SUBROUTINE\s+$unitname/i)) {
	    # check closing drhook
#	    print STDERR ">>> ...(END SUBROUTINE)\n";
	    while ($listlen-- > 0) {
		my $drname = pop(@list);
#		print STDERR "... $drname ...(END SUBROUTINE)\n";
		if (defined($hook{$drname})) {
		    my $curval = $hook{$drname};
		    if ($curval == 0) {
			print STDERR "$f(line#$ln): A closing DR_HOOK is missing for $drname. Spotted near the END of a subroutine.\n";
			++$errcnt;
		    }
		    #print STDERR "(3) Now undeffing $drname ...\n";
		    undef $hook{$drname};
		}
	    }
	    if ($hookstat++ == 2) { }
	    $in = $prev;
	    $unitname = "";
	    $hookname = "";
	    $hookstat = $savestat;
	    $br = 0;
	    next;
	}
	elsif ($in == $func and 
	       (m/^\s*END\s+FUNCTION\s+$unitname/i)) {
	    # check closing drhook
#	    print STDERR ">>> ...(END FUNCTION)\n";
	    while ($listlen-- > 0) {
		my $drname = pop(@list);
#		print STDERR "... $drname ...(END FUNCTION)\n";
		if (defined($hook{$drname})) {
		    my $curval = $hook{$drname};
		    if ($curval == 0) {
			print STDERR "$f(line#$ln): A closing DR_HOOK is missing for $drname. Spotted near the END of a function.\n";
			++$errcnt;
		    }
		    #print STDERR "(4) Now undeffing $drname ...\n";
		    undef $hook{$drname};
		}
	    }
	    if ($hookstat++ == 2) { }
	    $in = $prev;
	    $unitname = "";
	    $hookname = "";
	    $hookstat = $savestat;
	    $br = 0;
	    next;
	}
	elsif ($in == $prog or $in == $modu or $in == $subr or $in == $func) {
#	    print STDERR "<$ln> ($_) in=$in (PROG=$prog, MODU=$modu SUBR=$subr, FUNC=$func)\n";
	    if (m/^\s*(\d+\s+)?(RETURN|CYCLE|EXIT)\b/i) { # f.ex. 100 RETURN
		# missing drhook test
		my $what = "$2";
		if (($what =~ /return/i) or ($donest > 0 and ($what =~ /(cycle|exit)/i))) {
		    my $Listlen = $listlen;
		    my @List = @list;
#		print STDERR ">>> ...(at $what)\n";
		    while ($Listlen-- > 0) {
			my $drname = pop(@List);
#		    print STDERR "... $drname ...(at $what)\n";
			if (defined($hook{$drname})) {
			    my $curval = $hook{$drname};
			    if ($curval == 0) {
				print STDERR "$f(line#$ln): A closing DR_HOOK is (maybe) missing for $drname before ${what}-statement.\n";
				++$errcnt;
				$Listlen = 0;
			    }
			}
		    }
		}
		if ($hookstat == 2) { }
		next;
	    }
	    elsif (#$hookstat == 2 and 
		   m/(\)\s*)(RETURN|CYCLE|EXIT)\b(.*)/i) { # f.ex. IF (cond) RETURN
		# missing drhook test
		my $what = "$2";
#		print STDERR ">>> ...(at $what : $donest)\n";
		if (($what =~ /return/i) or ($donest > 0 and ($what =~ /(cycle|exit)/i))) {
		    my $Listlen = $listlen;
		    my @List = @list;
#		print STDERR ">>> ...(at $what)\n";
		    while ($Listlen-- > 0) {
			my $drname = pop(@List);
#		    print STDERR "... $drname ...(at $what)\n";
			if (defined($hook{$drname})) {
			    my $curval = $hook{$drname};
			    if ($curval == 0) {
				print STDERR "$f(line#$ln): A closing DR_HOOK is (maybe) missing for $drname before ${what}-statement.\n";
				++$errcnt;
				$Listlen = 0;
			    }
			}
		    }
		}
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

    print STDERR "$f: total $errcnt error(s) encountered\n" if ($errcnt > 0);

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
