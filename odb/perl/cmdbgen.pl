#!/usr/local/bin/perl5 -w
#
# A program to generate a new form of mapdb.F90
#
# Author: Sami Saarinen, ECMWF, November'99
#

#$cmdname=$0;

if ( @ARGV > 0 ) {
    while ($_ = $ARGV[0], /^-/) { 
	shift; 
	last if /^--$/;
    }
}


$dir = "/cc/rd/ifs/module";

@files = qw(yomdb yomdbaux);

open(X,"|cat");
print X "SUBROUTINE INITMDB\n";
print X "#include \"tsmbkind.h\"\n";
print X "USE PARCMA, ONLY : JPMXUP\n";
print X "USE YOMDB\n";
print X "USE YOMDBAUX\n";
print X "IMPLICIT NONE\n";
print X "INTEGER_M :: rc\n";
close(X);

open(OUT,"|sort");

foreach $file ( @files ) {
    $infile = $dir . "/" . $file . ".F90";

    open(IN, "<$infile") || die "Can't open data file '$infile'" ;
    @in = <IN>;
    close(IN);

    for (@in) {
	next if (!/^INTEGER_M ::\s+M(DB|LNK)/);
	if (/^INTEGER_M ::\s+(MDB\w+)\s*=\s*MDIDB\s*!\s*\w+:(\w+\@\w+)/) {
	    $mdbname = $1;
	    $colname = $2;
	    $colname = lc($colname);
	    print OUT "CALL cmdb_REG('$colname', '$mdbname', $mdbname, rc)\n";
	}
	elsif (/^INTEGER_M ::\s+(MDB\w+)\s*=\s*MDIDB\s*$/) {
	    $mdbname = $1;
	    $colname = $1;
	    $colname =~ s/^MDB_//;
	    $colname =~ s/_AT_/\@/;
	    $colname = lc($colname);
	    print OUT "CALL cmdb_REG('$colname', '$mdbname', $mdbname, rc)\n";
	}
	elsif (/^INTEGER_M ::\s+MLNK_(\w+)2(\w+)/) {
	    $mdbname = "MLNK_${1}2${2}";
	    $colname = "LINK($2)\@$1";
	    print OUT "CALL cmdb_VECREG('$colname', '$mdbname', $mdbname, 1, 2, rc)\n";
	}
	elsif (/^INTEGER_M ::\s+(MDB\w+)[(](\w+)[)].*!.*:(\w+)\[\$\w+\]\@(\w+)/) {
	    $mdbname = $1;
	    $index = $2;
	    $colname = "$3\@$4";
	    $colname = lc($colname);
	    print OUT "CALL cmdb_VECREG('$colname', '$mdbname', $mdbname, 1, $index, rc)\n";
	}
	elsif (/^INTEGER_M ::\s+(MDB\w+)[(](\w+)[)]/) {
	    $mdbname = $1;
	    $index = $2;
	    $colname = $1;
	    $colname =~ s/^MDB_//;
	    $colname =~ s/_AT_/\@/;
	    $colname = lc($colname);
	    print OUT "CALL cmdb_VECREG('$colname', '$mdbname', $mdbname, 1, $index, rc)\n";
	}
	else {
	    print OUT "??? $_";
	}
    }
}

close(OUT);

open(X,"|cat");
print X "END SUBROUTINE INITMDB\n";
close(X);

