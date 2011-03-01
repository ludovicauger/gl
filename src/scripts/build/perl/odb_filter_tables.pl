#
# Creates list of table names found in ODB data layout (ddl) file
#
# sami saarinen (ecmwf), 2002
#

$odbase   = $ENV{ODBASE}   || "";
$cpp      = $ENV{CPP}      || "/lib/cpp -P" ;
#$cpp     = $ENV{CPP}      || "cc -E" ;
$cppflags = $ENV{CPPFLAGS} || "-DECMWF" ;


foreach $file ( @ARGV ) {
    open FILE,"$cpp $cppflags $file 2>/dev/null |"
	or die "Unable to '$cpp $cppflags $file'";
    @in = <FILE>;
    close FILE;

    @tables = ();
    %set = ();
    
    $brcnt = 0;
    
    for ( @in ) {
	if (/^\s*CREATE\s+TABLE/) {
	    chop;
	    s/^\s*CREATE\s+TABLE\s+//;
	    s/\s+AS.*//;
	    if (/\[/) { $brcnt++; }
	    push @tables,lc($_);
	}
	elsif (/^\s*SET\s+[\$](\w+)\s*=\s*(\d+)/) {
	    $set{lc($1)} = $2;
	}
    }
    
    if ($brcnt > 0) {
	@tmp = ();
	for ( @tables ) {
	    if (/\[/) {
		s/\s*\[\s*/ /;
		s/\s*\]\s*$//;
		s/:/ /;
		@vals = split /\s+/,$_;
#	    print "name=$vals[0] ; val1=$vals[1] ; val2=$vals[2]\n";
		next if (!defined($vals[0]));
		$tbl = $vals[0];
		next if (!defined($vals[1]));
		$n1 = $vals[1];
		if (defined($vals[2])) {
		    $n2 = $vals[2];
		}
		else {
		    $n2 = $n1;
		}
		if ( $n1 =~ /^[\$](\w+)/ ) { $n1 = $set{$1}; }
		if ( $n2 =~ /^[\$](\w+)/ ) { $n2 = $set{$1}; }
#	    print "n1=$n1 ; n2=$n2\n";
		if ( $n1 < 0 ) {
		    for ($n=$n1; $n<0; $n++) {
			$nn = -$n;
			push @tmp,"$tbl" . "__" . $nn;
		    }
		}
		else {
		    for ($n=$n1; $n<=$n2; $n++) {
			push @tmp,"$tbl" . "_" . $n;
		    }
		}
	    }
	    else {
		push @tmp,$_;
	    }
	}
	@tables = @tmp;
    }

    for ( @tables ) {
	if ( "$odbase" eq "" ) {
	    print "$_\n";
	}
	else {
	    print "$odbase" . "_T_$_\n";
	}
    }
}
