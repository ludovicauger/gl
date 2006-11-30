#!/usr/local/bin/perl5 -w

$level = "(undefined)";

@set = (); 
$nsets = 0;

%typedef = (); 
@ordertypedef = (); 
$ntypedef = 0;

%table = (); 
@ordertable = (); 
$ntable = 0;

%ncmkey = ();

$dir = "/cc/rd/ifs/module";
@files = qw(parcma yomcma yomcmddr yomcmhdr yomcmbdy yomnmev yomcoctp);

$nalias = 0;

foreach $file ( @files ) {
    $infile = $dir . "/" . $file . ".F90";

    open(IN,  "<$infile") || die("Can't open input file '$infile'") ;
    @in = <IN>;
    close(IN);

    if ( $file eq "parcma" ) {
#-- Scan for tables ALIASies

      for (@in) {
	if (/^\s*!\s*ODB\s+ALIAS\s+(\w+)\s+IS\s+(\w+)/i) {
	    $slave = lc($1);
	    $master = lc($2);
	    $alias{$slave} = $master;
	    $nalias++;
	}
      }

      foreach $slave (sort keys %alias) {
	  $master = $alias{$slave};
	  print "// Table ALIAS $slave IS $master\n";
      }
    }

    if ($nalias > 0) {
	for (@in) {
	  $line = $_;
	  foreach $slave (keys %alias) {
	    if ($line =~ /\@$slave\b/) {
		$master = $alias{$slave};
		$line =~ s/\@$slave/\@$master/;
		$_ = $line;
		last;
	    }
	  }
	}
    }

    for (@in) {
	if (/^\s*PARAMETER\s+[(](\w+)\=([0-9]*)[)]/) {
	    $key = "\$" . uc($1);
	    $ref{$key} = $2;
	}
	elsif (/^\s*INTEGER_M\s+::\s+(N\w+)\b.*!\s+(\w+)\s+(\w+):([^@]*)\@(\w+)/) {
	    $ncm = $1;
	    $key = $2;
	    $type = $3;
	    $var = $4;
	    $name = $5;
	    next if ($key eq "LENGTH" || $key =~ /^OMIT_/);
#	print STDERR "$key $var $type $name\n";
	    if ($key eq "BITMAP") {
		add_typedef($name, "$var $type");
	    }
	    else {
		$reftdef{lc($type)} = 1;
		add_table($name, "$var $type"); 
	    }
	    add_set($var);
	    $key = "$var $type";
	    if ($key =~ /\[/) {
		$key =~ s/(.*)\[.*$/$1/;
	    }
	    elsif ($key =~ /_\d+$/) {
		$key =~ s/(.*)_\d+$/$1/;
	    }
	    $key .= "\@$name";
	    $key =~ s/^merge_//;
	    $key = lc($key);
	    $ncmkey{$key} = $ncm;
#	    print STDERR "$key : $ncm\n";
	}
	elsif (/^\s*!\s*ODB\s+LINK\s+(\w+)\s+TO\s+(\w+)\s+IN\s+(\w+)/i) {
	    $type = "\@LINK";
	    $var = lc($2);
	    $name = lc($1);
	    $target = "$3-base";
	    add_table($name, "// $var $type,\t// *** Meant only for $target");
	}
	elsif (/^\s*!\s*ODB\s+LINK\s+(\w+)\s+TO\s+(\w+)/i) {
	    $type = "\@LINK";
	    $var = lc($2);
	    $name = lc($1);
	    add_table($name, "$var $type");
	}
	elsif (/^\s*!\s*ODB\s+(\w+):(\w+)\@(\w+)\s+AS\s+(\w+)\s+IN\s+(\w+)/i) {
#	print STDERR "$1 $2 $3\n";
	    $type = $1;
	    $var  = $2;
	    $name = $3;	
	    $target = "$4 in $5-base";
	    add_table($name, "// $var $type,\t// *** Meant only for $target");
	}
	elsif (/^\s*!\s*ODB\s+(\w+):(\w+)\@(\w+)\s+AS\s+(\w+)/i) {
#	print STDERR "$1 $2 $3\n";
	    $type = $1;
	    $var  = $2;
	    $name = $3;	
	    add_table($name, "$var $type");
	}
	elsif (/^\s*!\s*ODB\s+BITMAP\s+(\w+):(\w+)\@(\w+)/i) {
#	print STDERR "$1 $2 $3\n";
	    $type = $1;
	    $var  = $2;
	    $name = $3;
	    add_typedef($name, "$var $type");
	}
	elsif (/^\s*!\s*ODB\s+TYPEDEF\s+(\w+)\s+AS\s+(\w+)/i) {
#	print STDERR "$1 $2 $3\n";
	    $name = $1;
	    $type = $2;
	    add_typedef($name, "$type (alias)");
	}
	elsif (/^\s*!\s*ODB\s+LEVEL\s+(\w+)/i) {
	    $level = "$1";
	}
	elsif (/^\s*!\s*ODB\s+SET\s+(\$\w+)\s+\=\s+(\d+)/i) {
	    $key = uc($1);
            $ref{$key} = $2;
#            print STDERR "found : $1 = $2\n";
	    add_set($key);
	}
	elsif (/^\s*!\s*\d+\s*(N\w+)\s*(?:R|IP|I)\s*(.*)/) {
	    $ncm = $1;
	    chomp($2);
	    $cmnt{$ncm} = "$2";
#	    print STDERR "comment('$ncm') : $2\n";
	}
	elsif (/^\s*!\s*["]?\s*(N\w+)\s*(?:R|IP|I)\s*(.*)/) {
	    $ncm = $1;
	    chomp($2);
	    $cmnt{$ncm} = "$2";
#	    print STDERR "comment('$ncm') : $2\n";
	}
    }
}


merge_bits();
compress_tables();

$maxdecl = 40;

print "//\n";
print "//  Data layout for $level\n";
print "//\n";
print "\n";
print "//\n";
print "// Variables\n";
print "//\n";
for ($j=0; $j<$nsets; $j++) {
    $key = uc($set[$j]);
    if (defined($ref{$key})) {
	print "SET  $key = $ref{$key};\n";
    }
    else {
	print "SET  $key = *undef*;\n";
    }
}

print "\n";
print "//\n";
print "// Type definitions\n";
print "//\n";
for ($j=0; $j<$ntypedef; $j++) {
    $name = $ordertypedef[$j];
    next if (!$reftdef{$name});
    @values = @{$typedef{$name}};
#    print STDERR "$name : $#values\n";
    if ($#values == 0 && $values[0] =~ /\(alias\)$/) {
	@t = split(/\s+/,$values[0]);
	print "TYPEDEF $name = $t[0];\n"
    }
    else {
	print "TYPEDEF $name = (\n";
	for (@values) {
          $line = "  $_,  ";
          $key = $_;
          $key =~ s/(.*)\[.*$/$1/;
          $key .= "\@$name";
          $key = lc($key);
	  if (defined($ncmkey{$key})) {
	      $ncm = $ncmkey{$key};
	      if (defined($cmnt{$ncm})) {
                  $lenline = length($line);
                  if ($lenline < $maxdecl) {
                     $line .= " " x ($maxdecl - $lenline);
                  }
                  $line .= "// $cmnt{$ncm}";
		  $line =~ s/NO\. OF BITS OCC\.//;
		  $line =~ s/ BITS OCC\.//;
	      }
	  }
          print "$line\n";
	}
	print ");\n";
    }
}

print "\n";
print "//\n";
print "// Table definitions\n";
print "//\n";
for ($j=0; $j<$ntable; $j++) {
    $name = $ordertable[$j];
    print "CREATE TABLE $name AS (\n";
    @values = @{$table{$name}};
    for (@values) {
        $line = "  $_,  ";
        $key = $_;
        $key =~ s/(.*)\[.*$/$1/;
        $key .= "\@$name";
        $key = lc($key);
	if (defined($ncmkey{$key})) {
	    $ncm = $ncmkey{$key};
	    if (defined($cmnt{$ncm})) {
                $lenline = length($line);
                if ($lenline < $maxdecl) {
                   $line .= " " x ($maxdecl - $lenline);
                }
                $line .= "// $cmnt{$ncm}";
	    }
	}
        print "$line\n";
    }
    print ");\n";
}


#*****************
#-- Subroutines --
#*****************


sub next_typedef {
    my($name) = @_;
    $name = lc($name);
    for (@ordertypedef) {
	return if ($_ eq $name);
    }
    $ordertypedef[$ntypedef++] = $name;
}


sub add_typedef {
    my($name, $typename) = @_;
    $name = lc($name);
    for (@{$typedef{$name}}) {
	return if ($_ eq $typename);
    }
    push(@{$typedef{$name}}, $typename);
    next_typedef($name);
}


sub merge_bits {
    my($j, $k, $total, $count);
    for ($j=0; $j<$ntypedef; $j++) {
	my($name) = $ordertypedef[$j];
	my(@vars) = @{$typedef{$name}};
	my($key, $num);
	my(@bits) = (); my(@names) = ();
	my($found) = 0;
	for (@vars) {
	    if (/(.*)\s+merge_bit([0-9]*)$/) {
		$key = $1; $num = $2;
		push(@names, $key);
		push(@bits, $num);
		$found++;
	    }
	}
	next if (!$found);
	my(@new) = ();
	for (@vars) {
	    next if (/(.*)\s+merge_bit([0-9]*)$/);
	    if (/(.*)\s+bit([0-9]*)$/) {
		$total = $2;
		$key = $1;
		$count = 0;
		for ($k=0; $k<@names; $k++) {
		    $num = $bits[$k];
		    $count += $num;
		    push(@new, "${key}_$names[$k] bit$num");
		}
		if ($count < $total) {
		    my($pad) = $total - $count;
		    push(@new, "_${key}_unused_$pad bit$pad");
		}
	    }
	    else {
		push(@new, $_);
	    }
	}
	@{$typedef{$name}} = @new;
    }
}


sub next_table {
    my($name) = @_;
    $name = lc($name);
    for (@ordertable) {
	return if ($_ eq $name);
    }
    $ordertable[$ntable++] = $name;
}


sub add_table {
    my($name, $typename) = @_;
    $name = lc($name);
    for (@{$table{$name}}) {
	return if ($_ eq $typename);
    }
    push(@{$table{$name}}, $typename);
    next_table($name);
}


sub compress_tables {
    my($j);
    for ($j=0; $j<$ntable; $j++) {
	my($name) = $ordertable[$j];
	my(@vars) = @{$table{$name}};
	my(%done) = ();
	my(%min) = (); my(%max) = ();
	my($key, $num, $rest);
	for (@vars) {
	    if (/^(.*)_([0-9]*)\s+/) {
		$key = $1; $num = $2;
		if (!defined($min{$key})) { $min{$key} = $num; }
		if (!defined($max{$key})) { $max{$key} = $num; }
		if ($num < $min{$key}) { $min{$key} = $num; }
		if ($num > $min{$key}) { $max{$key} = $num; }
		$done{$key} = 0;
	    }
	}
	my(@new) = ();
	for (@vars) {
	    if (/^(.*)_([0-9]*)\s+(.*)$/) {
		$key = $1; $num = $2; $rest = $3;
		next if ($done{$key});
		my($arridx);
		if ($min{$key} != 1) {
		    $arridx = "[" . $min{$key} . ":" . $max{$key} . "]";
		}
		else {
		    $arridx = "[" . $max{$key} . "]";
		}
		push(@new, "$key$arridx $rest");
		$done{$key} = 1;
	    }
	    else {
		push(@new, $_);
	    }
	}
	@{$table{$name}} = @new;
    }
}

sub next_set {
    my($name) = @_;
    $name = uc($name);
    for (@set) {
	return if ($_ eq $name);
    }
    $set[$nsets++] = $name;
}


sub add_set {
    my($name) = @_;
    return if (!/\$/);
    $_ = $name;
    while (/(\$\w+)\b/) {
	next_set($&);
	$_ = $';
    }
}

