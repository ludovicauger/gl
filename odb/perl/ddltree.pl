#!/usr/local/bin/perl5 -w

$CPP = "/lib/cpp -P";

$debug = 0;
$maxnest = 10;
$maxindent = 5;
$uppercase = 0;
$expand = 0;
$html = 0;
$define = "";

while ($_ = $ARGV[0], /^-/) { 
    shift; 
    last if /^--$/;
    if (/^-d/)    { $debug = 1; }
    elsif (/^-n(.*)$/) { $maxnest = $1; }
    elsif (/^-i(.*)$/) { $maxindent = $1; }
    elsif (/^-u/) { $uppercase = 2; }
    elsif (/^-c/) { $uppercase = 1; }
    elsif (/^-x/) { $expand = 1; }
    elsif (/^-h/) { $html = 1; }
    elsif (/^-D(.*)$/) { $define .= " -D$1"; }
}

if ( @ARGV != 1 ) {
    die "Usage: ddltree.pl [-Define] ddlfile";
}

($ddlfile) = @ARGV;


$label = $ddlfile;
$label =~ s/(.*)[.].*/$1/;
$define .= " -D$label";

print STDERR "Opening ddlfile='$ddlfile'\n";
if ($define ne "") {
  print STDERR "  Using defines='$define'\n";
}

if ($define ne "") {
  open(IN,"$CPP $define < $ddlfile |") || die "*** Error: Cannot pipe_open DDL-file '$ddlfile'\n";
}
else {
  open(IN,"$ddlfile") || die "*** Error: Cannot open DDL-file '$ddlfile'\n";
}
@in = <IN>;
close(IN);

(@in) = handle_includes($ddlfile, @in);

scan_sets();
scan_typedefs();

find_roots();

$nest = 0;
$lineno = 1;
$ntables = 0;
    
if ($html) { 
    prehtml(); 
    print_html_sets();
    print_html_typedefs();
}

foreach $root (@roots) {
    if ($html) { 
	print OUT "\n<P><H3><INPUT TYPE=RESET VALUE=\"Root TABLE = '$root':\"></H3>\n"; 
    }
    $maxlen = 0;
    $nest = 0;
    call_tree($root);
    
    $maxlen += 2;
    if ($maxindent > 0 && $maxlen > $maxindent) {
	$maxlen = $maxindent;
    }
    
    if ($maxlen < 4) { $maxlen = 4; }
    
    $spaces = "|" . " " x $maxlen;
    $arrow  = "+" . "-" x ($maxlen-2) . "> ";
    
    if ($html) { 
	print_html($root);
    } else {
	print_tree($root);
    }
}
if ($html) { 
    posthtml(); 
}


#*****************
#-- Subroutines --
#*****************


sub handle_includes {
    my($file, @myin) = @_;
    my($ninc) = 0;
    my($incfile);
    my(@inc) = ();

    my($base);
    if ($file =~ m#/#) {
	$base = $file;
	chomp($base);
	$base =~ s#(.*)/.*$#$1#;
    }
    else {
	$base = ".";
    }

    my($syspath);
    if (defined($ENV{ODB_SYSPATH})) {
	$syspath = $ENV{ODB_SYSPATH};
    }
    else {
	$syspath = "$base";
    }

#    print "base='$base'\n";
#    print "syspath='$syspath'\n";

    for (@myin) {
	if (/^(\#include|INCLUDE)\s+["']([^"']*)["']/) { # '"
	    $ninc++;
	    $incfile = $2;
	    $incfile =~ s#\$ODB_SYSPATH/#$base/#;
	    push(@inc, $incfile);
	}
    }

#    for (@inc) {
#	print "<$_>\n";
#    }

    my(@newin) = ();

    $ninc = 0;
    for (@myin) {
	if (/^(\#include|INCLUDE)\s+["']([^"']*)["']/) { # '"
	    $incfile = $inc[$ninc++];
	    print STDERR "  Opening INCLUDE-file '$incfile'\n";
	    if (!open(IN,"$incfile")) {
		warn "*** Warning: Cannot open INCLUDE-file '$incfile'\n";
		next;
	    }
	    if ($define ne "") {
		close(IN);
		open(IN,"$CPP $define < $incfile |") || 
		    warn "*** Error: Cannot pipe_open INCLUDE-file '$incfile'\n";
	    }
	    my(@tmpin) = <IN>;
	    close(IN);
	    (@tmpin) = handle_includes($incfile, @tmpin);
	    push(@newin, @tmpin);
	}
	else {
	    push(@newin, $_);
	}
    }

    return @newin;
}


sub scan_sets {
    $nsets = 0;
    @set = ();

    for (@in) {
	next if (m#^(?:\s*//|\s*$)#);
	if (/^\s*SET\s*(\$\w+)\s*=\s*([^;]*)/) {
	    $set[$nsets++] = uc($1) . " = " . "$2"; 
	}
    }
}


sub scan_typedefs {
    my($subr) = "";

    %typedef = ();
    $ntypedef = 0;
    @ordertypedef = ();

    for (@in) {
	next if (m#^(?:\s*//|\s*$)#);
	if ($subr ne "") {
	    if (/^\s*(?:\)\s*[;]?|CREATE\s+TABLE|TABLE|CREATE\s+VIEW|VIEW)\s*/) {
		$subr = "";
		next;
	    }
	    if (/^\s*([#]?\w+)\s+(\w+[^,]*)\s*[,]?/) { 
		my($typename) = "$1:". $2;
		$typename =~ s/\).*//;
		$typename =~ s/(\$\w+)/uc($1)/e;
		$typename =~ s/\s//g;
		add_typedef($subr, $typename);
	    }
	}
	elsif ($subr eq "" && /^\s*(?:TYPEDEF|TYPE)\s+(\w+)\s*(?:\=|\:|AS)\s*(\w+)/) { 
	    $subr = lc($1);
	    $ordertypedef[$ntypedef++] = $subr;
	    @{$typedef{$subr}} = (); # 
	    my($typename) = "$2 (alias)";
	    add_typedef($subr, $typename);
	    $subr = "";
	}
        elsif ($subr eq "" && /^\s*(?:TYPEDEF|TYPE)\s+(\w+)/) { 
	    $subr = lc($1);
	    $ordertypedef[$ntypedef++] = $subr;
	    @{$typedef{$subr}} = ();
	}
    }
}


sub find_roots {
    my($subr);
    my(@list) = ();

    for (@in) {
	next if (m#^(?:\s*//|\s*$)#);
	next if (!/^\s*(?:CREATE\s+TABLE|TABLE)\s+(\w+)/);
	$subr = lc($1);
	$ref{$subr} = 0;
	push(@list, $subr);
    }

    for (@in) {
	next if (m#^(?:\s*//|\s*$)#);
	next if (!/^\s*(\w+)\s+\@LINK/i);
	$subr = lc($1);
	$ref{$subr}++;
    }

    @roots = ();
    for (@list) {
	$subr = $_;
	if ($ref{$subr} == 0) { 
	    push(@roots, $subr); 
#	    print STDERR "\t$subr\n";
	}
    }
}


sub print_tabs {
    if ($nest > 0) {
	$_ = $spaces x ($nest - 1) . $arrow;
	if ($lineno%10 == 0) { s/\|/v/g; }
	if ($html) { print OUT; } else { print; }
    }
}


sub add_var {
    my($subr, $typename) = @_;
    for (@{$var{$subr}}) {
	($_ eq $typename) && return;
    }
    push(@{$var{$subr}}, $typename);
}


sub add_typedef {
    my($subr, $typename) = @_;
    for (@{$typedef{$subr}}) {
	($_ eq $typename) && return;
    }
    push(@{$typedef{$subr}}, $typename);
}


sub add_tree {
    my($subr, $call) = @_;
    if (!$expand) {
	for (@{$tree{$subr}}) {
	    ($_ eq $call) && return;
	}
    }
    push(@{$tree{$subr}}, $call);
}


sub call_tree {
    my($subr, $call, $len, $tmp);

    my($name) = @_;
    $name = lc($name);

    @{$tree{$name}} = ();
    @{$var{$name}} = ();
    $iswritten{$name} = 0;

    ($debug) && print STDERR "call_tree($name): ";

    ($nest >= $maxnest) && return;
    
    $subr = "";
    $nest++;
    for (@in) {
	next if (m#^(?:\s*//|\s*$)#);
	if ($subr ne "") {
	    last if (/^\s*(?:\)\s*[;]?|CREATE\s+TABLE|TABLE|TYPEDEF|TYPE|CREATE\s+VIEW|VIEW)\s*/);
	    if (/^\s*(\w+)\s+([@#]?\w+[^,]*)\s*[,]?/) { 
		my($typename) = "$2:". $1;
		$typename =~ s/\@link:/\@LINK:/i;
		$typename =~ s/\).*//;
		$typename =~ s/(\$\w+)/uc($1)/e;
		$typename =~ s/\s//g;
		add_var($subr, $typename);
	    }
	}
	!/^\s*(?:\)\s*[;]?|CREATE\s+TABLE|TABLE|(?:\w+)\s+\@LINK)\s*/i && next;
	if ($subr ne "") {
	    if (/^\s*(\w+)\s+\@LINK/i) {
		$call = lc($1);
		$len = length($call);
		($debug) && print STDERR "\t($subr:$call)\n";
		if ($len > $maxlen) { $maxlen = $len; }
		add_tree($subr, $call);
		defined($tree{$call}) && next;
		call_tree($call);
	    }
	}
	elsif ($subr eq ""  && /^\s*(?:CREATE\s+TABLE|TABLE)\s+(\w+)/) { 
	    $tmp = lc($1);
	    next if ($tmp ne $name);
	    $subr = $tmp;
	    $len = length($subr);
	    if ($len > $maxlen) { $maxlen = $len; }
	    @{$tree{$subr}} = ();
	}
    }
    $nest--;
    $ntables++;
}


sub print_tree {
    my($name) = @_;
    $name =~ tr/[A-Z]/[a-z]/;
    my($skip) = 0;

    (!$expand && $iswritten{$name}) && return;

    $_ = $name;
    printf("%7d  ",$lineno);
    print_tabs(STDOUT);
    if    ($uppercase == 1) { $_ = ucfirst($name); }
    elsif ($uppercase == 2) { $_ = uc($name); }
    else { $_ = $name; }
    print "$_";

#    {
#	my(@vars) = @{$var{$name}};
#	print "\n\t";
#	for (@vars) {
#	    print "$_\n\t";
#	}
#	print "\n";
#    }


    if (!$expand) {
	if ($iswritten{$name}) {
	    if ($#{$tree{$name}} >= 0) { 
		print " [see#$iswritten{$name}]"; 
	    }
	    $skip = 1;
	}
	else {
	    $iswritten{$name} = $lineno;
	}
    }

    print "\n";
    $lineno++;

    ($skip || $nest >= $maxnest) && return;

    if (!defined($tree{$name})) {
	($debug) && print STDERR "'$name' not defined\n";
	return;
    }

    $nest++;
    for (@{$tree{$name}}) {
	print_tree($_);
    }
    $nest--;
}


#****************
#-- HTML-stuff --
#****************

sub print_html_tabs {
    if ($nest > 0) {
	$_ = $spaces x ($nest - 1) . $arrow;
	s/\|/ /g;
	print OUT;
    }
}
sub prehtml {
    my($basename) = $ddlfile;
    $basename =~ s#.*/##;
    my($base) = $ENV{PWD};

    $doc = "$base/$basename.html";

    print STDERR "Creating HTML-doc 'file:$doc'\n";
    open(OUT, ">$doc") || die "*** Error: Cannot open '$doc'\n";

    my($title) = "Data layout for \"$basename\"";

    print OUT "<HTML>\n";
    print OUT "<HEAD>\n";
    print OUT "<TITLE>$title</TITLE>\n";
#    print OUT "<META http-equiv=\"refresh\" content=\"10\">\n";
    print OUT "</HEAD>\n";
    print OUT "<H1><A HREF=$doc>$title</A></H1>\n";
#    print OUT "<base href=file:$base/>\n";
    print OUT "<FORM METHOD=post>\n";
    print OUT "<PRE>\n";
}

sub posthtml {
#    print OUT "\n<P><H2><A HREF=$doc>Reset</A></H2>\n";
    print OUT "</PRE>\n";
    print OUT "<P><H3><INPUT TYPE=RESET VALUE=\"Total: $ntables tables\"></H3>\n";
    print OUT "</FORM></HTML>\n";
    close(OUT);
}


sub print_html {
    my($offset) = 9;
    my($name) = @_;
    $name =~ tr/[A-Z]/[a-z]/;
    my($skip) = 0;
    my($pname);

#    (!$expand && $iswritten{$name}) && return;

    printf(OUT "<a name=L%d></a> ",$lineno);
#    printf(OUT "%3d ",$lineno);
    print_html_tabs();

    $_ = $name;

    if    ($uppercase == 1) { $pname = ucfirst($name); }
    elsif ($uppercase == 2) { $pname = uc($name); }
    else { $pname = $name; }

    my($len) = length($pname);
    my($maxlen) = $len + $offset;
    {
	my(@var) = @{$var{$name}};
	for (@var) {
	    $len = length($_);
	    if ($len > $maxlen) { $maxlen = $len; }
	}
    }

    print OUT "<SELECT NAME=$name>\n";
    print OUT "<OPTION>TABLE $pname ";
    
    $len = length($pname) + $offset;
    if ($len < $maxlen) {
	my($delta) = $maxlen - $len;
	print OUT "-" x $delta;
    }
    print OUT "->\n";

    print OUT "<OPTION>" . ("=" x $maxlen) . "\n";
    {
	my(@var) = @{$var{$name}};
#	for (reverse sort @var) {
	for (@var) {
	    print OUT "<OPTION>$_\n";
	}
    }
    print OUT "</SELECT>";

    if (!$expand) {
	if ($iswritten{$name}) {
	    if ($#{$tree{$name}} >= 0) { 
		printf(OUT " <a href=%s#L%d>(again)</a>",
		       $doc,$iswritten{$name}); 
	    }
	    $skip = 1;
	}
	else {
	    $iswritten{$name} = $lineno;
	}
    }

    print OUT "\n";
    $lineno++;

    ($skip || $nest >= $maxnest) && return;

    if (!defined($tree{$name})) {
	($debug) && print STDERR "'$name' not defined\n";
	return;
    }

    $nest++;
    for (@{$tree{$name}}) {
	print_html($_);
    }
    $nest--;
}


sub print_html_typedefs {
    my($offset) = 8;
    my($j);

    return if ($ntypedef == 0);

    print OUT "\n<P><H2><INPUT TYPE=RESET VALUE=\"Explicit type definitions:\"></H2>\n";


    for ($j=0; $j<$ntypedef; $j++) {
	printf(OUT "<a name=L%d></a> ",$lineno);

	my($name) = $ordertypedef[$j]; 
	my(@values) = @{$typedef{$name}};
	printf(OUT "<a name=L%d></a>",$lineno);
#    printf(OUT "%3d ",$lineno);
	print_html_tabs();

	my($pname);
	if    ($uppercase == 1) { $pname = ucfirst($name); }
	elsif ($uppercase == 2) { $pname = uc($name); }
	else { $pname = $name; }

	my($len) = length($pname);
	my($maxlen) = $len + $offset;
	{
	    for (@values) {
		$len = length($_);
		if ($len > $maxlen) { $maxlen = $len; }
	    }
	}

	print OUT "<SELECT NAME=$name>\n";
	print OUT "<OPTION>TYPE $pname ";
    
	$len = length($pname) + $offset;
	if ($len < $maxlen) {
	    my($delta) = $maxlen - $len;
	    print OUT "-" x $delta;
	}
	print OUT "->\n";
	
	print OUT "<OPTION>" . ("=" x $maxlen) . "\n";
	
	{
	    for (@values) {
		print OUT "<OPTION>$_\n";
	    }
	}
	print OUT "</SELECT>\n";
	$lineno++;
    }
}


sub print_html_sets {
    my($offset) = 6;
    my($j);

    return if ($nsets == 0);

    print OUT "\n<P><H2><INPUT TYPE=RESET VALUE=\"Variable list:\"></H2>\n";

    printf(OUT "<a name=L%d></a> ",$lineno);
    print_html_tabs();

    my($len) = 0;
    my($maxlen) = $len + $offset;
    {
	for (@set) {
	    $len = length($_);
	    if ($len > $maxlen) { $maxlen = $len; }
	}
    }

    print OUT "<SELECT NAME=SET>\n";
    print OUT "<OPTION>SET ";

    $len = $offset;
    if ($len < $maxlen) {
	my($delta) = $maxlen - $len;
	print OUT "-" x $delta;
    }
    print OUT "->\n";
    print OUT "<OPTION>" . ("=" x $maxlen) . "\n";
	
    for ($j=0; $j<$nsets; $j++) {
	my($name) = $set[$j];
	my($pname);
	if    ($uppercase == 1) { $pname = ucfirst($name); }
	elsif ($uppercase == 2) { $pname = uc($name); }
	else { $pname = $name; }
	print OUT "<OPTION>$pname\n";
    }
    print OUT "</SELECT>\n";
    $lineno++;
}
