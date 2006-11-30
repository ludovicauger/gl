#!/usr/local/bin/perl5 -w

$debug = 0;
$maxnest = 2;
$maxindent = 6;
$uppercase = 0;
$stream = 0;
$nolib = 0;
$expand = 0;
$html = 0;

while ($_ = $ARGV[0], /^-/) { 
    shift; 
    last if /^--$/;
    if (/^-d/)    { $debug = 1; }
    elsif (/^-n(.*)$/) { $maxnest = $1; }
    elsif (/^-i(.*)$/) { $maxindent = $1; }
    elsif (/^-u/) { $uppercase = 2; }
    elsif (/^-c/) { $uppercase = 1; }
    elsif (/^-s/) { $stream = 1; }
    elsif (/^-N/) { $nolib = 1; }
    elsif (/^-x/) { $expand = 1; }
    elsif (/^-X(.*)$/) { 
	@x = split(/:/,lc($1)); 
	foreach $x (@x) {
	    $excluded{$x} = 1; 
	}
    }
    elsif (/^-E(.*)$/) { 
	@x = split(/:/,lc($1)); 
	foreach $x (@x) {
	    $exdir{$x} = 1; 
	}
    }
    elsif (/^-h/) { $html = 1; }
}

if ( @ARGV != 1 ) {
    die "Usage: calltree.pl -debug -nesting -indent -uppercase -capitilize -stream -Nolib -xpand -Xclude routine";
}

($root) = @ARGV;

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

$nest = 0;
$line = 1;

if ($html) { 
    prehtml($root);
    print_html($root);
    posthtml();
} else {
    print_tree($root);
    ($stream) && print "\n";
}

#*****************
#-- Subroutines --
#*****************

sub print_tabs {
    if ($nest > 0) {
	$_ = $spaces x ($nest - 1) . $arrow;
	if ($line%10 == 0) { s/\|/v/g; }
	if ($html) { print OUT; } else { print; }
    }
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
    my($file, $glob, $subr, $call, @in, $len, $dir);

    my($name) = @_;
    $name =~ tr/[A-Z]/[a-z]/;

    ($excluded{$name}) && return;

    $glob = "*/$name.[fF]*";
    $file = `(ls -C1tr $glob | tail -1) 2>/dev/null`; # Multiple files ? Take the latest version
#    $file = glob($glob); # Does not always work ??! A bug in PERL-5 ??
    chomp($file);

    $dir = $file;
    $dir =~ s#(.*)/.*$#$1#;
    if ($exdir{$dir}) {
	$excluded{$name} = 1;
	return;
    }

    @{$tree{$name}} = ();
    $islib{$name} = 0;
    $iswritten{$name} = 0;

    ($debug) && print "call_tree($name): ";

    ($debug) &&  print "file='$file' of glob='$glob'\n";
    if ($html) { $href{$name} = $file; }
    if ($file eq "") {
	$islib{$name} = 1;
	return;
    }

    ($nest >= $maxnest) && return;
    
    if (!open(IN,"$file")) { 
	warn "Cannot open '$file'\n"; 
	return; 
    }
    @in = <IN>;
    close(IN);

    $subr = "";
    $nest++;
    for (@in) {
#	/^[*Cc]|^[\#!]|^\s*$/ && next;
	/^[\#!]|^\s*$/ && next;
	!/(?:PROG|SUBR|RECUR|CALL|END)/i && next;
	if ($subr ne "") {
	    if (/^.*?CALL\s+(\w+)\b/i) {
		$call = $1;
		$call =~ tr/[A-Z]/[a-z]/;
		($excluded{$call}) && next;
		$len = length($call);
		($debug) && print "\t($subr:$call)\n";
		if ($len > $maxlen) { $maxlen = $len; }
		add_tree($subr, $call);
		defined($tree{$call}) && next;
		call_tree($call);
	    }
	    elsif (/^\s*END/i) {
		(/^\s*(?:END|END\s+(?:SUBROUTINE|PROGRAM)\s+$subr)\s*$/i) && last;
	    }
	}
	elsif (/^\s*(?:SUBROUTINE|PROGRAM|RECURSIVE\s+SUBROUTINE)\s+(\w+)\b/i) {
	    $subr = $1;
	    $subr =~ tr/[A-Z]/[a-z]/;
	    if ($subr ne $name) {
		warn "Routine name '$subr' inconsistent with its filename '$file'\n"
	    }
	    $len = length($subr);
	    if ($len > $maxlen) { $maxlen = $len; }
	    @{$tree{$subr}} = ();
	}
    }
    $nest--;
}


sub print_tree {
    my($name) = @_;
    $name =~ tr/[A-Z]/[a-z]/;
    my($lib) = $islib{$name} ? ":LIB?" : "";
    my($skip) = 0;

    ($nolib && $islib{$name}) && return;

    ($stream && !$expand && $iswritten{$name}) && return;

    $_ = $name;
    if (!$stream) {
	printf("%7d  ",$line);
	print_tabs(STDOUT);
	if    ($uppercase == 1) { $_ = ucfirst($name); }
	elsif ($uppercase == 2) { $_ = uc($name); }
	else { $_ = $name; }
    }
    print "$_$lib";

    if (!$expand) {
	if ($iswritten{$name}) {
	    if (!$stream && !$islib{$name} && $#{$tree{$name}} >= 0) { 
		print " [see#$iswritten{$name}]"; 
	    }
	    $skip = 1;
	}
	else {
	    $iswritten{$name} = $line;
	}
    }

    if (!$stream) { print "\n"; }
    else          { print ","; }
    $line++;

    ($skip || $nest >= $maxnest) && return;

    if (!defined($tree{$name})) {
	($debug) && print "'$name' not defined\n";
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

sub prehtml {
    my($name) = @_;

    $doc = "$name.html";

    print "Creating '$doc'\n";
    open(OUT, ">$doc") || die "Cannot open '$doc'\n";

    $name =~ tr/[a-z]/[A-Z]/;
    my($base) = $ENV{PWD};

    print OUT "<HTML>\n";
    print OUT "<HEAD><TITLE>Branch $name</TITLE></HEAD>\n";
    print OUT "<BODY>\n";
    print OUT "<H1><A HREF=$doc>Branch $name</A></H1>\n";
    print OUT "<base href=file:$base/>\n";
    print OUT "<UL><PRE>\n";
    print OUT "<P>\n";
}

sub posthtml {
    print OUT "</PRE></UL>\n";
    print OUT "</BODY>\n";
    print OUT "</HTML>\n";
    close(OUT);
}


sub print_html {
    my($name) = @_;
    $name =~ tr/[A-Z]/[a-z]/;
    my($lib) = $islib{$name} ? ":LIB?" : "";
    my($skip) = 0;

    ($nolib && $islib{$name}) && return;

    $_ = $name;
    printf(OUT "<a name=L%d></a> ",$line);
    printf(OUT "%7d  ",$line);
    print_tabs();
    if    ($uppercase == 1) { $_ = ucfirst($name); }
    elsif ($uppercase == 2) { $_ = uc($name); }
    else { $_ = $name; }

    if (!$islib{$name}) { 
	printf(OUT "<a href=%s>",$href{$name}); 
    }
    else {
	print OUT "<a>";
    }
    print OUT "$_$lib</a>";

    if (!$expand) {
	if ($iswritten{$name}) {
	    if (!$islib{$name} && $#{$tree{$name}} >= 0) { 
		printf(OUT " [<a href=%s#L%d>see#$iswritten{$name}</a>]",$doc,$iswritten{$name}); 
	    }
	    $skip = 1;
	}
	else {
	    $iswritten{$name} = $line;
	}
    }

    print OUT "\n";
    $line++;

    ($skip || $nest >= $maxnest) && return;

    if (!defined($tree{$name})) {
	($debug) && print "'$name' not defined\n";
	return;
    }

    $nest++;
    for (@{$tree{$name}}) {
	print_html($_);
    }
    $nest--;
}


