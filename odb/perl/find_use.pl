#!/usr/local/bin/perl5
#
# A program to find a unique set of module-files 
# for the given Fortran-90 files that contain USE-statement(s).
# Path to module source files (Fortran-90) is given
# via consecutive -I flags.
# Search is recursive i.e. if a module source contains
# USE-statement, it triggers search of the corresponding
# (module) source file, too.
#
# Author: Sami Saarinen, ECMWF, February'2000
#

$cmdname=$0;
$debug=0;
$rec = 0;
@spath=();

if ( @ARGV > 0 ) {
    while ($_ = $ARGV[0], /^-/) { 
	shift; 
	last if /^--$/;
	if (/^-I(.*)$/)    { push(@spath,$1); }
	elsif (/^-d/)      { $debug = 1; }
	elsif (/^-r/)      { $rec = 1; }
    }
}

if (( !$rec && @ARGV <= 0 ) ||
    (  $rec && @ARGV  > 0 )) {
    die "Usage: $cmdname -Ipath_1 [-Ipath_2 ...] [-r | Fortran-90_file(s)]";
}

#-- Initialize

%done=();
%f90file=();
@modules=();
$nf=0;
$nold=0;

#-- Scan#1

if ($rec) {
    $ls = `find . -name '*.F90' -print | sed 's#./##'`;
    @files = split('\s+',$ls);
    foreach $file ( @files ) {
	grep_use($file,0);
    }
}
else {
    foreach $file ( @ARGV ) {
	grep_use($file,0);
    }
}

f90files();

#-- Scan#2

for (;;) {
    foreach $file ( @modules ) {
	grep_use($file,0);
    }
    last if ( $nf == $nold );
    f90files();
    $nold = $nf;
}

#-- Print

if ($debug) { print_refs(); }

print_list();

#-- subroutines

sub grep_use() {
    my($infile, $bypass) = @_;
    my($name, $module, $file, @ret);

    @ret = ();

    $name = $infile;
    $name =~ s#.*/##;
    $name =~ s#\.F90##;

    return @ret if (!$bypass && defined($done{$name}));

    if (!($name =~ /\./)) { $done{$name} = 1; }

    if ($debug) { print STDERR "Opening '$infile' for reading ...\n"; }
    if (!open(IN,  "<$infile")) {
	warn("Can't open input file '$infile'") ;
	return @ret;
    }
    my(@in) = <IN>;
    close(IN);

    if (!$bypass) { $nf++; }
    @{$refs{$name}} = ();
    $count{$name} = 0;
   
    for ( @in ) {
	if (/^\s*USE\s+(\w+)/i) {
	    $module = lc($1);
#	    print STDERR "$module\n";
	    push(@{$refs{$name}},$module);
	    push(@ret, $module);
	    $count{$name}++;
	    $ismodule{$module} = 1;
	    if (!defined($f90file{$module})) { $f90file{$module} = "undef"; }
	}
        elsif (/^(\#include|INCLUDE)\s+["']([^"']*)["']/) { # '"
	    my($incl, $file, @found);
	    $incl = $2;
	    foreach $path ( @spath ) {
		$file = $path . "/$incl";
		next if ( ! -f $file );
		@found = grep_use($file,1);
		foreach $module (@found) {
		    push(@{$refs{$name}},$module);
		    push(@ret, $module);
		    $count{$name}++;
		    $ismodule{$module} = 1;
		    if (!defined($f90file{$module})) { $f90file{$module} = "undef"; }
		}
		last;
	    }
	}
    }

    return @ret;
}


sub f90files() {
    my($module, $path, $file);
    foreach $module ( keys %f90file ) {
	next if ($f90file{$module} ne "undef");
	foreach $path ( @spath ) {
	    $file = $path . "/$module" . ".F90";
	    next if ( ! -f $file );
	    $f90file{$module} = "$file";
	    push(@modules, $file);
	    last;
	}
    }
}


sub print_refs() {
    my($name, $module);
    foreach $name ( keys %done ) {
	print STDERR "$name [refcount=",$count{$name},"] :";
	foreach $module (@{$refs{$name}}) {
	    print STDERR " $module";
	}
	print STDERR "\n";
    }
    foreach $module ( keys %f90file ) {
	print STDERR "$module ==> $f90file{$module}\n";
    }
}


sub print_list() {
    my($cnt, $j);
    my($root) = 0;
    my($max) = 0;
    my($name);
    foreach $name ( keys %done ) {
	next if (!defined($ismodule{$name}));
	$cnt = $count{$name};
	if ($cnt == 0) {
	    if ($root == 0) {
		$root = "$name";
		if ($debug) 
		{ print STDERR "The root is '$root'\n"; }
	    }
	    else {
		warn("$name: Cannot have multiple roots");
	    }
	}
    }
    foreach $name ( keys %done ) {
	$cnt = $count{$name};
	if ($cnt > $max) { $max = $cnt; }
    }
    for ($j=0; $j<=$max; $j++) {
	foreach $name ( keys %done ) {
	    search($name, $j);
	}
    }
}

sub search() {
    my($name, $j) = @_;
    my($cnt) = $count{$name};

    return if ($cnt < 0);

    if ( $cnt == $j ) {
	if (defined($ismodule{$name})) { 
	    print "$count{$name}:$name:$f90file{$name}\n"; 
	}
	$count{$name} = -1;
	my($module);
	foreach $module (@{$refs{$name}}) {
	    search($module, $j);
	}
    }
}
