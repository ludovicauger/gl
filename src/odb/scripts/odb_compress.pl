#
# odb_compress.pl
#
# Control file pre-processor and command script generator for generic ODB compression
#
# Author: Sami Saarinen, ECMWF, 16..18-June-2004
#

use strict;
use Getopt::Long;

#--- Globals ---

my $hostname = `hostname`;
chomp($hostname);
my $devnull = "/dev/null";
my $errflg = 0;
my @ddfile = ();

#--- Argument list processing --

my $verbose = 0;
my $merge_pool = 0;
my $ctl_file = $devnull;
my $old_dbdir = "";
my $new_dbdir = "";
my $append = 0;
my $tmpdir = "";
my $tmpdir_given = 1;
my $pools = "";
my $io_method = 1;
#my $io_method = 4;
my $io_filesize = 64;
my $recomp = 0;
my $keep = 0;
my $min_alloc = 1000;
my $inc_alloc = 0;
my $dcagen = 0;

if (!GetOptions( "file_control_input=s" => \$ctl_file,
		 "input_database_directory=s" => \$old_dbdir,
		 "output_database_directory=s" => \$new_dbdir,
		 "tmpdir=s", => \$tmpdir,
		 "poolnos=s", => \$pools,
		 "io_method=i", => \$io_method,
		 "io_filesize=i", => \$io_filesize,
		 "merge_into_pool=i" => \$merge_pool,
		 "min_alloc=i", => \$min_alloc,
		 "inc_alloc=i", => \$inc_alloc,
		 "verbose!" => \$verbose,
		 "append_to_existing_database!" => \$append,
		 "create_new_database!" => \$recomp,
		 "keep_tmpdir!" => \$keep,
		 "dcagenerate!" => \$dcagen,
	       )) { 
  print STDERR "***Error: Check your command line argument(s)\n";
  $errflg++;
}

$min_alloc = 10           if ($min_alloc <= 0);
$inc_alloc = $min_alloc/2 if ($inc_alloc <= 0);
$inc_alloc = $min_alloc   if ($inc_alloc <= 0);

my @in;

my $saved_delim = $/;
$/ = ';';

if ( $ctl_file eq $devnull ) {
  @in = <>;
}
else {
  open(IN, "< $ctl_file") || die "Unable to open the control input file '$ctl_file'";
  @in = <IN>;
  close(IN);
}
my @ctl = @in;

if ($old_dbdir eq "") {
  print STDERR "***Error: Input database directory not specified\n";
  $errflg++;
}
elsif (! -d $old_dbdir) {
  print STDERR "***Error: Input database directory not found\n";
  $errflg++;
}

if ($new_dbdir eq "") {
  print STDERR "***Error: Output database directory not specified\n";
  $errflg++;
}

my $old_db = "";
my $new_db = "";

my @stmt = ();
my $chunk = 0;
my @cmd = ();
my @setddl = ();
my @typeddl = ();
my %bitfield = ();
my @ddl = ();
my @oldsql = ();
my %alias = ();
my %revalias = ();

print STDERR "-- Filter --\n" if ($verbose);

for (@in) {
  chomp; # get rid of the current delimiter ($/)
  next if (m/^\s*$/);
  s#(--\s+|//).*?([\n]|$)# #g;
  s/^\s+//;
  s/\s+/ /g;
  s/\s+$//;
  s/,\s*(from)\b/ $1/i;
  s/,\s*(where)\b/ $1/i;
  s/\bas\s+(select)\s*(distinct|all)\s+/$1 $2 /i;
  s/\bas\s+(select)(\s*)\s+/$1 /i;
  s/\bas\s+(select)\s+/$1 /i;
  s/,\s+/,/g;
  $chunk++;
  print STDERR "($chunk):\n" if ($verbose);
  print STDERR "$_\n" if ($verbose);
  push(@stmt,$_);
  if (m/^use\s*database\s+(\w+)$/i) {
    if ($old_db eq "") {
      $old_db = "\U$1";
      $old_db =~ s/_//;
    }
    else {
      print STDERR "***Error: Duplicate 'use database'-statement detected\n";
      $errflg++;
    }
  }
  elsif (m/^create\s*database\s+(\w+)$/i) {
    if ($new_db eq "") {
      $new_db = "\U$1";
      $new_db =~ s/_//;
    }
    else {
      print STDERR "***Error: Duplicate 'create database'-statement detected\n";
      $errflg++;
    }
  }
}

$/ = $saved_delim;

if ($old_db eq "") {
  print STDERR "***Warning: Initial scan of the control input file did not detect any 'use database'-statement\n";
  print STDERR "            Trying to determine the input database name from its directory path '$old_dbdir'\n";
  $old_db = $old_dbdir;
  $old_db =~ s#^.*/##;
  $old_db =~ s#\.*##;
  $old_db =~ s/_//;
  $old_db =~ tr/a-z/A-Z/;
  $errflg++ if ($old_db =~ m/^\s*$/);
}

if (-d $old_dbdir && ! -f "$old_dbdir/$old_db.dd") {
  print STDERR "***Error: Input database main metadata-file (ddfile) '$old_dbdir/$old_db.dd' not found\n";
  $errflg++;
}

#if (-d $old_dbdir && ! -f "$old_dbdir/$old_db.ddl" && ! -f "$old_dbdir/$old_db.sch" ) {
#  print STDERR "***Error: Neither ddl-file '$old_dbdir/$old_db.ddl' nor schema-file (.sch) found for input database\n";
#  $errflg++;
#}

if ($new_db eq "") {
  print STDERR "***Warning: Initial scan of the control input file did not detect any 'create database'-statement\n";
  print STDERR "            Trying to determine the output database name from its directory path '$new_dbdir'\n";
  $new_db = $new_dbdir;
  $new_db =~ s#^.*/##;
  $new_db =~ s#\.*##;
  $new_db =~ s/_//;
  $new_db =~ tr/a-z/A-Z/;
  $errflg++ if ($new_db =~ m/^\s*$/);
}

if ($errflg) {
  die "***Error: At least $errflg error(s) were encountered";
}

if ($tmpdir eq "") {
#  $tmpdir = "tmpdir." . getppid();
  $tmpdir = "__tmpdir__";
  $tmpdir_given = 0;
}

if (($recomp || !$keep) && !$tmpdir_given) {
  system("rm -rf $tmpdir");
}
system("mkdir -p $tmpdir") if (! -d $tmpdir);

$append = 0 if ($append && ! -d $new_dbdir);
$append = 0 if ($append && ! -f "$new_dbdir/$new_db.dd");

if ((!$append || $recomp) && -d $new_dbdir) { 
  # remove output database directory, unless
  # not in append mode or recompilation is requested
  system("/bin/rm -rf $new_dbdir");
}
system("mkdir -p $new_dbdir") if (! -d $new_dbdir);

$new_dbdir=`cd $new_dbdir >/dev/null 2>&1; pwd`;
chomp($new_dbdir);

$old_dbdir=`cd $old_dbdir >/dev/null 2>&1; pwd`;
chomp($old_dbdir);

print STDERR "-- Create code --\n" if ($verbose);

&input_ddfile();

push(@cmd,"./odb_compress.x");
my $maxpools = 1;
if ($old_db ne "") {
  push(@oldsql,"//");
  push(@oldsql,"// SQL(s) for input database '$old_db'");
  push(@oldsql,"//");
  push(@cmd,"-i $old_db");
  $maxpools=`head -5 $old_dbdir/$old_db.dd|tail -1`;
  chomp($maxpools);
}
$pools = &get_pools();

if ($new_db ne "") {
  push(@setddl,"//");
  push(@setddl,"// Output database '$new_db'");
  push(@setddl,"//");
  &copy_setvars();
  push(@ddl,"RESET ALIGN;");
  push(@ddl,"RESET ONELOOPER;");
  push(@cmd,"-o $new_db");
}

push(@cmd,"-a")             if ($append);
push(@cmd,"-m $merge_pool") if ($merge_pool > 0);

my @newsql = ();
my $newsql_cnt = 0;
my %link = ();
my %tablecols = ();
my %tablekeycol = ();
my @consider_tables = ();

for (@stmt) {
  print STDERR "$_\n" if ($verbose);
  if (m/^create\s*table\s+(\w+)\b/i) {
    my $table = "\L$1";
    push(@ddl,"");
    push(@ddl,"CREATE TABLE $table (");
    if (m/\bselect\b/i) {
      s/^.*?\b(select)\b/$1/i;
      push(@oldsql,"");
      push(@oldsql,"CREATE VIEW $table AS");
      push(@cmd,"-q $table");
      s/\bselect\b/SELECT/i;
      s/\bfrom\b/\n  FROM/i;
      s/\bwhere\b/\n WHERE/i;
      my @from_tables = ();
      push(@consider_tables,$table);
      for (split(/\n/)) {
	if (m/^\s*FROM\s+(.*)\s*/) {
	  my $tbl_list = "\L$1";
	  if ($tbl_list =~ m/[*]/) {
	    die("'FROM *' is not supported here");
	  }
	  my @from = split(/\s*,\s*/,$tbl_list);
	  for (@from) {
	    s/^\s+//;
	    s/\s+$//;
	    my $this_table = $_;
	    my $found = 0;
	    for (@from_tables) {
	      if ($_ eq $this_table) {
		$found = 1;
		last;
	      }
	    } # for (@from_tables)
	    push(@from_tables,$this_table) if (!$found);
	  } # for (@from)
	} # if (m/^\s*FROM\s+(.*)/)
      }
      for (@from_tables) { # Extend the 'consider_tables', if necessary
	my $this_table = $_;
	my $found = 0;
	for (@consider_tables) {
	  if ($_ eq $this_table) {
	    $found = 1;
	    last;
	  }
	} # for (@consider_tables)
	push(@consider_tables,$this_table) if (!$found);
      }
      for (split(/\n/)) {
	s/\s+$//;
	s/(SELECT DISTINCT|SELECT|FROM)\s+(.*)\s*/\U$1 \L$2/i;
	s/(WHERE)\s+(.*)\s*/\U$1 $2/i;
	s/,$//;
	if (m/^(SELECT DISTINCT|SELECT)\s+(.*)\s*/i) {
	  my $select_clause = "\U$1";
	  my $oldcols = "";
	  my $is_star = ($2 eq "*");
	  if ($is_star) { # get all columns from the current @from_tables
	    my @oldcols = ();
	    for (@from_tables) {
	      my $tbl = $_;
	      &get_ddfile($tbl);
	      if (defined(@{$tablecols{$tbl}})) {
		for (@{$tablecols{$tbl}}) {
		  my ($colnum,$col,$type) = split;
		  $oldcols .= "$col," if (!($col =~ m/^link.*\(/i));
		}
	      }
	    } # for (@from_tables)
	    $oldcols =~ s/,$//;
	  }
	  else {
	    my @oldcols = split(/\s*,\s*/,$2);
	    for (@oldcols) {
	      s/^\s*(\S+)\s+as\s+(\S+)\s*$/\L$1/gi;
	      $oldcols .= "$_,";
	    }
	    $oldcols =~ s/,$//;
	  }
	  push(@oldsql,"$select_clause $oldcols");
	  $_ = "$select_clause $oldcols" if ($is_star);
	}
	else {
	  push(@oldsql,$_);
	}
	s/SELECT DISTINCT/SELECT/i;
	if (m/^SELECT\s+(.*)/i) {
	  if (defined(@{$tablekeycol{$table}})) {
	    for (@{$tablekeycol{$table}}) {
	      push(@oldsql,"      ,$_ // a primary key column");
	    }
	  }
	  my @cols = &get_cols($1,$table,@from_tables);
	  for (@cols) {
	    if (m/,/) {
	      s/\@\S+\b//;
	      push(@ddl,"  $_");
	    }
	    elsif (m/\./) {
	      s/\./__DOT__/;
	      s/=.*$//;
	      s/\@\S+\b//;
	      push(@ddl,"  $_ pk1int, // the datatype determined from the bitfield");
	    }
	    else {
	      s/\@\S+\b//;
	      push(@ddl,"  $_ pk9real, // the datatype was guessed");
	    }
	  } # for (@cols)
	  if (defined($link{$table})) {
	    for (@{$link{$table}}) {
	      push(@ddl,"  $_ \@LINK,");
	    }
	  }
	} # if (m/^SELECT\s+(.*)/)
      } # for (split(/\n/))
      push(@ddl,");");
      push(@oldsql,";");
    }
  }
  elsif (m/^create\s*link(s)?\s+from\s+(\w+)\s+to\s+(\w+)\s+using\s+(\w+)\b/i ||
	 m/^create\s*link(s)?\s+between\s+(\w+)\s+and\s+(\w+)\s+using\s+(\w+)\b/i) {
    my $parent_table = "\L$2";
    my $child_table = "\L$3";
    my $keycol = "\L$4";
    push(@{$link{$parent_table}},$child_table);
    push(@cmd,"-l $parent_table,$child_table,$keycol");
    push(@{$tablekeycol{$parent_table}}, $keycol);
    push(@{$tablekeycol{$child_table}}, $keycol);
    if ($newsql_cnt == 0) {
      push(@newsql,"//");
      push(@newsql,"// SQL(s) for input database '$new_db'");
      push(@newsql,"//");
    }
    $newsql_cnt++;
    push(@newsql,"");
    push(@newsql,"CREATE VIEW ${parent_table}_2_$child_table AS");
    push(@newsql,"  SELECT $keycol READONLY,");
    push(@newsql,"         $child_table.offset UPDATED,");
    push(@newsql,"         $child_table.len UPDATED,");
    push(@newsql,"    FROM $parent_table");
    push(@newsql,";");
    push(@newsql,"");
    push(@newsql,"CREATE VIEW ${child_table}_2_$parent_table AS");
    push(@newsql,"  SELECT $keycol READONLY,");
    push(@newsql,"    FROM $child_table");
    push(@newsql,";");
  }
  elsif (m/^(onelooper|align)\b\s*(.*)\s*$/i) {
    my $keyword = "\U$1";
    my $therest = "\L$2";
    push(@ddl,"$keyword$therest;");
  }
  elsif (m/^set\s+(\$\w+)\s*=\s*(\S+)\s*$/i) {
    my $setvar = "\L$1";
    my $value = "\L$2";
    my $line = "SET $setvar = $value;";
    push(@setddl,$line);
    push(@oldsql,$line);
  }
  elsif (m/^use\s+database/i) {
    next;
  }
  elsif (m/^create\s+database/i) {
    next;
  }
  else {
    print STDERR "***Error: Unrecognized statement:\n";
    print STDERR "$_\n";
    $errflg++;
  }
}

if ($errflg) {
  die "***Error: At least $errflg unrecognized statement(s) encountered";
}

my $newddl = "$new_db.ddl";
print STDERR "-- Creating DDL-file '$newddl' for use by output database '$new_db'\n" if ($verbose);
open(DDL,"> $tmpdir/$newddl") || die("Unable to create DDL-file '$tmpdir/$newddl'");
for (@setddl) {
  print DDL "$_\n";
}
for (@typeddl) {
  print DDL "$_\n";
}
for (@ddl) {
  print DDL "$_\n";
}
close(DDL);

my $oldsql = "\L$old_db.sql";
print STDERR "-- Creating SQL-file '$oldsql' for use by input database '$old_db'\n" if ($verbose);
open(OLDSQL,"> $tmpdir/$oldsql") || die("Unable to create SQL-file '$tmpdir/$oldsql'");
for (@oldsql) {
  print OLDSQL "$_\n";
}
close(OLDSQL);

my $newsql = "\L$new_db.sql";
if ($newsql_cnt > 0) {
  print STDERR "-- Creating SQL-file '$newsql' for use by output database '$new_db'\n" if ($verbose);
  open(NEWSQL,"> $tmpdir/$newsql") || die("Unable to create SQL-file '$tmpdir/$newsql'");
  for (@newsql) {
    print NEWSQL "$_\n";
  }
  close(NEWSQL);
}

my $ctl = "$new_db.ctl";
print STDERR "-- The CTL-file '$ctl' that was used to create output database '$new_db'\n" if ($verbose);
open(CTL,"> $tmpdir/$ctl") || die("Unable to create CTL-file '$tmpdir/$ctl'");
print CTL "// The following CTL-file was used to create output database '$new_db'\n\n";
for (@ctl) {
  print CTL "$_\n";
}
print CTL "\n";
print CTL "// The following SQL [in comments] was used to extract from input database '$old_db',\n";
print CTL "//   which reside under '${hostname}:$old_dbdir'\n";
for (@oldsql) {
  print CTL "-- $_\n";
}
print CTL "\n";
if ($newsql_cnt > 0) {
  print CTL "// The following SQL [in comments] was used to create link(s)\n";
  print CTL "\n";
  for (@newsql) {
    print CTL "-- $_\n";
  }
print CTL "\n";
}
close(CTL);

my @prepcmd = ();
push(@prepcmd,'#!/bin/ksh');
push(@prepcmd,"set -ex");
push(@prepcmd,"cd $tmpdir");
push(@prepcmd,"ln -s $old_dbdir/$old_db.dd . 2>/dev/null || :");
if (-f "$old_dbdir/$old_db.sch") {
  push(@prepcmd,"ln -s $old_dbdir/$old_db.sch . 2>/dev/null || :");
}
elsif (-f "$old_dbdir/$old_db.ddl") {
  push(@prepcmd,"ln -s $old_dbdir/$old_db.ddl . 2>/dev/null || :");
}
else { # Generate .sch-file from .dd-file
  push(@prepcmd,"rm -f $old_db.sch");
  push(@prepcmd,"dd2ddl $old_dbdir/$old_db.dd");
}
push(@prepcmd,"ln -s $old_dbdir/$old_db.flags . 2>/dev/null || :");
push(@prepcmd,"ln -s $old_dbdir/$old_db.iomap . 2>/dev/null || :");
if ($merge_pool > $maxpools) {
  push(@prepcmd,"export ODB_IOASSIGN_MAXPROC=$merge_pool");
}
else {
  push(@prepcmd,"export ODB_IOASSIGN_MAXPROC=$maxpools");
}
push(@prepcmd,"recomp=$recomp");
if ($recomp == 0) {
  push(@prepcmd,"[[ -f lib$new_db.a ]] || recomp=1");
  push(@prepcmd,"[[ -f $new_db.ddl_ ]] || recomp=1");
  push(@prepcmd,"[[ -f $new_db.h    ]] || recomp=1");
}
push(@prepcmd,"[[ \$recomp -eq 0 ]] || odbcomp -l$new_db $new_db.ddl");
if ($newsql_cnt > 0) {
  push(@prepcmd,"odbcomp -l$new_db $newsql");
}
push(@prepcmd,"recomp=$recomp");
if ($recomp == 0) {
  push(@prepcmd,"[[ -f lib$old_db.a ]] || recomp=1");
  push(@prepcmd,"[[ -f $old_db.ddl_ ]] || recomp=1");
  push(@prepcmd,"[[ -f $old_db.h    ]] || recomp=1");
}
push(@prepcmd,"[[ \$recomp -eq 0 ]] || odbcomp -l$old_db $old_db.sch");
push(@prepcmd,"odbcomp -l$old_db $oldsql");
push(@prepcmd,"create_odbglue $old_db $new_db");
push(@prepcmd,"ar -xv \$ODB_LIBPATH/libodbmain.a Odb_compress.o");
push(@prepcmd,"odbf90 Odb_compress.o -l$old_db -l$new_db -o odb_compress.x");
my $consider_tables = join('/',@consider_tables);
push(@prepcmd,"export ODB_CONSIDER_TABLES=/$consider_tables/");
push(@prepcmd,"export ODB_SRCPATH_$old_db=$old_dbdir");
push(@prepcmd,"export ODB_DATAPATH_$old_db=$old_dbdir");
push(@prepcmd,"export ODB_SRCPATH_$new_db=$new_dbdir");
push(@prepcmd,"export ODB_DATAPATH_$new_db=$new_dbdir");
if ( -d "$old_dbdir/dca" ) {
  my $dcalist = "(cd $old_dbdir/dca; dcafix";
  my $cnt = 0;
  for (@consider_tables) {
    my $dcafile = "$_.dca";
    if ( -s "$old_dbdir/dca/$dcafile" ) {
      $dcalist .= " $dcafile";
      $cnt++;
    }
  }
  $dcalist .= ")";
  if ($cnt) {
    push(@prepcmd,$dcalist);
    push(@prepcmd,"export ODB_IO_METHOD_$old_db=\$\{ODB_IO_METHOD_$old_db\:=5\}");
  }
}
push(@prepcmd,"export ODB_IO_METHOD=$io_method");
push(@prepcmd,'export ODB_IO_GRPSIZE=$ODB_IOASSIGN_MAXPROC');
push(@prepcmd,"export ODB_IO_FILESIZE=$io_filesize");
if ($pools ne "") {
  push(@prepcmd,"export ODB_PERMANENT_POOLMASK=$pools");
  push(@prepcmd,"export ODB_PERMANENT_POOLMASK_${old_db}=$pools");
}
if ($merge_pool > 0) {
  push(@prepcmd,"export ODB_PERMANENT_POOLMASK_${new_db}=$merge_pool");
}
push(@prepcmd,"export ODB_MIN_ALLOC=$min_alloc");
push(@prepcmd,"export ODB_INC_ALLOC=$inc_alloc");
push(@prepcmd,'export IOASSIGN=$(pwd)/IOASSIGN');
push(@prepcmd,"rm -f *IOASSIGN*");
push(@prepcmd,"chmod u+x $new_db.setup");
push(@prepcmd,"./$new_db.setup > $new_dbdir/$new_db.IOASSIGN");
push(@prepcmd,"(cd $new_dbdir; ln -s $new_db.IOASSIGN IOASSIGN 2>/dev/null || :)");
push(@prepcmd,"cp $new_db.ctl $new_dbdir/");
push(@prepcmd,"cp $new_db.setup $new_dbdir/");
push(@prepcmd,"(cd $old_dbdir; create_ioassign -l $old_db)");
push(@prepcmd,"cat $old_dbdir/$old_db.IOASSIGN $new_dbdir/$new_db.IOASSIGN > \$IOASSIGN");
#push(@prepcmd,"");

print STDERR "-- CMD --\n" if ($verbose);
for (@prepcmd) {
  print "$_\n";
}

foreach (sort(keys %alias)) {
  push(@cmd,"-A $_=$alias{$_}");
} 
my $cmd = join(' ',@cmd);
print "$cmd\n";

my @postcmd = ();
if ($append) { # remove dormant directories, if any
  push(@postcmd,"(cd $new_dbdir; rmdir [0-9]* 2>/dev/null || :)");
}
push(@postcmd,"(cd $new_dbdir; dcagen -F)") if ($dcagen);
if (!$keep && !$tmpdir_given) {
  push(@postcmd,"cd ..");
  push(@postcmd,"rm -rf $tmpdir");
}
push(@postcmd,"exit 0");

for (@postcmd) {
  print "$_\n";
}

exit(0);

#--- Subroutines ---

sub input_ddfile {
  my $ddfile = "$old_dbdir/$old_db.dd";
  open(DDFILE,"< $ddfile") || die("Cannot open ddfile '$ddfile' for reading");
  @ddfile = <DDFILE>;
  close(DDFILE);
}

sub get_ddfile {
  my ($reftable) = @_;
  return if (defined(@{$tablecols{$reftable}}));
  my $in_table = 0;
  my $tbl = "";
  my $colnum = 0;
  my $lines = 0;
  my $this;
  for (@ddfile) {
    if ($in_table && $lines > 0 && m/^\s*(\w+)\s+(\d+)/i) {
      my $member = "\L$1";
      my $bits = $2;
      push(@$this,"  $member bit$bits,");
      if (--$lines == 0) {
	push(@$this,");");
      }
    }
    elsif (m/^\s*\@(\w+)\s+(\d+)/i) {
      $in_table = 0;
      $tbl = "\L$1";
      next if ($tbl ne $reftable);
      $colnum = 0;
      $in_table = 1;
    }
    elsif ($in_table && m/^\s*(\w+):(\S+)\b\s+(\d+)/i) {
      my $type = "\L$1";
      my $col  = "\L$2";
      $lines = $3;
      my $tmp = $col;
      $tmp =~ s/^.*\@(.*)/$1/;
      $col =~ s/\@.*//;
      $col =~ s/\blinkoffset\(/LINKOFFSET\(/;
      $col =~ s/\blinklen\(/LINKLEN\(/;
      $colnum++;
      push(@{$tablecols{$reftable}}, "$colnum $col\@$tmp $type");
      if ($type eq "bitfield") {
	my $bit_type = "${col}_${tmp}_t";
	if (!defined(@{$bitfield{$bit_type}})) {
	  @{$bitfield{$bit_type}} = ();
	  $this = \@{$bitfield{$bit_type}};
	  push(@$this,"");
	  push(@$this,"CREATE TYPE $bit_type (");
	}
	else {
	  $lines = 0;
	}
      }
    }
  }
}

sub copy_setvars {
  for (@ddfile) {
    if (m/^(\$\w+)\s+(\S+)\s*$/i) {
      push(@setddl,"SET $1 = $2;");
    }
  }
}

sub get_cols {
  my ($col_list,$table,@from_tables) = @_;
  my @cols = split(/\s*,\s*/,"\L$col_list");
  if (defined(@{$tablekeycol{$table}})) {
    push(@cols, @{$tablekeycol{$table}});
  }
  my @uniq_cols = ();
  for (@cols) {
    s/^\s+//;
    s/\s+$//;
    my ($left, $right);
    my @pair = split(/\s+as\s+/i); # left as right i.e. colname as nickname
    chomp(@pair);
    print STDERR ">>$table:$_<<\n" if ($verbose);
    if ($#pair + 1 == 2) {
      ($left, $right) = @pair;
      $right =~ s/\@.*//;
      $right .= "\@$table";
      if (!($left =~ m/\@.*/)) { # wasn't a fully qualified column ==> must search
	my $leftcomp = $left;
	$leftcomp =~ s/\..*//;
	my $found = 0;
	my $tbllist = "";
	print STDERR ">>must search its table: left=$left (when right=$right)\n" if ($verbose);
	for (@from_tables) {
	  my $tbl = $_;
	  &get_ddfile($tbl);
	  if (defined(@{$tablecols{$tbl}})) {
	    for (@{$tablecols{$tbl}}) {
	      my ($colnum,$col,$type) = split;
	      $col =~ s/\@.*//;
	      if ($col eq $leftcomp) {
		$tbllist .= "\@$tbl";
		$found++;
	      }
	    } # for (@{$tablecols{$tbl}})
	  }
	}
	if (!$found) {
	  die "Could not find originating table for SELECTed item '$left'. Use syntax 'colname.member\@table'";
	}
	elsif ($found > 1) {
	  die "SELECTed item '$left' is found from more than one table: $tbllist. Use syntax 'colname.member\@table'";
	}
	else {
	  $left .= "$tbllist";
	}
	print STDERR ">>found=$found: left=$left\n" if ($verbose);
      }
      $alias{$left} = $right;
      print STDERR "alias\{$left\}='$right'\n" if ($verbose);
      $revalias{$right} = $left;
    }
    else {
      $left = $right = $pair[0];
    }
    my $keycol = $right;
    $keycol .= "\@$table" if (!($keycol =~ m/\@/));
#fix    $keycol =~ s/\@.*//;
    my $found = 0;
    for (@uniq_cols) {
      if ($_ eq $keycol) {
	$found = 1;
	last;
      }
    }
    push(@uniq_cols,$keycol) if (!$found);
  }

  for (@from_tables) {
    my $tbl = $_;
    &get_ddfile($tbl);
    if (defined(@{$tablecols{$tbl}})) {
      for (@uniq_cols) {
	next if (m/,/); # type already assigned
	my $keycol = $_;
#fix	my $right = "$keycol\@$table";
	my $right = $keycol;
	if (defined($revalias{$right}) && $revalias{$right} =~ m/\./) {
	  $keycol .= "=$revalias{$right}";
#fix	  $keycol =~ s/\@.*//;
	}
	for (@{$tablecols{$tbl}}) {
	  my ($colnum,$col,$type) = split;
	  my $origcol = $col;
	  $col = $alias{$col} if (defined($alias{$col}));
	  my $tmp = $col;
	  $tmp =~ s/^.*\@(\S+)/$1/;
#fix	  $col =~ s/\@.*//;
	  if ($col eq $keycol) {
	    if ($type eq "bitfield") {
	      $origcol =~ s/\@.*//;
	      my $bit_type = "${origcol}_${tmp}_t";
	      $keycol .= " $bit_type,";
	      print STDERR "typeddl(1)[$tbl]:col=$col;origcol=$origcol;tmp=$tmp;bit_type=$bit_type\n" if ($verbose);
	      push(@typeddl,@{$bitfield{$bit_type}});
	    }
	    else {
	      $keycol .= " $type,";
	    }
	    last;
	  }
	} # for (@{$tablecols{$tbl}})
	$_ = $keycol;
      } # for (@uniq_cols)
    } # if (defined(@{$tablecols{$tbl}}))
  } # for (@from_tables)

  # Calculate how many columns still haven't got a type
  my $notype; 
  $notype = 0;
  for (@uniq_cols) {
    next if (m/,/); # type already assigned
    next if (m/=/); # type to be determined from the bitfield
    $notype++;
  }
  if ($notype > 0) {
    for (@uniq_cols) {
      next if (m/,/); # type already assigned
      next if (m/=/); # type to be determined from the bitfield
      print STDERR "get_cols($table): Variable '$_' still without a type\n" if ($verbose);
    }
  }

  if ($notype > 0) {
    for (@from_tables) {
      my $tbl = $_;
      &get_ddfile($tbl);
      if (defined(@{$tablecols{$tbl}})) {
	for (@uniq_cols) {
	  next if (m/,/); # type already assigned
	  next if (m/=/); # type to be determined from the bitfield
	  my $keycol = $_;
	  $keycol =~ s/\@.*//;
	  for (@{$tablecols{$tbl}}) {
	    my ($colnum,$col,$type) = split;
	    my $origcol = $col;
#no	    $col = $alias{$col} if (defined($alias{$col}));
	    my $tmp = $col;
	    $tmp =~ s/^.*\@(\S+)/$1/;
	    $col =~ s/\@.*//;
	    if ($col eq $keycol) {
	      if ($type eq "bitfield") {
		$origcol =~ s/\@.*//;
		my $bit_type = "${origcol}_${tmp}_t";
		$keycol .= " $bit_type,";
		print STDERR "typeddl(2)[$tbl]:col=$col;origcol=$origcol;tmp=$tmp;bit_type=$bit_type\n" if ($verbose);
		push(@typeddl,@{$bitfield{$bit_type}});
	      }
	      else {
		$keycol .= " $type,";
		print STDERR "type found: $keycol\n" if ($verbose);
	      }
	      last;
	    }
	  } # for (@{$tablecols{$tbl}})
	  $_ = $keycol;
	} # for (@uniq_cols)
      } # if (defined(@{$tablecols{$tbl}}))
    } # for (@from_tables)

    $notype = 0;
    for (@uniq_cols) {
      next if (m/,/); # type already assigned
      next if (m/=/); # type to be determined from the bitfield
      $notype++;
    }
    if ($notype > 0) {
      for (@uniq_cols) {
	next if (m/,/); # type already assigned
	next if (m/=/); # type to be determined from the bitfield
	print STDERR "get_cols($table): Variable '$_' still (even after exhaustive search) without a type\n";
      }
      die "Unable to proceed";
    }
  } # if ($notype > 0)
  return @uniq_cols;
}

sub get_pools {
  my $rc = "";
  if ($pools ne "") {
    my @outcome = ();
    $pools =~ s/\s+//g;
    my @pools = split(/,/,$pools);
    for (@pools) {
      my $min = $maxpools;
      my $max = 0;
      if (m/^(\d+)-(\d+)$/) {
	$min = $1;
	$max = $2;
      }
      elsif (m/^(\d+)$/) {
	$min = $1;
	$max = $1;
      }
      elsif (m/^(\d+)-([*])?$/) {
	$min = $1;
	$max = $maxpools;
      }
      else {
	next;
      }
      $min = $maxpools if ($min > $maxpools);
      $min = 1         if ($min < 1);
      $max = $maxpools if ($max > $maxpools);
      $max = 1         if ($max < 1);
      push(@outcome,"$min-$max");
    } # for (@pools)
    for (@outcome) {
      push(@cmd,"-p $_");
      if ($rc ne "") {
	$rc .= ",$_";
      }
      else {
	$rc = $_;
      }
    } # for (@outcome)
  }
  return $rc;
}



__DATA__
use database ECMA //this is a comment; 
create database XYZ;
create link from hdr to body using seqno;
create link from hdr to update using seqno;
align(body,update);
create table hdr as 
  select distinct seqno,lat,lon,OBSTYPE,statid
    from hdr, body
   where obstype = $airep and varno in ($u,$v)
;
create table body as 
  select seqno,varno,press,obsvalue,an_depar,fg_depar
    from hdr, body
   where obstype = $airep and varno in ($u,$v)
;
create table update as 
  select seqno,varno,lores,hires
    from hdr, body, update_1
   where obstype = $airep and varno in ($u,$v)
;
