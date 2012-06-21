use strict;
use Getopt::Long;

#--- Globals ---

my $undef = "_undef_";

my $allattr = 0;
my %allfrom = (); 
my $debug = 0;
my $devnull = "/dev/null";
my $master = "hdr.seqno";
my $mdi = 2147483647;
my $mysql = "_mysql";
my $last_table = $undef;
my $setvar_print = 1;
my $verbose = 0;

#--- Argument list processing --

my $aidfile = $devnull;
my $flagsfile = $devnull;
my $minmaxfile = $devnull;
my $mysqlfile= $devnull;
my $odblabel = "";
my $odbsqlfile= $devnull;
my $schemafile = $devnull;
my $system_configfile = $devnull;
my $user_configfile = $devnull;

GetOptions(
	   "database_label_of_odb=s" => \$odblabel,
	   "flags_file=s" => \$flagsfile,
	   "odb_schema_input_file=s" => \$schemafile,
	   "system_config_file=s" => \$system_configfile,
	   "user_config_file=s" => \$user_configfile,
	   "minmax_input_file=s" => \$minmaxfile,
	   "mysql_output_file=s" => \$mysqlfile,
	   "odbsql_output_file=s" => \$odbsqlfile,
	   "aid_file_for_f90=s" => \$aidfile,
	   "master_column_name=s" => \$master,
	   "debug!" => \$debug,
	   "verbose!" => \$verbose,
	   "set_variable_print!" => \$setvar_print,
	   "translate_all_attributes!" => \$allattr,
	  );

my ($master_tbl, $master_col) = &get_tblcol($master);
$master = "$master_tbl.$master_col";
my $odbmaster = "$master_col\@$master_tbl";

exit 1 if ($odblabel eq "");

$schemafile = "$odblabel.sch"   if ($schemafile eq $devnull);

$flagsfile  = "$odblabel.flags" if ($flagsfile eq $devnull);
$flagsfile  = $devnull if (! -r $flagsfile);

#--- Initialize ---

my $nsets = 0;
my %set = ();

my $ntypes = 0;
my %type = ();
my $nrefs = 0;
my %typeref = ();

my $ntables = 0;
my %table = ();
my %tablechild = ();
my @tableorder = ();
my %wherecond = ();
my %parents = ();

my %reqtable = ();
my %reqattr = ();

my %attrinfo = ();
my %attrinttype = ();

my %idmap = ();
my %typemap = ();
my %exclude = ();

#--- Read config (i.e. wishlist) ---

print STDERR "Opening F90 aid-file '$aidfile' for writing\n";
open(AID,"> $aidfile") || die "Unable to open aid-file '$aidfile' for writing";
&read_config($user_configfile, $system_configfile);
close(AID);

&add_config($master) if (!&in_config($master));

#--- Read and store from data layout ---

print STDERR "Opening ODB schema-file '$schemafile' for reading\n";
open(IN, "< $schemafile") || die "Unable to open ODB schema-file '$schemafile' for reading";
my @in = <IN>;
close(IN);

&read_set();
&read_type();
&read_table();

#--- Read min/max -file ---

&read_minmax($minmaxfile);

#--- Print MySQL schema ---

&print_mysql($mysqlfile);

#--- Print ODB/SQL for data fetching ---

&print_odbsql($odbsqlfile);

#--- Debug print ---

if ($debug) {
  &dbgprint_set();
  &dbgprint_type();
  &dbgprint_table();
}

#--- Subroutines ---

#== SET ==

sub read_set {
  for (@in) {
    if (m/^\s*SET\s+\$(\w+)\s*=\s*(\S+)\s*;/i) {
      my $name = $1; $name =~ tr/A-Z/a-z/;
      my $value = $2;
      $nsets++;
      $set{$name} = $value;
    }
    elsif (m/^\s*SET\s+\$(\w+)\s*;/i) {
      my $name = $1; $name =~ tr/A-Z/a-z/;
      my $value = 0;
      $nsets++;
      $set{$name} = $value;
    }
  }
}

sub dbgprint_set() {
  if ($nsets > 0) {
    my $name;
    for $name (sort keys %set) {
      my $value = $set{$name};
      print STDERR "SET \$$name = $value\n";
    }
  }
}

#== TYPE ==

sub read_type {
  my $in_type = 0;
  my $tp = "";
  for (@in) {
    if (m/^\s*CREATE\s*TYPE\s+(\w+)\b/i) {
      $tp = $1; $tp =~ tr/A-Z/a-z/;
      $ntypes++;
      @{$type{$tp}} = ();
      $typemap{$tp} = "INT UNSIGNED" if ($tp =~ m/(bitfield|_t$)/ && !defined($typemap{$tp}));
      $in_type = 1;
    }
    elsif ($in_type && m/^\s*(\w+)\s+bit(\d+)/i) {
      my $member = $1; $member =~ tr/A-Z/a-z/;
      my $bits   = $2;
      push(@{$type{$tp}}, "$member $bits");
    }
    if ($in_type && m/;/) {
      $tp = "";
      $in_type = 0;
    }
  }
}
  
sub dbgprint_type() {
  if ($ntypes > 0) {
    my $tp;
    for $tp (sort keys %type) {
      print STDERR "TYPE $tp\n";
      print STDERR "\t(Referenced by$typeref{$tp})\n" if (defined($typeref{$tp}));
      for (@{$type{$tp}}) {
	print STDERR "\t$_\n";
      }
    }
  }
}

#== TABLE ==

sub read_table {
  my $in_table = 0;
  my $tbl = "";
  for (@in) {
    if (m/^\s*CREATE\s*TABLE\s+(\w+)\b/i) {
      $tbl = $1; $tbl =~ tr/A-Z/a-z/;
      next if (defined($exclude{$tbl}));
      $reqtable{$tbl} = 0 if ($allattr && !defined($reqtable{$tbl}));
      $allfrom{$tbl} = 1 if ($allattr);
      push(@tableorder, $tbl);
      $ntables++;
      @{$table{$tbl}} = ();
      $in_table = 1;
    }
    elsif ($in_table && m/^\s*(\w+)\s+\@link/i) {
      my $col = $1; $col =~ tr/A-Z/a-z/;
      next if (defined($exclude{$col}));
      @{$tablechild{$tbl}} = () if (!defined($tablechild{$tbl}));
      push(@{$tablechild{$tbl}}, $col);
      @{$parents{$col}} = () if (!defined($parents{$col}));
      push(@{$parents{$col}}, $tbl);
    }
    elsif ($in_table && m/^\s*(\w+)\s+(\w+)/) {
      my $col = $1; $col =~ tr/A-Z/a-z/;
      my $type = $2; $type =~ tr/A-Z/a-z/;
      my $tmp = "$tbl.$col";
      &add_config($tmp, $col) if (!defined($reqattr{$tmp}) && defined($allfrom{$tbl}));
      push(@{$table{$tbl}}, "$col $type");
      if (&in_config($tmp) && $type =~ m/(bitfield|_t$)/) {
	$typeref{$type} = "" if (!defined($typeref{$type}));
	$typeref{$type} .= ":$tmp";
	$nrefs++;
      }
    }
    if ($in_table && m/;/) {
      $tbl = "";
      $in_table = 0;
    }
  }
}

sub dbgprint_table() {
  if ($ntables > 0) {
    my $tbl;
    for $tbl (sort keys %table) {
      print STDERR "TABLE $tbl\n";
      for (@{$table{$tbl}}) {
	print STDERR "\t$_\n";
      }
      if (defined($tablechild{$tbl})) {
	for (@{$tablechild{$tbl}}) {
	  print STDERR "\t$_ [child]\n";
	}
      }
    }
  }
}

#== CONFIG ==

sub get_tblcol {
  my ($key) = @_;
  my @rc = ("$last_table",$undef);
  $key =~ tr/A-Z/a-z/;
  $key =~ s/\s+//g;
  if ($key eq "*") {
    @rc = ("$last_table", "*");
  }
  elsif ($key =~ m/\./) {
    @rc = split(/\./,$key);
  }
  elsif ($key =~ m/\@/) {
    @rc = reverse(split(/\@/,$key));
  }
  else {
    @rc = ("$last_table", "$key");
  }
  return @rc; # returns ($tbl, $col) -array; in this order
}

sub add_config {
  my ($tblcol, $alias) = @_;
  my ($tbl,$col) = &get_tblcol($tblcol);
  return if ($tbl eq $undef || $col eq $undef);
  my $tmp = "$tbl.$col";
  return if (defined($reqattr{$tblcol}));
  $reqtable{$tbl} = 0 if (!defined($reqtable{$tbl}));
  $reqtable{$tbl}++;
  $alias = "$col" if (!defined($alias));
  $reqattr{$tmp} = "$alias";
}

sub in_config {
  return 1 if ($allattr);
  my ($tblcol) = @_;
  return 1 if (defined($reqattr{$tblcol}));
  my ($tbl,$col) = &get_tblcol($tblcol);
  return 1 if (defined($allfrom{$tbl}));
  return 0;
}

sub read_config {
  for (@_) {
    my $infile = $_;
    if (defined($infile) && $infile ne "" && $infile ne $devnull && -r $infile) {
      my $in_exclude = 0;
      my $in_idmap = 0;
      my $in_typemap = 0;
      $last_table = $undef;
      print STDERR "Opening config file '$infile' for reading\n";
      open(IN,"< $infile") || die "Unable to open config file '$infile' for reading";
      for (<IN>) {
	next if (m/^\s*$/); # skip blank lines
	s/^\s+//;
	chomp;
	next if (m?^(\#|\!|//|--)?); # skip lines starting with '#' or '!' or '//' or '--'
	if (m/^\[\s*(\w+)\s*\]/) { # [table]
	  $last_table = $1;
	  $in_exclude = 0; $in_idmap = 0; $in_typemap = 0;
	  next;
	}
	elsif (m/^\[\s*(\*)\s*\]/) { # [*]
	  $last_table = "";
	  $allattr = 1;
	  $in_exclude = 0; $in_idmap = 0; $in_typemap = 0;
	  next;
	}
	elsif (m#/\s*end\s*/#i) {
	  $in_exclude = 0; $in_idmap = 0; $in_typemap = 0;
	  next;
	}
	elsif (m#/\s*exclude\s*/#i) {
	  $in_exclude = 1; $in_idmap = 0; $in_typemap = 0;
	  next;
	}
	elsif (m#/\s*idmap\s*/#i) {
	  $in_exclude = 0; $in_idmap = 1; $in_typemap = 0;
	  next;
	}
	elsif (m#/\s*typemap\s*/#i) {
	  $in_exclude = 0; $in_idmap = 0; $in_typemap = 1;
	  next;
	}
	elsif ($in_exclude && m/^(\w+)\s*$/) {
	  my $tbl = $1; $tbl =~ tr/A-Z/a-z/;
	  $exclude{$tbl} = 1;
	  next;
	}
	elsif ($in_idmap && m/^(\w+)\s*=>\s*(\w+)\s*$/) {
	  my $from = $1; $from =~ tr/A-Z/a-z/;
	  my $to   = $2; $to   =~ tr/A-Z/a-z/;
	  $idmap{$from} = $to;
	  next;
	}
	elsif ($in_typemap && m/^(\w+)\s*=>\s*(.*)\s*$/) {
	  my $from = $1; $from =~ tr/A-Z/a-z/;
	  my $to   = $2;
	  $typemap{$from} = $to; 
	  next;
	}
	else {
	  $in_exclude = 0; $in_idmap = 0; $in_typemap = 0;
	}
	next unless (m/^(\w+|\$\w+)/);
	my ($odbname, $aliasname, $descr, $units, $a, $b, $odbfilter) = split(/\s*:\s*/);
	$odbname =~ tr/A-Z/a-z/;
	if ($odbname =~ m/^(\$\w+)/) {
	  if (defined($descr)) {
	    $units = "" if (!defined($units));
	    $attrinfo{$1} = "$descr:$units:::";
	  }
	  next;
	}
	my ($tbl,$col) = &get_tblcol($odbname);
	if ($col eq "*") {
	  $allfrom{$tbl} = 1;
	  next;
	}
	my $tmp = "$tbl.$col";
	next if (&in_config($tmp));
	$aliasname = "$col" if (!defined($aliasname) || $aliasname eq "");
	$aliasname =~ tr/A-Z/a-z/;
	&add_config($tmp, $aliasname);
	$descr = "$aliasname" if (!defined($descr) || $descr eq "");
	$units = "" if (!defined($units));
	$a = 1 if (!defined($a) || $a eq "");
	$b = 0 if (!defined($b) || $b eq "");
	print AID "$col\@$tbl $a $b\n";
	if (defined($odbfilter) && $odbfilter ne "") {
	  $wherecond{$tbl} = "" if (!defined($wherecond{$tbl}));
	  $odbfilter =~ s/\b(and|or|in|not|between|like|rlike|notin)\b/uc($1)/gei;
	  $odbfilter =~ s/\'/\"/g;
	  $wherecond{$tbl} .= "\n  AND ($odbfilter)";
	}
	else {
	  $odbfilter = "";
	}
	$attrinfo{$tmp}  = "$descr:$units:$a:$b:$odbfilter";
      }
      close(IN);
      $last_table = $undef;
    }
  }
}

sub read_minmax {
  for (@_) {
    my $infile = $_;
    if (defined($infile) && $infile ne "" && $infile ne $devnull && -r $infile) {
      $last_table = $undef;
      print STDERR "Opening min/max -file '$infile' for reading\n";
      open(IN,"< $infile") || die "Unable to open min/max -file '$infile' for reading";
      for (<IN>) {
	next if (m/^\s*$/); # skip blank lines
	s/^\s+//;
	chomp;
	next if (m?^(\#|\!|//|--)?); # skip lines starting with '#' or '!' or '//' or '--'
	if (m/^\[\s*(\w+)\s*\]/) { # [table]
	  $last_table = $1;
	  next;
	}
	next unless (m/^\w+/);
	s/\s+/ /g;
	my ($odbname, $minval, $maxval) = split(/\s+/);
	next if (!defined($minval) && !defined($maxval));
	next if ($minval > $maxval);
	next if ($minval <= -$mdi || $maxval >= $mdi);
	next if ($minval != int($minval) || $maxval != int($maxval));
	my ($tbl,$col) = get_tblcol($odbname);
	my $tmp = "$tbl.$col";
	next if (!&in_config($tmp));
	my $intlen = 0;
	if    ($minval >=      0 && $maxval <=   255) { $intlen =  1; }
	elsif ($minval >=   -128 && $maxval <=   127) { $intlen = -1; }
	elsif ($minval >=      0 && $maxval <= 65535) { $intlen =  2; }
	elsif ($minval >= -32768 && $maxval <= 32767) { $intlen = -2; }
	elsif ($minval >=      0 && $maxval <   $mdi) { $intlen =  4; }
	elsif ($minval >   -$mdi && $maxval <   $mdi) { $intlen = -4; }
	else { next; }
	my $type = "";
	if    (abs($intlen) == 1) { $type = "TINYINT"; }
	elsif (abs($intlen) == 2) { $type = "SMALLINT"; }
	elsif (abs($intlen) == 4) { $type = "INT"; }
	else { next; }
	if ($intlen > 0) { $type .= " UNSIGNED"; }
	$attrinttype{$tmp} = $type;
	print STDERR "$_ ($type:$intlen)\n" if ($debug);
      }
      close(IN);
      $last_table = $undef;
    }
  }
}

#== MYSQL ==

sub print_mysql {
  my ($outfile) = @_;
  print STDERR "Opening MySQL schema file '$outfile' for writing\n";
  open(DDL,"> $outfile") || die "Unable to open MySQL schema file '$outfile' for writing";
  print DDL "\n-- Main TABLEs and their associated information TABLEs --\n";
  my $tbl;
  for $tbl (@tableorder) {
    next if (!defined($reqtable{$tbl}));
    my $rt = $tbl;
    $rt = defined($idmap{$tbl}) ? $idmap{$tbl} : $tbl;
    print DDL "\nCREATE TABLE $rt (\n";
    my $unique = ($tbl eq $master_tbl) ? " UNIQUE" : "";
    print DDL "  _id INT NOT NULL$unique,\n";
    for (@{$table{$tbl}}) {
      my ($col, $type) = split(/\s+/);
      my $tmp = "$tbl.$col";
      next if ($tmp eq $master); # we skip the master purposely
      if (&in_config($tmp)) {
	my $extra = "";
	my $ra = $reqattr{$tmp};
	$ra = defined($idmap{$ra}) ? $idmap{$ra} : $ra;
#	$extra .= " NOT NULL UNIQUE" if ($tmp eq $master);
	if (defined($typemap{$type}) && defined($typeref{$type})) {
	  my $add = "_$tmp";
	  $add =~ s/\./\$/;
	  $extra .= " COMMENT '$add'";
	}
	if (defined($attrinttype{$tmp})) {
	  $type = $attrinttype{$tmp};
	}
	else {
	  $type = defined($typemap{$type}) ? $typemap{$type} : $type;
	}
	print DDL "  $ra $type$extra,\n";
      }
    }
    print DDL "  _id_$rt INT UNSIGNED AUTO_INCREMENT NOT NULL,\n";
    print DDL "  PRIMARY KEY(_id, _id_$rt),\n";
    print DDL ");\n";
    my $infotbl = "_info4$rt";
    print DDL "\nCREATE TABLE $infotbl (\n";
    print DDL "  name VARCHAR(255),\n";
    print DDL "  odbname VARCHAR(255),\n";
    print DDL "  description VARCHAR(255),\n";
    print DDL "  units VARCHAR(255),\n";
    print DDL "  a DOUBLE PRECISION,\n";
    print DDL "  b DOUBLE PRECISION,\n";
    print DDL "  odbfilter VARCHAR(255),\n";
    print DDL ");\n";
    for (@{$table{$tbl}}) {
      my ($col, $type) = split(/\s+/);
      my $tmp = "$tbl.$col";
      next if ($tmp eq $master); # we skip the master purposely
      if (&in_config($tmp)) {
	my $ra = $reqattr{$tmp};
	$ra = defined($idmap{$ra}) ? $idmap{$ra} : $ra;
	print DDL "INSERT INTO $infotbl (name, odbname, description, units, a, b, odbfilter)\n VALUES (";
	print DDL "'$ra', '$col\@$tbl', ";
	my($descr, $units, $a, $b, $filter) = split(/\s*:\s*/, defined($attrinfo{$tmp}) ? $attrinfo{$tmp} : "");
	$descr = "$ra" if (!defined($descr) || $descr eq "");
	$units = " "   if (!defined($units) || $units eq "");
	$a = 1         if (!defined($a) || $a eq "");
	$b = 0         if (!defined($b) || $b eq "");
	$filter = " "  if (!defined($filter) || $filter eq "");
	print DDL "'$descr', '$units', $a, $b, '$filter');\n";
      }
    }
  }
  if ($nrefs > 0) {
    print DDL "\n-- Auxiliary TABLEs --\n";
    my $tp;
    for $tp (keys %typeref) {
      my $t = $typeref{$tp};
      $t =~ s/^\s*://;
      my @types = split(/\s*:\s*/, $t);
      for (@types) {
	s/\./\$/;
	$tbl = "_$_";
	print DDL "\nCREATE TABLE $tbl (\n";
	print DDL "  name VARCHAR(64),\n";
	print DDL "  offset TINYINT,\n";
	print DDL "  length TINYINT,\n";
	print DDL "  mask   INT UNSIGNED,\n";
	print DDL ");\n";
	my $mask;
	my $nbits = 0;
	for (@{$type{$tp}}) {
	  my ($member, $bits) = split(/\s+/);
	  $mask = ($bits >= 32) ? 4294967295 : (1<<$bits)-1;
	  print DDL "INSERT INTO $tbl (name, offset, length, mask)";
	  print DDL " VALUES ('$member', $nbits, $bits, $mask);\n";
	  $nbits += $bits;
	}
	$mask = ($nbits >= 32) ? 4294967295 : (1<<$nbits)-1;
	print DDL "INSERT INTO $tbl (name, offset, length, mask)";
	print DDL " VALUES ('total#', -1, $nbits, $mask);\n";
      }
    }
  }
  if ($nsets > 0 && $setvar_print) {
    print DDL "\n-- ODB's SET-variables --\n";
    my $name;
    print DDL "\nCREATE TABLE _set (\n";
    print DDL "  name VARCHAR(64),\n";
    print DDL "  value DOUBLE PRECISION,\n";
    print DDL "  description VARCHAR(255) DEFAULT ' ',\n";
    print DDL ");\n";
    for $name (sort keys %set) {
      my $value = $set{$name};
      my $tmp = "\$$name";
      my($descr, $units) = split(/\s*:\s*/, defined($attrinfo{$tmp}) ? $attrinfo{$tmp} : "");
      $descr = "" if (!defined($descr) || $descr eq "");
      $units = "" if (!defined($units) || $units eq "");
      if ($descr eq "") {
	print DDL "INSERT INTO _set (name, value) VALUES ('$tmp', $value);\n";
      }
      else {
	$descr .= "; units $units" if ($units ne "");
	print DDL "INSERT INTO _set (name, value, description)\n VALUES (";
	print DDL "'$tmp', $value, '$descr');\n";
      }
    }
  }
  close(DDL);
}

#=== ODB/SQL ===

my %written = ();
my %done = ();
my @fromlist = ();

sub get_odbattr {
  my ($tbl) = @_;
  my $space = "         ";
  my $rc = "";
  if (defined($reqtable{$tbl})) {
    for (@{$table{$tbl}}) {
      my ($col, $type) = split(/\s+/);
      my $tmp = "$tbl.$col";
      $rc .= "\n$space$col\@$tbl," if (&in_config($tmp));
    }
  }
  return $rc;
}

sub print_where {
  for (@_) {
    if (defined($wherecond{$_})) {
      print SQL "  $wherecond{$_}\n";
    }
  }
}

sub rec_parents() {
  my ($tbl) = @_;
  $tbl =~ tr/A-Z/a-z/;
  my $rc = "";
  if (!defined($done{$tbl})) {
    $done{$tbl} = 1;
    $rc = "$tbl/";
  }
  if ($tbl ne $master_tbl && defined($parents{$tbl})) {
    for (@{$parents{$tbl}}) {
      $rc .= &rec_parents($_);
    }
  }
  return "$rc";
}

sub rec_print_sql {
  my ($tbl) = @_;
  return if (!defined($tablechild{$tbl}));
  for (@{$tablechild{$tbl}}) {
    my $child = $_;
    if (!$written{$child}) {
      if (defined($reqtable{$child})) {
	print SQL "CREATE VIEW $child$mysql AS\n";
	my $odbattr = &get_odbattr($child);
	print SQL "  SELECT $odbmaster,$odbattr\n";
	print SQL "  FROM ";
	push(@fromlist,$child);
	for (@fromlist) { print SQL "$_,"; }
	print SQL "\n  WHERE 1";
	my $cnt = 0;
	my $prev = "";
	for (@fromlist) {
	  print SQL "  AND ($_.len\@$prev > 0)" if ($cnt > 0);
	  print_where($_);
	  $cnt++;
	  $prev = $_;
	}
	print SQL ";\n";
	$written{$child} = 1;
	pop(@fromlist);
      }
      &rec_print_sql($child);
    }
  }
}

sub print_odbsql {
  my ($outfile) = @_;
  print STDERR "Opening ODB/SQL schema file '$outfile' for writing\n";
  open(SQL,"> $outfile") || die "Unable to open MySQL schema file '$outfile' for writing";
  print SQL "READONLY;\n";
  
  my $tbl;
  
  for $tbl (@tableorder) { $written{$tbl} = 0; }
  
  my $consider_tables= ($allattr) ? "*" : "/$master_tbl/";
  if (!$allattr) {
    $done{$master_tbl} = 1;
    for $tbl (@tableorder) {
      next if (!defined($reqtable{$tbl}));
      $consider_tables .= &rec_parents($tbl);
    }
  }
  print SQL "// ODB_CONSIDER_TABLES=$consider_tables\n";
  
  print SQL "CREATE VIEW $master_tbl$mysql AS\n";
  my $odbattr = &get_odbattr($master_tbl);
  print SQL "  SELECT $odbmaster,$odbattr\n";
  print SQL "  FROM $master_tbl\n";
  print SQL "  WHERE 1";
  print_where($master_tbl);
  print SQL ";\n";
  $written{$master_tbl} = 1;
  
  push(@fromlist, $master_tbl);
  &rec_print_sql($master_tbl);
  
  for $tbl (@tableorder) {
    if (defined($reqtable{$tbl}) && !$written{$tbl} && defined($tablechild{$tbl})) {
      my $child;
      for $child (@{$tablechild{$tbl}}) {
	next unless ($child eq $master_tbl);
	print SQL "CREATE VIEW $tbl$mysql AS\n";
	$odbattr = &get_odbattr($tbl);
	print SQL "  SELECT $odbmaster,$odbattr\n";
	print SQL "  FROM $tbl,$master_tbl\n";
	print SQL "  WHERE $master_tbl.len\@$tbl == 1";
	print_where($master_tbl);
	print_where($tbl);
	print SQL ";\n";
	$written{$tbl} = 1;
	last;
      }
    }
  }
  
  for $tbl (@tableorder) {
    if (defined($reqtable{$tbl}) && !$written{$tbl}) {
      print SQL "CREATE VIEW $tbl$mysql AS\n";
      $odbattr = &get_odbattr($tbl);
      print SQL "  SELECT $odbattr\n";
      print SQL "  FROM $tbl\n";
      print SQL "  WHERE 1";
      print_where($tbl);
      print SQL ";\n";
      $written{$tbl} = 1;
    }
  }
}



