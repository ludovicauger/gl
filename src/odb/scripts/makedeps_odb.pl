#!/usr/local/bin/perl

# Read environment variables
$ccpath = $ENV{'CCPATH'};
$tmppath = $ENV{'TMPPATH'};
@ccincl = split(' ',$ENV{'CCINCL'});
@ccdirs = split(' ',$ENV{'CCDIRS'});
$ccmodule = $ENV{'CCMODULE'};
@ccpathm = split(' ',$ENV{'CCPATHM'});
@ccpathe = split(' ',$ENV{'CCPATHE'});
@ccinclm = split(':',$ENV{'CCINCLM'});
@ccincle = split(':',$ENV{'CCINCLE'});

push(@ipaths,$ccpath."/".$ccmodule);
for (@ccincl ) {
  push(@ipaths,$ccpath."/".$_);
}
$i = 0;
for (@ccpathm) {
  push(@ipaths,$_."/".$ccinclm[$i]);
  $i++;
}
$i = 0;
for (@ccpathe) {
  $path = $_;
  @dirs = split(' ',$ccincle[$i]);
  for (@dirs) {
    push(@ipaths,$path."/".$_);
  }
  $i++;
}
print "@ipaths \n";

for (@ipaths) {
  $path = $_;
  chdir($path) || die("Can't cd to $path");
  print "Changing directory to $path\n";
# Obtain list of modules from own VOB

  opendir(DIR,".") || die("Could not open $path");
  (@files)=sort grep(/^\w+\.[Fh](90)*$|/,readdir(DIR));
  closedir(DIR);

# Find out what modules use other modules (and which)

  for (@files) {
    $fname=$_;
    $module = $_;
    if(/.F(90)*$/) {
      $module =~s/^(\w+)\.F(90)*$/$1/;
      push(@modfiles,$fname);
    }
    @lines=&readfile($fname);
    for (@lines) {
      if(/^\s*use\s+\b(\w+)\b/i) {
	$modname=$1;
	$modname =~ tr/A-Z/a-z/;
	$modrec{$module} .= $modname.",";
      }
      if(/^#include\s*"(\w+\.h)"/i) {
	$modname=$1;
	$modrec{$module} .= $modname.",";
      }
    }
  }
}



# Follow up recursive dependencies and add to modrec

$recurse = 1;
while ($recurse) {
  $recurse = 0;
  foreach $module (sort keys(%modrec)) {
    $deps = $modrec{$module};
    chop($deps);
    @depsa = split(/,/,$deps);
    DEPS2: for (@depsa) {
      if($modrec{$_}) {	    
	$deps2 = $modrec{$_};
	chop($deps2);
	@depsa2 = split(/,/,$deps2);
	for (@depsa2) {
	  $mod2 = $_;
	  for (@depsa) {
	    next DEPS2 if ( $_ eq $mod2);
	  }
	  $modrec{$module} .= $mod2.",";
	  $recurse = 1;
	}
      }
    }
  }
}

# make associative array pointing from module to filename

for (@modfiles) {
  $modname =$_;
  $modname =~ s/^(\w+)\.F(90)*$/$1/;
  $mod_to_file{$modname} = $_;
}

# Look through all the files in CCDIRS and find out what module and
# include depandencies thay have got. Construct the moduse and incuse
# associative arrays containing the modules ore include file as keys
# and a list of all the routines dependent on the keys as the target

print "Start building bin files \n";
chdir($ccpath) || die("Can't cd to $ccpath");
#@ccdirs=("sinvect");
for (@ccdirs) { 
  $dir=$_;
  opendir(DIR,$dir) || die("Could not open $dir");
  (@files)=sort grep(/^\w+\.(c|l|y|h|inc|ddl|sql|F(90)*)$/,readdir(DIR));
  $nfil=@files;
  closedir(DIR);
  chdir($dir) || die("Can't cd to $dir"); 
  $db = "";
  if ( $dir =~ /^ddl\./ ) {
      $db=$dir;
      $db =~ s/^ddl\.//;
  }
  print "Directory $dir\n";
#  if ( $db ne "" ) { print "\tODB-database $db\n"; }
  for (@files) {
    $fname=$_;
#    print "fname='$fname'\n";
    @lines=&readfile($fname);
    if ( $db ne "" && $fname =~ /\.sql$/ ) {
	push(@lines,"#include \"$db.ddl\"");
    }
    for (@lines) {
      if(/^\s*(use)\s+\b(\w+)\b/i      | 
	 /^#(include)\s*"(\w+\.h)"/i   |
	 /^#(include)\s*"(\w+\.c)"/i   |
	 /^#(include)\s*"(\w+\.ddl)"/i |
	 /^#(include)\s*"(\w+\.inc)"/i ) {
	$usestmt = $1;
	$modname = $2;
	if ( $usestmt =~ /^use$/i ) { $modname =~ tr/A-Z/a-z/; }
#	print "  modname='$modname'\n";
	$moduse{$modname} .= $dir."/".$fname . ",";
	if ($modrec{$modname}) {
	  $deps = $modrec{$modname};
	  chop($deps);
	  @depsa = split(/,/,$deps);
	  for (@depsa) {
	    $moduse{$_} .= $dir."/".$fname . ",";
	  }
	}
      }
    }
  }
  chdir($ccpath) || die("Can't cd to $ccpath");
}

# Write out the bin files for modules

print "Writing out bin files to $tmppath\n";
chdir($tmppath) || die("Can't cd to $tmppath");
foreach $module (sort keys(%moduse)) {
  $deps = $moduse{$module};
  chop($deps);
  @depsa = split(/,/,$deps);
  &make_uniq(*depsa);
  if( $module =~/\.(h|inc|ddl|c)$/) {
    $file = $module;
  } else {
    $file = $mod_to_file{$module};
  }
  open(OUT,">".$file)|| die("Could not open $file");
  for (@depsa) {
    print OUT "$_\n";
  }
  close(OUT);
}


#---------------------------------------------------------------------

sub readfile {
  local($fname)=@_;
  local(@lines);
  if(!open(INFIL,$fname)) {
    print STDERR "Can't open $fname \n";
    next;
  }
  @lines=<INFIL>;
  close INFIL;
  (@lines);
}
sub make_uniq {
  local(*vars) = @_;
  local(@vars_uq);
  @vars_uq=();
  $varold="";
  for (sort @vars) {
    if( $_ ne $varold ) {
      push(@vars_uq,$_);
      $varold=$_;
    }
  }
  @vars=@vars_uq;
}




