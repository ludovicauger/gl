
# update Makefile.dep for e-make
# (2000) Eric.Sevault@meteo.fr
# modified Nils Wedi 2001/07/10

$fmodext = $ENV{FMODEXT};
$fmodup  = $ENV{FMODUP};
$odbase  = $ENV{ODBASE} || "__none__";
$yacclex = $ENV{YACCLEX} || "no";
$yacclex = lc($yacclex);
$mkroot  = $ENV{MKROOT} || ".";
$task    = $ENV{TASK} || "";
$odbsql  = '$(ODBSQL)';
@odbsql  = ( "$odbsql",
	     "odb98.flags", "odb98.ok",
	     "odb.ok", "alloc.ok", "privpub.ok", 
	     "swapbytes.ok", "magicwords.ok", "dca.ok",
	     "bits.ok", "idx.ok", "odb_macros.ok", "cdrhook.ok", "pcma_extern.ok",
	     "funcs.ok", "info.ok", "ecstdlib.ok", 
	     "odbcrc.ok", "odbmd5.ok" ); # hardcoding ;-(
@odbmisc = ( "$odbase.ddl_", "$odbase.h" );
$odbmisc = join(" ",@odbmisc);
@odboks  = (@odbmisc);

# read existing Makefile.dep

$fname = "Makefile_" . $fmodext . "_" . $fmodup . ".dep" . ".$task" ;
$fnameold = $fname . "_old";

if ( -f $fname && $odbase eq __none__ ) {
  open DEPEND, "<$fname"
    or die "unable to open $fname\n";
  for ( grep /^.+:.+/, <DEPEND> ) {
    ( $target, $deps ) = split /:/;
    @deps = split /\s+/, $deps;
    $deps{$target} = [ @deps ];
  }
  close DEPEND;
  rename $fname, $fnameold
      or warn "unable to rename $fname to $fnameold\n";
}

# read files

foreach $file ( @ARGV ) {

# ignore files without any suffix
  if (!($file =~ /\./)) {
      print STDERR "***Warning: Ignoring file=$file from dependency checking : no suffix found\n";
      next;
  }

  $code = getcode($file, 1);

  ( $base = $file ) =~ s/\.(\w+)\s*$//;
  $suffix = $1;

  if ( $suffix eq "h" ) {
    $target = "$base.ok";
  }
  elsif ( $suffix eq "inc" ) {
    next;
  }
  elsif ( $yacclex eq "yes" && ( $suffix eq "c" || $suffix eq "l") ) {
    $target = "$base.o";
    if ( $code =~ /^[\#]\s*include\s+[\"]defs[\.]h/ ) { # defs.h included ==> y.tab.h included, too
      $dep = "yacc.o"; # we must enforce 'yacc'-ing to be done first
      $deps{$target} = [ "$dep" ];
    }
  }
  elsif ( $suffix eq "ddl" ) {
    $target = "$base.o";
    if ( -f "$base.ddl" ) {
	$cmd = "perl -w $mkroot/perl/odb_filter_tables.pl $base.ddl|";
	open TG, "$cmd"
	  or die "Unable to '$cmd'";
	@tg = <TG>;
	close TG;
	for ( @tg ) {
	  chop;
	  $target .= " $_.o";
	}
        @alloks = (@odboks);
	while ( ($code =~ /^\s*\#*(?:include)\b[\s\"]+([\w\.]+)/giom) ) {
	  ( $inc = $1 ) =~ s/\.(\w+)\s*$//;
	  $dep = "$inc.ok";
	  push @alloks, $dep;
	  push @odbsql, $dep;
	}
	foreach $dep ( @alloks ) {
	  push @{$deps{$target}}, $dep unless grep { $_ eq $dep } @{$deps{$target}};
	}
	# -- add dependency on the possible rebuilt ODB/SQL compiler executable
	$target = $odbmisc;
	foreach $dep ( @odbsql ) {
	  push @{$deps{$target}}, $dep unless grep { $_ eq $dep } @{$deps{$target}};
	}
	#-- handle problematic *_Sstatic.o -cases
	$target = "$base" . "_Sstatic.o";
	$dep = "do_nothing";
	push @{$deps{$target}}, $dep unless grep { $_ eq $dep } @{$deps{$target}};
    }
  } 
  elsif ( $suffix eq "sql" ) {
    $target  = "$base.o";
    @alloks = (@odboks);
    if ( -f "$odbase.ddl" ) {
      $odbasecode = getcode("$odbase.ddl");
      while ( ($odbasecode =~ /^\s*\#*(?:include)\b[\s\"]+([\w\.]+)/giom) ) {
	( $inc = $1 ) =~ s/\.(\w+)\s*$//;
	$dep = "$inc.ok";
	push @alloks, $dep;
	push @odbsql, $dep;
      }
    }
    foreach $dep ( @alloks ) {
      push @{$deps{$target}}, $dep unless grep { $_ eq $dep } @{$deps{$target}};
    }
    # -- add dependency on the possible rebuilt ODB/SQL compiler executable
    $target = $odbmisc;
    foreach $dep ( @odbsql ) {
      push @{$deps{$target}}, $dep unless grep { $_ eq $dep } @{$deps{$target}};
    }
    #-- handle problematic *_Sstatic.o -cases
    $target = "$odbase" . "_Sstatic.o";
    $dep = "do_nothing";
    push @{$deps{$target}}, $dep unless grep { $_ eq $dep } @{$deps{$target}};
  } 
  else {
    $target = "$base.o";
#    print $code;
    if ( $code =~ /\A\s*\n*module\b\s*(\w+)/gimos ) {
      $module = ( $fmodup eq "yes" ) ? "\U$1" : "\L$1";
      if ( "\L$module" eq "\L$base" ) {
        $target .= " $module.$fmodext";
        $deps{$target} = [ "$file" ];
	if( $fmodup eq "yes" ) {
	  $deps{"$module.$fmodext"} = [ "\L$module.o" ];
	}
      } 
      else {
	if( $fmodup eq "yes" ) {
	  $deps{"$module.$fmodext"} = [ "$file \L$module.o" ];
	} else {
	  $deps{"$module.$fmodext"} = [ "$file" ];
	}
      }
#      print "clue",$file," ",$module . $fmodext;
    }
  }

# filter .s as it only resulted in wrong dependencies
  if ( $suffix ne "s" && $suffix ne "sql") {
#      print $code;
  if ( $suffix ne "c" && $suffix ne "cc" && $suffix ne "h" ) {
    while ( ($code =~ /^\s*\#*(?:use|include)\b[\s\"|\<]+([\w\.\/]+)/giom) ) {
#      print "filter ",$1,$2,$3,"\n";
      #( $base = $1 ) =~ s/\.(\w+)\s*$//;
      ($base,$ext)=($1=~/\/?([\w\.]+?)(?:\.(\w+))?\s*$/);
      $base ||= "";
      $ext ||= "";
      next if ( ($base =~ /^y.tab$/i) || ($base =~ /^iso_c_binding$/i) );
      next if ( $ext eq "inc" );
      $bmod = ( $fmodup eq "yes" ) ? uc($base) : lc($base);
      $dep = ( $ext eq "h" ) ? "$base.ok" : "$bmod.$fmodext";
      push @{$deps{$target}}, $dep unless grep { $_ eq $dep } @{$deps{$target}};
    }
  }
  else {
    while ( ($code =~ /^\s*\#*(?:use|include)\b[\s\"]+([\w\.\/]+)/giom) ) {
#      print "filter ",$1,$2,$3,"\n";
      #( $base = $1 ) =~ s/\.(\w+)\s*$//;
      ($base,$ext)=($1=~/\/?([\w\.]+?)(?:\.(\w+))?\s*$/);
      $base ||= "";
      $ext ||= "";
      next if ( ($base eq "y.tab") || ($base eq "iso_c_binding") );
      $bmod = ( $fmodup eq "yes" ) ? uc($base) : lc($base);
      if ( $suffix eq "c" ) {
	$dep = ( $ext eq "h" ) ? "$base.ok" : "$base.o"; #include "xxx.h" or #include "xxx.c"
      }
      else {
	$dep = ( $ext eq "h" ) ? "$base.ok" : "$bmod.$fmodext";
      }
      push @{$deps{$target}}, $dep unless grep { $_ eq $dep } @{$deps{$target}};
    }
  }
 }
}

open DEPEND, ">$fname"
  or die "unable to open $fname for writting\n";

for ( sort keys %deps ) {
  print DEPEND "$_: @{$deps{$_}}\n";
}

close DEPEND;

#-- local sub routine 

sub getcode {
  my $code = "";
  my ($file, $do_die) = @_;
  return "$code" if (!defined($file));
  $do_die = 0 if (!defined($do_die));
  my $in_error = 0;
  open FILE, "$file" or $in_error = 1;
  if ($in_error && $do_die) {
    die "getcode() at depend.pl: unable to open file $file\n";
  }
  if (!$in_error) {
    $code = join("",grep { /^\s*([\#]\s*include\s+[\"|\<]|use\s+|include\s+[\']|module\s+)/io } <FILE>);
    close FILE;
  }
  return "$code";
}





