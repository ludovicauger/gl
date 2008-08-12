#!/usr/bin/perl  -I/home/khatib/bin/gmkpack.6.3.1beta4/aux

use File::Find;

require 'lib-file.pl';
require 'lib-shell.pl';


#
## SUB Exit: exit if error 
#

sub Exit {
  my $msg = shift;
  print STDERR "gmak: Error: $msg\n";
  exit(1); 
}


#
## SUB Warn: send a warning to standard error output
#

sub Warn {
  my $msg = shift;
  print STDERR "gmak: Warning: $msg\n"; 
}


#
## SUB Eval: read parameters from a file 
#

sub Eval {

  my $file = shift;
  my $content = &cat( $file );

  $content =~ s/\s+\\\n\s*/ /g;

  my @LIST;

  if ( $file eq $GCOCONF ) { @LIST = @VARLIST }
  else { @LIST = @CONF_VARLIST }

  my @cmd  = split /\n/, $content;

  for ( @cmd ) {

    if ( $_ !~ /^#/ && $_ !~ /^\s*$/ ) {

      $_ =~ s/^\s*//;
      $_ =~ s/\s*$//;
      $_ =~ s/\$\*/\\\$\\\*/g;

      ( $param, $value ) = ( $_ =~ /^(\w+)\s*=\s*(.*)$/ );

      if ( grep { $_ eq $param } @LIST ) {
        eval ( '$' . $param . ' = "' . $value . '"' );
        eval ( '$GMKLOC{"' . $param . '"} = "' . $value . '"' );
      }
      elsif ( $file ne $GCOCONF ) { &Warn( "'$param' can't be modified in file '$file'" ) }

    }

  }

}


#


#
## SUB reset_loc: reset hash GMKLOC
#

sub reset_loc {

  %GMKLOC = ();

  $GMKLOC{'MODINC'}      = $MODINC;
  $GMKLOC{'MODEXT'}      = $MODEXT;
  $GMKLOC{'INC_PATH'}    = $INC_PATH;
  $GMKLOC{'MKTOP'}       = $MKTOP;
  $GMKLOC{'MKMAIN'}      = $MKMAIN;
  $GMKLOC{'MKPACK'}      = $MKPACK;
  $GMKLOC{'MKPROJECT'}   = $MKPROJECT;
  $GMKLOC{'MODE'}        = $MODE;
  $GMKLOC{'DEPSEARCH'}   = $DEPSEARCH;
  $GMKLOC{'MKBRANCHES'}  = $MKBRANCHES;
  $GMKLOC{'SRC_NOTUSED'} = $SRC_NOTUSED;
  $GMKLOC{'DIR_NOTUSED'} = $DIR_NOTUSED;

}


#
#

#
## SUB getdeps: get dependencies
#

sub getdeps {

  my $file   = shift;
  my $branch = $GMKFPROP{$file}{branch};
  my $base   = &basename( $file );

  if ( ! $branch ) {
    $GMKFPROP{$file}{branch} = $GMKLOCBR;
    $branch = $GMKLOCBR;
  }

  my $content  = &cat( "$MKTOP/$branch/$file" );
  my $isModule = 0;
  my $modname;

  ( $modname ) = ( $content =~ /^\s*module\s+([\w\-]+)/im );

  if ( $modname ) { $isModule = 1 }
  else { ( $modname ) = ( $base =~ /^(.*)\.(c|f|F|f90|F90|mnh|h|inc|sql|ddl)$/ ) }

  $modname =~ tr/A-Z/a-z/;

  $MODEXT = $GMKLOC{'MODEXT'};

  my @mod = map { ( $mod = $_ ) =~ tr/A-Z/a-z/;"$mod.$MODEXT" } ( $content =~ /^\s*use\s+([\w\-]+).*$/img );
  my @inc1 = ( $content =~ /^\s*#include\s*"([\w\-\.]+\.h)"/mig );
  my @inc2 = ( $content =~ /^\s*include\s*'([\w\-]+\.inc)'/mig );
  my @inc  = ( @inc1, @inc2 );

  map { $_ =~ s/\.(h|inc)$/\.ok/ } @inc;

  @mod = &tri_unique( @mod );
  @inc = &tri_unique( @inc );

  my %out = (
              mod     => [ @mod ],
              inc     => [ @inc ],
              modname => $modname,
              module  => $isModule,
            );

  return %out;

}

#
## SUB mk_depend: create dependencies file
#

sub mk_depend {

  open DEP, ">$MKTMP/local.sds" or Exit( "Can't open file '" . &basename( $file ) . "'" );

  print ">  Creating list of dependencies ...\n";

  my $olddir;
  my @list = split /\n/, &cat( "$MKTMP/packlist" );

  foreach $file ( @list ) {

    $base = &basename( $file );
    $dir  = &dirname( $file );

    if ( $olddir ne $dir ) {
      &reset_loc;
      chdir ( "$MKMAIN/$dir" );
      $olddir = $dir;
    }

    print "  > $file\n";

    $content = &cat( $base );

    %filedeps = &getdeps( $file );
    @mod      = @{$filedeps{mod}};
    @inc      = @{$filedeps{inc}};
    $modname  = $filedeps{modname};
    $isModule = $filedeps{module};

    @tmp = ( @mod, @inc );
    map { $_ = "'$_'" } @tmp;
    $inc = join ",", @tmp;

    $branch = $GMKLOCBR;

    $m = ( $isModule ? $file : '' );

    if ( $m ) {
      print DEP "\$GMKFPROP{'$file'}{modname} = '$modname'; \$GMKFPROP{'$file'}{branch} = '$branch'; \@{\$GMKFPROP{'$file'}{deps}} = ( $inc ); \$GMKNAME{'$modname'} = '$m';\n";
    }
    else {
      print DEP "\$GMKFPROP{'$file'}{modname} = '$modname'; \$GMKFPROP{'$file'}{branch} = '$branch'; \@{\$GMKFPROP{'$file'}{deps}} = ( $inc );\n";
    }

  }

  &reset_loc;
  close DEP;

}


#
#
## SUB mk_dep_list: dependencies search
#

sub mk_dep_list {

  print ">  Searching dependencies...\n";

  @GMKDEPS = ();

  for ( %GMKFPROP )
    { push( @GMKDEPS, "$_:$GMKFPROP{$_}{modname}: @{$GMKFPROP{$_}{deps}}" ) }

  @GMKDEPLIST = ();

  foreach $file ( @GMKTOPLIST ) {
    if ( $GMKFLAGDEP{$file} ne "1" && $GMKFLAGCOMP{$file} ) { &deps( $file ) }
    $GMKFLAGDEP{$file} = 1;
  }

  %tmp = (); @GMKDEPLIST = grep { $tmp{$_}++ == 0 } @GMKDEPLIST;

}


#
## SUB deps: search for a file's dependencies
#

sub deps {

  my $fullname = shift;
  my $deck     = &basename( $fullname );
  my $base;
  my $suff;
  my $mod;
  my $dep;

  print "  > dependencies of $fullname ...\n";

  $GMKFLAGDEP{$fullname} = 1;

  print "    > $fullname from '$GMKFPROP{$fullname}{branch}'\n";

  if ( $deck =~ /^(.*)\.(f|F|f90|F90|mnh|h|inc)$/ ) {

    $base = $1;
    $suff = $2;

    if ( $suff eq 'h' || $suff eq 'inc' ) { $dep = "$base.ok" }

    else {

      $dir = &dirname( $fullname );
     
      if ( $dir =~ /module/ ) { $dep = "$GMKFPROP{$fullname}{modname}.$MODEXT" }
     
      else { $dep = "$base.$MODEXT" }

    };

    my @deps = map { transform($_) } grep { index( $_, " $dep" ) >= 0 } @GMKDEPS;
    @deps = grep { $proj = (split /\//)[0]; $MKPROJECT =~ /\s*$proj\s*/ } @deps;

    for ( @deps ) { print "    > $_ from '$GMKFPROP{$_}{branch}'\n" }

    push( @GMKDEPLIST, @deps );

    for ( @deps ) {
      if ( is_module($_) ) {
        &deps( $_ ) if $GMKFLAGDEP{$_} ne "1";
      }
    }

  }

}


sub transform {  return (split /:/, shift)[0] };



#
## SUB mk_files_properties: get files' properties
#

sub mk_files_properties {

  print ">  Read dependencies ...\n";

  foreach $branch ( split /\s+/, $MKBRANCHES ) {

    $GMKDEP = "$MKTOP/.gmak/$branch.sds";
    if ( $branch eq $GMKLOCBR ) { $GMKDEP = "$MKTMP/$branch.sds"}
    $coderep = &plEval( $GMKDEP );
    Exit( "File '$GMKDEP' not found" ) if $coderep;

    if ( $branch eq $GMKLOCBR && ! @_ )
      { @COMPLIST = grep { $GMKFPROP{$_}{branch} eq $branch } %GMKFPROP }

  }

}

#
#
## SUB get_gmk_env: return a gmak's env variable
#

sub get_gmk_env {

  my $param = shift;

  if ( $param eq 'INC_PATH' ) {
    &get_inc_path;
    return;
  }

  print "$param=\"$GMKLOC{$param}\"\n";

}



#
## SUB ord_top_list
#

sub ord_top_list {

  my $dir;
  my $branch;

  foreach $file ( @GMKTOPLIST ) {

    $dir     = &dirname( $file );
    $branch  = $GMKFPROP{$file}{branch};

    if ( $GMKFLAGCOMP{$file} ne "1" ) {
      &find_and_flag( $file );
      push( @COMP_LIST, "$file $branch" );
    }

    $GMKFLAGCOMP{$file} = "1";

  }

}


#
## SUB ord_dep_list
#

sub ord_dep_list {

  my $dir;
  my $branch;

  foreach $file ( @GMKOTHERLIST ) {

    $dir     = &dirname( $file );
    $branch  = $GMKFPROP{$file}{branch};

    if ( $GMKFLAGCOMP{$file} ne "1" ) {
      push( @COMP_LIST, "$file $branch" );
    }

    $GMKFLAGCOMP{$file} = "1"; 

  }

}


sub ord_other_list {

  my $dir;
  my $branch;

  foreach $file ( @GMKOTHERLIST ) {

    $dir     = &dirname( $file );
    $branch  = $GMKFPROP{$file}{branch};

    if ( $GMKFLAGCOMP{$file} ne "1" ) {
      push( @COMP_LIST, "$file $branch" );
    }

    $GMKFLAGCOMP{$file} = 1;

  }

}


#
## SUB find_and_flag
#

sub find_and_flag {

  my $file    = shift;

  my $dir;
  my $branch;

  foreach $dep ( @{$GMKFPROP{$file}{deps}} ) {

    if ( $dep =~ /\.ok$/ ) {
      $base = &basename( $dep, '.ok' );
#
      ( $modf ) = grep /\/$base\.(?:h|inc)/, @GMKTOPLIST;
    }

    elsif ( $dep =~ /\.$MODEXT$/ ) {
      $base = &basename( $dep, ".$MODEXT" );
      ( $base = &basename( $GMKNAME{$base} ) ) =~ s/\./\\\./g;
      ( $modf ) = grep /\/$base$/, @GMKTOPLIST;
    }

    $dir     = &dirname( $modf );
    $branch  = $GMKFPROP{$modf}{branch};

    if ( $GMKFLAGCOMP{$modf} ne "1" ) { &find_and_flag( $modf ) }

  }

  $dir     = &dirname( $file );

  if ( $GMKFLAGCOMP{$file} ne "1" ) {
    push( @COMP_LIST, "$file $GMKFPROP{$file}{branch}" );
    $GMKFLAGCOMP{$file} = 1;
  }

}


#
## SUB get_comp_list: get ordered list for compilation
#

sub get_comp_list {

  &mk_files_properties( @_ );

  @COMPLIST = @_ if @_;

  for ( @COMPLIST ) {
    if ( is_module($_) ) { push( @GMKTOPLIST, $_ ) }
    else { push( @GMKOTHERLIST, $_ ) }
  }

  if ( @GMKTOPLIST ) {

    &ord_top_list;

    if ( $DEPSEARCH ) {

      &mk_dep_list;

      if ( @GMKDEPLIST ) {

        my @TMPLIST = @GMKOTHERLIST;

        @GMKTOPLIST   = ();
        @GMKOTHERLIST = ();

	for ( @GMKDEPLIST ) {
          if ( is_module($_) ) { push( @GMKTOPLIST, $_ ) }
          else { push( @GMKOTHERLIST, $_ ) }
        }

        $OLD_DEPSEARCH = $DEPSEARCH;
        $DEPSEARCH     = 0;

        if ( @GMKTOPLIST ) {
          for ( @GMKTOPLIST ) { $GMKFLAGCOMP{$_} = "0" if $GMKFLAGCOMP{$_} ne "1" }
          &ord_top_list;
        }

        $DEPSEARCH = $OLD_DEPSEARCH;

        &ord_dep_list if @GMKOTHERLIST && $GETCOMPLIST eq "c";

	@GMKOTHERLIST = @TMPLIST;

        @TMPLIST = ();

      }

    }

  }
  
  &ord_other_list if @GMKOTHERLIST && $GETCOMPLIST eq "c";

  %tmp = ();
  @COMP_LIST = grep { $_ ne "" && $tmp{$_}++ == 0 } @COMP_LIST;
  @COMP_LIST = grep !/^\s*$/, @COMP_LIST;

  my $listname;

  if ( $GETCOMPLIST eq "c" ) { $listname = "$MKTMP/comp_list" }
  else { $listname = "$MKMAIN/mod_list" }

  open COMPLIST, ">$listname";
  for ( @COMP_LIST ) { print COMPLIST "$_\n" }
  close COMPLIST;

  print ">  Ordered list in file $listname\n";

}


#
#
## sub is_module: test if a file is a module (or an include)
#

sub is_module {

  my $file = shift;

  return 1 if $file =~ /\.(h|inc)$/;
  return 0 if $file =~ /\.(c|sql|ddl)$/;
  
  my $content = &cat( "$MKTOP/$GMKFPROP{$file}{branch}/$file" );

  if ( $content =~ /^\s*module\s+/im ) { return 1 }
  else { return 0 }

}


#
## Main
#

$| = 1;

$GMKFILEPATH = $ENV{GMKFILEPATH};
$GMKFILE     = $ENV{GMKFILE}; 
$FLAVOUR     = $ENV{FLAVOUR}; 
$GCOCONF     = "$GMKFILEPATH/$FLAVOUR";

$GMK_EXEC_PATH = $ENV{'PWD'};

# list of env variables

@VARLIST = qw( MODINC MODEXT INC_PATH MKTOP MKMAIN MODE DEPSEARCH MKBRANCHES MKPROJECT SRC_NOTUSED DIR_NOTUSED );

@CONF_VARLIST = qw( MODINC MODEXT INC_PATH MODE DEPSEARCH SRC_NOTUSED DIR_NOTUSED );

@LOC_VARLIST = qw( MODINC INC_PATH SRC_NOTUSED );


# read default parameters

$GMKLOC = ();

&Eval( $GCOCONF );


# check env 

$MKTOP      = $ENV{MKTOP};
$MKMAIN     = $ENV{MKMAIN};
$MKBRANCHES = $ENV{MKBRANCHES};
$MKPROJECT  = $ENV{MKPROJECT} if $ENV{MKPROJECT};
$GMKLOCAL   = $ENV{GMKLOCAL};
$MKTMP      = $ENV{MKTMP};

Exit( '$MKTOP is undefined' ) unless $MKTOP;
Exit( "directory MKTOP=$MKTOP not found" ) unless -d $MKTOP;

( $MKPACK = $MKTOP ) =~ s!/src$!!;
$PACK   = &basename( $MKPACK );

Exit( "directory MKMAIN=$MKMAIN not found" ) unless -d $MKMAIN;

$GMKLOCBR = &basename( $MKMAIN ) unless $GMKLOCBR;


# overwrite parameters with ENV variables

for ( @VARLIST ) {
  eval( '$' . $_ . ' = "' . $ENV{$_} . '"' )
      if ( $ENV{$_} ne ""
           && $_ ne 'MKTOP'
           && $_ ne 'MKMAIN'
           && $_ ne 'MKBRANCHES'
           && $_ ne 'MKPROJECT' )
}


# hash for local use

%GMKLOC = ();
&reset_loc;


# hash for files' properties

%GMKFPROP = ();
%GMKNAME  = ();


# arrays for files' lists

@GMKTOPLIST   = ();
@GMKDEPLIST   = ();
@GMKOTHERLIST = ();
@COMP_LIST    = ();

$flag_comp = 0;

%GMKFLAGDEP  = ();
%GMKFLAGCOMP = ();
%GMKFLAGERR  = ();
$GMKDIR = '';


# paths for modules

@MOD_PATH = ();


# check coherence between MKMAIN and MKBRANCHES 

my $locbr1 = &basename( $MKMAIN );
@tmp = split /\s+/, $MKBRANCHES; my $locbr2 = $tmp[@tmp-1];

Exit( "Incoherence between \$MKMAIN and \$MKBRANCHES:\nMKMAIN=$MKMAIN\nMKBRANCHES=$MKBRANCHES" )
  if $locbr1 ne $locbr2;


# logfile

$LOGFILE = "$MKMAIN/gmak.log";


# list mode ( equal to 1 if files are compiled from an ordered list )

$LISTMODE = 0;


# read args

@COMP_ARGS = ();

my $run = 1;
$GETCOMPLIST = "";

while ( @ARGV ) {

  $arg = $ARGV[0];

  if ( $arg eq '-d' || $arg eq 'depend' ) { $run = 0; shift( @ARGV ); &mk_depend }

  elsif ( $arg eq 'comp_list' ) { $run = 0; shift( @ARGV ); $GETCOMPLIST = "c"; &get_comp_list }

  elsif ( $arg eq 'mod_list' ) { $run = 0; shift( @ARGV ); $GETCOMPLIST = "m"; &get_comp_list }

}
