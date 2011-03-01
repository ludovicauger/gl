#!/usr/bin/perl

use File::Find;


$HANDLER_IN  = 'HIGHLY_IMPROBABLE_HANDLER_NAME_IN';
$HANDLER_OUT = 'HIGHLY_IMPROBABLE_HANDLER_NAME_OUT';


sub fileError {
  my $sub = shift;
  my $msg = shift;
  print STDERR "$sub: $msg\n";
  exit(1);
}


sub cp {

  &fileError( 'cp', 'Insufficient arguments' ) if @_ < 2;

  my $targ;
  my $outfile;
  my $content;

  my $target = pop();

  &fileError( 'cp', "Target $target must be a directory" ) if -f $target &&  @_ > 1;

  if ( -d $target ) { $targ = 'dir' }
  else { $targ = 'file' }

  for ( @_ ) {

    if ( $targ eq 'file' ) { $outfile = $target }
    else { $outfile = $target . '/' . &basename($_) }

    if ( open $HANDLER_OUT, ">$outfile" ) {
      $content = &cat( $_ );
      if ( -f $_ ) {
        print $HANDLER_OUT "$content\n";
        close $HANDLER_OUT;
      }
    }

    else { &fileError( 'cp', "cannot create $outfile" ) }

  }

}


sub cpdir {

  &fileError( 'cpdir', 'Insufficient arguments' ) if @_ < 2;

  my $target = pop();

  if ( ! -d $target ) { &fileError( 'cpdir', "$target not found" ) if @_ > 1 }

  my @list;
  my $oldpwd;

  $oldpwd = &pwd();
  my $locdir;
  my $basedir;

  foreach $dir ( @_ ) {

    if ( $dir =~ /\// ) { $locdir = $dir }
    else { $locdir = "$oldpwd/$dir" }

    if ( chdir( "$locdir" ) ) {
    &find( sub {
                  $FILE = $File::Find::name;
                  push( @list, "$locdir/$FILE" ) if -f "$locdir/$FILE";
                }, "." ) }
     else { &fileError( 'cpdir', "cannot access $dir" ) }

  }

  chdir( $oldpwd );

  my $base;
  my $name;
  my $dir;
  my $flag_del_target;

  foreach $file ( @list ) {

    ( $base, $name ) = split m!/\./!, $file;

    if ( $target eq '' ) { $target = &basename( $base ) }

    if ( -d $target ) {
      $flag_del_target = 0;
      $target = &basename( $base );
    }
    else { $flag_del_target = 1 }
    
    $dir = $target . '/' . &dirname( $name );

    $target = '' if $flag_del_target;

    &Mkdir( $dir ) unless -d $dir;
    &cp( $file, $dir );

  }

}


sub mv {

  &cp( @_ );
  pop();
  unlink( @_ );

}


sub rm {

  if ( ! @_ ) { &fileError( 'rm', 'Insufficient arguments' ) }
  else { for ( @_ ) { unlink( $_ ) or &fileError( 'rm', "$_: No such file or directory" ) } }

}


sub cat {

  my $cat;

  if ( ! @_ ) { &fileError( 'cat', 'Insufficient arguments' ) }
  
  else {

    my $content;

    for ( @_ ) {

      if ( open $HANDLER_IN, $_ ) {
	{ local($/) = undef; $content = <$HANDLER_IN> }
	$cat .= $content;
        close( $HANDLER_IN );
      }

      else { &fileError( 'cat', "cannot open $_" ) }

    }

  }

  chomp( $cat );
  return $cat;

}


sub ls {

  my @list;
  my @tmp;

  if ( ! @_ ) {

    if ( opendir $HANDLER_IN, '.' ) {
      @list = sort grep !/^\.{1,2}$/, readdir( $HANDLER_IN );
      close $HANDLER_IN;
    }

    else { &fileError( 'ls', ".: No such file or directory" ) }

  }

  else {

    for ( @_ ) {

      if ( opendir $HANDLER_IN, $_ ) {
        @tmp = sort grep !/^\.{1,2}$/, readdir( $HANDLER_IN );
        close $HANDLER_IN;
	push( @list, @tmp )
      }

      else { &fileError( 'ls', "$_ No such file or directory" ) }

    }

  }

  return @list;

}


sub lsdir {

  my @list;
  my @tmp;

  if ( @_ ) {

    foreach $dir ( @_ ) {
      @tmp = grep { -d "$dir/$_" } &ls( $dir );
      push( @list, @tmp );
    }

  }

  else { @list = grep { -d "./$_" } &ls() }

  return @list;

}


sub lsfile {

  my @list;
  my @tmp;

  if ( @_ ) {

    foreach $dir ( @_ ) {
      @tmp = grep { -f "$dir/$_" } &ls( $dir );
      push( @list, @tmp );
    }
  
  }

  else { @list = grep { -f "./$_" } &ls() }

  return @list;

}


sub lslink {

  my @list;
  my @tmp;

  if ( @_ ) {

    foreach $dir ( @_ ) {
      @tmp = grep { -l "$dir/$_" } &ls( $dir );
      push( @list, @tmp );
    }

  }

  else { @list = grep { -l "./$_" } &ls() }

  return @list;

}


sub Mkdir {

  if ( ! @_ ) { &fileError( 'Mkdir', "usage: Mkdir( dir1, dir2, ... )" ) }

  else {

    my $dir;

    foreach $d ( @_ ) {

      if ( $d =~ m!^/! ) { $dir = '/' }
      else { $dir = '' }

      for ( split /\//, $d ) {

        if ( $dir eq '' ) { $dir = $_ }
        else { $dir = "$dir/$_" }

        if ( ! -d $dir ) { mkdir( $dir, 0755 ) }

      }

    }

  }

}


sub basename {

  if ( @_ < 1 || @_ > 2 ) { &fileError( 'basename', "Bad argument count" ) }

  my $arg = shift;

  my @tmp = split /\//, $arg;
  my $arg = pop( @tmp );

  if ( ! @_ ) { return $arg }

  else {

    my $suff = shift;

    $suff =~ s/\./\\\./g;
    $suff =~ s/\+/\\\+/g;

    my $base;
    ( $base ) = ( $arg =~ /(.*)$suff$/ );

    if ( $base ) { return $base }
    else { return $arg }

  }

}


sub dirname {

  if ( @_ <=> 1 ) { &fileError( 'dirname', "Bad argument count" ) }

  my $arg = shift;
  my @tmp = split /\//, $arg;

  pop( @tmp );

  return join "/", @tmp;

}


sub suffix {

  if ( @_ <=> 1 ) { &fileError( 'suffix', "Bad argument count" ) }

  my @tmp = split /\./, shift;
  my $suff = pop( @tmp );
 
  return $suff;

}


sub pwd {
  if ( @_ <=> 0 ) { &fileError( "Bad argument count" ) }
  return $ENV{PWD};
}


sub finddir {

  my @list;
  my $file;

  &find( sub {
                $file = $File::Find::name;
                -d $file && push( @list, $file );
             }, @_ );

  return @list;

}


1;
