## Configuration file to control individual members of an ensemble.
## Defaults are taken from sms/config_exp.h.
## All modifications should be done in the perl hash %env below.
## The keys of %env are environment variable names, e.g. "ANASURF", "ANAATMO", etc.
## The values ($env{var}) can be given in four different ways:
## 1. A hash reference, i.e., 'VAR' => { m1 => 'val1', m2 => 'val2', ... }
##    m1, m2, etc. are numbers (members listed in $ENSMSEL in config_exp.h, in any order).
## 2. An array reference, i.e., 'VAR' => [ 'val1','val2',... ]
##    Value order is the same as member order in $ENSMSEL.
##    An array that is too short is recycled from the beginning,
##    e.g. 'PHYSICS' => [ 'arome','alaro' ] would mean that every second member
##    run with arome physics and the others with alaro.
## 3. A scalar, i.e., 'VAR' => 'string'. This string is subject to variable substitution,
##    i.e., any appearance of @EEE@ is substituted with the corresponding 3-digit member
##    number.
## 4. A code reference, i.e., 'VAR' => sub { perl code; return something member specific; }
##    This subroutine is given the same arguments as the invoking &Env('VAR',args) call
##    (except 'VAR' of course) and should return a string which will then be the return
##    value of this &Env call.

%env = (
   'ANAATMO'  => { 0 => '3DVAR', 1 => '3DVAR' },
   'HWRITUPTIMES' => { 0 => '00-21:3,24-60:6', 1 => '00-21:3,24-60:6' },
   'LSMIXBC'  => { 0 => 'yes', 1 => 'yes' },
   'ANASURF'  => { 0 => 'CANARI_OI_MAIN', 1 => 'CANARI_OI_MAIN' },
   'FCINT'    => { 0 => 6,       1 => 6 },
   'ENSBDMBR' => [ 0, 0, 1..20 ],
   'PHYSICS'  => [ 'arome','alaro','alaro','arome' ],
   'ENSCTL'   => [ '000',  '001',  '001',  '000' ],
   'TSTEP'    => [ '60',  '80',  '80',  '60' ],
# START Example of SLAF setup
#   'ENSBDMBR' => [ 0 ],
#   'PHYSICS'  => ['arome'],
#   'ENSCTL'   => ['000'],
#   'TSTEP'    => ['60'],
#   'SLAFLAG'  => [    0,    6,     6,    12,     12,   18,    18,    24,    24] ,
#   'SLAFK'    => ['0.0','1.75','-1.75','1.50','-1.50','1.25','-1.25','1.0','-1.0'],
# END Example of SLAF setup

### Normally NO NEED to change the variables below
   'ARCHIVE' => '${ARCHIVE}/mbr@EEE@/',
   'EXTRARCH' => '${EXTRARCH}/${OBSMON_EXP}/mbr@EEE@/',
   'CLIMDIR' => '$CLIMDIR/mbr@EEE@',
   'OBDIR'   => '$OBDIR/mbr@EEE@',
   'VFLDEXP' => '${EXP}mbr@EEE@',
   'BDDIR'   => sub { my $mbr = shift;
		    if ($ENV{COMPCENTRE} eq 'ECMWF') {
		       return '$BDDIR/mbr'.sprintf('%03d',$mbr);
		    } else {
		       return '$BDDIR/mbr'.sprintf('%03d',&Env('ENSBDMBR',$mbr));
		    }
                  },
   'FirstHour' => sub { my $mbr = shift;
			return $ENV{StartHour} % &Env('FCINT',$mbr);
                      }
    );


## ============================================================================
## No need to change the subroutine below unless you know what you are doing

sub Env {
# Usage: Env('var','mbr'[,'test'])
# If 'mbr' is a number or 'min' or 'max', then 'test' is ignored (should be empty).
# If 'mbr' is 'any' or 'all', 'test' should be a string.

   my $var = shift;
   my $mbr = shift;
   my $test = shift;
   die "Nonexistent environment variable '$var' in &Env\n"
      unless (exists $ENV{$var});
   die "Illegal second argument in &Env('$var','$mbr')\n"
       unless ($mbr =~ /^([+-]?\d+|all|any|min|max)$/);
   my $dbg = ($DEBUG > 2);

   my %inires = ( 'all'=>1, 'min'=>2147483647, 'max'=>-2147483647 );
   my $result = ( exists $inires{$mbr} ? $inires{$mbr} : 0 );
   my @elist = split(':',$ENV{ENSMSELX});
   for (my $i=0; $i<=$#elist; $i++) {
      my $eee = $elist[$i];
      my $e = sprintf("%d",$eee);
      my $val = $ENV{$var};
      if ( exists $env{$var} ) {
	 if ( ref($env{$var}) eq 'HASH' ) {
	    if ( exists $env{$var}{$e} ) {
	       $val = $env{$var}{$e};
	    } elsif ( exists $env{$var}{$eee} ) {
	       $val = $env{$var}{$eee};
	    }
	 } elsif ( ref($env{$var}) eq 'ARRAY' ) {
	    my $alen = scalar(@{$env{$var}});
	    my $aix = $i % $alen;   # cycle array if too short
	    $val = $env{$var}[$aix];
	 } elsif ( ref($env{$var}) eq 'CODE' ) {
	    my $cref = $env{$var};
	    $val = &{$cref}($mbr,$test,@_);
	 } else {
	    $val = $env{$var};
	    $val =~ s|\@EEE\@|$eee|g;
	    $val =~ s|/mbr\-1||g;
	 }
      } else {
	 return $val unless ($mbr eq 'any' or $mbr eq 'all');
      }
      if ($mbr eq 'any') {
	 $result |= ($val eq $test);
      } elsif ($mbr eq 'all') {
	 $result &= ($val eq $test);
      } elsif ($mbr eq 'min') {
	 $result = $val if ($val < $result);
      } elsif ($mbr eq 'max') {
	 $result = $val if ($val > $result);
      } elsif ($mbr == $e) {
	 print DEBUG "Env($var,$mbr) -> $val\n" if $dbg;
	 return $val;
      }
   }
   print DEBUG "Env($var,$mbr,$test) -> $result\n" if $dbg;
   return $result;
}
