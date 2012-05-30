## Configuration file to control individual members of an ensemble.
## Defaults are taken from sms/config_exp.h.
## All modifications should be done in the perl hash %env below.
## The keys of %env are environment variable names, e.g. "ANASURF", "ANAATMO", etc.
## The values ($env{var}) can be given in three different ways:
## 1. A hash reference, i.e., 'VAR' => { m1 => 'val1', m2 => 'val2', ... }
##    m1, m2, etc. are numbers (members listed in $ENSMSEL in config_exp.h, in any order).
## 2. An array reference, i.e., 'VAR' => [ 'val1','val2',... ]
##    Value order is the same as member order in $ENSMSEL.
##    An array that is too short is recycled from the beginning,
##    e.g. 'PHYSICS' => [ 'arome','alaro' ] would mean that every second member
##    run with arome physics and the others with alaro.
## 3. A scalar, i.e., 'VAR' => 'string'. This string is subject to variable substitution,
##    i.e., any appearance of @EEE@ is substituted with the corresponding 3-digit member number.
##

%env = (
	'ANAATMO' => { 0 => '3DVAR' },
	'FCINT' => [ 6, 12, 12 ],
	'PHYSICS' => [ 'arome','alaro','arome' ],
	'ARCHIVE' => '${ARCHIVE}mbr@EEE@/',
	'BDDIR' => '$BDDIR/mbr@EEE@',
	'INT_BDFILE' => '${INT_BDFILE}mbr@EEE@',
	'INT_SINI_FILE' => '${INT_SINI_FILE}mbr@EEE@',
	'VFLDEXP' => '${EXP}mbr@EEE@',
	);


## ============================================================================
## No need to change below unless you know what you are doing

sub Env {
# Usage: Env('var','mbr'[,'test'])
# If 'mbr' is a number, 'test' is ignored (should be empty).
# If 'mbr' is 'any' or 'all', 'test' should be a string.

   my $var = shift;
   my $mbr = shift;
   my $test = shift;
#  die "Nonexistent environment variable '$var' in &Env\n"
#      unless (exists $ENV{$var});
   die "Illegal second argument '$mbr' in &Env\n"
       unless ($mbr =~ /^\d+$/ or $mbr eq 'all' or $mbr eq 'any');
   my $dbg = ($DEBUG > 2);

   my $result = 0;
   $result = 1 if ($mbr eq 'all');
   my @elist = split(':',$ENV{ENSMSELX});
   for (my $i=0; $i<=$#elist; $i++) {
      my $e = $elist[$i];
      my $val = $ENV{$var};
      if ( exists $env{$var} ) {
	 if ( ref($env{$var}) eq 'HASH' ) {
	    if ( exists $env{$var}{$e} ) {
	       $val = $env{$var}{$e};
	    }
	 } elsif ( ref($env{$var}) eq 'ARRAY' ) {
	    my $alen = scalar(@{$env{$var}});
	    my $aix = $i % $alen;   # cycle array if too short
	    $val = $env{$var}[$aix];
	 } else {
	    my $eee = sprintf("%03d",$e);
	    $val = $env{$var};
	    $val =~ s/\@EEE\@/$eee/g;
	 }
      } else {
	 return $val;
      }
      if ($mbr eq 'any') {
	 $result = $result or ($val eq $test);
      } elsif ($mbr eq 'all') {
	 $result = $result and ($val eq $test);
      } elsif ($mbr == $e) {
	 print DEBUG "Env($var,$mbr) -> $val\n" if $dbg;
	 return $val;
      }
   }
   print DEBUG "Env($var,$mbr,$test) -> $result\n" if $dbg;
   return $result;
}
