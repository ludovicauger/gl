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
##    Also, if &{...} is found in the string, ... is eval'ed (after @EEE@ substitution),
##    and &{...} is replaced by the result of the eval. 
##

%env = (
        'ANAATMO' => { 0 => '3DVAR', 1 => '3DVAR' },
        'ANASURF' => { 0 => 'CANARI_OI_MAIN', 1 => 'CANARI_OI_MAIN' },
        'FCINT'   => { 0 => 6,       1 => 6 },
        'PHYSICS' => [ 'arome'  , 'arome'  ],
        'SURFACE' => [ 'surfex' , 'surfex' ],
        'ENSCTL'  => [ '000'    , '001'    ],
        'ENSBDMBR' => [ 0, 0, 1..20 ],
### Normally NO NEED to change the variables below
	'ARCHIVE' => '${ARCHIVE}mbr@EEE@/',
	'CLIMDIR' => '$CLIMDIR/mbr@EEE@',
	'BDDIR' => '$BDDIR/mbr' . '&{sprintf("%03d",&Env("ENSBDMBR","@EEE@"))}',
        'OBDIR' => '$OBDIR/mbr@EEE@',
        'VFLDEXP' => '${EXP}mbr@EEE@',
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
            if ( $elist[$i] == -1 ) {
              # No ensemble (bd) member set
              $val = -1 ;
            } else {
	      my $alen = scalar(@{$env{$var}});
              my $aix = $elist[$i] % $alen;   # cycle array if too short
              $val = $env{$var}[$aix];
            }
	 } else {
	    $val = $env{$var};
	    $val =~ s|\@EEE\@|$eee|g;
	    if ( $val =~ /^(.*)\&\{([^\{]+)\}(.*)$/ ) {
		$val = $1 . eval($2) . $3;
		die "&Env('$var','$mbr'): Bad &{...} expression: $@\n" if($@);
	    }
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
