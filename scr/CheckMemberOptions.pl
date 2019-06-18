##$DEBUG = 1;
##if ($DEBUG) {
##   open(DEBUG,">$ENV{HM_DATA}/debug.log");
##}

my $ensmsel = $ENV{ENSMSEL};
print STDERR "ENSMSEL = $ensmsel\n";
if ( $ensmsel ne '' ) {
# look for suite specific configuration file
 my $suite = $ENV{PLAYFILE} || 'harmonie';
 eval { require $ENV{HM_LIB}."/suites/$suite.pm"; };
 if ( $@ ) {
   print STDERR "$@\n";
   print STDERR "No suite specific definitions ($suite.pm) loaded.\n";
   exit 0;
 } else {
   print STDERR "Loaded suite configuration $suite.pm.\n";
 }

# special handling of FCINT
 unless ( $ENV{FCINT} ) {
   $ENV{FCINT} = &Env('FCINT',-1);
 }

 my %DEFENV = %ENV;

 my @seedarray = split(':',$ENV{ENSMSELX});
 my @slaflagarray = split(':',$ENV{ENSMSELX});

 my $nyrlag = 4;

 for my $eee ( split(':',$ENV{ENSMSELX}) ) {
   my $file = "# Member specific settings\n";
   for my $var ( sort keys %env ) {
      $defenv = $ENV{$var};  #default environment
      $newenv = &Env($var,$eee);
      print STDERR "$eee $var '$defenv' -> '$newenv'\n";
      if ($newenv ne $defenv) {
         if ($var eq 'SLAFLAG') {
	     if ($newenv < 0) {
		 my $startdate = $ENV{StartDate};
                 my $starthour = $ENV{StartHour};
                 my $dtg = $ENV{DTG};
                 print STDERR "DTG = $dtg, ";
                 if ($dtg eq '' || $dtg eq '00') {
		     $dtg = 100 * $startdate + $starthour;
		 }
		 my $seed = $dtg + $newenv;
		 print STDERR "Member = $eee, dtg = $dtg, seed = $seed\n";
		 $seedarray[$eee] = $seed;
		 srand($seed);
		 my $newslaflag = 24 * (int(rand 41) - 20);  #+/- 20 days
		 print STDERR "newslaflag = $newslaflag\n";
		 my $yearlag = int(rand $nyrlag);  #pick from 3 most recent years
		 print STDERR "yearlag = $yearlag\n";
		 if ($yearlag == 0) {
		     if ($newslaflag < 0) {
			 $newslaflag = -$newslaflag;
		     }
		     while ($newslaflag < 120) {
			 $newslaflag = 24 * (int(rand 41) - 20);
			 print STDERR "newslaflag = $newslaflag\n";
			 if ($newslaflag < 0) {
			     $newslaflag = -$newslaflag;
			 }
		     }
		 }
		 $newslaflag = $newslaflag + $yearlag * 8760;
		 print STDERR "newslaflag = $newslaflag\n";
		 my $alldiff = 'no';
		 while ($alldiff eq 'no') {
		     print STDERR "Test that SLAFLAG = $newslaflag has not been used for other members\n";
		     $alldiff = 'yes';
		     for my $fff ( split(':',$ENV{ENSMSELX}) ) {
			 if ($newslaflag == $slaflagarray[$fff] && $seedarray[$eee] != $seedarray[$fff]) {
			     $alldiff = 'no';
			     $newslaflag = 24 * (int(rand 41) - 20);
			     print STDERR "newslaflag = $newslaflag\n";
			     $yearlag = int(rand $nyrlag);
			     if ($yearlag == 0) {
				 if ($newslaflag < 0) {
				     $newslaflag = -$newslaflag;
				 }
				 while ($newslaflag < 120) {
				     $newslaflag = 24 * (int(rand 41) - 20);
				     print STDERR "newslaflag = $newslaflag\n";
				     if ($newslaflag < 0) {
					 $newslaflag = -$newslaflag;
				     }
				 }
			     }
			     $newslaflag = $newslaflag + $yearlag * 8760;
			     print STDERR "newslaflag = $newslaflag\n";
			 }
		     }
		     if ($alldiff eq 'yes') {
			 print STDERR "SLAFLAG = $newslaflag is unique!\n";
		     }
		 }
		 $slaflagarray[$eee] = $newslaflag;
		 $newenv = $newslaflag;
	     }
	 }
	 $file .= "$var=\"$newenv\"\n";
      }
      $ENV{$var} = $newenv;
   }
   ## Special check on DTGBEG 
   my $dtgbeg = $ENV{DTGBEG} || $ENV{DTG};
   my $hhbeg = substr($dtgbeg,8,2);
   my @cycles = &expand_list($ENV{HH_LIST},"%d");
   push(@cycles,$cycles[0]+24);
   my $found = 0;
   my $next = -1;
   for (my $i=0; $i<=$#cycles; $i++) {
      my $hh = $cycles[$i];
      if ($hh == $hhbeg) {
	 $found = 1;
	 last;
      } elsif ( $hh > $hhbeg ) {
	 $next = sprintf "%02d", $hh % 24;
	 last;
      }
   }
   if ( not $found ) {
      if ( $next < 0 ) {
	 # This should never happen, but ...
	 die "Internal error, could not determine DTGBEG for member $eee\n";
      } else {
	 $file .= "DTGBEG=".substr($dtgbeg,0,8).$next."\n";
      }
   }
   $file .= "# End of member specific settings\n";
   my $ret = system "perl -S CheckOptions.pl -d";   # dry run
   if ($ret) {
      my $ensmbr = sprintf("%d",$eee);
      die "CheckOptions.pl failed for member $ensmbr - abort!\n";
   }
   $config_mbr = $ENV{HM_LIB}."/ecf/config_mbr$eee.h";
   open CU, ">$config_mbr" or die "Cannot open $config_mbr\n";
   print CU $file;
   close CU;
   %ENV = %DEFENV;
 }
}
