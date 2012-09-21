
##$DEBUG = 1;
##if ($DEBUG) {
##   open(DEBUG,">$ENV{HM_DATA}/debug.log");
##}

# look for suite specific configuration file
my $suite = $ENV{PLAYFILE} || 'harmonie';
eval { require $ENV{HM_LIB}."/msms/$suite.pm"; };
if ( $@ ) {
   print STDERR "$@\n";
   print STDERR "No suite specific definitions ($suite.pm) loaded.\n";
   exit 0;
} else {
   print STDERR "Loaded suite configuration $suite.pm.\n";
}

my %DEFENV = %ENV;

for my $eee ( split(':',$ENV{ENSMSELX}) ) {
   my $file = "# Member specific settings\n";
   for my $var ( sort keys %env ) {
      $defenv = $ENV{$var};
      $newenv = &Env($var,$eee);
##      print STDERR "$eee $var '$defenv' -> '$newenv'\n";
      if ($newenv ne $defenv) {
	 $file .= "$var=\"$newenv\"\n";
      }
      $ENV{$var} = $newenv;
   }
   $file .= "# End of member specific settings\n";
   my $ret = system "perl -S CheckOptions.pl -d";   # dry run
   if ($ret) {
      my $ensmbr = sprintf("%d",$eee);
      die "CheckOptions.pl failed for member $ensmbr - abort!\n";
   }
   $config_mbr = $ENV{HM_LIB}."/sms/config_mbr$eee.h";
   open CU, ">$config_mbr" or die "Cannot open $config_mbr\n";
   print CU $file;
   close CU;
   %ENV = %DEFENV;
}
