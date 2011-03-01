#
# find what kind of Fortran-file we are most likely dealing with
#
# possibilities are:
# 1) #include "tsmbkind.h" found -->  no autodbl
#
# (2002) Sami.Saarinen@ecmwf.int


foreach $file ( @ARGV ) {
  $auto="auto"; # keep autopromotion ON unless #include "tsmbkind.h" -line is found
  open FILE,"$file" or die "Unable to open '$file'";
  @in = <FILE>;
  close FILE;
	
  for (@in) {
    if (/^\s*!\s*AUTOPROMOTE/i) {
      $auto="auto";
      last;
    } elsif (/^\s*USE\s+PARKIND/i) {
      $auto="no";
      last;
    }
  }
}

print "$auto\n";
