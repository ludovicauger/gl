#!/usr/bin/env perl
#!/usr/bin/perl

# Fixes the case of ".mod" targets and dependencies in the Makefile.dep
# depend.pl just puts them in lowercase. However the F90 file
# used to generate the ".mod" may have a different case.
# So we need to search the VPATH for the "parent" of the ".mod"
# and replace the dependency with one of the right case.

# Paul Burton 19/11/2007
# (C)2009 ECMWF

use strict;
use locale;

my ($target,$deps,@deps,%deps,$dep,$dir,$parent,@files,@targets,$subtarget,
    %FileName,%FileNameLocal,$file,$file_root,);

my $fmodext = $ENV{FMODEXT};
my $fmodup  = $ENV{FMODUP};
my $task    = $ENV{TASK} || "";
my $DepFileName = "Makefile_" . $fmodext . "_" . $fmodup . ".dep" . ".$task" ;

my @VPATH=split(/\s+/,$ENV{VPATH});

if (-r $DepFileName) {

  # Read in the existing dependency file
  open(DEPEND,"<$DepFileName") or die "Unable to open $DepFileName for reading\n";
  for ( grep /^.+:.+/, <DEPEND> ) {
    ( $target, $deps ) = split /:/;
    @deps = split /\s+/, $deps;
    $deps{$target} = [ @deps ];
  }
  close DEPEND;
  
  # Go through the VPATH and find all the .F90 or .f90 files
  
  for $dir (@VPATH) {
    if (-d $dir) {
      opendir(DIR,$dir);
      @files = grep { /\.F90$/i } readdir(DIR);
      closedir(DIR);
      for $file (@files) {
        ($file_root=$file)=~s/\.F90$//i;
        $FileName{lc($file_root)}=$file_root if (! exists($FileName{lc($file_root)}));
      }
    }
  }
  
  # Find all .F90/.f90 files in local directory
  opendir(DIR,".");
  @files = grep { /\.F90$/i } readdir(DIR);
  closedir(DIR);
  for $file (@files) {
    ($file_root=$file)=~s/\.F90$//i;
    $FileNameLocal{lc($file_root)}=$file_root if (! exists($FileNameLocal{lc($file_root)}));
  }
  
  open(DEPEND,">$DepFileName") or die "Unable to open $DepFileName for writing\n";
  
  for $target (sort(keys(%deps))) {     # loop over all targets
    @deps=@{$deps{$target}};
    @targets=split(/\s+/,$target);
    for $subtarget (@targets) {         # check each target
      if ($subtarget =~ /\.mod$/) {     # if it's a ".mod" file
        ($parent=lc($subtarget))=~s/\.mod$//;  # this is the parent to look for
        if (exists($FileNameLocal{$parent})) {
          $subtarget=$FileNameLocal{$parent}.".mod"; # replace with the parent's case
        }
      }
    }
      
    for $dep (@deps) {            # loop over all dependencies for this target
      if ($dep =~ /\.mod$/) {     # and if this dependency is a ".mod" file
        ($parent=lc($dep))=~s/\.mod$//;
        if (exists($FileName{$parent})) {
          $dep=$FileName{$parent}.".mod";
        }
      }
    }

    print DEPEND "@targets: @deps\n";
  }
  close(DEPEND);
          
}
