use File::Basename;

$mybindir="";
while ($ARGV[0] =~/^-/) {
  $_=shift;
  if (/^-b$/) {
    $mybindir=shift;
    die "-b must be followed by the name of an existing directory\n" if (! -d $mybindir);
  }
  elsif (/^-r$/) {
    $root=shift;
    die "-r must be followed by the name of an existing directory\n" if (! -d $root);
  }
  else {
    print "USAGE: recursive_bins -b mybindir\n";
    die "Unrecognized switch: $_\n";
  }
}
die "You must specify an existing directory project\n" if (! -d $mybindir);

($mybinbase=$mybindir)=~s:^\s*(.*)/\S+$:$1:;
@vpath=@ARGV;
print "@vpath \n";
foreach (@vpath) {
  next if ! /$root/;
  s:^($root/([^/])+)\S+$:$1/bin:;
  $base=$_;
  opendir(DIR,$_) || die("Can't open $_");
  print "BASEDIR $_ \n";
  @bindirs=readdir(DIR);
  foreach $bindir (@bindirs){
    if($base eq $mybinbase) {
      next unless $base . "/" . $bindir eq $mybindir;
    }
    next if $bindir=~/^\.+$/;
    next unless -d $base.'/'.$bindir;
    push(@tmpdirs,$base.'/'.$bindir)
  }
  closedir(DIR);
}
$prevdir="";
foreach (sort(@tmpdirs)){
  push (@allbindirs,$_) if($_ ne $prevdir);
  $prevdir=$_;
}
foreach (@allbindirs) {
  print "DIR $_ \n";
}

# Obtain list of files in current bin directory
chdir($mybindir)|| die("Can't cd to $mybindir");
opendir(DIR,'.') ||die "Can't open $mybindir";
my(@mybinfiles)=readdir(DIR);
closedir(DIR);

# Obtain list of bin-files from allbindirs
foreach $path (@allbindirs) {
  chdir($path)|| die("Can't cd to $path");
  opendir(DIR,'.') ||die "Can't open $path";
  @files=readdir(DIR);
  closedir(DIR);
  foreach $file (@files) {
    push(@allbinfiles, $path . "/" . $file);
  }
}

#Fill associative array %binlines
#Also sort lines and remove duplicates
foreach $file (@allbinfiles) {
  next if -d $file;
  @oldlines=&readfile($file);
##  print "YYY $file  @oldlines \n";
  (@lines)=sort(@oldlines);
  $pline='';
  @ulines = ();
  foreach (@lines) {
    chomp;
    if($_ ne $pline) {
      push(@ulines,$_);
    }
    $pline=$_;
  }
  $binlines{$file}=join(':',@ulines);
##  print "BINLINES $file XXX $binlines{$file}\n";
}

#Sort lines and remove duplicates in current bin directory
chdir($mybindir)|| die("Can't cd to $mybindir");
foreach $myfile (@mybinfiles)  {       
  next if -d $myfile;
  @oldlines=&readfile($myfile);
  (@lines)=sort(@oldlines);
  @ulines = ();
  $pline='';
  foreach $line (@lines) {
    if($line ne $pline) {
      push(@ulines,$line);
    }
    $pline=$line;
  }
  &writefile($myfile,@ulines);
}

#1. Loop through all the filenames in current bin directory
#2. Look for this filename (xxx) in any of the files in the allbin directory
#3. If found in file yyy then:
# a/ if file yyy does not exist in current bin directory copy xxx to yyy
# b/ if yyy already exist append xxx to yyy making sure there are no duplicate lines
#4. For entries of type abc/*.suf make sure we don't put "virtual" duplicates in 
#5. Do this recursively until nothing changes any longer

$recurse=1;
while ($recurse) {
  $recurse=0;
  foreach $myfile (@mybinfiles)  {
##    $doprint1=0;
##    $doprint1=1 if ($myfile eq 'control_vectors.F90'); 
##    print "MYFILE= $myfile \n" ;
    next if -d $myfile;
    @oldlines=&readfile($myfile);
    foreach $ffile (sort keys(%binlines)) {
      $file = basename($ffile);
##      print "ZZZ $ffile $file \n";
      next if ($myfile eq $file);
      $lines=$binlines{$ffile};
##      $doprint=$doprint1;
##      $doprint=1 if ($file=~/mpif\.h/); 
##      $doprint=1 if ($file=~/control_vectors\.F90/); 
##      print "FILE= $file \n" if $doprint;
##      print "ZXZ $lines \n";
      if ($lines=~/\b$myfile\b/) {
##	print "FOUND SOMETHING $myfile $file \n" if $doprint;
	if( ! -f $mybindir.'/'.$file ) {
	  &writefile($mybindir.'/'.$file,@oldlines);
##	  print "FOUND SOMETHING NEW $file \n" if $doprint;
	  push(@mybinfiles,$file);
	  $recurse=1;
	}
	else {
##	  print "FOUND SOMETHING OLD $myfile $file \n" if $doprint;
	  @existlines=&readfile($mybindir.'/'.$file);
##	  if($doprint) {
##	    foreach (@existlines) {
##	      print " YYY $_" ;
##	    }
##	  }
	  foreach $oldline (@oldlines) {
	    $new=1;
# Avoid duplicate entries
	    foreach $existline (@existlines) {
##	      print " O $oldline N $existline " if $doprint;
	      if($oldline eq $existline) {
		$new=0;
		last;
	      }
# Avoid duplicate "virtual" entries (aaa/*.suf type lines)
	      if($existline =~/(.+)\*(.+)/) {
		$before=$1;
		$after=$2;
##		print "BEFORE $before AFTER $after" if $doprint;
		if($oldline =~/$before\w+$after/){
		  $new=0;
		  last;
		}
	      }
	    }
	    if($new) {
	      push(@existlines,$oldline);
##	      print "PUSH X $oldline " if $doprint;
	      $recurse=1;
	    }
	  }
	  &writefile($mybindir.'/'.$file,@existlines);
	}
      }
    }
  }
}

#Sort lines and remove duplicates in current bin directory
chdir($mybindir)|| die("Can't cd to $mybindir");
foreach $myfile (@mybinfiles)  {       
  next if -d $myfile;
  @oldlines=&readfile($myfile);
  (@lines)=sort(@oldlines);
  @ulines = ();
  $pline='';
  foreach $line (@lines) {
    next if ($line =~ /\.intfb\.h$/);
    if($line ne $pline) {
      push(@ulines,$line);
    }
    $pline=$line;
  }
  &writefile($myfile,@ulines);
}

#End of main program

sub readfile {
  my($fname)=@_;
  my(@lines);
  if(!open(INFIL,$fname)) {
    print STDERR "Can't open $fname \n";
    die("");
  }
  @lines=<INFIL>;
  close INFIL;
  (@lines);
}
sub writefile {
  my($fname,@lines)=@_;
  if(!open(OUTFIL,">".$fname)) {
    print STDERR "Can't open $fname \n";
    exit;
  }
  print OUTFIL @lines;
  close OUTFIL;
}
