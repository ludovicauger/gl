# executes $command, traverses up to 4 directory levels
# eliminates the need of recursive calls to make
# typical tasks:
#  - find modified files to be re-compiled
#  - clean tasks
#  - info display

# (C) Nils Wedi 2001/07/10

my $my_dir = $ARGV[0];
my $command = $ARGV[1];
my (@excludes,@fpexcludes);

chdir $my_dir || die "can't chdir : $my_dir !";
my $pwd=`pwd`;
chomp($pwd);
#print "current: ",$pwd,"\n";

opendir(DIR, $my_dir) || die "can't opendir : $my_dir !";

$include_dirs = $ENV{CCINCLUDE} || "";
if( length($include_dirs) > 0 ) { 
  @list = split(" ",$include_dirs); 
}
else {
  @list = grep {!/^\./ && !/^lost\+found\b/ && !/^bin\b/ } readdir(DIR);
}

$exclude_dirs = $ENV{CCEXCLUDE} || "";
if( length($exclude_dirs) > 0 ) { @excludes = split(" ",$exclude_dirs); }
foreach my $elem (@excludes)
  {
    push(@fp_excludes,$pwd."/$elem");
    @list=grep {!/^${elem}\b/} @list;
  }

$ret=system($command);
if( ($ret/256) != 0 ) {
  exit(1);
  die "Error executing: $command";
}
foreach my $elem (@list)
  {
    my $subd1 = $pwd . "/" . $elem;
    if ( -d $subd1 && (! grep(/^$subd1$/,@fp_excludes))) {
      opendir(DIR1, $subd1 ) || die "can't opendir : $subd1 !";
      @ll1=grep {!/^\./ && !/^lost\+found\b/} readdir(DIR1);
      chdir $subd1 || die "can't chdir : $subd1 !";
#      print "sub1: ",$subd1,"\n";
      $ret = system($command);
      if( ($ret/256) != 0 ) {
        exit(1);
	    die "Error executing: $command";
      }
      foreach my $elem1 (@ll1)
	{
         my $xx = $elem . "/" . $elem1;
         my $nn = grep {/^${xx}$/} @excludes;
         next if $nn > 0;
	  my $subd2 = $subd1 . "/" . $elem1;

	  if ( -d $subd2 && (! grep(/^$subd2$/,@fp_excludes))) {

#	    print "sub2: ",$subd2,"\n";
	    opendir(DIR2, $subd2) || die "can't opendir : $subd2 !";
	    chdir $subd2;
	    @ll2=grep {!/^\./ && !/^lost\+found\b/} readdir(DIR2);
	    $ret = system($command);
	    if( ($ret/256) != 0 ) { 
          exit(1);
	      die "Error executing: $command"; 
	    }
	    foreach my $elem2 (@ll2)
	      {
              my $xx = $elem . "/" . $elem1 . "/" . $elem2;
              my $nn = grep {/^${xx}$/} @excludes;
              next if $nn > 0;
		my $subd3 = $subd2 . "/" . $elem2;

		if ( -d $subd3 && (! grep(/^$subd3$/,@fp_excludes))) {

#		  print "sub3: ",$subd3,"\n";
		  opendir(DIR3, $subd3) || die "can't opendir : $subd3 !";
		  @ll3=grep {!/^\./} readdir(DIR3);
		  chdir $subd3;
		  $ret = system($command);
		  if( ($ret/256) != 0 ) { 
            exit(1);
		    die "Error executing: $command"; 
		  }
		  foreach my $elem3 (@ll3)
		    {
                    my $xx = $elem . "/" . $elem1 . "/" . $elem2 . "/" . $elem3;
                    my $nn = grep {/^${xx}$/} @excludes;
                    next if $nn > 0;
		      my $subd4 = $subd3 . "/" . $elem3;
		      if ( -d $subd4 && (! grep(/^$subd4$/,@fp_excludes))) {
			chdir $subd4;
			$ret = system($command);
			if( ($ret/256) != 0 ) { 
              exit(1);
			  die "Error executing: $command"; 
			}
			chdir "../.";
		      }
		    }
		  closedir(DIR3);
		  chdir "../.";
		}
	      }
	    closedir(DIR2);
	    chdir "../.";
	  }
	}
      closedir(DIR1);
      chdir "../.";
    }
  }
closedir DIR;
