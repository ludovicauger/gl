#!/usr/bin/env perl
#!/usr/bin/perl

# Dependency analysis for IFS system
# Performs dependency analysis for a particular TASK of a PROJECT
# Author Paul.Burton@ecmwf.int
# (C)2009 ECMWF

use strict;
use Getopt::Long;
use File::Path;

# Get stuff from the environment
my $VPATH=$ENV{VPATH};
my $PROJECT=$ENV{PROJECT};
my $TASK=$ENV{TASK};

my $MKDEPENDBINPATH=$ENV{MKDEPENDBINPATH};
my $DO_FORWARD_DEPEND="true";
my $RECURSIVE_FORWARD_DEPEND="true";

my $FMODEXT=$ENV{FMODEXT} || "mod";
my $FMODUP=$ENV{FMODUP} || "no";
my $ODBASE= $ENV{ODBASE} || "__none__";
my $YACCLEX = lc($ENV{YACCLEX} || "no");
my $MKROOT  = $ENV{MKROOT} || ".";
my $ODBSQL  = '$(ODBSQL)';
my @ODBSQL  = ( "$ODBSQL",
	     "odb98.flags", "odb98.ok",
	     "odb.ok", "alloc.ok", "privpub.ok", 
	     "swapbytes.ok", "magicwords.ok", "dca.ok",
	     "bits.ok", "idx.ok", "odb_macros.ok", "cdrhook.ok", "pcma_extern.ok",
	     "funcs.ok", "info.ok", "ecstdlib.ok" ); # hardcoding ;-(
my @ODBOKS  = ( "$ODBASE.ddl_", "$ODBASE.h" );
my $ODBMISC = join(" ",@ODBOKS);

my $MAKEFILE_NAME="Makefile_".$FMODEXT."_".$FMODUP.".dep".".$TASK";

(my $SUBDIR)=($ENV{PWD}=~/(?:.*\/)?([^\/]*)$/); 
(my $DBNAME)=($SUBDIR=~/^ddl\.(.*)$/);

#print "SUBDIR: $SUBDIR DBNAME: $DBNAME : ODBASE: $ODBASE\n";

my ($rc,@FilesToProcess,@VPATH,%VPATHFileList,%DependencyCache,%DoneRecursive,
    @COMPILER_FILES);


$rc=GetOptions("vpath=s"=>\$VPATH,
               "project=s"=>\$PROJECT,
               "task=s"=>\$TASK,
               "forward_depend=s"=>\$DO_FORWARD_DEPEND,
               "recursive_forward=s"=>\$RECURSIVE_FORWARD_DEPEND,
               "bin_path=s"=>\$MKDEPENDBINPATH,
               "<>"=>sub{push(@FilesToProcess,shift)},
              );

@VPATH=split(/\s*,\s*|\s*:\s*|\s+/,$VPATH);

# Some lists of files are required for hacking the ODB forward depenedencies
if ($SUBDIR eq "compiler") {
  opendir(MYDIR,$ENV{PWD});
  @COMPILER_FILES = grep {/\.[yl]$/ } readdir(MYDIR);
  closedir(MYDIR);
} elsif ($DBNAME && -d "$ENV{PWD}/../compiler") {
  opendir(MYDIR,"$ENV{PWD}/../compiler");
  @COMPILER_FILES = grep {/\.[ylch]$/ } readdir(MYDIR);
  closedir(MYDIR);
}

DoDependencies();


sub DoDependencies {
  # Calculates the dependencies (ie. what does each file file depend on?)
  # and the forwards dependencies (what files depend on each file in this directory?)
  my ($file,$stem,$lcstem,$ext,%code,$target,$deps,%dependencies,@tables,$inc,
      @alloks,$module,$incBase,$incExt,@includes,
      %ForwardDepends,%UpdatedForwardDepends,$dep,@newdeps);
  
  # Read in any existing dependency file
  if (-f $MAKEFILE_NAME && $ODBASE eq "__none__") {
    open (MAKEFILE, "<$MAKEFILE_NAME");
    for ( grep /^.+:.+/, <MAKEFILE> ) {
      ($target, $deps ) = split /:/;
      for (split(/\s+/,$deps)) {
        $dependencies{$target}{$_}=1;
      }
    }
    close(MAKEFILE);
  }
  
  # Read in all the existing forward dependencies
  if ($DO_FORWARD_DEPEND eq "true") {
    if (-d $MKDEPENDBINPATH) {
      opendir(BINDIR, $MKDEPENDBINPATH) or die "Can't open directory $MKDEPENDBINPATH: $!";
      while (defined($file = readdir(BINDIR))) {
        if (-f "$MKDEPENDBINPATH/$file" && -r "$MKDEPENDBINPATH/$file") {
          open(BINFILE,"< $MKDEPENDBINPATH/$file") or die "Can't open file $MKDEPENDBINPATH/$file: $!";
          while (<BINFILE>) {
           chomp;
           $ForwardDepends{$file}{$_}=1;
          }
          close(BINFILE);
        }
      }
      closedir(BINDIR);
    }
  }

  
  for $file (@FilesToProcess) {
    next if $file !~ /\./;  # Ignore any files without an extension
    #print "Processing $file\n";

    ($stem,$ext)=($file=~/^(.*?)(?:\.(\w+))?$/);
    $lcstem=lc($stem);
    
    if ($ext eq "sql" && -f "$ODBASE.ddl") {
      %code=%{GetCode("$ODBASE.ddl")};
    } else {
      %code=%{GetCode($file)};
    }

    #for (sort(keys(%code))) {
    #  print "$_ : $code{$_}\n";
    #}
    
    if ($ext eq "h" ) {
      $target="$stem.ok";
    
    } elsif ($YACCLEX eq "yes" && ($ext eq "c" || $ext eq "l")) {
      $target="$stem.o";
      if (exists($code{HASHINCLUDE}{'defs.h'})) {
        AddDependencies(-Dependencies=>\$dependencies{$target},-NewDependencies=>['yacc.o'],
                        -Overwrite=>1,-UseFileCase=>1);
      }

    } elsif ($ext eq "ddl" || $ext eq "sql") {
      $target="$stem.o";
      if ($ext eq "ddl") {
        @tables=GetODBTableNames(-file=>$file);
        for (@tables) {
          $target.=" $_.o";
        }
      }
      @alloks=(@ODBOKS);
      if ($ext eq "ddl" || -f "$ODBASE.ddl") {
        for $inc (keys(%{$code{HASHINCLUDE}})) {
          $inc=~s/(\w+)(?:\.\w+)?/$1.ok/;
          push(@alloks,$inc);
          push(@ODBSQL,$inc);
        }
      }
      AddDependencies(-Dependencies=>\$dependencies{$target},-NewDependencies=>\@alloks);
      
      # Add dependency on the possible rebuilt ODB/SQL compiler executable
      AddDependencies(-Dependencies=>\$dependencies{$ODBMISC},-NewDependencies=>\@ODBSQL);
      
      # Handle problematic *_Sstatic.o cases
      if ($ext eq "ddl") {
        $target=$stem."_Sstatic.o";
      } else {
        $target=$ODBASE."_Sstatic.o";
      }
      AddDependencies(-Dependencies=>\$dependencies{$target},-NewDependencies=>["do_nothing"]);

    } else {
      $target="$stem.o";
      if ($ext =~ /^F/i) {
        for $module (keys(%{$code{MODULE}})) {
          $module=uc($module) if ($FMODUP eq "yes");
          if ($module=~/^$stem$/i) {
            $target .= " $stem.$FMODEXT";
            AddDependencies(-Dependencies=>\$dependencies{$target},-NewDependencies=>[$file],-Overwrite=>1);
            if ($FMODUP eq "yes") {
              AddDependencies(-Dependencies=>\$dependencies{uc($module).".$FMODEXT"},-NewDependencies=>[$file],
                              -Overwrite=>1,UseFileCase=>0);
            }
          } else {
            if ($FMODUP eq "yes") {
              AddDependencies(-Dependencies=>\$dependencies{uc($module).".$FMODEXT"},-NewDependencies=>[$file],
                              -Overwrite=>1);
            } else {
              AddDependencies(-Dependencies=>\$dependencies{lc($module).".$FMODEXT"},-NewDependencies=>[$file],-Overwrite=>1);
            }
          }
        }
      }
    }
    
    next if ($ext eq "s");
    if ($ext eq "sql") {
      AddForwardDepend(-Dependencies=>\%ForwardDepends,-UpdateLog=>\%UpdatedForwardDepends,-SourceFile=>$file,
                       -NewDependencies=>["$DBNAME.ddl"])
        if ($DO_FORWARD_DEPEND eq "true");
      next;
    }
      

    if ($ext =~ /^[Fh]/i) {
      for $module (keys(%{$code{USE}})) {
        next if ($module =~ /iso_c_binding/i); # Do not create dependencies on iso_c_binding module!
        next if ($module =~ /odb_c_binding/i); # Do not create dependencies on iso_c_binding module!
        if ($FMODUP eq "yes") {
          AddDependencies(-Dependencies=>\$dependencies{$target},-NewDependencies=>[uc($module).".$FMODEXT"],-UseFileCase=>0);
        } else {
          AddDependencies(-Dependencies=>\$dependencies{$target},-NewDependencies=>[lc($module).".$FMODEXT"]);
        }
        AddForwardDepend(-Dependencies=>\%ForwardDepends,-UpdateLog=>\%UpdatedForwardDepends,-SourceFile=>$file,
                         -NewDependencies=>["$module.F90"])
          if ($DO_FORWARD_DEPEND eq "true");
      }
    }

    @includes=(keys(%{$code{HASHINCLUDE}}),keys(%{$code{FORTINCLUDE}}));
    if ($ext ne "h" && $ext ne "c" && $ext ne "cc") {
      push(@includes,keys(%{$code{HASHINCLUDE_ANGLEQUOTE}}));
    }
    for $inc (@includes) {
      #($incBase,$incExt)=($inc=~/(\S+?)(?:\.(\w+))?$/);
      ($incBase,$incExt)=($inc=~/\/?([\w\.]+?)(?:\.(\w+))?\s*$/);
      $incExt ||= "";
      next if (($incBase eq 'y.tab') || ($incBase eq 'iso_c_binding'));
      if ($incExt eq "h") {
        AddDependencies(-Dependencies=>\$dependencies{$target},-NewDependencies=>["$incBase.ok"]);
        AddForwardDepend(-Dependencies=>\%ForwardDepends,-UpdateLog=>\%UpdatedForwardDepends,-SourceFile=>$file,
                         -NewDependencies=>["$incBase.h"])
          if ($DO_FORWARD_DEPEND eq "true");
      } elsif ($incExt eq "inc") {
        AddDependencies(-Dependencies=>\$dependencies{$target},-NewDependencies=>["$inc"]);
        AddForwardDepend(-Dependencies=>\%ForwardDepends,-UpdateLog=>\%UpdatedForwardDepends,-SourceFile=>$file,
                         -NewDependencies=>["$inc"])
          if ($DO_FORWARD_DEPEND eq "true");
      } else {
        AddDependencies(-Dependencies=>\$dependencies{$target},-NewDependencies=>["$incBase.o"]);
        AddForwardDepend(-Dependencies=>\%ForwardDepends,-UpdateLog=>\%UpdatedForwardDepends,-SourceFile=>$file,
                         -NewDependencies=>["$incBase.c"])
          if ($DO_FORWARD_DEPEND eq "true");
      }
    }
    
    if (($ext eq "ddl") || (($SUBDIR eq "compiler") && ($ext eq "c"))) {
      AddForwardDepend(-Dependencies=>\%ForwardDepends,-UpdateLog=>\%UpdatedForwardDepends,-SourceFile=>$file,
                       -NewDependencies=>[@COMPILER_FILES])
          if ($DO_FORWARD_DEPEND eq "true");
    }      

  }   

  #print "Creating $MAKEFILE_NAME in $ENV{PWD}\n";
  open(MAKEFILE,">$MAKEFILE_NAME");
  for (sort(keys(%dependencies))) {
    print MAKEFILE "$_:  @{$dependencies{$_}}\n";
    #print "$_: @{$dependencies{$_}}\n";
  }
  close(MAKEFILE);
           
  # And write out any modified forward dependencies
  if ($DO_FORWARD_DEPEND eq "true") {
    mkpath($MKDEPENDBINPATH) if (! -d $MKDEPENDBINPATH);
    for $file (keys(%UpdatedForwardDepends)) {
      open(BINFILE,"> $MKDEPENDBINPATH/$file") or die "Can't write to file $MKDEPENDBINPATH/$file: $!";
      for $dep (sort(keys(%{$ForwardDepends{$file}}))) {
        print BINFILE "$dep\n";
      }
      close(BINFILE);
    }
  }

}


sub GenerateVPATHFileList {
  # Generates a full list of all files found a VPATH component
  # Takes arguments:
  #   -path : Path component to generate for
  #   -force : Regenerate even if already generated
  
  my %args=(-force=>0,
            @_);

  my ($file,$stem);  
  
  # don't bother regenerating unless -force is set
  return if (! $args{-force} && exists($VPATHFileList{$args{-path}}));
  # just return empty handed if the directory does not exist
  if (! -d $args{-path}) {
    $VPATHFileList{$args{-path}}={};
    return;
  }
  
  # Now build a list of all the files
  
  opendir(DIR,$args{-path});
  while (defined($file = readdir(DIR))) {
    ($stem=$file)=~s/\.\w+$//;
    $stem=lc($stem);
    push(@{$VPATHFileList{$args{-path}}{$stem}},$file);
  }
  closedir(DIR);
}

sub GetCode {
  my ($file)=@_;
  my (@code,%code,$line,$type,$name,$quote,$path);
  %code=();
  return \%code if ($file eq "" || ! -f $file || ! -r $file);
  
  open(FILE,"<$file") or return %code;
  @code=grep { /^\s*([\#]\s*include\s+[\"|\<]|use\s+|include\s+[\']|module\s+)/i } <FILE>;
  close(FILE);
  for $line (@code) {
    ($type,$quote,$name)=($line=~/^\s*(\S+)\s+([\"\'\<])?([\w\.\/]+)[\"\'\>]?/);

    if ($type =~ /\#include/) {
      if (defined($quote) && $quote eq '<') {
        $code{HASHINCLUDE_ANGLEQUOTE}{$name}=1;
        #print "Got HASHINCLUDE_ANGLEQUOTE $name\n";
      } else {
        # Strip any include path prefix and leave only the include file name.
        ($path,$name)=($name=~/([\w\.\/]+\/)?([\w\.]+)/);
        $code{HASHINCLUDE}{$name}=1;
        #print "Got HASHINCLUDE $name\n";
      }
    } elsif ($type =~ /use/i) {
      $code{USE}{$name}=1;
      #print "Got USE $name\n";
    } elsif ($type =~ /include/i) {
      $code{FORTINCLUDE}{$name}=1;
      #print "Got FORTINCLUDE $name\n";
    } elsif ($type =~ /module/i) {
      next if ($name =~ /PROCEDURE/i);
      $code{MODULE}{$name}=1;
      #print "Got MODULE $name\n";
    } else {
      $code{$type}{$name}++;
      print "Unrecognised : $type : $name ($file : $line)\n";
    }
  }
  return \%code;
}

sub GetODBTableNames {
  my %args=(@_);
  my $CPP      = $ENV{CPP} || "/lib/cpp -P" ;
  my $CPPFLAGS = $ENV{CPPFLAGS} || "-DECMWF" ;
  
  my (@in,@tables,%set,$brcnt,@tmp,@vals,$tbl,$n1,$n2,$n,$nn);
  
  return @tables if (! -f $args{-file} || ! -r $args{-file});
  
  open(FILE,"$CPP $CPPFLAGS $args{-file} 2>/dev/null |")
    or die "Unable to \"$CPP $CPPFLAGS $args{-file}\"";
  @in=<FILE>;
  close(FILE);
  
  for (@in) {
    if (/^\s*CREATE\s+TABLE/) {
      chop;
      s/^\s*CREATE\s+TABLE\s+//;
      s/\s+AS.*//;
      if (/\[/) { $brcnt++; }
      push @tables,lc($_);
    }  elsif (/^\s*SET\s+[\$](\w+)\s*=\s*(\d+)/) {
      $set{lc($1)} = $2;
    }
  }
    
  if ($brcnt > 0) {
    for ( @tables ) {
      if (/\[/) {
        s/\s*\[\s*/ /;
        s/\s*\]\s*$//;
        s/:/ /o;
        @vals = split /\s+/,$_;
        # print "name=$vals[0] ; val1=$vals[1] ; val2=$vals[2]\n";
	next if (!defined($vals[0]));
	$tbl = $vals[0];
	next if (!defined($vals[1]));
	$n1 = $vals[1];
	if (defined($vals[2])) {
	  $n2 = $vals[2];
	} else {
	  $n2 = $n1;
	}
	if ( $n1 =~ /^[\$](\w+)/ ) { $n1 = $set{$1}; }
	if ( $n2 =~ /^[\$](\w+)/ ) { $n2 = $set{$1}; }
        # print "n1=$n1 ; n2=$n2\n";
	if ( $n1 < 0 ) {
	  for ($n=$n1; $n<0; $n++) {
	    $nn = -$n;
	    push @tmp,"$tbl" . "__" . $nn;
	  }
	} else {
	  for ($n=$n1; $n<=$n2; $n++) {
	    push @tmp,"$tbl" . "_" . $n;
	  }
	}
      } else {
        push @tmp,$_;
      }
    }
    @tables = @tmp;
  }

  for ( @tables ) {
    if ($ODBASE ne "") {
      $_="$ODBASE"."_T_$_";
    }
  }
  return @tables;

}

sub AddDependencies {
  my %args=(-Overwrite=>0,
            -UseFileCase=>0,
            @_);
  my ($dep,$stem,$ext,$dotext,$dir,$file,$fstem,$fext,$new);
  
  # Need to look for the correct file
  
  if (! $args{-UseFileCase}) {
    for $dep (@{$args{-NewDependencies}}) {
      if (exists($DependencyCache{$dep})) {
        $dep=$DependencyCache{$dep};
      } else {
        ($stem,$ext)=($dep=~/(\S+?)(?:\.(\w+))?$/);
        $ext ||= "";
        next if ("$ext" eq "o");
        if ($ext ne "") {
          $dotext=".$ext";
        } else {
          $dotext="";
        }
        $new="";        
        DIR: for $dir (@VPATH) {
          GenerateVPATHFileList(-path=>$dir) if (! exists($VPATHFileList{$dir}));
          if (exists($VPATHFileList{$dir}{lc($stem)})) {
            for $file (@{$VPATHFileList{$dir}{lc($stem)}}) {
              ($fstem,$fext)=($file=~/(\S+?)(?:\.(\w+))?$/);
              $fext ||= "";
              if ($ext eq $FMODEXT) {
                $new=$fstem.$dotext if ($fext =~ /^F/i);
              } elsif ($ext eq "ok") {
                $new=$fstem.$dotext if ($fext =~ /^h$/);
              } else {
                $new=$fstem.$dotext if ($fext eq $ext);
              }
              last DIR if ($new ne "");
            }
          }
        }
        if ($new ne "") {
          #print "Setting dependency cache $dep : $new\n";
          $DependencyCache{$dep}=$new;
          $dep=$new;
        }
      }          
    }
  }    


  if ((ref($args{-Dependencies}) eq "SCALAR") || $args{-Overwrite}) {
    ${$args{-Dependencies}}=[];
  }
  
  for $dep (@{$args{-NewDependencies}}) {
    push(@{${$args{-Dependencies}}},$dep) unless grep { $_ eq $dep} @{${$args{-Dependencies}}};
  }
}

sub AddForwardDepend {
  my %args=(@_);
  
  my ($dep,$stem,$ext,$new,$dir,$dotext,$file,$fstem,$fext);
  
  return if ($DO_FORWARD_DEPEND ne "true");

    
  for $dep (@{$args{-NewDependencies}}) {
    if (exists($DependencyCache{$dep})) {
      #print "Found $dep in cache : $DependencyCache{$dep}\n";
      $dep=$DependencyCache{$dep};
    } else {
      ($stem,$ext)=($dep=~/(\S+?)(?:\.(\w+))?$/);
      $ext ||= "";
      next if ("$ext" eq "o");
      if ($ext ne "") {
        $dotext=".$ext";
      } else {
        $dotext="";
      }
      $new="";
      DIR: for $dir (@VPATH) {
        #print "searching $dir\n";
        GenerateVPATHFileList(-path=>$dir) if (! exists($VPATHFileList{$dir}));
        if (exists($VPATHFileList{$dir}{lc($stem)})) {
          for $file (@{$VPATHFileList{$dir}{lc($stem)}}) {
            ($fstem,$fext)=($file=~/(\S+?)(?:\.(\w+))?$/);
            $fext ||= "";
            if ($ext eq $FMODEXT) {
              $new=$file if ($fext =~ /^F/i);
            } elsif ($ext eq "ok") {
              $new=$file if ($fext =~ /^h$/);
            } else {
              $new=$file if (($fext eq $ext) || (($fext =~ /^F/i) && ($ext =~ /^F/i)));
            }
            last DIR if ($new ne "");
          }
        }
      }
      if ($new ne "") {
        #print "Setting Forward Dependency Cache : $dep : \"$new\"\n";
        $DependencyCache{$dep}=$new;
        $dep=$new;
      }
    }          
  }
  
  for $dep (@{$args{-NewDependencies}}) {
    #print "Adding $SUBDIR/$args{-SourceFile} to $dep\n";
    $args{-Dependencies}{$dep}{"$SUBDIR/$args{-SourceFile}"}=1;
    $args{-UpdateLog}{$dep}=1;
  }
}
