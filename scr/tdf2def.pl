# mini SMS.  Gerard Cats.  May/June 2000.     -*- perl -*-

use FileHandle;
STDOUT->autoflush(1);
STDERR->autoflush(1);

# 0.1 Identify yourself
#     -----------------
$I_am = "__mSMS__";
$ENV{$I_am} = 1 unless defined( $ENV{$I_am} );
$pID = $$;
$pIDfile = "mSMS.pid";

# 1.  Command Line Arguments
#     ----------------------
# 1.1 defaults
&DefaultCLA;

# 1.2 analyse ARGV
$help = 1 if ($#ARGV < 0 );

while ( $#ARGV >=0 )  {
   $_ = $ARGV[0];
   if ( s/^--// ) {
      if    ( /^al/     ) { ( $TouchCKPint = $ARGV[1], shift ) if
                                 ( defined($ARGV[1]) && $ARGV[1] =~ /\d+/ );
                          }
      elsif ( /^autoa/  ) { $Abortafter = 20;
                            ( $Abortafter = $ARGV[1], shift ) if
                                 ( defined($ARGV[1]) && $ARGV[1] =~ /\d+/ );
                          }
      elsif ( /^autoe/  ) { $Exitafter = 20;
                            ( $Exitafter = $ARGV[1], shift ) if
                                 ( defined($ARGV[1]) && $ARGV[1] =~ /\d+/ );
                          }
      elsif ( /^de?b/   ) { $DEBUG = 2;
                            ( $DEBUG = $ARGV[1], shift ) if
                                 ( defined($ARGV[1]) && $ARGV[1] =~ /\d+/ );
                          }
      elsif ( /^di/     ) { $Die = $ARGV[1]; shift; }
      elsif ( /^clocksp/) { $clockspeed = $ARGV[1]; shift; }
      elsif ( /^clockst/) { $clockstart = $ARGV[1]; shift; }
      elsif ( /^ha/     ) { $halted= 1; }
      elsif ( /^he/     ) { $help  = 1; }
      elsif ( /^fo/     ) { $folo  = 1; $lead  = 0; $play   = 1;}
      elsif ( /^le/     ) { $lead  = 1; $folo  = 0;
                            ( $SendCKPint = $ARGV[1], shift ) if
                                 ( defined($ARGV[1]) && $ARGV[1] =~ /\d+/ );
                          }
      elsif ( /^pl/     ) { $play  = 1; }
      elsif ( /^pr/     ) { $prep  = 1; }
      elsif ( /^sl/     ) { $SLEEP = $ARGV[1]; shift; }
      elsif ( /^taskmax/) { ( $Taskmax = $ARGV[1], shift ) if ( defined($ARGV[1]));
                            unless ( $Taskmax =~ /^\d+$/ ) {
                              die "ERROR, non-numeric argument to option --taskmax (probably wrong SMSTASKMASK setting)\n";
                            }
                          }
      elsif ( /^monitor/) { $monitored = 1; }
   } else {
      $msms = $_;
   }
   shift;
}

# 1.3 check format
$DEBUG          =~ /^\d+$/ || (&DefaultCLA, $help = 1);
$Die            =~ /^\d+$/ || (&DefaultCLA, $help = 1);
$SLEEP          =~ /^\d+$/ || (&DefaultCLA, $help = 1);
$Abortafter     && ( $Abortafter        =~ /^\d+$/ || (&DefaultCLA, $help = 1));
$Exitafter      && ( $Exitafter         =~ /^\d+$/ || (&DefaultCLA, $help = 1));
$TouchCKPint    && ( $TouchCKPint       =~ /^\d+$/ || (&DefaultCLA, $help = 1));
$SendCKPint     && ( $SendCKPint        =~ /^\d+$/ || (&DefaultCLA, $help = 1));
( $clockspeed =~ /^\d*\.?\d*$/ && $clockspeed =~ /\d/ ) || (&DefaultCLA, $help = 1);
if ( $clockspeed && $help != 1 ) {
   $Die         *= $clockspeed if $Die;
   $SLEEP       *= $clockspeed if $SLEEP;
   $Abortafter  *= $clockspeed if $Abortafter;
   $Exitafter   *= $clockspeed if $Exitafter;
   $TouchCKPint *= $clockspeed if $TouchCKPint;
   $SendCKPint  *= $clockspeed if $SendCKPint;
}
$msms  =~ /^\w+$/  || (&DefaultCLA, $help = 1);
($prep || $play ) || (&DefaultCLA, $help = 1);
($prep && $monitored) && (&DefaultCLA, $help = 1);

# 2.  help!
#     -----

print <<EOH if $help;
usage: $0 [--help] [--halted] \
          [--die lifetime] [--sleep interval] [--alive interval] \
          [--debug debuglevel] [--autoexit [after]] \
          [--prepare] [--play] [--follow|--lead [interval]] [suite_definition]
        --help          print this message
                        if --prepare nor --play or --follow are specified,
                        nothing more will happen
        --halted        do not start the scheduler yet
                        (only useful if the user can start it through GUI)
        --autoexit [n]  if complete, exit after n seconds (only if GUI is active).
                        default: without the option, do not exit. with the
                        option but without n, n defaults to 20.
                        if the GUI is not active, mSMS will exit at once when complete.
        --die n         die after n seconds of inactivity
        --sleep n       wait at most n seconds between successive status
                        checks (default 120).  after a status change has
                        been detected, the wait time increases gradually
                        from 0 to n seconds.
        --alive n       number of seconds between modification time changes
                        for the checkpoint file; can be used to test whether
                        mini-SMS is still alive
        --debug n       debugging (for --play)
                  n     (each level implies all lower levels)
                  0:    error messages on STDERR, logging on msms.log
                  1:
                  2:    diagnostics of msms.def on msms.log
                  3:
                  4:    the scheduler script, and interpreted
                        triggers, etc., on msms.db
                  5:    diagnostics on job submitted, on msms.db
                  6:    diagnostics on state changes and waiting
                        for semaphores, on msms.db. Lots of output!
                  9:    the waiting fors are also printed to STDOUT
                 10:    jobs are not submitted at all, but they
                        are assumed to complete
        --prepare       create the suite definition file (.def) from
                        template (.tdf)
        --play          play the suite definition file (.def)
        --follow        follow a different run
        --lead [nn]     send information to enable a different run to follow me
                        --follow and --lead are mutually exclusive
                        a --lead run sends the checkpoint file to a --follow
                        run; the --follow run will attempt to display the
                        status of the --lead run.
                        sending is by a script Send that the user
                        must provide in his path; usage: Send CKP <chkpfile>
                        if --lead is followed by an integer, it is the number
                        of seconds between two checkpoint file sends
        --clockspeed n  make the internal clock run n times faster
        --taskmax n     limitation of number of tasks to have submitted at a time,
                        default is n=0, which means unlimited
        --monitored     mSMS to be revived from the monitor mXCdp

suite_definition is the file name without the extension (.def. or .tdf),
default is `msms'.
EOH
#` (to make emacs perl-mode happy)

# 3.  actions as per command line arguments
#     -------------------------------------
# 3.0 preliminaries

$SIG{CHLD} = 'IGNORE'; # ignore signals from child processes

push ( @INC, split(/:/,$ENV{PATH}) ); #  unless grep m(^./scripts$/), @INC; # search for libs in PATH

# look for suite specific configuration file
eval { require "$msms.pm" };
if ( $@ ) {
   print STDERR "$@\n";
   print STDERR "No suite specific definitions ($msms.pm) loaded.\n";
} else {
   print STDERR "Loaded suite configuration $msms.pm.\n";
}

# 3.1 parse template file
PrepDef($msms) if $prep;

# 3.2 unless monitoring is explicitly disabled, check if it can be done
unlink ".xmon.OK";
if (exists $ENV{mXCdp} && $ENV{mXCdp} eq 'DISABLE') {
   print STDERR "Built-in monitoring disabled (\$mXCdp=DISABLE)\n";
   $xmonOK = 0;
} else {
   if ( $ENV{mXCdp_plib} ) {
      eval { require "$ENV{mXCdp_plib}" };
   } else {
      eval { require "mXCdp.plib" };
   }
   if ( $@ ) {
      print STDERR "$@\n";
      print STDERR "mXCdp: initialization error, monitoring disabled.\n";
      $xmonOK = 0;
   } else {
      $xmonOK = 1;
      system("touch .xmon.OK") if $play;
   }
}
$xmon = $xmonOK;
$xmon = 0 if (exists $ENV{mXCdp} && ! $ENV{mXCdp});
$webOK = ($folo == 0);    # no remote connections for a follower
if ( $webOK ) {
   eval { require "WebServer.pl" };
   if ( $@ ) {
      print STDERR "$@\n";
      print STDERR "Remote monitoring initialization error - disabled\n";
      $webOK = 0;
   } else {
      print STDERR "Remote monitoring (over http) enabled.\n";
   }
}
if ( not $webOK and $ENV{mSMS_SIGNAL_TRANSPORT} eq 'http' ) {
   die "mSMS_SIGNAL_TRANSPORT=http requires a working web server - ABORT!\n";
}


# useless to continue if this is an unmonitored `follow' run
die  "a 'follow-run' is useless without monitoring; stopped" if ( !$xmon && $folo == 1 );
# useless to continue if started from the monitor but monitoring disabled
die "Option --monitored useless since remote monitoring disabled, stopped!"
    if ( (!$webOK) && $monitored );

# 3.3 play the definition file if requested
if ($play) {
  # write process ID and suite def name into file to indicate mSMS is running
  open(PID,">$pIDfile") or die "cannot open $pIDfile for writing";
  print PID "$pID\n$msms\n";
  close(PID) or die "cannot close $pIDfile";
  $starttime = time;

  # Remove pid-file if scheduler dies
  $SIG{__DIE__} =
      sub { unlink $pIDfile; };

  # Trap the most common signals, and rewrite checkpoint file before exit
  for my $signal ( 'TERM','QUIT','XCPU','INT','ILL','TRAP','BUS','SEGV' ) {
     $SIG{$signal} = sub { 
	 &RewriteCKP;
	 print LOGFILE "ABORTED\n";
	 die "Got signal: $_[0], exiting!\n";
     };
  }

  my $envfile = "_mSMS_env";
  if ( ! $monitored ) {
     # Save environment in case of later restarts
     open(ENV,">$envfile") or die "cannot open $envfile for writing";
     for (sort keys %ENV) {
      # Skip function call defined in the environment
      unless ( $ENV{$_} =~ /\(( ){0,}\)( ){0,}\{/ ) {
       print ENV "\$ENV{$_}='$ENV{$_}';\n";
      }
     # Ensure $envfile returns a "true" value
     print ENV "1;\n";
     }

     close(ENV);
  } else {
     # Run restarted from monitor, restore original environment 
     eval qx( cat $envfile );
     die "$@" if $@;
  }

  # Run scheduler
  $result = MSMS($msms);

  # Restore default die handler
  $SIG{__DIE__} = 'DEFAULT';

  # remove the pid-file
  if ( open(PID,$pIDfile) ) {
    chomp($ID = <PID>);
    close(PID) or die "cannot close $pIDfile\n";
    if ($ID eq $pID) {
      print STDERR "mSMS: removing $pIDfile\n";
      unlink $pIDfile;
    } else {
      # Should this really be allowed to happen???
      print STDERR "mSMS: another mSMS process seems to run, leaving $pIDfile untouched\n";
    }
  }
}

# exit with MSMS return code
exit $result;

#  while (($key,$val) = each %ecm) {print $key, ':=:', $val,"\n";}

# ------------------------------------------------------------------------------
sub DBstatus{
# DBstatus: print statusses
# synopsis: DBstatus("header string")
# author: Gerard Cats, 13 June 2000
   my ($type, $value);
   my $String = shift(@_);
   if ($DEBUG > 1) { print LOGFILE "_" x 80,"\n", $String;
      print LOGFILE "\n", " " x 4, "list of variables: type, values, and name:\n";
      print LOGFILE  " " x 10, "(type T: task); " .
                               "I:Integer, D:Date, B:Boolean)\n";
      print LOGFILE  " " x 4, "type    value       name\n";
      foreach ( my $i = 0; $i <= $VarNumber; $i ++  ) {
         my $var = $VarNumber[$i];
         $type  = $VAR_T{$var};
         next unless $type eq 'T';
         $value = $STSGNF[$VAR_V{$var}];
         printf LOGFILE "%8s %10s     %s\n", $type, $value, $var;
      }
      print LOGFILE  "\n", " " x 10, "(type: S: suite, family; ".
                               "I:Integer; D:Date; B:Boolean)\n";
      print LOGFILE  " " x 4, "type    value       name\n";
      foreach ( my $i = 0; $i <= $VarNumber; $i ++  ) {
         my $var = $VarNumber[$i];
         $type  = $VAR_T{$var};
         next if $type eq 'T';
         $value = $VAR_V{$var};
         if ( $type eq 'S' ) { $value = $STSGNF[$value] }
         printf LOGFILE "%8s %10s     %s\n", $type, $value, $var;
      }
      print LOGFILE "-" x 80,"\n";
   }
}
# ------------------------------------------------------------------------------
sub DefaultCLA{
# DefaultCLA: set command line arguments to their defaults
# synopsis: &DefaultCLA
# author: Gerard Cats, 15 June 2000
   $DEBUG = 0;
   $Die   = 24 * 3600;
   $SLEEP = 10;
   $prep  = 0;
   $halted= 0;
   $help  = 0;
   $play  = 0;
   $msms  = "msms";
   $lead  = 0;
   $folo  = 0;
   $SendCKPint  = 300;
   $TouchCKPint = 120;
   $clockspeed = 0;     # same as 1
   $Taskmax = 0;
   $monitored = 0;
}
# ------------------------------------------------------------------------------
sub ErrMsg{
# ErrMsg: print error message to STDERR
# synopsis: ErrMsg($Severity,$Msg) || die "stopped"
# author: Gerard Cats, 31 May 2000

# Severity: 0,1: informative, 2: serious, 3: fatal
#                $! is printed unless $Severity==0
# note that "die" is not invoked, so as to allow line number diagnostics
   my $S=shift(@_);
   my @E=@_;
   print (STDERR $!,"\n") if ($S > 0);
   print (STDERR "warning: ") if ($S == 2);
   print (STDERR @E);
   print (STDERR " - fatal") if ($S == 3);
   print (STDERR "\n");
   if ($S>2) { $ERRCOUNT ++;return 0 } else { return 1 };
}
# ------------------------------------------------------------------------------
sub Follower{
# Follower: do the actions for a `follow-run'
#           regularly check wheter the checkpoint file is new. If so, read it,
#           and communicate the new status to the monitor program
#           also regularly check the GUI for user input
# synopsis: &Follower
# author: Gerard cats, 8 December 2000
  my ($recvCKPtim) = (0);               # last time a checkpoint file was received
  local ($path, $status, $rep);

# the infinite loop:
SWEEP:
  while (1) {

# User input? and wait a while to save CPU
     Xupdate(5);

# administation
   &settimes;

# if xmon has been switched off, stop this run
     exit 0 if ( ! $xmon );

# check the checkpoint file is new
     if ( ! $recvCKPtim || (stat($CKPFILE))[9] > $recvCKPtim ) {
        if ( ! open(CKPFILE,"<$CKPFILE") ) {
           print STDERR "couldn't open $CKPFILE; wait a while\n";
           sleep 10;
           next SWEEP;
        }
# a new checkpoint file: read it
        while ( <CKPFILE> ) {
           next if /^\s*eval\s+/;
           ($path, $status, $rep) = split(/\s+/);
           $VAR_V{$path} = $status;
# invoke the monitor for the node, not for the variable
           $status = $VAR_V{$path} if ( $path =~ s/:.*// );
           XnodeStC($path,$STSGNF[$status]);
# update repeat variable
           Xrepeat($path) if (exists $REPEAT{$path});
        }
# close the checkpoint file
        close(CKPFILE);
        $recvCKPtim = time;
     }
  }
}
# ------------------------------------------------------------------------------
sub Gcondition{
# Gcondition: generate the scheduler code for a condition
# synopsis: $Gcondition=Gcondition($ConditionLine, $type);
# a variable name is assumed to consist of `path:name' or `name'
# it may be followed by + or - an integer
# This routine replaces the variable names by the actual variable
# author: Gerard Cats, 8 June 2000

   my $Tline=shift(@_);
   my $type =shift(@_);
   local($key,$val,$var,$line,$set);
   $_ = $Tline;

   if ($DEBUG > 3 ) { print DBFILE "# $path: condition $_ converted to\n"; }
# replace keywords by values

   foreach $set ("STSGNF", "EVSGNF", "COMPOP", "LOGICOP"){
      while (($key,$val) = each %$set) { s/(\b)$key(\b)/$1$val$2/g; }
   }
# prepend each name with a path
   s/[\.\/\w]*:?[a-zA-Z\.\/][\.\/\w]*/$path\/..\/$&/g;
# remove ./ , // and treat /../
   while (s(/\./)(/)) {}
   while (s([^/]*/\.\./)()){}
   while (s(//)(/)){}

# convert numbers seemingly octal
   s/\b0*(?=[1-9][0-9]*\b)//g;

# replace 'var +/- number' by newdate, if necessary
   $line = $_;
   while ( $line =~ s/\/[\/\w:]*// ) {
      $var = $&;
      if ( ! $VAR_T{$var} ) { ErrMsg(3, "undefined variable $var"); return undef;}
      if ($VAR_T{$var} eq D ) {
         s!($var)\s*([+-])\s*(\d*)!newdate($1,$2$3)!g;
      }
   }
# add to lists of triggers and completes (for debugging purposes)
   my @vars = ( m/(\/[\/\w:]+)/g );
   my $j = $VarNumber{$path};
   foreach my $a ( @vars ) {
      my $i = $VarNumber{$a};
      if ( $type eq 'TRIGGER' ) {
         push @{$MyTRIGGER[$j]},  $i unless grep m(^$i$), @{$MyTRIGGER[$j]};
      } elsif ( $type eq 'COMPLETE' ) {
         push @{$MyCOMPLETE[$j]},  $i unless grep m(^$i$), @{$MyCOMPLETE[$j]};
      }
   }
# replace each variable by its value
   s/\/[\/\w:]+/\$VAR_V{"$&"}/g;

   if ($DEBUG > 4 ) { print DBFILE "# $_\n"; }
   return $_;
}
# ------------------------------------------------------------------------------
sub Gaddline{
# Gaddline: add a single line to the scheduler code
# synopsis: Gaddline($code[,$noindent])
# Introduced to improve the readability of the other G-routines
# author: Ole Vignes, 26 Jan 2014
   my($code,$noindent) = @_;
   $LNr++;
   $SCHEDULER .= ($noindent ? "" : $indent) . $code . " #$LNr\n";
}
# ------------------------------------------------------------------------------
sub Geventsmonitor{
# Geventsmonitor: generate the events monitor
# synopsis: Geventsmonitor()
# author: Gerard Cats, 1 November 2001

# event: a meter change, handled by routine Smeter
   local %ecm = ();
   JfindEdit('/','/');
   my $fdir = JeditString($ecm{"%SMSFLAGDIR%"});
   for $path ( keys %METERS ) {
      for $meter ( keys %{$METERS{$path}} ) {
	 Gaddline("Smeter('$path', '$meter', '$fdir');");
      }
   }
}
# ------------------------------------------------------------------------------
sub Gpostamble{
# Gpostamble: generate the postamble to the scheduler
# synopsis: Gpostamble()
# author: Gerard Cats, 9 June 2000
  Gaddline('SCDPcmd;');
  Gaddline('}');
}
# ------------------------------------------------------------------------------
sub Gpreamble{
# Gpreamble: generate the preamble to the scheduler
# synopsis: Gpreamble()
# author: Gerard Cats, 9 June 2000
  Gaddline('SCDPclean;');
  Gaddline('while ( &Srunning ) {');
}
# ------------------------------------------------------------------------------
sub Gscheduler{
# Gscheduler: generate the code for the scheduler
# synopsis: Gscheduler($type,$path)) # $type is sms|suite|family|task $path=FullNodePath
# Gscheduler processes the lines for node $Node from $DEF{$Node}
# author: Gerard Cats, 9 June 2000

  my ($type,$path)=@_;
  local($trigger, $complete);
  local($repeat,$rvar,$rstart,$rend,$rint);
  local($subnode);

# get the lines for this node as provided in the suite definition:
  my @deflines = split(/\n/,$DEF{$path});
  $trigger  = $TRIGGER{$path};
  $complete = $COMPLETE{$path};
  $repeat   = $REPEAT{$path};

# treat check complete: skip this node completely if complete or suspended
  Gaddline("# ===============$path",1);
  Gaddline("if (\$VAR_V{'$path'} != $STSGNF{complete} && \$VAR_state{'$path'} != 1) { # complete or suspended?");
  $indent = "  " x $NDt;
  $NDt++;

# local variables to this block

# initial status: unknown for tasks, complete for families
# (so empty families are complete, but others acquire the highest kids' status)
  if ( $type eq "task" || $SUBNODES{$path} ) {
     Gaddline('local($status)='.$STSGNF{"unknown"}.';');
  } else {
     Gaddline('local($status)='.$STSGNF{"complete"}.';');
  }
  Gaddline('local($newstatus,$oldstatus);');
  if ($SUBNODES{$path}) {
     Gaddline('local($nfailed)=0;');
  }

# obtain the current status
  Gaddline('$oldstatus = $VAR_V{"'.$path.'"};');
# treat a trigger, if instructed so
  if ( $trigger ) {
     $trigger = Pcondition($trigger,$path,'TRIGGER' );
     Gaddline("if ( $trigger ) { # trigger for $path");
  }
# treat a complete, if instructed so
  if ( $complete ) {
      $complete = Pcondition($complete,$path,'COMPLETE');
      Gaddline("if ( $complete ) { # complete for $path");
      Gaddline("SubnodesStC('$path','complete');");
      if ($DEBUG > 4 ) {
	 my $lnr = $LNr + 1;
	 Gaddline('print DBFILE "Line '.$lnr.': node '.$path.' was instructed to be complete\n";');
      }
      Gaddline('} else {');
  }

# loop over all lines for this node
  foreach (@deflines) {

# suite and family lines switch to processing the next node; find maximum of statusses
     if ( /^\s*(sms|suite|family|task)\s+([^\s]*)/ ) {
        $subnode = $2;

# process the subnode
        Gscheduler(split(/\s+/,$_,2));

# status of the subnode: modify status of the parent accordingly
	Gaddline('$newstatus = $VAR_V{"'.$subnode.'"};');
        if ($DEBUG > 5 ) {
	   Gaddline('print DBFILE "Line '.$LNr.':subnode '.$subnode.' status was $newstatus, node status was $status\n";');
        }
# status propagation is not trivial in case of fault tolerance, hence a new subroutine
	Gaddline('SnewStatus('."'$path'".',$newstatus,\$status,\$nfailed);');   # note the use of references
        next;
     }
  }

# submit if a task
  if ( $type eq "task" ) {
     Gaddline('Stask("'.$path.'");');
     Gaddline('$status=$VAR_V{"'.$path.'"};');
  }
# register the status change; but not for the root if it was shutdown or halted

  if ( $path eq '/' ) {
     Gaddline('SnodeStC("'.$path.'",$STSGNF[$status]) ' .
	      "unless ( \$VAR_V{'/'} == $STSGNF{'halted'} || \$VAR_V{'/'} == $STSGNF{'shutdown'} );");
  } else {
     Gaddline('SnodeStC("'.$path.'",$STSGNF[$status]);');
  }
# closing
  Gaddline('} # close complete') if($complete);
  Gaddline('} # close trigger') if($trigger);
# repeat if instructed so
  Gaddline('Srepeat("'.$path.'",0);') if($repeat);
  $NDt--;
  $indent = "  " x $NDt;
  Gaddline("} # close $path");

  if ($DEBUG > 1){print LOGFILE "---------------------for $type $path:\n";
                   if ( $trigger ) { print LOGFILE "  trigger: $trigger\n"; }
                   if ( $repeat ) { print LOGFILE "  repeat: $repeat\n"; }
                   if ( $type ne "task" ) { print LOGFILE "  subnodes: $SUBNODES{$path}\n"; }
                   if ( $ECM{$path} ) {
                      print LOGFILE "edit commands:\n";
                      print LOGFILE $ECM{$path};
                   }
                  }
}
# ------------------------------------------------------------------------------
sub Init{
# Init: initialise variables
# synopsis: Init("msms");
# author: Gerard Cats, 8 June 2000

   local $msms=shift(@_);

# keywords for STatus SiGNiFicance
   $STSGNF{"unknown"}   = 0;
   $STSGNF{"complete"}  = 1;
   $STSGNF{"queued"}    = 2;
   $STSGNF{"submitted"} = 3;
   $STSGNF{"active"}    = 4;
   $STSGNF{"suspended"} = 5;
   $STSGNF{"aborted"}   = 6;
   $STSGNF{"shutdown"}  = 7;
   $STSGNF{"halted"}    = 8;
   @STSGNF = ( "unknown"  , "complete", "queued"   ,
               "submitted", "active"  , "suspended",
               "aborted"  , "shutdown", "halted"   );
# keywords for EVents values
   $EVSGNF{"clear"}     = 0;
   $EVSGNF{"set"}       = 1;
# character COMParisons OPerators
   $COMPOP{"gt"}        = ">";
   $COMPOP{"ge"}        = ">=";
   $COMPOP{"eq"}        = "==";
   $COMPOP{"ne"}        = "!=";
   $COMPOP{"le"}        = "<=";
   $COMPOP{"lt"}        = "<";
# LOGIcal Character OPerators
   $LOGICOP{"and"}      = "&&";
   $LOGICOP{"or"}       = "||";
   $LOGICOP{"not"}      = "!";
# SEQuence of STatusses: what was the previous situation?
   $SEQST{"aborted"}    = "active";
   $SEQST{"complete"}   = "active";
   $SEQST{"active"}     = "submitted";
   $SEQST{"submitted"}  = "queued";

# root start value and type: start queued
   $VAR_V{'/'}          = $STSGNF{"queued"};
   $VAR_T{'/'}          = "S";                  # status
   $VAR_state{'/'}      = 0;                    # not suspended

# files
   $DEFFILE = "$msms.def";      # suite definition file
   $DBFILE  = "$msms.db";       # debug output
   if ( $DEBUG > 2 ) {
      open(DBFILE,">$DBFILE") || die "FATAL ERROR, cannot open $DBFILE for debug output: $!. stopped";
      DBFILE->autoflush(1);
   }
   $LOGFILE = "$msms.log";      # log file
   open(LOGFILE,">$LOGFILE") || ( $folo == 1 ) || die "FATAL ERROR, cannot open logfile $LOGFILE: $!. stopped";
   $CKPFILE = "$msms.check";    # checkpoint file
   $CKPFIL2 = "$msms.check.b";  # checkpoint file backup

# SMS variables (add to edit commands of root node)
   $_ = `pwd`; chop; $SMSHOME = $_;             # default is cwd
   $_ = `hostname`; chop; $SMSNODE = $_;        # default is this host
   $R_ECM{SMSHOME}         =$SMSHOME;
   $R_ECM{SMSNODE}         =$SMSNODE;
   $R_ECM{SMSHOST}         ="%SMSNODE%";
   $R_ECM{SMSCMD}          ="%SMSJOB% 1> %SMSJOBOUT% 2>&1 &";
   $R_ECM{SMSTRIES}        =1;
   $R_ECM{SMS_PROG}        =000;
   $R_ECM{SMS_VERS}        =001;
   $R_ECM{SMSLOG}          =$LOGFILE;
   $R_ECM{SMSCHECK}        =$CKPFILE;
   $R_ECM{SMSCHECKOLD}     =$CKPFIL2;
   $R_ECM{SMSFILES}        ="%SMSHOME%/scripts";
   $R_ECM{SMSINCLUDE}      ="%SMSFILES%/include";
   $R_ECM{SMSJOB}          ="%SMSHOME%%SMSNAME%.job%SMSTRYNO%";
   $R_ECM{SMSJOBOUT}       ="%SMSHOME%%SMSNAME%.%SMSTRYNO%";
   $R_ECM{SMSFLAGDIR}      ="%SMSHOME%";

# administation
   &settimes;
   $taskcounter = $Taskmax > 0 ? 0 : -1;
}
# ------------------------------------------------------------------------------
sub InitCKP{
# InitCKP: read checkpoint file, if available, and rewrite
# synopsis: InitCKP()
# author: Gerard Cats, 13 June 2000
   local ($var, $val,$rep);
   local $status;
   local $type;
   local $path;
   local($rvar,$rstart,$rend,$rint);
   local @abt=();

   if ( -s $CKPFILE ) {
      print LOGFILE "Continue where an earlier MSMS left off, using $CKPFILE\n";
      open(CKPFILE,"<$CKPFILE") || die "FATAL ERROR, couldn't open $CKPFILE: $!, stopped";
# read
      while (<CKPFILE>) {

# execute evals
         if ( s/^\s*eval\s+// ) { eval $_; next;}

# other format: variable_name value [{%rep%}]
         ($var, $val, $rep) = split(/\s+/);
         $type = $VAR_T{$var};
# suspended? -> remember previous status; else, set new status
         if ( $type eq S || $type eq T ) {  # avoid doing this for non-status vars
            if ( $val == $STSGNF{suspended} ) {
               $VAR_state{$var} = 1;
            } else {
               $VAR_state{$var} = 0;
               $VAR_V{$var} = $val;
            }
         } else {
             $VAR_V{$var} = $val;
	     if ($type eq C or $type eq E) {
		my($path,$rv) = split(':',$var);
		($rvar,$rstart,$rend,$rint) = split(' ',$REPEAT{$path});
		my @a = split(',',$rint);
		for(my $i=0;$i<$rend;$i++) {
		   if ( ($type eq C and $a[$i] eq $val) or
			($type eq E and $a[$i] == $val) ) {
		      $VAR_index{$var} = $i;
		      last;
		   }
		}
	     }
         }
# consistency: if the previous run was interrupted somewhere
# in Srepeat, complete the missing part of Srepeat
         if ( $rep eq "%rep%" ) {       # this is a repeated path
            ($path, $rvar) = split (/:/,$var);
#OV??            Srepeat($path,1);           # repeat without advancing
	    print STDERR "When restarting from checkpoint file, skipping repeat without advance"
		." for '$var', since the reason is not understood!\n";
         }
      }
      close(CKPFILE);

# consistency: if the previous run was interrupted somewhere
# during the submission process of the task, let the user sort it
# out!
      while (($var,$val) = each %VAR_V ) {
         if ( $val == 990) {
	    if ( $monitored ) {
	       $VAR_V{$var} = $STSGNF{"unknown"};
	    } else {
	       print STDERR <<EOM;
a previous run was interrupted during the submission of task $var.
you must sort out how to continue before resubmission:
 - delete the last line '$var 990' from
      file $CKPFILE if you want $var to be run (again)
 - replace '990' in the last line '$var 990' in
      file $CKPFILE by '3' if you do\'nt want $var to be (re)submitted
EOM
               exit 2;
            }
         }
      }
# consistency: if the previous run was interrupted between the
# report of a status change and the removal of the file that
# provoked that change: remove the file
      foreach $status ( "active", "aborted", "complete" ){
         while (($var,$val) = each %VAR_V ) {
            if ( $VAR_T{$var} eq T ) {
               if ( $val == $STSGNF{$status} ) {
                  $wait = $var;
                  $wait =~ s(/)(%)g;
                  unlink("$wait.$status");
               }
            }
         }
      }
      DBstatus("after processing the checkpoint file:");

# consistency: not worth resuming if a status was 'aborted' unless monitoring
      while (($var,$val) = each %VAR_V ) {
         if ( $type eq T ) {
            push(@abt,"$var\n") if ( $val == $STSGNF{"aborted"} );
         }
      }
      print STDERR<<EOM if ( (!$monitored) && $#abt>=0 );
Mini-SMS can't restart because a previous run left some tasks
with status `aborted'.  First sort out how to resume:
 - if the job has to be rerun:
                replace $STSGNF{"aborted"} by $STSGNF{"queued"}
 - if the job has been run OK in the mean time:
                replace $STSGNF{"aborted"} by $STSGNF{"complete"}
in file $CKPFILE, for the following task(s):
@abt
EOM
   }

# a lead run needs a sending mechanism
   $SendCKP = ( $ENV{SendCKP} || "Send CKP" ) . " $CKPFILE &" if ( $lead == 1 );

# rewrite the file -which also opens it
   &RewriteCKP;

# if this is not a follow run, start queued or halted, as the user may wish:
   $VAR_V{"/"} = $STSGNF{$halted?"halted":"queued"} unless ( $folo == 1 );
}
# ------------------------------------------------------------------------------
sub JeditFile{
# JeditFile: do all SMS editing in file
# synopsis: JeditFile($Inpf,$Path,$Mode,$Nest,$Task)
# global variables:  JOBF  output file handle
#                    %ecm  edit commands, an associative array $val=$ecm{$key}
#                    $MAN  1 iff processing a section of the manual
# author: Gerard Cats, 29 May 2000
   my $Inpf = shift(@_);
   my $Path = shift(@_);
   my $Mode = shift(@_);
   my $Nest = shift(@_);
   my $Task = shift(@_);
   local($incl,$file,$include,$line);
   local($nop) = 0;
   local($cmt) = 0;
   local($replaced) = 0;

# obtain the head of the semaphore files
   $_ = $Task;
   s/\//%/g;
   $SEMAPHORE_H{ $Task } = JeditString($ecm{"%SMSFLAGDIR%"}) . '/' . $_;

#  define file handle
   $incl=INCL.$Nest;

# locate and open the file
   $file = findpath($Path, $Inpf, $Mode);
        if (!$file) {
           print STDERR "couldn't locate $Inpf in $Path for $Task\n"; $ERRCOUNT++;
           return 0;
        }
   if ( ! open($incl,"<$file")  ) {
      print STDERR "couldn't open $file for $Task: $! \n"; $ERRCOUNT++;
      return 0;
   }

# edit
   while(<$incl>){

# skip comments
      if (/^%comment/) {$cmt = 1; next;}
      if ($cmt) {
         $cmt = 0 if (/^%end/);
         next;
      }
# no processing if nopp
      if (/^%nopp/) { $nop = 1; next;}
      if ($nop) {
         if (/^%end/) {$nop = 0; next;}
         print JOBF $_;
         next;
      }
# is this a manual section?
      if (/^%manual/) {$MAN = 1; next;}
      if ($MAN) {
         if (/^%end/) {$MAN = 0; next;}
      }
# save %%
      chop;
      s/%%/\n/g;
# carry out string replacements
      $replaced = 1;
      $replaced = 0 if ($MAN);  # not in manual sections (I hope)
      while($replaced ){
         $replaced = 0;
         while(($key,$value) = each %ecm ){
            $replaced+=s/$key/$value/g;
         }
      }
# include files
      if (/^%include *<([^>]*)>/ ) {

# the msms header is hardcoded:
         $include = $1;
         if ( $include eq "msms.h" ) {
            Jsmsheader($Task);
         } else {
            $include = JeditString( $include );
            JeditFile($include, $SMSINCLUDE, 'r',$Nest + 1, $Task);
         }
         next;
      }
# show the result
      if ( !$MAN ) {
         $line = $_;
         s/\n/%/g;
         print JOBF $_,"\n";

# error messages if incorrect % signs
         if ($line =~ /.*%.*/) {
            print LOGFILE "incorrect % signs in $Inpf:\n";
            print LOGFILE $_,"\n";
            $_ = $line;
            s/[^%\n]/-/g;
            s/%/^/g;
            s/\n/%/g;
            print LOGFILE $_,"\n";
         }
      }
   }
   close($incl);
}
# ------------------------------------------------------------------------------
sub JeditString{
# JeditString: do SMS editing in string
# synopsis: $Result=JeditString($String)
# global variables:
#                    %ecm  edit commands, an associative array $val=$ecm{$key}
# author: Gerard Cats, 30 May 2000
   local($replaced)=1;
# save %%
   my $String=shift(@_);
# $String =~ s/%%/\n/g;                     # include if %% to be protected
# carry out string replacements
   while($replaced ){
      $replaced=0;
      while(($key,$value) = each %ecm ){
         $replaced+=($String =~ s/$key/$value/g);
      }
   }
#  $String =~ s/\n/%/g;                      # include if %% to be protected
   return $String;
}
# ------------------------------------------------------------------------------
sub JfindContainer{
# JfindContainer: find container file in SMSFILES
# synopsis: $container=JfindContainer($Task, $Path);
# author: Gerard Cats, 11 June 2000
   my $Task=shift(@_);
   my $Path=shift(@_);
   local ($task, $key, $val, $nextnode, $line);
   local ($rvar,$rstart,$rend,$rint);
   $task = basename($Task);
# 1.  apply from this task
   if ( $DEBUG > 5 ) { print DBFILE "JfindContainer: processing node $Path, for task $Task\n"; }
# 1.2 container file
   $val = "$SMSFILES$Path/$task.sms";
   if ( -s $val ) { $container = $val;
      if ( $DEBUG > 5 ) {print DBFILE "found container $val\n";}
   } else {
      if ( $DEBUG > 5 ) {print DBFILE "no container file $val\n";}
   }
# 2. if this is the last node
   if ( $Task eq $Path ) { return "$container";}
# 3. descend one node
   $Path = "" if ( $Path eq "/" );
   $nextnode = $Task;
   $nextnode =~ s(^$Path/[^/]*)($&);
   $nextnode = $&;
   JfindContainer($Task, $nextnode);
}
# ------------------------------------------------------------------------------
sub JfindEdit{
# JfindEdit: prepare job submission: descend path for editing commands
# synopsis: $container=""; %ecm=(); JfindEdit($Task, $Path);
# author: Gerard Cats, 11 June 2000
   my $Task=shift(@_);
   my $Path=shift(@_);
   local ($task, $key, $val, $nextnode, $line);
   local ($rvar,$rstart,$rend,$rint);
   $task = basename($Task);
# 1.  apply from this task
   if ( $DEBUG > 5 ) { print DBFILE "JfindEdit: processing node $Path, for task $Task\n"; }

# 1.1 insert the root-node edit commands
   if ( $Path eq "/" ) {
     while (($key,$val) = each %R_ECM) {
        $ecm{"%".$key."%"} = $val;
     }
   }
# 1.2 edit commands
   if ( $ECM{$Path}) {
      foreach $line (split(/\n+/, $ECM{$Path} )) {
         $line =~ s/^\s*//;
         ($key,$val) = split(/\s+/,$line,2);
         if ( $val =~ /^\s*\'(.*)\'\s*$/ ) { $val = $1; }
         elsif ( $val =~ /^\s*\"(.*)\"\s*$/ ) { $val = $1; }
         $ecm{"%".$key."%"} = $val;
      }
   }
# 1.3 repeat: communicate the value of the counter
   if ($REPEAT{$Path}) {
      ($rvar,$rstart,$rend,$rint) = split(/\s+/,$REPEAT{$Path});
      $ecm{"%$rvar%"} = $VAR_V{"$Path:$rvar"};
   }
# 1.9 debug
   if ( $DEBUG > 5 ) {print DBFILE "edit commands after this node:\n";
      while (($key,$val) = each %ecm) {print DBFILE "\t".$key, ":\t", $val,"\n";}
   }
# 2. if this is the last node
   if ( $Task eq $Path ) { return 1;}
# 3. descend one node
   $Path = "" if ( $Path eq "/" );
   $nextnode = $Task;
   $nextnode =~ s(^$Path/[^/]*)($&);
   $nextnode = $&;
   JfindEdit($Task, $nextnode);
}
# ------------------------------------------------------------------------------
sub Jsms2job{
# Jsms2job: convert a .sms to .job
# synopsis: Jsms2job($Task)
# author: Gerard Cats, 29 May 2000
   my $Task=shift(@_);
   local($file,$path,$key,$val);
   local($f,$d,$job,$out);
   local($MAN) = 0; # set to 1 if in a manual section


# some of the editing commands are needed at this level, but they may need editing
# these are SMSJOB and SMSJOBOUT (to create their directories)
#           SMSJOB also as output file title

# SMSJOB and SMSJOBOUT:
   $job = JeditString($ecm{"%SMSJOB%"});
   $out = JeditString($ecm{"%SMSJOBOUT%"});
   $ecm{"%SMSJOB%"}   = $job;
   $ecm{"%SMSJOBOUT%"}= $out;
   if ($xmonOK or $webOK) {
      $xjobfile{$Task} = $job;
      $xoutfile{$Task} = $out;
   }
# create the directories for SMSJOB and SMSJOBOUT
   foreach $f ($job, $out) {
      $d = $f;
      $d =~ s/[^\/]*$//;
      if ("$d" ) { Mkdir($d,0751);}
   }
# open outputfile to make sure directories exists
#  if ( ! OpenW(OUTF,$out,0751) ) {
#     print STDERR "couldn't create output file $out for job $job: $! \n"; $ERRCOUNT++;
#  }
#  close(OUTF);

# open jobfile
   if ( ! OpenW(JOBF,$job,0751) ) {
      print STDERR "couldn't open job file $job: $! \n"; $ERRCOUNT++;
   }

# edit the sms container
   JeditFile($container,"",'rx',0,$Task);
   close(JOBF);

   chmod 0751,$job;
}
# ------------------------------------------------------------------------------
sub Jsmsheader{
# Jsmsheader: hardcoded file msms.h
# synopsis: Jsmsheader($Task)
# author: Gerard Cats, 13 June 2000
   my $Task=shift(@_);
   $_ = $Task;
   s/\//%/g;

   print JOBF "$I_am=$ENV{$I_am} export $I_am\n";

   local $sem = JeditString($ecm{"%SEMAPHORE%"});
   local $s;
   $s = $sem;
   $s =~ s/MSMSsemaphore/$_.active/g;
   print JOBF "smsinit()\n{ ".$s."; }\n";
   $s = $sem;
   $s =~ s/MSMSsemaphore/$_.aborted/g;
   print JOBF "smsabort()\n{ ".$s."; }\n";
   $s = $sem;
   $s =~ s/MSMSsemaphore/$_.complete/g;
   print JOBF "smscomplete()\n{ ".$s."; }\n";
}
# ------------------------------------------------------------------------------
sub Jsubmit{
# Jsubmit: prepare a job for submission
# synopsis: Jsubmit($Task, $Allowsubmission, $Manual);
# author: Gerard Cats, 14 June 2000
   my ( $Task, $Allowsubmission, $Manual ) = @_;
   local %ecm=();               # collect edit commands for this node
   local $container="";         # name of the container file
   local ($SMSINCLUDE, $SMSFILES);

# SMS variables

# edit commands, container (.sms), and include files for this task

# collect edit commands
   JfindEdit($Task,"/");

# avoid submission if the maximum number of trials has been exceeded
   return 0 if ( not $Manual and $SMSTRYNO{$Task} >= $ecm{"%SMSTRIES%"} );

# check against Taskmax. Manual submission or _mSMS_nowait=1 overrides.
   my $nowait = (exists $ecm{'%_mSMS_nowait%'} ? $ecm{'%_mSMS_nowait%'} : 0);
   if ( $taskcounter >= $Taskmax ) {
      if ( $nowait ) {
	 print DBFILE "Stask: submitting $Task even though taskmax reached since _mSMS_nowait set!\n"
	     if ($DEBUG > 4);
      } elsif ( $Manual ) {
	 print DBFILE "Stask: submitting $Task manually even though taskmax reached\n"
	     if ($DEBUG > 4);
      } else {
	 print DBFILE "Stask: maximum task number ($Taskmax) reached, waiting to submit $Task\n"
	     if ($DEBUG > 4);
	 return -2;
      }
   }
   $ecm{"%SMSTRYNO%"} = ++ $SMSTRYNO{$Task};

# find container; first look in SMSFILES; failing that, try SMSSCRIPT
   $SMSFILES  = JeditString($ecm{"%SMSFILES%"});
   $container = JfindContainer($Task,"/");
   if ( ! $container ) { $container = $ecm{"%SMSSCRIPT%"};}
   if ( ! $container ) {
      print LOGFILE "could not find $Task.sms anywhere in $SMSFILES, SMSSCRIPT\n";
      print  STDERR "could not find $Task.sms anywhere in $SMSFILES, SMSSCRIPT\n";
      return 0;
   }
# include files
   $SMSINCLUDE  = JeditString($ecm{"%SMSINCLUDE%"});

# node where to run, and how to semaphore back to SMSNODE
   $SMSHOST = JeditString($ecm{"%SMSHOST%"});
   $SMSFLAGDIR = JeditString($ecm{"%SMSFLAGDIR%"});
   if ( ! $ecm{"%SEMAPHORE%"} ) {
      if ( $SMSHOST eq $SMSNODE ) {
         $ecm{"%SEMAPHORE%"} = "echo > %SMSFLAGDIR%/MSMSsemaphore";
      } else {
         $ecm{"%SEMAPHORE%"} = "echo > MSMSsemaphore; rcp MSMSsemaphore %SMSNODE%:%SMSFLAGDIR%; rm MSMSsemaphore";
      }
   }

# convert from container to job, and obtain submission command
   Jsms2job($Task);
   $smscmd{$Task}=JeditString($ecm{"%SMSCMD%"});

# debug messages
   if ( $DEBUG > 4 ) {
      print DBFILE "edit commands for task $Task:\n";
      while (($key,$val) = each %ecm) {print DBFILE "\t".$key, ":\t", $val,"\n";}
      print DBFILE "\tSMSINCLUDE:\t$SMSINCLUDE\n\tSMSFILES:\t$SMSFILES\n";
      print DBFILE "submitting\t$Task\n\tcontainer file:\t$container\n\tjobfile:\t$ecm{\"%SMSJOB%\"}\n";
      print DBFILE "\tsubmit with:\t$smscmd{$Task}\n";
   }

# errors occurred
   if ( $ERRCOUNT ) { $ERRCOUNT=0; return 0; }

# submit unless disallowed
   unless ($Allowsubmission) {
      $ecm{"%SMSTRYNO%"} = -- $SMSTRYNO{$Task};
      return -1;
   }

# checkpoint start of submission process
   print CKPFILE "$Task 990\n"; $CKPlines++;
   $TouchCKPtim = $nowtime;

# submit unless debugging level is very high or task to be skipped
   $SKIP{$Task} = $ecm{'%_mSMS_skip%'} if (exists $ecm{'%_mSMS_skip%'});
   unless ( $DEBUG > 9 || $SKIP{$Task} ) {
     local $SIG{CHLD} = '';     # submitted jobs must not ignore their child signals
###old:     system "$smscmd{$Task}";
## NOTE: cannot use "system" in case $mSMS_SIGNAL_TRANSPORT=http, since "system" blocks
##       until Submit.pl is complete. This would deadlock for tasks set immediately complete
##       by submission.db, since these use msms_client to send signals over http, and will
##       wait for a response from the mSMS server. Therefore the fork.
     my $pid = fork();
     if ( $pid == 0 ) {
	## The child submits the job, and never returns
	exec "$smscmd{$Task}";
     } elsif ( defined($pid) ) {
	## The parent serves http requests in the meantime
	use POSIX ":sys_wait_h";
	my $kid;
	do {
	   $kid = waitpid($pid,WNOHANG);    #check child non-blocking
	   &Wserve() if $webOK;             #serve http requests
	   select(undef,undef,undef,0.2);   #sleep 0.2 seconds
	} while ($kid != $pid);
     } else {
	## fork failed, so submission failed
	return -1;
     }
   }
   if ($Taskmax > 0 && ! $SKIP{$Task}) {
     $taskcounter++;
     print DBFILE "Jsubmit: number of running tasks increased to $taskcounter\n" if ( $DEBUG > 4 );
   }

# status changed
   SnodeStC($Task,"submitted");

# success
   return 1;
}
# ------------------------------------------------------------------------------
sub Lcomplete{
# Lcomplete: treat a `complete' line in the suite definition file
# synopsis: Lcomplete($Line)
# author: Gerard Cats, 13 June 2000
# for later reference, the line number is prepended
   my $Line=shift(@_);
   if ( $COMPLETE{$path} ) {ErrMsg(3,"Line $.: more than 1 complete for node $path");return}
   $COMPLETE{$path}="$. $Line";
}
# ------------------------------------------------------------------------------
sub Ldate{
# Ldate: treat a `date' line in the suite definition file
# synopsis: Ldate($Line)
# author: Gerard Cats, 25 September 2001
# The format is checked, then the date is stored in %DATE
   my $Line=shift(@_);
   $_ = $Line;
# check format: dd.mm.yyyy where each field may be replaced by a single *
   unless ( s/^\s*(\d{1,2}|\*)\.(\d{1,2}|\*)\.(\d{1,4}|\*)\s*$/$3$2$1/ ) {
      ErrMsg(3,"format error in line nr $., must be dd.mm.yyyy (* for wildcard)\n");
      return undef;
   }
   my $day = $_;
   s/\*/01/g; # the first of each day, month, year, is a legal value for *
   unless ( isadate($_) ) {
      ErrMsg(3,"error in line nr $.: $day is not a valid date\n");
      return undef;
   }

# store the info in %DATE
   $DATE{$path} .= "$Line;";
}
# ------------------------------------------------------------------------------
sub Lday{
# Lday: treat a `day' line in the suite definition file
# synopsis: Lday($Line)
# author: Gerard Cats, 25 September 2001
# The format is checked, then the day is stored in %DAY
   my $Line=shift(@_);
   my $day;
   foreach (split(/[\s,;]+/,$Line) ) {
# check format: an English weekday, 0-6
          if ( /^Su/i ) { $day= "Su"
     } elsif ( /^M/i  ) { $day= "Mo"
     } elsif ( /^Tu/i ) { $day= "Tu"
     } elsif ( /^W/i  ) { $day= "We"
     } elsif ( /^Th/i ) { $day= "Th"
     } elsif ( /^F/i  ) { $day= "Fr"
     } elsif ( /^Sa/i ) { $day= "Sa"
     } else {
       ErrMsg(3,"error in line nr $.: $_ is not a valid day\n");
         return undef;
     }
# store the info in %DATE
     $DAY{$path} .= "$day;";
   }
}
# ------------------------------------------------------------------------------
sub Ldefstatus{
# Ldefstatus: treat a `defstatus' line in the suite definition file
# synopsis: Ldefstatus($Line)
# author: Gerard Cats, 25 November 2001
   my $Line=shift(@_);
   $_ = $Line;
# queued is the default anyway: (may be an extension to full SMS?)
   return if /queued/;
# check legal status:
   unless ( defined( $STSGNF{$_} ) ) {
      ErrMsg(3,"$_ is not a legal status; line nr $.\n");
      return
   }
# apply - check SMS compliance later on
   SnodeStC( $path, $_, 1 );
# void for the root node:
   ErrMsg(3,"rootnode cannot start $_; line nr $.\n")
          if $path eq "/";
# and also for suites
   ErrMsg(3,"suite ($path) cannot start $_; line nr $.\n")
          if $path =~ m(^\s*/[^/]*\s*$);
# suspended? need the monitor to resume!
##   ErrMsg(3,"$path cannot start suspended without the monitor; line nr $.\n")
##          if ( /suspended/ && ! ($xmon or $monitored) );
# families: only suspended is allowed:
   ErrMsg(3,"family $path cannot start $_; line nr $.\n")
          if ! /suspended/ && $VAR_T{$path} eq "S";
# only allow suspended or complete
   ErrMsg(3,"$path cannot start $_; line nr $.\n")
          unless /suspended/ or /complete/;
}
# ------------------------------------------------------------------------------
sub Ledit{
# Ledit: treat an `edit' line in the suite definition file
# synopsis: Ledit($Line)
# author: Gerard Cats, 5 June 2000
   my $Line=shift(@_);
   local ($var,$val) = split(/\s+/,$Line,2);
# some require immediate action
# (hope this is consistent...some files may be open already)
   if ($var eq SMSLOG )         {$LOGFILE=$val;}
   if ($var eq SMSCHECK )       {$CKPFILE=$val;}
   if ($var eq SMSCHECKOLD )    {$CKPFIL2=$val;}

# _mSMS_values are kept for possible later use
   if ( $var =~ /^_mSMS_/ ) {
# if it is a URL, append it to the value already there, unless it is fully qualified
      if ( $var =~ /URL/ ) {
         unless ( $val =~ /^(?:https?:|file:)/i ) {
            my $old = $$var{$path};
            if ( $old =~ /\/$/ ) {              # must be a directory
               $val = "$old$val";
            } elsif ( $old =~ /\.html?$/i ) {   # assume it is an html (htm?) file
               $old =~ s/\/?[^\/]*$//;
               $val = "$old/$val";
            } else {                            # assume it is a directory
               $val = "$old/$val";
            }
         }
      }
      if ( $var =~ /maxfailed$/ ) {
	 $MaxFailed{$path} = $val;
	 ErrMsg(3,"illegal value for _mSMS_maxfailed: $val; line nr $.\n")
	     if ($val !~ /^\d+$/);
	 return;   # not going into ECM
      } else {
	 $$var{$path} = $val;
      }
   }
   $ECM{$path} .= "$var $val\n";
}
# ------------------------------------------------------------------------------
sub Lmeter{
# Lmeter: treat a meter line in the suite definition file
# synopsis: Lmeter($Line)
# author: Gerard Cats, 13 June 2000
   unless ( $VAR_T{$path} eq "T" ) { ErrMsg(3,"Line $.: a meter can only be defined for a task");return}
   my ( $meter, $start, $end, $threshold ) = split;
   my $err = 0;
   unless ( defined($end) ) { ErrMsg(3,"Line $.: incorrect meter line, must be 'meter name start end threshold'");return}
   $threshold = $end unless defined($threshold);
   foreach ( $start, $end, $threshold ) {
      unless ( /[+-]?\d+/ ) {
         ErrMsg(3,"Line $.: $_ is not an integer");
         $err ++;
      }
   }
   my $var = "$path:$meter";
   if ( defined($VAR_V{$var}) ) { ErrMsg(3,"Line $.: name $var already in use"); $err ++}
   return if $err;
   if ( $end < $start ) {ErrMsg(3,"Line $.: end ($end) is less than start ($start)");return}
   $VAR_V{$var} = $start;
   $VAR_T{$var} = 'I';
   $METERS{"$path"}{"$meter"} = [ $start, $end, $threshold ];
   Lvarcount( $path, ":$meter" );
}
# ------------------------------------------------------------------------------
sub Lrepeat{
# Lrepeat: treat a `repeat' line in the suite definition file
# synopsis: Lrepeat($Line)
# author: Gerard Cats, 5 June 2000
   my $Line=shift(@_);
   local ($type, $rvar, $rstart, $rend, $rint, $rtxt);
   $_=$Line;
   if ( $REPEAT{$path} ) {ErrMsg(3,"Line $.: more than 1 repeat for node $path");return}
   if ( /^(date|integer)\s+(\w+)\s+([-+]?\d+)\s+([-+]?\d+)(\s+[-+]?\d+)?/ ) {
# extract 4 or 5 words
      ($type,$rvar,$rstart,$rend,$rint)=split;
   } elsif ( /^(string|enumerated)\s+(\w+)\s+([\w\s]+)/ ) {
      ($type,$rvar,$rtxt)=($1,$2,$3);
      my @rlist = split(' ',$rtxt);
      $rstart = $rlist[0];
      $rend = scalar(@rlist);
      $rint = join(',',@rlist);
   } else {
      ErrMsg(3,"Line $.: repeat line not understood: repeat $_");
      return;
   }
# check if variable name is still free
   if ($VAR_T{"$path:$rvar"} ) {
      ErrMsg(3,"Line $.: variable $path:$rvar already in use");
      return;
   }
   $VAR_V{"$path:$rvar"} = $rstart;
   if ( $type eq "date" ) {
      $VAR_T{"$path:$rvar"}="D";
      if ("$rstart-$rend" !~ /^\d{8}-\d{8}$/)
        {ErrMsg(3,"Line $.: illegal start or end date: repeat $_"); return; }
   } elsif ( $type eq "integer" ) {
      $VAR_T{"$path:$rvar"}="I";
   } elsif ( $type eq "string" ) {
      $VAR_T{"$path:$rvar"}="C";  # S already in use
      $VAR_index{"$path:$rvar"}=0;  # first element
   } elsif ( $type eq "enumerated" ) {
      $VAR_T{"$path:$rvar"}="E";
      $VAR_index{"$path:$rvar"}=0;
   }
   if ( ! $rint ) { $rint = 1; }
# fill repeat array
   $REPEAT{$path}="$rvar $rstart $rend $rint";
   Lvarcount( $path, ":$rvar" );
}
# ------------------------------------------------------------------------------
sub Ltime{
# Ltime: treat a `time' line in the suite definition file
# synopsis: Ltime($Line)
# author: Gerard Cats, 25 September 2001
# The format is checked, then the times are stored in %TIME
   my $Line=shift(@_);

# callback to check time format hh:mm, and convert to seconds since midnight
   my $timecheck = sub {
                      my $t = shift (@_);
                      if ( $t =~ /(\d{1,2}):(\d{2})/ ) {
                         return undef if ( $1 > 23 || $2 >59 );
                         return $1 * 3600 +  $2 * 60;
                      } else {
                         return undef;
                      }
                   };
# extract the three times
   my ( $start, $end, $int ) = split (/\s+/, $Line );

# check format: hh:mm hh:mm hh:mm
   if ( defined($int) ) {
      foreach $var ( $start, $end, $int ) {
         $var = &$timecheck($var);
         unless ( defined($var) ) {
            ErrMsg(3,"time format (hh:mm) error at line number $.\n");
         }
      }
   } else {
      ErrMsg(3,"need 3 times hh:mm for start, end, interval, line number $.\n");
   }
# store the info in %TIME
   $TIME{$path} .= "$start $end $int; ";
}
# ------------------------------------------------------------------------------
sub Ltrigger{
# Ltrigger: treat a `trigger' line in the suite definition file
# synopsis: Ltrigger($Line)
# author: Gerard Cats, 5 June 2000
# for later reference, the line number is prepended
   my $Line=shift(@_);
   if ( $TRIGGER{$path} ) {ErrMsg(3,"Line $.: more than 1 trigger for node $path");return}
   $TRIGGER{$path}="$. $Line";
}
# ------------------------------------------------------------------------------
sub Lvarcount{
# Lvarcount: count variables, in order of appearance in suite definition file
# synopsis: Lvarcount($Var)
# author: Gerard Cats, 25 December 2001
   my $parent = shift;
   my $Var = $parent . shift;
   $VarNumber[ ++ $VarNumber ]  = $Var;
   $VarNumber{$Var}             = $VarNumber;
   $VarParent[ $VarNumber ]     = $VarNumber{$parent || '/'};
}
# ------------------------------------------------------------------------------
sub MSMS{
# MSMS: run MSMS
# synopsis: MSMS($DefinitionFile)
# author: Gerard Cats, 5 June 2000

   local ($ERRCOUNT)=0;         # error count
   local ($SCHEDULER)="";       # the scheduler script
   local (%DEF)=();             # suite definition lines for a node
   local (%VAR)=();             # list of IOI variables for the node
   local (%ECM)=();             # edit commands for a node, separated by \n
   local (%R_ECM)=();           # edit commands for the root node, set internally by mSMS
   local (%REPEAT)=();          # repeat command for a node
   local (%TIME)=();            # time line (format: series of "hh:mm hh:mm hh:mm; ")
   local (%DATE)=();            # date line (format: series of "yyyymmdd with ?? allowed; ")
   local (%DAY)=();             # day line (format: ???)
   local (%TRIGGER)=();         # trigger condition for a node
   local (%COMPLETE)=();        # complete condition for a node
   local (%SUBNODES)=();        # subnodes for a node
   local (%VAR_V);              # values of the variables found in the definition file
   local (%VAR_T);              # types of the variables found in the definition file
   local (%VAR_state);          # state of variables, 0 = not suspended, 1 = suspended
   local (%VAR_index);          # used only by repeat string|enumerated
   local (%SKIP);               # tasks to be skipped
   local (%KILL_CMD)=();        # kill command for the job, possibly given to smsinit()
   local (%VIEW_CMD)=();        # command to view log of active task, possibly given to smsinit()
   local (%WSIGNAL)=();         # work array for job signals received via HTTP
   local (%EOJ_CMD)=();         # end command for the job, possibly given to smsabort/smscomplete
   local (%WAIT_PID)=();        # pids of forked children (e.g., as result of eoj commands)
   local (%MaxFailed)=();       # Fault tolerance: max number of failed subnodes accepted
   local $wLocalPort=0;         # port to listen to for web connections
   local $wchild=0;             # is the web server a forked child?
##   local $wsfile;               # File that indicates a running server
   local $weblog;               # name of log file for web server
   local *WEBLOG;               # filehandle for web server log file
   local $wconntime=0;          # time of last web client connection
   local ($SuiteList);          # list of suites
#  local (@METERS)=();          # METERS{$path}{metername} = [ start, end, threshold ]
#  local (@EVENTS)=();
   local ($StC)=1;              # count number of status changes -set to start quickly
   local ($CKPlines) = 0;       # count number of lines on the checkpoint file
   local ($NDt)=0;              # nesting depth
   local $VarNumber=0;          # number of nodes encountered
   local $VarNumber[0]="/";     # name of node in suite definition file order
   local $VarNumber{"/"}=0;     # number of node in suite definition file
   local ($LNr)=0;              # line number of the scheduler script
   local $sweep=0;              # number of sweeps
   local $abmsg=0;              # has an abort message been written?
   local $SendCKPtim;           # last time 'Send CKP' was invoked
   local $TouchCKPtim;          # last time CKPFIL was touched
   local $mSMSmode=0;           # mode to run:
                                #       0       normal
                                #       1       single sweep
   local $Sleep=0;              # how much to sleep this sweep
   local $indent="";            # how much to indent in the scheduler script
   local $mail_sent=1;          # whether MAIL_ON_ABORT message is already sent

   local ($DEFFILE, $DBFILE, $CKPFILE);

   my $xexit = 0;               # if 1, the user indicated it is time to exit
   my $autox = 0;               # if 1, the system indicated it is time to exit

   Init(@_);

   if ( $DEBUG > 9 ) {
      print STDERR "Warning: at debug level $DEBUG jobs will be assumed complete, without actual submission\n";
   }
# first scan over the suite definition file
   ParseDef($DEFFILE);
   if ( "$ERRCOUNT" ) { die "FATAL ERROR, $ERRCOUNT compilation errors in suite definition file $DEFFILE; stopped"}

# generate the scheduler script: preamble, monitor, core, and postamble (not for a follow-run)
   if ( $folo == 0 ) {
      Gpreamble();
      Geventsmonitor();
      Gscheduler("sms","/");
      Gpostamble();
   }
# print the tree of triggers
    &PdependencyTree if $DEBUG > 2;

   if ($DEBUG > 3 ) { print DBFILE "# <<<<scheduler script as generated:>>>>\n\n$SCHEDULER\n";}

# abort in case of compilation errors
   if ( "$ERRCOUNT" ) { die "FATAL ERROR, $ERRCOUNT compilation errors in suite definition file $DEFFILE; stopped"}
# debug so far
   DBstatus("after processing the definition file:");

# flush checkpoint file for the obvious reason...
   CKPFILE->autoflush(1);
# flush other output files while running - to aid monitoring
   LOGFILE->autoflush(1);

# checkpoint file
   InitCKP() unless ( $folo == 1 );

# initialize graphical monitoring
   $xmon = Xinit() if $xmon;

# initialize remote connections
   #$webOK = Winit() if $webOK;
   if ( $webOK ) {
     $webOK = Winit() ;
     # Save environment in case of later restarts
     my $envfile = "_mSMS_env";
     open(ENV,">$envfile") or die "cannot open $envfile for writing";
     for (sort keys %ENV) {
      # Skip function call defined in the environment
      unless ( $ENV{$_} =~ /\(( ){0,}\)( ){0,}\{/ ) {
       print ENV "\$ENV{$_}='$ENV{$_}';\n";
      }
     }
     # Ensure $envfile returns a "true" value
     print ENV "1;\n";
   }

     close(ENV);

# a follow-run merely follows:
   ( &Follower, exit ) if ( $folo == 1 );

# run the scheduler
   $mail_sent = 0;
   if ( ! eval $SCHEDULER ) {
      if ($@ and not $wchild) {
	 seek STDERR,0,2;  # advance to end of log file
	 print STDERR "\nError in scheduler: $@\n" ;
      }
   }
   if ( $webOK ) {
      exit if ($wchild);  # forked child
      close(WEBLOG);
      &WsaveData();
##      unlink $wsfile if ( -f $wsfile );
   }

# report error status

   $exit=0;
   seek STDOUT,0,2;  # advance to end of log file
   if ( $VAR_V{"/"} == $STSGNF{"complete"} ) {
      print LOGFILE "COMPLETE\n";
      print "MSMS finished with status complete\n";
   } elsif ( $VAR_V{"/"} == $STSGNF{"aborted"} ) {
      print "MSMS finished with status aborted\n";
      $DEBUG=2; DBstatus("current status of the tasks and variables:");
      print LOGFILE "ABORTED\n";
      $exit=1;
   }
   unlink ".xmon.OK" if $xmonOK;

# rewrite the checkpoint file and return with latest exit code
   &RewriteCKP;
   return $exit;
}
# ------------------------------------------------------------------------------
sub NewNode{
# Newnode: add a new node
# synopsis: Newnode($NodeBasename,$Type);  # default type = S
# author: Gerard Cats, 6 June 2000
   my $Base=shift(@_);
   my $Type=shift(@_);
   local $p = $path;
   local($key, $val, $set);

# check it is a legal name
   if ( $Base !~ /^[\w]+$/ ) {
      ErrMsg(3,"line $.: `$Base' is not a legal node name");
      return undef;
   }
   foreach $set ("STSGNF", "EVSGNF", "COMPOP", "LOGICOP"){
      while (($key,$val) = each %$set) {
         if ($Base eq $key ) {
            ErrMsg(3,"line $.: `$Base' is a reserved word");
            return undef;
         }
      }
   }
# add path
   $path ="" if ( $path eq "/");
   Lvarcount( $path, "/$Base" );
   $path .= "/$Base";
# check if not used yet
   if ($VAR_T{$path} ) {
      ErrMsg(3,"variable $path already in use");
      return;
   }
# add
   $VAR_V{$path}   = $STSGNF{"queued"};
   $VAR_state{$path} = 0;       # nothing peculiar yet
   $VAR_T{$path}   = $Type;     # type
   $DEF{$path}     = "";        # no suite definition lines for this node yet
   $SUBNODES{$p}  .= " $path";  # add to subnodes
   if ( $path ne "/" ) {
      $ECM{$path}  = "";        # default is no edit commands, unless root
   }
   $SUBNODES{$path}= "";        # default is no subnodes

# for tasks only:
   if ( $Type eq T ) {
      $ECM{$path}     .= "SMSNAME $path\n";
      $SMSTRYNO{$path} = 0;
      $smscmd{$path} = "";
   } else {
      $MaxFailed{$path} = 0;
   }

# for support and help
   $_mSMS_supportkw{$path}        = $Base;                      # default is basename
   $_mSMS_DocURL{$path}           = $_mSMS_DocURL{$p};          # inherit
   $_mSMS_supportfile{$path}      = $_mSMS_supportfile{$p};     # inherit
   $_mSMS_localsupportfile{$path} = $_mSMS_localsupportfile{$p};# inherit
}
# ------------------------------------------------------------------------------
sub ParseDef{
# ParseDef: parse definition file, first stage
# synopsis: ParseDef($DefFile)
# ParseDef collects all lines for node $Node into $DEF{$Node}
# author: Gerard Cats, 3 June 2000

   my $File=shift(@_);
   local($path)="/";      # path name for the node
   local($taskopen) = 0; # is a task open?
   local($suiteopen) = 0;# is a suite open?
   local ($key, $val, $cond);
   local ($contline) = "";
# open definition file
   open(DEFFILE,"<$File") || die "FATAL ERROR, couldn't open $File: $!; stopped";

   $DEF{$path}="";       # commands for the node
   $VAR{$path}="";       # list of IOI variables for the node
   while(<DEFFILE>){

# lines to renumber lines
      if ( /^#line\s+(\d+)\s+/ )        { $. = $1; next }
      if ( /^#lines\s+(\d+) - (\d+):/ ) { $. = $2; next }

      chop;

# treat continuation lines
      if ( /\\$/ ) { chop; $contline = "$contline$_"; next; }
      $_=$contline . $_;
      $contline="";

# remove comments and empty lines
      s/\s*(#.*)*$//;    # remove comments and trailing white space
      if (/^[\s]*$/)           { next;}

# node-defining lines
      if (/^\s*suite *([^\s]*)/){ $DEF{"/"} .= "suite /$1\n";
                                  NewNode($1,"S");
                                  $SuiteList .= " $1";
                                  $suiteopen = 1;
                                next;}
      if (/^\s*family *([^\s]*)/){
                                   if ($taskopen) {
                                    $taskopen = 0;
                                    $path=dirname($path);
                                   }
                                   $DEF{$path} .= "family $path/$1\n";
                                   NewNode($1,"S");
                                next;}
      if (/^\s*task *([^\s]*)/) { if ($taskopen) { $path=dirname($path);}
                                  $DEF{$path} .= "task $path/$1\n";
                                  NewNode($1,"T");
                                  $taskopen = 1;
                                  Ledit("TASK $1");  # convert %TASK%
                                next;}
      if (/^\s*endtask/)        { if ($taskopen) {
                                    $taskopen = 0;
                                    $path=dirname($path);
                                  } else {
                                    ErrMsg(3,"line $.: endtask without task");
                                  }
                                next; }
      if (/^\s*endfamily/)      { if ($taskopen) {
                                    $taskopen = 0;
                                    $path=dirname($path);
                                  }
                                  $path=dirname($path);
                                  if ( $path =~ /^\/*$/) {
                                    ErrMsg(3,"line $.: $path: endfamily without family");
                                  }
                                next;}
      if (/^\s*endsuite/)       { if ($suiteopen) {
                                    $suiteopen = 0;
                                    $path="/";
                                  } else {
                                    ErrMsg(3,"line $.: endsuite without suite");
                                next; }
                                }
      if (s/^\s*trigger\s+//)   { Ltrigger($_); next;}
      if (s/^\s*complete\s+//)  { Lcomplete($_); next;}
      if (s/^\s*repeat\s+//)    { Lrepeat($_); next;}
      if (s/^\s*date\s+//)      { Ldate($_); next;}
      if (s/^\s*day\s+//)       { Lday($_); next;}
      if (s/^\s*defstatus\s+//) { Ldefstatus($_); next;}
      if (s/^\s*time\s+//)      { Ltime($_); next;}
      if (s/^\s*edit\s+//)      { Ledit($_); next;}
      if (s/^\s*meter\s+//)     { Lmeter($_); next;}
# add other commands to their node
      $DEF{$path} .="$_\n";
   }
   close(DEFFILE);
   if ($DEBUG) { print LOGFILE "\nNodes and commands for the nodes:\n";
                 print LOGFILE   "---------------------------------\n";
                 while (($node, $comm)=each %DEF){
                    print LOGFILE "$node:\n$comm"; }
               }

   if (!$DEF{"/"}) { ErrMsg(3,"No suite found") || die "stopped";}

# a preliminary eval on the conditions, to check their syntax

  foreach $type ("TRIGGER", "COMPLETE"){
     while (($key,$val) = each %$type) {
        $cond = Pcondition($val, $key, 'testing' );
        ErrMsg(3,"Error in condition on line $val:\n\t$@") if ( ! eval "$cond"  && "$@" );
     }
  }
}
# ------------------------------------------------------------------------------
sub Pcondition{
# Pcondition: parse a condition line - with a line number prepended
# synopsis: ExpandedCondition=Pcondition($ConditionLine, $Path, $type )
# author: Gerard Cats, 6 June 2000
   my $Line=shift(@_);
   my $Path=shift(@_);
   my $type=shift(@_);
   local $path = $Path;
   local ($line, $condition) = split(/\s+/,$Line,2);
   $condition=Gcondition($condition, $type);
   if ($condition) {
      return $condition;
   } else {
      print STDERR "error at line number $line\n";
      return undef;
   }
}
# ------------------------------------------------------------------------------
sub PdependencyTree{
# PdependencyTree: Print the tree of dependencies between all variables
# synopsis: PdependencyTree()
# author: Gerard Cats, 27 December 2001
# Method: complete MyTRIGGER by adding parent nodes, into 'parents'
#         and invert the parents relations into 'children'

   @parents = ();               # the list of parents
   @children = ();              # the list of children
# the list of dependencies is that of the triggers, plus the direct parents
   foreach ( my $i = 1; $i <= $VarNumber; $i ++  ) {
      $parents[$i] = [ @{$MyTRIGGER[$i]}, $VarParent[$i] ];
   }
# invert the relations
   foreach ( my $i = 0; $i <= $VarNumber; $i ++  ) {
      foreach ( @{$parents[$i]} ) { push @{$children[$_]},  $i }
# treat 'complete' lines as if triggers - but note: commented out
#     foreach my $a ( @{$MyCOMPLETE[$i]} ) {
#        push @{$children[$a]},  $i unless grep m(^$i$), @{$children[$a]};
#     }
   }
   foreach ( my $i = 0; $i <= $VarNumber; $i ++  ) {
      my $var = $VarNumber[$i];
      print DBFILE "# $VarNumber[$i] (node nr $i) is triggered by:\n";
      print DBFILE "#\t$VarParent[$i]\t(its parent)\n";
      foreach ( @{$MyTRIGGER[$i]} ) {
         print DBFILE "#\t", $_, "\t",  $VarNumber[$_], "\n";
      }
      print DBFILE "# and it triggers:\n" if @{$children[$i]};
      foreach ( @{$children[$i]} ) {
         print DBFILE "#\t", $_, "\t",  $VarNumber[$_], "\n";
      }
   }
}
# ------------------------------------------------------------------------------
sub PrepDef{
# PrepDef: create .def file from template .tdf
# by inserting environment variables and evaluating function calls
# synopsis: PrepDef($DefinitionFile)
# author: Gerard Cats, 14 June 2000
# replace ! by #, if the first non-white character on a line
#               (this for future pre-processing by cpp)
# interpret conditional blocks (ifeq, ifgt, iflike etc.)
# interpret loops with arbitrary nesting
# replace $ENV{V} by the value of the environment variable V
# replace function calls &f() by the function result
# evaluate [ ] tests in completes

# 0.1 Identify yourself
#     -----------------
   my $I_am = "__pSMS__";
   $ENV{$I_am} = $ENV{$I_am} || 1;

   my $suite = shift (@_);
   local ($inp, $out, $line);
   local $pre = 0;
   local $ns = 0;                 # nesting depth of suite
   local $nf = 0;                 # nesting depth of families
   local $nt = 0;                 # nesting depth of task
   local $indent = "";            # initial indent in the html file
   local $iflevel = 0;            # conditional block level indicator
   local @activeblock = ();       # activity indicator for conditional blocks
   local $activeblock;            # shorthand indicator for active conditional block
   local $LNr = 0;                # input line counter
   local $LNc = 1;                # line counter for start of comment paragraphs
   local $LNu = 0;                # if non-zero line number update is to be done before next line scan
   local $loop = 0;               # if n, now reading interior of loop n
   local $inloop = 0;             # if n, now processing lines within loop n
   local $activeloop;             # indicator for active loop block
   local $count = 0;              # counter for nested loops (working variable)
   local @count = ();             # counter for nested loops at the same nesting level
   local @LoopBody = ();          # buffers for loop interiors
   local @LineBuf = ();           # temporary line buffers for loop interiors
   local (@istart,@istop,@istep); # loop properties
   local (@index,@frmt,@llnr);    # loop properties
   local (@ii,@ff);               # loop index properties
   local $pbuf = "";              # a print out buffer
   local $contline = '';          # continuation line buffer for if/elsif-statements
   local %MY = ();                # for local "my" variables

# find template in path
   $inp = findpath($ENV{PATH}, "$suite.tdf", 'rx' ) ||
          die "FATAL ERROR, couldn't locate file $suite.tdf in $ENV{PATH}; stopped";
   &ResolveInc($suite) ;
   $inp = findpath($ENV{PATH}, "$inp", 'r' ) ||
          die "FATAL ERROR, couldn't locate file $inp in $ENV{PATH}; stopped";
   open(IN,"<$inp") || die "FATAL ERROR, couldn't open input file $inp: $!; stopped";
   $out = "$suite.def";
   open(OUT,">$out") || die "FATAL ERROR, couldn't open output file $out: $!; stopped";
   $out = "$suite.html";
   open(HTML,">$out") || die "FATAL ERROR, couldn't open output file $out: $!; stopped";



# parse the template file line by line
   LINE: while ( $_ = shift(@{$LineBuf[$inloop]}) || <IN> ) {
      $LNr = $LNu if $LNu;
      $LNr++;
      $LNu = 0;

# treat continuation lines, but only in if/elsif
      if ( $pre and /\\$/ ) {
	 if ( /^\s*(if|elsif)/ or $contline ) {
	    chomp; chop;  # remove terminating \
	    s/^\s{2,}/ /;  # squash multiple leading spaces
	    $contline .= $_;
	    next LINE;
	 }
      }
      if ($contline) {
	 s/^\s{2,}/ /;  # squash multiple leading spaces
	 $_ = $contline . $_;
	 $contline = '';
      }

# flush print buffer from former scan
      if ($pbuf) {
        if ( $ENV{SCHEDULER} eq 'ECFLOW' ) {
          $pbuf =~ s/SMSTRIES/ECF_TRIES/g  ;
          $pbuf =~ s/complete( {1,})1/defstatus complete/g  ;
        } 
        print OUT $pbuf;
        $pbuf = "";
      }

# process html (in $line) between <PRE> and </PRE>
      if ( /^<\/PRE>$/ ) {
         $pre=0;
         $LNc = $LNr;
       }

# the html file is a copy, but with some html added
      $line = $_;
      if ( $pre ) {
         $line =~ s(<)(&lt;)g;
         $line =~ s(>)(&gt;)g;
      }
      $line =~ s(<PRE>)(<BLOCKQUOTE><FONT COLOR="#CC0000"><PRE>)ig;
      $line =~ s(</PRE>)(</PRE></FONT></BLOCKQUOTE>)ig;

# the following block causes the indent marks
      if ( $pre ) {
         if ( /^\s*endsuite/ )  { $ns=0; $nf=0; $nt=0; }
         if ( /^\s*endfamily/ ) { $nf--; $nt=0; }
         if ( /^\s*endtask/ )   { $nt=0; }
         if ( /^\s*task/ )      { $nt=0; }
         if ( /^\s*family/ )    { $nt=0; }
         if ( /^\s*suite/ )     { $nf=0; $nt=0; }
         $indent = '<FONT COLOR="#00E0FF">' . '|  ' x ($ns+$nf+$nt) . '</FONT>' . $indent;
         $indent = "" if ( /^\s*if(eq|ne|lt|gt|le|ge|like|notlike|\b)/ ||
                           /^\s*elsif(eq|ne|lt|gt|le|ge|like|notlike|\b)/ ||
                           /^\s*else/ ||
                           /^\s*endif/ ||
                           /^\s*[!#]/ || ! $ns );
         $indent = "" if ( /^\s*loop/ || /^\s*endloop/ );
         $line =~ s(^\s*\([^\s]\))($indent$1) if ($ns);
         if ( /^\s*task/ )   { $nt=1; }
         if ( /^\s*family/ ) { $nf++; $nt=0; }
         if ( /^\s*suite/ )  { $ns=1; $nf=0; $nt=0; }
         if ( /\\$/ )        { $indent = "    "; }     else { $indent = ""; }
      }

# print to HTML
      print HTML $line unless ($inloop);

# print a line number line to OUT if not between <PRE>'s
      if ( /^<PRE>$/ ) {
         $pre=1;
         print OUT "#line $LNc - $LNr: comment\n" unless ( $loop || $DEBUG == 0 ) ;
         push @{$LoopBody[$loop][$count]}, $_ if $loop; # add to loop body for correct line count
         next LINE;
      }
      if ( ! $pre ) {
         push @{$LoopBody[$loop][$count]}, $_ if $loop; # add to loop body for correct line count
         next LINE;
      }

      $activeblock = ( $iflevel == 0 ||
                       ($iflevel && ( ( $activeblock[$iflevel] > 0 && ! /^\s*elsif/ ) ||
                       ( $activeblock[$iflevel] == 0 && /^\s*elsif/ ) ) )
                     );

# replace ! by #
      s/^(\s*)\!/$1#/;

# replace environment variables unless in comment, read-loop mode (except loop head), or inactive conditional block
# also drop it in pure if-statements and [] tests as these will be eval'ed by perl anyway
      my $do_replace = ( ( ! /^\s*#/ && ! $loop ) || /^\s*loop/ ) && $activeblock
			   && ! /^\s*(els)?if\b/ && ! /^\s*complete\s*\[/ ;
      if ( $do_replace ) {
         while (s/\$ENV\{(\w+)\}/$ENV{$1}/) {
            die "FATAL ERROR, $inp line $LNr: $1 not in the environment; stopped" unless exists $ENV{$1};
         }
      }

# loop processing
# there are two layers of operation:
#  1. reading the loop content ($loop >0)
#  2. processing the loops ($inloop >0)
      if ( /^\s*loop\s*\((\w+),([^,]+),([^,]+)(.*)\)/ ) {
         $loop++;
         $count[$loop] = 0 unless (defined $count[$loop]);
         $count[$loop]++;
         $count = $count[$loop];
         $index[$loop][$count] = $1;
         $istart[$loop][$count] = $2;
         $istop[$loop][$count] = $3;
         $istep[$loop][$count] = 1;
         my $tmp = $4;
         if ( $tmp =~ /^,.+$/ ) { $istep[$loop][$count] = substr($tmp,1); }
         if ( $loop > 1 ) { # nested loops
            # register nested loop in the parent loop body
            push @{$LoopBody[$loop-1][$count[$loop-1]]}, "nestloop $count $istart[$loop][$count] $istop[$loop][$count] $istep[$loop][$count]\n";
         }
         my $chars = length($istart[$loop][$count]);
         if ( $chars == length($istop[$loop][$count]) ) {
            $frmt[$loop][$count] = "%0${chars}d";
         } else {
            $frmt[$loop][$count] = '';
         }
         $llnr[$loop][$count] = $LNr - 1; # the -1 is to account for the following info line
         push @{$LoopBody[$loop][$count]}, "#line $LNr loop ${loop}.${count} -- $index[$loop][$count] = \@$index[$loop][$count]\@\n" if $DEBUG > 0;
         next LINE;
      }
      if ( /^nestloop (\d+) (\S+) (\S+) (\S+)$/ ) {
         die "FATAL ERROR, nestloop detected without being in loop processing mode; stopped at $inp line $LNr\n" unless $inloop;
         $LNr--;               # adapt line counter
         $inloop++;            # dive into nested loop
         $count[$inloop] = $1; # identifiy the nested loop
         $count = $count[$inloop];
         # reestablish nested loop command line
         $istart[$inloop][$count] = eval $2; die "Bad nested loop start: $@\n" if($@);
         $istop[$inloop][$count] = eval $3; die "Bad nested loop stop: $@\n" if($@);
         $istep[$inloop][$count] = eval $4; die "Bad nested loop step: $@\n" if($@);
         # variable substitution in nested loop command
         for my $loop (1 .. $inloop - 1) {
            $istart[$inloop][$count] =~ s/\@$index[$loop][$count[$loop]]\@/$ff[$loop][0]/g;
            $istop[$inloop][$count] =~ s/\@$index[$loop][$count[$loop]]\@/$ff[$loop][0]/g;
            $istep[$inloop][$count] =~ s/\@$index[$loop][$count[$loop]]\@/$ff[$loop][0]/g;
            # substitute any pointer to a former index
            /()/; # empty $1
            $istart[$inloop][$count] =~ s/\@$index[$loop][$count[$loop]]-(\d+)\@/$ff[$loop][$1]/g;
            if ( $activeblock && $1 && $ii[$loop] - $1 < 0 ) {
               die "FATAL ERROR, loop index in line $LNr (\@$index[$loop][$count[$loop]]-$1\@) points outside the loop range\n";
            }
            /()/; # empty $1
            $istop[$inloop][$count] =~ s/\@$index[$loop][$count[$loop]]-(\d+)\@/$ff[$loop][$1]/g;
            if ( $activeblock && $1 && $ii[$loop] - $1 < 0 ) {
               die "FATAL ERROR, loop index in line $LNr (\@$index[$loop][$count[$loop]]-$1\@) points outside the loop range\n";
            }
            /()/; # empty $1
            $istep[$inloop][$count] =~ s/\@$index[$loop][$count[$loop]]-(\d+)\@/$ff[$loop][$1]/g;
            if ( $activeblock && $1 && $ii[$loop] - $1 < 0 ) {
               die "FATAL ERROR, loop index in line $LNr (\@$index[$loop][$count[$loop]]-$1\@) points outside the loop range\n";
            }
         }
         # set the nested loop index
         $ii[$inloop] = $istart[$inloop][$count];
         if ($ii[$inloop] <= $istop[$inloop][$count]) {
            @{$ff[$inloop]} = ();
            $ff[$inloop][0] = ( $frmt[$inloop][$count] ? sprintf($frmt[$inloop][$count], $ii[$inloop]) : $ii[$inloop] );
         }
         @{$LineBuf[$inloop]} = @{$LoopBody[$inloop][$count]};
         $LNr = $llnr[$inloop][$count];
         next LINE;
      }
      if ( /^\s*endloop/ ) {
         die "FATAL ERROR, endloop without matching loop, $inp line $LNr; stopped\n" unless $loop;
         $ii[$loop] = $istart[$loop][$count];
         if ($ii[$loop] <= $istop[$loop][$count]) {
            @{$ff[$loop]} = ();
            $ff[$loop][0] = ( $frmt[$loop][$count] ? sprintf($frmt[$loop][$count], $ii[$loop]) : $ii[$loop] );
            if ($loop == 1 ) { # end of outermost loop encountered, start processing loop bodies
               $inloop = 1;
               @{$LineBuf[$loop]} = @{$LoopBody[$loop][$count]};
            }
         }
         $LNr = $llnr[$loop][$count] if ($loop == 1);
         $loop--;
         $count = $count[$loop] if ($loop);
         next LINE;
      }
      if ( $loop ) {
         # read in line of the current loop body
         push @{$LoopBody[$loop][$count]}, $_;
         next LINE;
      }
      if ( $inloop ) {
         # do variable substitution down to current nesting level
         for my $loop (1 .. $inloop) {
            s/\@$index[$loop][$count[$loop]]\@/$ff[$loop][0]/g;
            # substitute any pointer to a former index of the loop
	    while ( /\@$index[$loop][$count[$loop]]-(\d+)\@/ ) {
	       my $i = $1;
	       $_ = $` . $ff[$loop][$i] . $';   #'
	       if ( $activeblock && $i && $ii[$loop] - $i < 0 ) {
		  die "FATAL ERROR, loop index in line $LNr (\@$index[$loop][$count[$loop]]-$1\@) points outside the loop range\n";
	       } 
	    }
         }
         # check whether current loop body is processed
         while ($inloop > 0 and $#{$LineBuf[$inloop]} < 0) {
            # increment the loop index, and repeat the loop body, if appropriate
            $activeloop = ( $istart[$inloop][$count] =~ /^\-?\d+$/ &&
                            $istop[$inloop][$count] =~ /^\-?\d+$/ &&
                            $istep[$inloop][$count] =~ /^\-?\d+$/
                          );
            $ii[$inloop] += $istep[$inloop][$count] if $activeloop;
            if ($activeloop && $ii[$inloop] <= $istop[$inloop][$count]) {
               # add the incremented index to the list of formated indices, so former indices are still availabe for substitution
               unshift @{$ff[$inloop]}, ( $frmt[$inloop][$count] ? sprintf($frmt[$inloop][$count], $ii[$inloop]) : $ii[$inloop] );
               @{$LineBuf[$inloop]} = @{$LoopBody[$inloop][$count]};
               $LNu = $llnr[$inloop][$count];
            } else {
               $pbuf .= sprintf "#line %d end loop $inloop.$count\n", $LNr + 1 if $DEBUG > 0 ;
               $inloop--;
               # clean the loop buffers, if all loops are processed
               if ($inloop == 0) {
                  @LoopBody = ();
                  @count = ();
                  $count = $count[1];
                  $LNu = $LNr + 1;
               } else {
                  $count = $count[$inloop];
                  if ($#{$LineBuf[$inloop]} < 0) {
                     $LNu = $llnr[$inloop][$count];
                     $LNr++;
                  } else {
                     $LNu = $LNr + 1;
                  }
               }
            }
         }
         if ( ! $activeblock && /^\#line (\d+) loop/ && $DEBUG > 0) {
            # print indication for inactive loops for the sake of completeness
            s/\#line (\d+) loop/\#line $1 inactive loop/;
            $pbuf = $_;
            next LINE;
         }
      }

# evaluate function calls under same conditions as for environment variables, but after @X@ replacement
      if ( $do_replace ) {
         while ( /\&[\w_]+\([^\)]+\)/ ) {
            my $result = eval $&;
	    die "FATAL ERROR, $inp line $LNr: $@\n" if ($@);
	    $_ = $` . $result . $';   #'
         }
         while (s/\$MY\{(\w+)\}/$MY{$1}/) {
            die "FATAL ERROR, $inp line $LNr: $1 not a my variable; stopped" unless exists $MY{$1};
         }
      }

# check for local "my" variables
      if ( /^\s*my\s+(\w+)\s*=\s*(.+)$/ ) {
	 $MY{$1} = $2;
	 next LINE;
      }

# treat conditional blocks (if constructs)
# format: ifeq (string1,string2)  spaces between ( and ) are significant!
#
# $iflevel indicates the nesting level of the currently read line
# $activeblock[] indicates for each nesting level the status of 
# the conditional block processing:
#
#   0: a block with condition fulfilled has not been found yet
#   1: an if|elsif-block with condition fulfilled is currently read
#   2: an else block with condition fulfilled is currently read
#  -1: processing of the active block has finished, following blocks are to be ignored
#  -2: processing of the active block has finished, following blocks are to be ignored,
#      and no further "else" or "elsif" is allowed

# treat inactive if-blocks
      if ( $iflevel && $activeblock[$iflevel] < 1 ) {
         if ( /^\s*endif/ ) {
            print OUT "#line $LNr endif ($iflevel)\n" if $DEBUG > 0 ;
            $iflevel--;
            next LINE;
         }
         if ( /^\s*if(eq|ne|lt|gt|le|ge|like|notlike)\s*\(([^,]*),([^)]*)/ ) {
            $iflevel++;
            print OUT "#line $LNr inactive if $2 $1 $3 ($iflevel)\n" if $DEBUG > 0 ;
            $activeblock[$iflevel] = -1;
            next LINE;
         }
         if ( /^\s*if\s*\((.+)\)/ ) {
            $iflevel++;
            print OUT "#line $LNr inactive if '$1' ($iflevel)\n" if $DEBUG > 0 ;
            $activeblock[$iflevel] = -1;
            next LINE;
         }
         if ( /^\s*elsif(eq|ne|lt|gt|le|ge)\s*\(([^,]*),([^)]*)/ ) {
            die "FATAL ERROR, found extra elsif after an else construct, line $LNr, stopped\n" if ($activeblock[$iflevel] == -2);
            if ($activeblock[$iflevel] == 0) {
               print OUT "#line $LNr elsif $2 $1 $3 ($iflevel)\n" if $DEBUG > 0 ;
               $activeblock[$iflevel] = 1 if (eval "\"$2\" $1 \"$3\"" ? 1 : 0);
            } else {
               print OUT "#line $LNr inactive elsif $2 $1 $3 ($iflevel)\n" if $DEBUG > 0 ;
            }
            next LINE;
         }
         if ( /^\s*elsif\s*\((.+)\)/ ) {
            die "FATAL ERROR, found extra elsif after an else construct, line $LNr, stopped\n" if ($activeblock[$iflevel] == -2);
            if ($activeblock[$iflevel] == 0) {
               print OUT "#line $LNr elsif '$1' ($iflevel)\n" if $DEBUG > 0 ;
	       my $test = $1;
	       my $ret = eval $test;
               die "line $LNr elsif: '$test': $@\n" if($@);
               $activeblock[$iflevel] = 1 if ($ret);
            } else {
               print OUT "#line $LNr inactive elsif '$1' ($iflevel)\n" if $DEBUG > 0 ;
            }
            next LINE;
         }
         if ( /^\s*elsif(like|notlike)\s*\(([^,]*),([^)]*)/ ) {
            die "FATAL ERROR, found extra elsif$1 after an else construct, line $LNr, stopped\n" if ($activeblock[$iflevel] == -2);
            if ($activeblock[$iflevel] == 0) {
               print OUT "#line $LNr elsif $2 $1 $3 ($iflevel)\n" if $DEBUG > 0 ;
               $activeblock[$iflevel] = 1 if ($1 eq "like" && $2 =~ /$3/);
               $activeblock[$iflevel] = 1 if ($1 eq "notlike" && $2 !~ /$3/);
            } else {
               print OUT "#line $LNr inactive elsif $2 $1 $3 ($iflevel)\n" if $DEBUG > 0 ;
            }
            next LINE;
         }
         if ( /^\s*else/ ) { # if the else block is the "true branch"
            die "FATAL ERROR, found extra else after an else construct, line $LNr, stopped\n" if ($activeblock[$iflevel] == -2);
            if ($activeblock[$iflevel] == 0) {
               print OUT "#line $LNr else ($iflevel)\n" if $DEBUG > 0 ;
               $activeblock[$iflevel] = 2;
            } else {
               print OUT "#line $LNr inactive else ($iflevel)\n" if $DEBUG > 0 ;
            }
            next LINE;
         }
         next LINE;
      }

# test if condition and active block treatment
      if ( /^\s*if(eq|ne|lt|gt|le|ge)\s*\(([^,]*),([^)]*)/ ) {
         $iflevel++;
         print OUT "#line $LNr if $2 $1 $3 ($iflevel)\n"  if $DEBUG > 0 ;
         if ( eval "\"$2\" $1 \"$3\"" ? 1 : 0 ) {
           $activeblock[$iflevel] = 1;
         } else {
           $activeblock[$iflevel] = 0;
         }
         next LINE;
      }
      if ( /^\s*if\s*\((.+)\)/ ) {
         $iflevel++;
         print OUT "#line $LNr if '$1' ($iflevel)\n" if $DEBUG > 0 ;
	 my $test = $1;
	 my $ret = eval $test ? 1 : 0;
	 die "line $LNr if: '$test': $@\n" if($@);
	 $activeblock[$iflevel] = $ret;
         next LINE;
      }
      if ( /^\s*if(like|notlike)\s*\(([^,]*),([^)]*)/ ) {
         $iflevel++;
         print OUT "#line $LNr if $3 $1 $2 ($iflevel)\n" if $DEBUG > 0 ;
         if ( $1 eq "like" ) {
            if ( $2 =~ /$3/ ) {
               $activeblock[$iflevel] = 1;
            } else {
               $activeblock[$iflevel] = 0;
            }
         } else {
            if ( $2 =~ /$3/ ) {
               $activeblock[$iflevel] = 0;
            } else {
               $activeblock[$iflevel] = 1;
            }
         }
         next LINE;
      }
      if ( /^\s*endif/ ) {
         print OUT "#line $LNr endif ($iflevel)\n" if $DEBUG > 0 ;
         $activeblock[$iflevel] = 0;
         $iflevel--;
         next LINE;
      }

# test alternatives to if-test; can only come here if
# the previous branch was the true branch; so skip the rest
      if ( /^\s*elsif(eq|ne|lt|gt|le|ge)\s*\(([^,]*),([^)]*)\)/ ||
           /^\s*elsif(like|notlike)\s*\(([^,]*),([^)]*)\)/ ||
           /^\s*elsif\s*\((.+)\)/ ) {
         die "FATAL ERROR, cannot associate elsif to any if-construct, line $LNr, stopped\n" if ($iflevel == 0 || $activeblock[$iflevel] == 2);
         print OUT "#line $LNr inactive elsif $2 $1 $3 ($iflevel)\n" if $DEBUG > 0 ;
         $activeblock[$iflevel] = -1;
         next LINE;
      }
      if ( /^\s*else/ ) {
         die "FATAL ERROR, cannot associate else to any if-construct, line $LNr, stopped\n" if ($iflevel == 0 || $activeblock[$iflevel] == 2);
         print OUT "#line $LNr inactive else ($iflevel)\n" if $DEBUG > 0 ;
         $activeblock[$iflevel] = -2;
         next LINE;
      }
# end of if processing

# evaluate [ test ] in complete
      if ( $activeblock && ! $loop && /^(\s*complete)\s*\[(.+)\]\s*$/ ) {
         my $comp = $1;
	 my $test = $2;
         my $ret = eval $test ? 1 : 0;
	 die "FATAL ERROR, line $LNr, [ $test ]: $@" if($@);
	 print OUT "#line $LNr [ $test ] -> '$ret'\n" if $DEBUG > 0 ;
         next LINE unless $ret;   # no need to include 'complete 0'
	 $_ = "$comp 1\n";
      }

      if ( $ENV{SCHEDULER} eq 'ECFLOW' ) {
        s/SMSTRIES/ECF_TRIES/g  ;
        s/complete( {1,})1/defstatus complete/g;
        if ( $ENV{PLAYFILE} eq 'climsim' ) {
        s/repeat date YMD.*/repeat enumerated YMD $ENV{climsim_ym}/g;  # Converts "repeat date" only for climsim playfile
        }
      }
      print OUT;

   }

   die "FATAL ERROR, missing endloop in template file; encountered EOF while scanning for loop body\n" if ($loop);
   die "FATAL ERROR, missing endif in template file; encountered EOF while parsing conditional body\n" if ($iflevel);

   close(IN);
   close(OUT);
   close(HTML);
}
# ------------------------------------------------------------------------------
sub RewriteCKP{
# RewriteCKP: to reduce the file size, by defining a new state ab initio
# synopsis: &RewriteCKP
# author: Gerard Cats, 5 December 2000
   my($Path)=@_;
   local ($path,$val);

# not for a `follow-run'
   return if ( $folo == 1);

# open the file
   open(CKPFIL2, ">$CKPFIL2")  || die "FATAL ERROR, couldn't open $CKPFIL2: $!, stopped";

# note that there is no %rep% or so, to avoid consistency checks: it is assumed
# that the statusses are consistent
# the only thing to take care of is that suspended nodes are reported as such AFTER
# the `real' status has been reported
   while (($path,$val) = each %VAR_V) {
         print CKPFIL2 "$path $val\n";
         print CKPFIL2 "$path " . $STSGNF{"suspended"} . "\n" if (
            ( $VAR_T{$path} eq S || $VAR_T{$path} eq T ) &&
            $VAR_state{$path} == 1 );
   }
# report previous date
   print CKPFIL2 "eval \$prevdate = $prevdate\n";
   print CKPFIL2 "eval \$prevday  = $prevday\n";

# rename the backup to the primary checkpoint file
   close(CKPFIL2);
   close(CKPFILE);
   rename($CKPFIL2, $CKPFILE);

# send the new file if this is a leading run
   if ( $lead == 1 ) {
      system ($SendCKP);
      if ($DEBUG > 4 ) { print DBFILE "$curlog: Invoked 'Send CKP $CKPFILE'\n"; }
      $SendCKPtim = time;
   }

# open the primary file again
   open(CKPFILE,">>$CKPFILE") || die "FATAL ERROR, cannot append to checkpoint file $CKPFILE: $!, stopped";
   $CKPlines = 0;
}
# ------------------------------------------------------------------------------
sub SCDP{
# SCDP: process a CDP command
# synopsis: SCDP( $cdp_command )
# author: Gerard Cats, 26 March 2002
   $_ = shift;

# login
# -----
   if ( s/^\s*login\s*// ) {
   # ignored

# makebin
# -------
   } elsif ( s/^\s*makebin\s*// ) {
      if ( $_ ) {
         local *FH;
         if ( open ( FH, ">$_" ) ) {
            print FH $SCHEDULER;
            close FH;
         } else {
            print STDERR "makebin: could not open binfile $_\n";
         }
      } else {
         print STDERR "syntax: makebin binfile\n";
      }

# force
# -----
   } elsif ( s/^\s*force\s*// ) {
      my ( $status, $node ) = /(.*)\s+(.*)\s*/;
      if ( defined( $STSGNF{ $status } ) && $VAR_T{$node} eq 'T' ) {
         print DBFILE "SCDP: forced status change to $status for node $node" if ( $DEBUG > 0 );
         SnodeStC( $node, $status );
         SparentsStC( $node, 'unknown' );
      } else {
         print STDERR "SCDP: syntax ERROR in CDP command\n";
      }

# unrecognised command
# --------------------
   } else {
      print STDERR "unknown CDP command: $_\n";
   }
}
# ------------------------------------------------------------------------------
sub SCDPfile{
# SCDPfile: read CDP commands from a CDP input file
# synopsis: SCDPfile($CDPfile)
# author: Gerard Cats, 26 March 2002
# modified: Ole Vignes, 26 May 2014 for http signal transfer
   my($file,$method) = @_;

   if ( $method eq 'http' ) {
      my $cmd = $WSIGNAL{$file};
      SCDP( $cmd ) if $cmd;
      delete $WSIGNAL{$file};
      if ( $DEBUG > 5 ) { print DBFILE "deleting WSIGNAL $file\n"; }
   } else {
      open (CDPFIL, "<$file") || return;
      while ( <CDPFIL> ) {
	 last unless chomp;        # half-hearted attempt to handle race conditions
	 SCDP( $_ );
      }
      close CDPFIL;
      unlink $file;
   }
}
# ------------------------------------------------------------------------------
sub SCDPcmd{
# SCDPcmd: check for CDP commands given by CDP input file
# synopsis: SCDPcmd
# author: Kai Sattler, 21 Jan 2008
   while (glob("*.cdp")) {
     print STDERR "SCDPcmd: to execute cdp command file $_\n";
     SCDPfile($_);
   }
# cdp files to process at next sweep
   while (glob("*.cdp.wait")) {
     my $old = $_;
     s/\.wait$//;
     rename $old, $_ or print STDERR "SCDPcmd: ERROR, could not rename $old";
   }
}
# ------------------------------------------------------------------------------
sub SCDPclean{
# SCDPclean: remove all CDP command files
# synopsis: SCDPclean
# author: Kai Sattler, 31 Jan 2008
   foreach $suffix ("cdp", "cdp.wait") {
     while (glob("*.$suffix")) {
       unlink $_;
     }
   }
}
# ------------------------------------------------------------------------------
sub SendMail{
# SendMail: send mail on abort
# synopsis: SendMail($path)
# author: Ole Vignes, May 2013
   my $task = $_[0];

   # No mail if the task was manually submitted
   local %ecm = ();
   JfindEdit($task,"/");
   return 0 if ( $SMSTRYNO{$task} > $ecm{"%SMSTRIES%"} );

   # Also no mail if this is in the startup phase (first minute)
   # of a run restarted from the monitor
   return 0 if ( $monitored and $nowtime - $starttime < 60 );

   # Attach the log file to the mail if possible
   my $logfile = $xoutfile{$task};
   my @log = ();
   if ( -r $logfile and open(LOG,$logfile) ) {
      @log = <LOG>;
      close LOG;
   } else {
       push @log, "ERROR: Failed to open logfile '$logfile'\n";
   }
   my $subject = "mini-SMS abort in $SuiteList\n";
   my $recipients = join(' ',split(/[, ]/,$ENV{MAIL_ON_ABORT}));
   my $mailx = $ENV{MAILX} || 'mailx -n';
   eval {
      open(MX,"|$mailx -s '$subject' $recipients") || die "Could not run '$mailx'!\n";
      print MX "Task $task became aborted.\nLog follows:\n";
      print MX "----------8<----------------------------------------------------------\n";
      print MX @log;
      close(MX);
   };
   if ($@) {
      print STDERR "\nERROR: mail on abort failed: '$@'\n\n";
   } elsif ($DEBUG > 2) {
      print DBFILE "$curlog Abort-mail sent to '$recipients'\n";
   }
}
# ------------------------------------------------------------------------------
sub Smeter{
# Smeter: follow a meter
# synopsis: Smeter( $path, $meter)
# author: Gerard Cats, 1 November 2001
  my ( $path, $meter, $flagdir ) = @_;
  my $file = $path;
  $file =~ s(/)(%)g;
  $file .= "=$meter";
  $file = "$flagdir/$file" if $flagdir;
  my $name = "$path:$meter";
  local(*FH);
  if ( -r $file ) {
     if ( open( FH, "<$file" ) ) {
	my($val,$newstart,$newend) = split(' ',<FH>);
	close FH;
	unlink $file; # immediately, to allow renewal by the metered process
	my ( $start, $end, $threshold ) = @{$METERS{$path}{$meter}};
	if ( $val =~ /^[+-]?\d+$/ && $val > $VAR_V{$name} ) {
	   $VAR_V{$name} = $val;
	   print CKPFILE "$name $val\n"; $CKPlines++; $TouchCKPtim = $nowtime;
	   print LOGFILE "# LOG:$curlog meter:$name to $val\n";
	}
	if ($newstart or $newend) {
	   $start = $newstart if ( $newstart =~ /^[+-]?\d+$/ );
	   $end = $newend if ( $newend =~ /^[+-]?\d+$/ );
	   $METERS{$path}{$meter} = [ $start,$end,$threshold ];
	}
	if ( $DEBUG > 4 ) {
	   print DBFILE "Smeter: $name increased, to $_; other parms: $start, $end, $threshold\n";
        }
     }
  }
}
# ------------------------------------------------------------------------------
sub SnewStatus{
# SnewStatus: update status and number of child failures of a node
# synopsis: SnewStatus($Path,$NewStatus,$ref2status,$ref2nfailed);
# Without fault tolerance, task propagation from child to parent is simple,
# but with fault tolerance a separate scheduler subroutine is needed.
# author: Ole Vignes, 27 Jan 2015
   my($Path,$news,$stref,$nfref) = @_;
   if ($news != $STSGNF{"aborted"} or $MaxFailed{$Path} == 0) {
      # no fault tolerance, use the old logic
      $$stref = $news if ($news > $$stref);
      return;
   }
   # New status must be "aborted" to reach here, increment nfailed
   $$nfref++;
   if ($$nfref > $MaxFailed{$Path}) {
      # We should really propagate aborted in this case
      $$stref = $news if ($news > $$stref);
      if ($DEBUG > 2) {
	 print DBFILE "SnewStatus('$Path') now aborted, nfailed=$$nfref\n";
      }
   } else {
      # New status not propagated, nothing more to do
      if ($DEBUG > 2) {
	 print DBFILE "SnewStatus('$Path') not propagating abort, nfailed=$$nfref\n";
      }
   }
}
# ------------------------------------------------------------------------------
sub SnodeStC{
# SnodeStC: change status of a node
# synopsis: SnodeStC($Path,$NewStatus),[$NoCkp])
# do not write to the checkpoint file if $NoCkp!=0;
# author: Gerard Cats, 12 June 2000
   my $Path = shift(@_);
   my $NewS = shift(@_);
   my $NoCkp  = shift(@_) || 0;
   my $olds;
   my $news = $STSGNF{$NewS};
   if ( $VAR_state{$Path} == 1 ) {
      $olds = $STSGNF{"suspended"};
   } else {
      $olds = $VAR_V{$Path};
   }
# check status has changed
   if( $olds != $news ) {
      $StC++;

      if ($DEBUG > 4 ) {
         print DBFILE "SnodesStC: $Path: change status nr $StC, from $STSGNF[$VAR_V{$Path}] to $NewS\n";
      }
# if a task is re-queued:
      if ( $VAR_T{$Path} eq 'T'  && $NewS eq 'queued' ) {
         $SMSTRYNO{$Path} = 0;
         $smscmd{$Path} = "";
# reset meters and remove their semaphores
         if ( exists $METERS{$Path} ) {
	    local %ecm = ();
	    JfindEdit('/','/');
	    my $fdir = JeditString($ecm{"%SMSFLAGDIR%"});
            for $meter ( keys %{$METERS{$Path}} ) {
               my $name = "$Path:$meter";
               my $val = $VAR_V{$name} = $METERS{$Path}{$meter}[0];
               if ( $NoCkp == 0 ) { print CKPFILE "$name $val\n"; $CKPlines++; $TouchCKPtim = $nowtime }
               print LOGFILE "# LOG:$curlog meter:$name to $val\n";
               my $wait = $Path;
               $wait =~ s:/:%:g;
	       $wait = "$fdir/$wait" if $fdir;
               unlink "$wait=$meter";
            }
         }
      }
# checkpoint if this is a task or if manual intervention is on (but never checkpoint the root)
      if( $Path ne "/" && ( $VAR_T{$Path} eq T || $xmon ) ) {
         if ( $NoCkp == 0 ) { print CKPFILE "$Path $news\n"; $CKPlines++; $TouchCKPtim = $nowtime }
         print LOGFILE "# LOG:$curlog $NewS:$Path\n";
      }
# effectuate change
      if ( $NewS eq "suspended" ) {
         $VAR_state{"$Path"} = 1;
      } else {
         $VAR_state{"$Path"} = 0;
         $VAR_V{$Path} = $news;
      }

# tell the monitoring program
      XnodeStC($Path,$NewS) if $xmon;
   }
}
# ------------------------------------------------------------------------------
sub SparentsStC{
# SparentsStC: change statusses of parent nodes, recursively
# synopsis: SparentsStC( $Path, $NewStatus )
# author: Gerard Cats, 13 January 2002
# the root directory cannot be changed if it was shutdown or halted
   my ( $Path, $NewStatus ) = @_;
PARENT:
   while ( $Path =~ s(/[^/]+$)() ) {
      $Path="/" unless $Path;
      my $oldst = $VAR_state{$Path};
      unless ( $Path eq "/" &&  (
                 $VAR_V{$Path} == $STSGNF{"halted"} ||
                 $VAR_V{$Path} == $STSGNF{"shutdown"}  ) ) {
         SnodeStC( $Path, $NewStatus );
# suspended parents remain suspended, and break upward propagation
         ( SnodeStC($Path, "suspended"), last PARENT ) if ( $oldst == 1 );
      }
   }
}
# ------------------------------------------------------------------------------
sub Spause{
# Spause: give the scheduler a break to save CPU time
#         but handle X events in case of graphical monitoring
# synopsis: Spause($Sleep)  # Sleep is given in seconds
# author: Ole Vignes, 13 November 2000
   my $Sleep = shift(@_);
   if ($xmon) {
      Xupdate($Sleep);
   } elsif ($xmonOK && -f ".xmon.requested") {
      local(*REQ);
      if ( open(REQ, "<.xmon.requested") ) {
         while ( <REQ> ) {
            chomp;
            if (/^\s*DISPLAY\s*=\s*(\S+)/) {
                $ENV{DISPLAY} = $1;
                $xmon = Xinit();
            } elsif (/^\s*DEBUG\s*=\s*(\d+)/) {
               $DEBUG = $1;
               if ( $DEBUG > 2 and tell(DBFILE) < 0 ) {
                  if ( open(DBFILE,">$DBFILE") ) {
		     DBFILE->autoflush(1);
		  } else {
                     warn "cannot open $DBFILE for debug output: $!";
		  }
               }
            }
         }
         close REQ;
      }
      unlink ".xmon.requested";
      print STDERR "mXCdp: monitoring activated on user request.\n" if $xmon;
   } else {
      sleep $Sleep;
   }
}
# ------------------------------------------------------------------------------
sub Sprevtimes{
# Sprevtimes: fill $prevdate, $prevtime, and $prevday
# synopsis: &Sprevtimes
# author: Gerard Cats, 23 September 2001
# on the first time, insert values earlier than today
# unless already set e.g. from the checkpoint file
# on later executions, simply remember $curdate, $curtime, and $curday

# prevtime has already been set on second or later execution, so
   if (defined($prevtime) ) {
      if ( $prevdate != $curdate ) {

# checkpoint date change
         print CKPFILE "eval \$prevdate = $curdate\n"; $CKPlines++;
         print CKPFILE "eval \$prevday  = $curday\n";  $CKPlines++;
      }
      $prevtime = $curtime;
      $prevdate = $curdate;
      $prevday  = $curday;
      return;
   }
# the first time through:
   $prevtime = 0;
   $prevdate = newdate($curdate, -1) if ( ! defined($prevdate) );
   if ( ! defined($prevday) ) {
      $prevday = $curday - 1;
      $prevday = 7 if $curday == 0;
   }
}
# ------------------------------------------------------------------------------
sub Srepeat{
# Srepeat: treat a repeat in a node
# synopsis: Srepeat($Path,[$NoAdvance])  # do not advance if NoAdvance != 0
#                                          do not checkpoint if > 0
# author: Gerard Cats, 13 June 2000
   my $Path = shift(@_);
   my $NoAdv = shift(@_) || 0;
   my ($repeat,$rvar,$rstart,$rend,$rint);
   my ($var);
   $repeat = $REPEAT{$Path};
   if ( $repeat) {
      ($rvar,$rstart,$rend,$rint) = split(/\s+/,$repeat);
      $var = "$Path:$rvar";
      if ( $NoAdv or $VAR_V{$Path} == $STSGNF{"complete"} ) {
# avoid advancing (notably: if this is a recovery from CKPFILE)
         if ( $NoAdv > 0 ) {
            $VAR_state{$var} = 0;  ##??
         } elsif ( $NoAdv == 0 ) {
            if ( $VAR_T{$var} eq D ) {  # increment date
              if ( $rint < 0 ) { 
		 # Make sure we only pass the month 
		 $VAR_V{$var} = substr $VAR_V{$var},0,-2; 
		 $VAR_V{$var} = $VAR_V{$var}."01"; 
		 $VAR_V{$var} = newdate($VAR_V{$var}, 31); 
		 $VAR_V{$var} = substr $VAR_V{$var},0,-2; 
		 $VAR_V{$var} = $VAR_V{$var}."01"; 
	      } else { 
		 $VAR_V{$var} = newdate($VAR_V{$var}, $rint); 
	      }
            } elsif ( $VAR_T{$var} eq I ) {  # increment integer
	       $VAR_V{$var} = $VAR_V{$var} + ($rint);
	    } else {  # increment string or enum
	       my @a = split(',',$rint);
	       my $ix = $VAR_index{$var};
	       $VAR_index{$var}++;
	       $VAR_V{$var} = $a[($ix+1)%$rend];
	    }
# checkpointing: record the advanced value
            print CKPFILE "$var $VAR_V{$var} %rep%\n"; $CKPlines++;
            $TouchCKPtim = $nowtime;
         }
         print LOGFILE "# LOG:$curlog repeat:$var to $VAR_V{$var}\n";

	 if ( $VAR_T{$var} eq C or $VAR_T{$var} eq E ) {
	    # type string/enum needs special handling
	    if ( $VAR_index{$var} < $rend ) {  # re-q all subnodes
	       SubnodesStC($Path,"queued", $NoAdv);
	    } else {                           # this loop is complete
	       $VAR_index{$var} = 0;           # reset counter
	       SnodeStC( $Path, "complete", $NoAdv );
	    }
	 } else {  # date or integer
	    if ( $VAR_V{$var} <= $rend ) {  # re-q all subnodes
	       SubnodesStC($Path,"queued", $NoAdv);
	    } else {                        # this loop is complete
	       $VAR_V{$var} = $rstart;      # reset counter
	       SnodeStC( $Path, "complete", $NoAdv );
	    }
	 }
         if ($DEBUG > 4 ) {
            print DBFILE "Srepeat: new counter value $var=$VAR_V{$var}\n";
	    if ( $VAR_T{$var} eq C or $VAR_T{$var} eq E ) {
	       print DBFILE "Srepeat: new index value $var=$VAR_index{$var}\n";
	    }
         }
      }
      if ( $NoAdv < 0 ) { # record new value (notably: if changed by the GUI)
         print CKPFILE "$var $VAR_V{$var}\n"; $CKPlines++;
         $TouchCKPtim = $nowtime;
      }
      Xrepeat($Path) if $xmon;
   }
}
# ------------------------------------------------------------------------------
sub Srunning{
# Srunning: test whether to continue the scheduler, viz after an abort
# synopsis: $running=Srunning;
# author: Gerard Cats, 2 July 2000
   local ($path, $status);

#  remember number of status changes
   my $nstc = $StC;

#  in single sweep mode, halt before this sweep
   ( SnodeStC("/","halted"), $mSMSmode -- ) if ( $mSMSmode % 2 == 1 );

# pause until mSMS is not halted anymore; at least pause once
   do {

#  if the user requested exit, do not obstruct this:
      return 0 if ($xexit);

      if ( $StC > 0 ) {
         $Sleep = 0;
      } elsif ( $xmon && $Sleep < 5 ) {
         $Sleep++;
      } elsif ( $Sleep < $SLEEP ) {
         $Sleep++;
      }
      Spause($Sleep);

# administration
      &Sprevtimes;
      &settimes;
      if ( $StC ) {
         $autox = 0;
         $last_activity = $nowtime ;
      }
      $StC = 0;

# actions
      &SrunningActions;

   } while ( $VAR_V{"/"} == $STSGNF{"halted"} );

# if autox is on, exit
   return 0 if $autox;

   $sweep ++;

#  no jobs are running if all are complete (but continue if monitoring):
   if  ( $VAR_V{"/"} == $STSGNF{"complete"} ) {
      $aborting = 0;
      return $xmon;
   }
#  some jobs are running if there was no abort; this also covers `all queued'
   return 1 if ( $VAR_V{"/"} != $STSGNF{"aborted"} );

#  look for a running task in case there was an abort
   while ( ($path, $status) = each %VAR_V ){
      if ( ( $VAR_T{$path} eq T             ) &&
           ( $status == $STSGNF{"submitted"}  ||
             $status == $STSGNF{"suspended"}  ||
             $status == $STSGNF{"active"}   )
         ) {
         print LOGFILE "TO BE ABORTED - waiting for jobs to run down\n" if ( ! $abmsg);
         $abmsg=1;
         $nstc = 1;     # these tasks count as status change
      }
   }
# $aborting indicates that mini-SMS became aborted but continues to process status changes
   if ( $nstc ) {
      $aborting = 1;
   } else {
      $aborting = 0;
   }
# continue if just started, to give monitor time to connect
   my $startup_patience = ( defined($Abortafter) ? $Abortafter : 30 );
   return 1 if ($nowtime - $starttime < $startup_patience);

# send abort mail if this feature turned on
   if ( $ENV{MAIL_ON_ABORT} and not $mail_sent ) {
      my $Task = '';
      # Find first aborted task
      foreach ( my $i = 0; $i <= $VarNumber; $i++ ) {
         my $path = $VarNumber[$i];
	 if ( $VAR_T{$path} eq T && $VAR_V{$path} == $STSGNF{"aborted"} ) {
	    $Task = $path;
	    last;
	 }
      }
      if ( $Task ) {
	 &SendMail($Task);
	 $mail_sent = 1;
      }
   }

# abort if $Abortafter is exceeded, regardless of monitoring
   return 0 if ( defined($Abortafter) and $nowtime - $last_activity > $Abortafter );

# continue if monitored
   return 1 if ($xmon or $nowtime-$wconntime < 1800 );

# continue if in aborting state
   return $aborting;    # keep on submitting jobs as long as there are changes
}
# ------------------------------------------------------------------------------
sub SrunningActions{
# SrunningActions: actions to be taken regularly, even when waiting for user-input
# synopsis: &SrunningActions;
# author: Gerard Cats, 8 April 2001

# follow running tasks
   &StasksUpdate;

# limit checkpoint file size, and send regularly if this is a lead run
   &RewriteCKP if ( $CKPlines > 10000 ||
                  ( $lead == 1 && $nowtime - $SendCKPtim > $SendCKPint )
                  ) ;

# touch the checkpoint file regularly to remember mini-SMS is alive
   utime( $TouchCKPtim = $nowtime, $nowtime, $CKPFILE ) if
        ( $nowtime - $TouchCKPtim > $TouchCKPint );

# service remote socket connections
   &Wserve() if $webOK;

# reap forked children that are done
   for my $pid ( keys %WAIT_PID ) {
      use POSIX ":sys_wait_h";
      my $kid = waitpid($pid,WNOHANG);    #check child non-blocking
      if ($kid == $pid) {
	 delete $WAIT_PID{$pid};
      }
   }

# die after long inactivity
   if ( $nowtime - $last_activity > $Die ) {
      print STDERR "mini-SMS will die because of long-lasting inactivity\n";
      $xmon  = 0;
      $xexit = 1;
      $VAR_V{"/"} = $STSGNF{"aborted"};
   }
}
# ------------------------------------------------------------------------------
sub Stask{
# Stask: process a task. Submit if queued, and follow-up upon submission
# synopsis: Stask($Path)
# author: Gerard Cats, 12 June 2000

# if a task has a certain status, try to promote it by one step.
# the order of the checks is important: after a status change,
# the change must be propagated through all parent nodes.  a next status
# change must only be effectuated in a new invocation of Stask.
# this may be relaxed if the user submitted a job interactively

   my $Path=shift(@_);
   unless ( exists $SEMAPHORE_H{$Path} ) {
      my $p = $Path;
      local %ecm = ();
      JfindEdit('/','/');
      my $fdir = JeditString($ecm{"%SMSFLAGDIR%"});
      $p =~ s(/)(%)g;
      $p = "$fdir/$p" if $fdir;
      $SEMAPHORE_H{ $Path } = $p;
   }
   my $method = $ENV{mSMS_SIGNAL_TRANSPORT} || 'file';
   local $wait    = $method eq 'file' ? $SEMAPHORE_H{$Path} : $Path;
   local $status  = $VAR_V{$Path};
   local $waitfor;
   local $test;

# interaction with activated tasks
   foreach $test ( "aborted", "complete", "active") {
# remove the semaphore left over (can only happen after inconsistent user interference)
      unlink "$wait.$test" if ( $status == $STSGNF{$test} );
# promote the status by one step when the semaphore is there
      if ( $status == $STSGNF{$SEQST{$test}} ) {
         $waitfor = "$wait.$test";
         if ( -r $waitfor or exists $WSIGNAL{$waitfor} ) {

# process the cdp file, if there, when complete or aborted
            if ( $test eq "aborted" || $test eq "complete" ) {
               SCDPfile( "$wait.cdp",$method ) if ( -r "$wait.cdp" or exists $WSIGNAL{"$wait.cdp"} );
	       delete $KILL_CMD{$Path};
	       delete $VIEW_CMD{$Path};
	       my $eojcmd = $method eq 'http' ? $WSIGNAL{$waitfor} : qx(cat $waitfor);
	       chomp($eojcmd);
	       if ( $eojcmd !~ /^\s*$/ ) {
		 $EOJ_CMD{$Path} = $eojcmd;
		 print DBFILE "$Path eoj_cmd: " . $EOJ_CMD{$Path} . "\n" if ($DEBUG > 2);
		 ## TODO: check for possibly dangerous shell metacharacters(?)
		 my $pid = &Fork($eojcmd);
		 $WAIT_PID{$pid} = 1 if $pid;   #reap later
	       }
            } elsif ( $test eq "active" ) {
	       my $buffer = $method eq 'http' ? $WSIGNAL{$waitfor} : qx(cat $waitfor);
	       for my $line ( split(/\&\&/,$buffer) ) {
		  next if ($line =~ /^\s*$/);
		  if ($line =~ /^kill=(.*)$/) {
		     $KILL_CMD{$Path} = $1 if($1);
		     print DBFILE "$Path kill_cmd: '" . $KILL_CMD{$Path} . "'\n" if ($DEBUG > 2);
		  } elsif ($line =~ /^view=(.*)$/) {
		     $VIEW_CMD{$Path} = $1 if($1);
		     print DBFILE "$Path view_cmd: '" . $VIEW_CMD{$Path} . "'\n" if ($DEBUG > 2);
		  } else {
		     print STDERR "Unrecognized smsinit line for path $Path: '$line'\n";
		  }
	       }
	       delete $EOJ_CMD{$Path};
            }

# reduce task counter if task status was active, or if in dry run mode
            if ( $STSGNF[$status] eq "active" ) {
              if ($Taskmax > 0) {
                $taskcounter--;
                print DBFILE "Stask: number of running tasks decreased to $taskcounter\n" if ( $DEBUG > 4 );
              }
            }

# change the status
            SnodeStC($Path,$test);
            select(undef,undef,undef,0.2);    #sleep 0.2 seconds
            if ($method eq 'file') {
	       unlink $waitfor;
	    } else {
	       if ($DEBUG > 5) { print DBFILE "deleting WSIGNAL $waitfor\n"; }
	       delete $WSIGNAL{$waitfor};
	    }
         } elsif ( $SKIP{$Path} and $test ne 'aborted' ) {
            SnodeStC($Path,$test);
         } else {
            if ( $DEBUG > 5 ) { print DBFILE "waiting for $waitfor\n"; }
	    if ( $DEBUG > 6 ) {
	       print DBFILE "WSIGNALS:\n";
	       for my $key (keys %WSIGNAL) {
		  my $val = $WSIGNAL{$key};
		  print DBFILE "$key => $val\n";
	       }
	    }
            if ( $DEBUG > 8 ) { print "waiting for $waitfor\n"; }
            if ( $DEBUG > 9 ) {
              SnodeStC($Path,$test);
              if ($Taskmax > 0 && $test eq "complete") {
                $taskcounter--;
                print DBFILE "Stask: number of running tasks decreased to $taskcounter\n";
              }
##OV ???              sleep 1;
	      select(undef,undef,undef,0.1);    #sleep 0.1 seconds
            }
         }
      }

   }

# highlight the first aborted task in the monitor
   if ( $xmon && $VAR_V{$Path} == $STSGNF{aborted} ) {
      XselectNode($Path) unless $xSelectedNode;
   }
# queued? -> submit unless to shutdown or task number limit is reached
   if ( $VAR_V{"/"} != $STSGNF{"shutdown"} ) {
      $test = "submitted";
      if ( ($status       == $STSGNF{$SEQST{$test}}) ||
# also retry aborted tasks (Jsubmit will fail after SMSTRIES; it may modify $VAR_V{$Path})
           ($VAR_V{$Path} == $STSGNF{"aborted"}    ) ) {
# remove the semaphores left over
         unlink "$wait.aborted", "$wait.complete", "$wait.active";
# submit
         if ( ! Jsubmit($Path,1,0) ) { SnodeStC($Path,"aborted") };
      }
# complete? -> reset SMSTRYNO
##why?      $SMSTRYNO{$Path} = 0 if ( $VAR_V{$Path} == $STSGNF{"complete"} );
   }
}
# ------------------------------------------------------------------------------
sub StasksUpdate{
# StasksUpdate: continue to update task statusses even if mini-SMS is halted
# synopsis: &StasksUpdate
# author: Gerard Cats, 18 January 2001
   my $status;
   my ( $sd, $ac)  = ( $STSGNF{submitted},$STSGNF{active});
   while ( my ($path, $type ) = each %VAR_T ) {
      next unless $type eq 'T';
      $status = $VAR_V{ $path };
      next unless ($status == $sd or $status == $ac );
      Stask($path);
   }
}
# ------------------------------------------------------------------------------
sub SubnodesStC{
# SubnodesStC: change statusses of subnodes, recursively
# synopsis: SubnodesStC($Path,$NewStatus))
# author: Gerard Cats, 13 June 2000
   my ( $Path, $NewS, $NoCkp ) = @_;
   local(@sn,$sn);
# this node
   SnodeStC($Path,$NewS, $NoCkp);
# subnodes
   if ( $SUBNODES{$Path} ) {
      @sn=split(/\s+/,$SUBNODES{$Path});
      foreach $sn ( @sn ) { if ($sn) {SubnodesStC($sn,$NewS, $NoCkp); }}
   }
}
# ------------------------------------------------------------------------------
sub nextdate{
# nextdate: return the day after
# synopsis: $NextDate=nextdate($Date); # format of dates: yyyymmdd
# author: Gerard Cats, 1 June 2000
   my $Date=shift(@_);
   local ($y,$m,$d);
   local (@md) = (31,28,31,30,31,30,31,31,30,31,30,31);

   $d = $Date % 100; $y = ($Date - $d ) / 100;
   $m = $y    % 100; $y = ($y    - $m ) / 100;

   $d++;
   if ( $d > $md[$m-1] ) {
      if ( $m == 2 && $d > 29 ) { $d = 1; $m = 3 ;}
      elsif (( $m != 2 ) || !
           (( $y % 4 == 0 )  && (($y % 100 != 0 ) || ($y % 400 == 0 )))) {
         $d = 1; $m++;
         if ($m > 12 ) { $m = 1; $y++ ;}
      }
   }
   return $y * 10000 + $m * 100 + $d;
}
# ------------------------------------------------------------------------------
sub newdate{
# newdate: calculate new date from old plus increment (in days, pos or neg)
# synopsis: $newdate=newdate($date,$dif);
# author: Gerard Cats, 2 September 2000
   my $old=shift(@_);
   my $inc=shift(@_);
   $old=idat2c($old)+$inc;
   return ic2dat($old);
}
# ------------------------------------------------------------------------------
sub ic2dat{
# ic2dat: return date from century day
# synopsis: $date=ic2dat($Cday);
# author: Gerard Cats, 2 June 2000
   my $Cday=shift(@_);
   local($y, $m, $d, $l, $m);

      $l = $Cday + 68569 + 2415020;
      $d = 4*$l;
      $n = ($d-$d%146097) / 146097;
      $d = 146097*$n + 3;
      $l = $l - ( $d-$d%4) / 4;
      $d = 4000*($l+1);
      $y = ( $d-$d%1461001 ) / 1461001;
      $d = 1461*$y;
      $l = $l - ($d-$d%4)/ 4 + 31;
      $d = 80*$l;
      $m = ($d-$d%2447) / 2447;
      $d = 2447*$m;
      $d = $l - ($d-$d%80)/ 80;
      $l = ($m-$m%11) / 11;
      $m = $m + 2 - 12 * $l;
      $y = 100 * ( $n- 49 ) + $y + $l;

   return 10000*$y+$m*100+$d;
}
# ------------------------------------------------------------------------------
sub idat2c{
# idat2c: return century day from date
# synopsis: $cday=idat2c($Date);
# author: Gerard Cats, 2 June 2000
   my $Date=shift(@_);
   local($y,$m,$d,$r);
   $y=($Date-$Date%10000)/10000;
   $r=$Date-$y*10000;
   $m=($r-$r%100)/100+1;
   $d=$r-$m*100;
   if($m<=3){ $y=$y-1; $m=$m+12; }
   $r=($y - $y%100)/100;
   return 365*$y-693923+($y-$y%4)/4 -$r+($r-$r%4)/4+int(30.6001*$m)+$d;
}
# ------------------------------------------------------------------------------
sub isadate{
# isadate: return century day from date
# synopsis: isadate($string) || die;
# author: Gerard Cats, 8 January 2001
   local($_)=shift;
   my ($y, $m, $d ) = /^([0-9]{1,4})(0[1-9]|1[012])(0[1-9]|[12][0-9]|3[01])$/;
   return 0 unless $y;
   return 0 if ( $d == 31 && grep /$m/, ("02","04","06","09",11));
   return 1 unless ( $m == 2);
   return 0 if ( $d == 30);
   return 1 unless ( $d == 29);
   return 0 unless ( $y % 4 == 0);
   return 1 unless ( $y % 100 == 0);
   return 0 unless ( $y % 400 == 0);
   return 1;
}
# ------------------------------------------------------------------------------
sub settimes{
# settimes: fill $nowtime, $curdate, $curtime, and $curlog
# synopsis: &settimes
# author: Gerard Cats, 06 July 2000
   my @days = ( "sunday", "monday", "tuesday", "wednesday", "thursday", "friday", "saturday");
   my @months = ( "january", "february", "march", "april", "may", "june", "july", "august", "september", "october", "november", "december");

# time variables:
# nowtime:      internal clock, as per Unix timer
# lasttime:     previous value of nowtime
# wallcock:     wall clock, as per Unix timer
# lastwallc:    previous wallclock at which nowtime changed

   $lasttime    = $nowtime ? $nowtime : time;
   $wallclock   = time;

# allow fast clock
   if ( $clockspeed ) {
      $lastwallc = $wallclock unless $lastwallc;
      $nowtime   = $lasttime + int ( ( $wallclock - $lastwallc ) * $clockspeed );
      $lastwallc = $wallclock unless ( $nowtime == $lasttime );
   } else {
      $nowtime   = $wallclock;
   }

   local ($sec,$min,$hour,$mday,$mon,$year,$wday,$yday,$isdst) = gmtime($nowtime);
   ( $year += 1900 ) if ( $year < 1900 );
   $mon ++;
   foreach ($hour,$min,$sec,$mday,$mon ){
      $_=sprintf "%2.2d",$_;
   }

# current time, day, date, and log
   $curtime  = $hour * 3600 + $min * 60 + $sec;
   $curdate  = "$year$mon$mday";
   $curday   = $wday;
   $curlog   = "[$hour:$min:$sec $mday.$mon.$year]";

# SMS variables
   $R_ECM{DATE}         ="$mday.$mon.$year";
   $R_ECM{DAY}          =$days[$wday];
   $R_ECM{DD}           =$mday;
   $R_ECM{DOW}          =$wday;
   $R_ECM{DOY}          =$yday;
   $R_ECM{MM}           =$mon;
   $R_ECM{MONTH}        =$months[$mon-1];
   $R_ECM{YYYY}         =$year;
   $R_ECM{SMSDATE}      =$curdate;
   $R_ECM{SMSTIME}      ="$hour:$min";

# touch pIDfile
   utime $nowtime,$nowtime,$pIDfile;
}
# ------------------------------------------------------------------------------
sub dirname{
# dirname: remove last component
# synopsis: $dirname=dirname($Path);
# author: Gerard Cats, 3 June 2000
   my $Path=shift(@_);
   $Path =~ s/(\/|^)[^\/]*\/*$//;
   return $Path;
}
# ------------------------------------------------------------------------------
sub basename{
# basename: return last component
# synopsis: $basename=basename($Path);
# author: Gerard Cats, 5 June 2000
   my $Path=shift(@_);
   if ($Path =~/^$/) { return ".";}
   if ($Path =~ /^\/*$/ ) { return "/"; }
   $Path =~ s/\/*$//;
   $Path =~ s/^.*\///;
   return $Path;
}
# ------------------------------------------------------------------------------
sub Mkdir{
# Mkdir: make a directory, recursively.  return the return value of the last
#        mkdir attempted
# synopsis: Mkdir($Dir, $Mode) || die "couldn't make $Dir: $!; stopped"
# author: Gerard Cats, 31 May 2000
   my $Dir=shift(@_);
   my $Mode=shift(@_);
   local($d);
   local($wd,@s);

   if ($Dir =~ /^\/.*/ ) {
      $d="/";
   } else {
      $d="";
   }
   @s=split("/",$Dir);
   foreach $wd (@s) {
      {  $d=$d.$wd;
         next if ( -d $d);
         mkdir($d, $Mode) || return;
      }
      continue {$d=$d."/"}
   }
   $! = ""; return 1;
}
# ------------------------------------------------------------------------------
sub OpenW{
# OpenW: open a file for writing; but first, make the required directories with $Mode
# synopsis: OpenW(Filehandle,File,$Mode)  || die "couldn't make $File: $!; stopped"
# author: Gerard Cats, 31 May 2000
   my $Fh=shift(@_);
   my $Fil=shift(@_);
   my $Mode=shift(@_);
   local($d);
   local($f,@s);
   $d=$Fil; $d =~ s/\/[^\/]*$//; if($Fil !~ /.*\/.*/) {$d="";}
   if ("$d" && !-d $d) {Mkdir($d,$Mode) || return;}
   open($Fh,">".$Fil) || return;
   $! = ""; return 1;
}
# ------------------------------------------------------------------------------
sub findpath {
# findpath: find a file in a path
# synopsis: $full_path=findpath($Path,$File,$Mode)
#                      || die "couldn't locate $File in $Path; stopped";
# findpath works like GNU-findpath (3C)
# author: Gerard Cats, 29 May 2000

   local($dir);
   my $Path = shift(@_);
   my $File = shift(@_);
   my $Mode = shift(@_);
   $_ = $File;
   if (/^\//)
# the path is not relative:
      { testmode($Mode,"$File") && return "$File"}
   else
# the path may be relative:
   {  foreach $dir (split(/:/,$Path)){
      if ( $dir eq "" ) {
# an empty path component returns unadourned file
         testmode($Mode,"./$File") && return "$File" ;
      }
      testmode($Mode,"$dir/$File") && return "$dir/$File" ;
      }
   }
   return "";
}
# ------------------------------------------------------------------------------
sub testmode{
# testmode: test whether a file has all required modes
# synopsis: $success=testmode($Mode, $File)
# returns 1 if file $file exists and all modes in $mode are true for it, else 0
# author: Gerard Cats, 29 May 2000

   my ($Mode, $File) = @_;
   ( -e $File ) || return 0;
   $_ = $Mode;
   /r/ && (! -r _ ) && return 0;
   /w/ && (! -w _ ) && return 0;
   /x/ && (! -x _ ) && return 0;
   /f/ && (! -f _ ) && return 0;
   /b/ && (! -b _ ) && return 0;
   /c/ && (! -c _ ) && return 0;
   /d/ && (! -d _ ) && return 0;
   /p/ && (! -p _ ) && return 0;
   /u/ && (! -u _ ) && return 0;
   /g/ && (! -g _ ) && return 0;
   /k/ && (! -k _ ) && return 0;
   /s/ && (! -s _ ) && return 0;
   return 1;
}

#-----------------------------------------------------------------------

=head1 NAME

Fork - Safely fork a process

=head1 SYNOPSIS

$pid_of_child = Fork(@command)

=head1 DESCRIPTION

Taken from the `camel', description of `fork'

=head1 NOTE

Must be followed by a wait to reap zombied children

=head1 AUTHOR

Gerard Cats, 4 January 2001

=cut

sub Fork{
   my $cla = @_;
   print DBFILE  "Submitted by Fork: @_\n" if ( $DEBUG > 2 );
#   use Errno qw(EAGAIN);
FORK: {
      if ( my $pid = fork ) {
         return $pid;
      } elsif ( defined $pid) {
# if output redirect or background: allow shell interpretation
         if ( grep /&|>/, @_ ) {
            { exec "@_" };
         } else {
            { exec @_ };
         }
         print "can't fork @_: $!\n"; return 0;
#  } elsif ( $! == EAGAIN) {
#     sleep 5;
#     redo FORK;
      } else {
         print STDERR "Can't fork: @_: $!\n";
         return 0;
      }
   }
}

#-----------------------------------------------------------------------

=head1 NAME

parse_htmlsnippet - mini parser for html

=head1 SYNOPSIS

$parsed = parse_htmlsnippet($html, $LL);

=head1 DESCRIPTION

return a string ready for display. $LL is the maximum line length.
$bulletlist may be set to a list of bullets (default: *+=#, cyclic)
Only a few html tags are recognised, and rudimentarily interpreted:

        pre /pre
        ul /ul
        ol /ol
        dl /dl
        li
        dt
        dd
        blockquote /blockquote
        address /address
        p
        br
        hr
        h[1-3] /h[1-3]
        h[4-9] /h[4-9]

All others are ignored.
Notably, the presence of tables, frames destroys all formatting

=head1 BUGS

An html tag is considered a word boundary when wrapping long lines

=head1 AUTHOR

author: Gerard Cats, 3 January 2001

=cut

sub parse_htmlsnippet{
   my @html = split (/(<.*?>)/, shift); # split html in segments
   my $LL = shift;              # maximum line length

   my $result = "";             # output accumulator
# state indicators:
   my $pre = 0;                 # is this a preformatted segment?
# list processing:
   my $listdepth = 0;           # nesting depth of lists, blockquotes
   my $bulletlist = $bulletlist || "*+=#";      # list of bullets
   my $bulletll = length ($bulletlist);
   my @bullet;                  # bullet for the current list depth
                                # (use 0 for an ordered list)
   my $bullet;                  # pointer to where we are in $bulletlist
   my @itemnr;                  # item number in list at depth listdepth
# formatting
   my $indent = 0;              # number of spaces to indent
   my $nl;                      # newline + indentation on next line
   my $nchars = 0;              # number of characters on the line
   my $word;                    # word in a text segment
   my $tmp;                     # temporary

# treat each segment
   foreach (@html){
      $nl = "\n" . " " x $indent;       # newline plus indent on next line
# preformatting:
      /^<\s*pre/i   && do { $pre++; $result .= $nl; $nchars = $indent; next };
      /^<\s*\/pre/i && do { $pre--; $result .= $nl; $nchars = $indent; next };
# start a list:
      /^<\s*[uod]l/i && do { # common to all lists
                $listdepth ++;
                $itemnr[ $listdepth ] = 0;
                $indent += 3;
                };
      /^<\s*ul/i && do {
                $bullet[ $listdepth ] = substr( $bulletlist, $bullet % $bulletll, 1);
                $bullet ++;
                next };
      /^<\s*ol/i && do {
                $bullet[ $listdepth ] = 0;
                next };
      /^<\s*dl/i && do {
                $bullet[ $listdepth ] = 0;
                next };
# end a list
      /^<\s*\/[uod]l/i && do { # common to all lists
                $listdepth --;
                $indent -= 3;
                $result .= "\n" . " " x $indent;
                $nchars = $indent;
                };
      /^<\s*\/ul/i && do {
                $bullet --;
                next };
      /^<\s*\/[od]l/i && do {
                next };
# a list item
      /^<\s*li/i && do {
                $itemnr[ $listdepth ] ++;
                if ( $bullet[ $listdepth ] ) {
                   $tmp = " " . $bullet[ $listdepth ] . " ";
                } else {
                   $tmp = sprintf "%-3d", $itemnr[ $listdepth ];
                }
                $result .= "\n" . " " x ($indent - 3) . $tmp;
                $nchars = $indent;
                next };
      /^<\s*dt/i && do {
                $result .= "\n" . " " x ($indent - 3);
                $nchars = $indent - 3;
                next };
      /^<\s*dd/i && do {
                $result .= $nl;
                $nchars = $indent;
                next };
# blockquotes
      /^<\s*blockquote/i && do {
                $indent += 3;
                $result .= "\n" . " " x $indent;
                $nchars = $indent;
                next };
      /^<\s*\/blockquote/i && do {
                $indent -= 3;
                $result .= "\n" . " " x $indent;
                $nchars = $indent;
                next };
# addresses
      /^<\s*address/i && do {
                $indent += 6;
                $result .= "\n" . " " x $indent;
                $nchars = $indent;
                next };
      /^<\s*\/address/i && do {
                $indent -= 6;
                $result .= "\n" . " " x $indent;
                $nchars = $indent;
                next };
# paragraphs, breaks
      /^<\s*p/i && do {
                $result .= "\n$nl";
                $nchars = $indent;
                next };
      /^<\s*br/i && do {
                $result .= $nl;
                $nchars = $indent;
                next };
# sections
      /^<\s*hr/i && do {
                $result .= "\n" . "-" x $LL . $nl;
                $nchars = $indent;
                next };
      /^<\s*h[1-3]/i && do {
                $result .= "\n\n";
                next };
      /^<\s*\/h[1-3]/i && do {
                $result .= "\n$nl";
                $nchars = $indent;
                next };
      /^<\s*h[4-9]/i && do {
                $result .= "\n";
                next };
      /^<\s*\/h[4-9]/i && do {
                $result .= "$nl";
                $nchars = $indent;
                next };
# ignore all other tags
      /^</          && do { next };

# format the text
         s/\s+/ /g;
# asciitise several characters
         s/&gt;/>/g;
         s/&lt;/</g;
         s/&quot;/"/g;
         s/&eacute;/e/g;
         s/&([AOUaou])uml;/$1e/g;
         s/&([aA])ring;/$1a/g;
         foreach $word ( split(/( )/) ) {
# time to remove non-breaking spaces
            $word =~ s/&nbsp;/ /g;
# spaces are not relevant at the beginning of a line
            next if ( $word eq " " and $nchars == $indent );
# word length
            $len = length( $word );
# a short word can be added immediately
            if ( $nchars + $len <= $LL ) {
               $result .= $word;
               $nchars += $len;
               next;
            }
# a very long word is output without indentation
            if ( $indent + $len > $LL ) {
               $result =~ s/[\n]? *$//;
               while ( $len > 0 ) {
                  $word =~ s/^(.{1,$LL})//;
                  $result .= "\n$1" if $1;
                  $len -= $LL;
               }
               $result .= $nl;
               $nchars = $indent;
               next;
            }
# put the word on a new line (but spaces are ignored here)
            if ( $word ne " " ) {
               $result =~ s/[\n]? *$/$nl$word/;
               $nchars = $indent + $len;
            }
         }
   }
   $result =~ s/\s*$/\n/;
   return $result;
}

sub ResolveInc{

   my $suite = shift (@_);
   #
   # Incorporate include files
   # We do not yet handle several levels of include files
   #

   open(IN,"<$inp") || die "FATAL ERROR, couldn't open input file $inp: $!; stopped";
   $inpi="$ENV{HM_DATA}/".$suite.".tdfinc";
   print STDERR "Open include parsed file $inpi \n";
   open(OUT,">$inpi") || die "FATAL ERROR, couldn't open intermediate input file $inpi: $!; stopped";
   my $pre = 0;
   while ( <IN> ) {
      $pre = 1 if ( /^<PRE>$/ );
      $pre = 0 if ( /^<\/PRE>$/ );
      if ( $pre and $_ =~ /^\s*include\s/ ) {
      chomp ;
       @inc = split(" ") ;
        $inc = findpath($ENV{PATH}, "$inc[1]", 'r' ) ||
            die "FATAL ERROR, couldn't locate include file $inc[1] in $ENV{PATH}; stopped";
        open(INC,"<$inc") || die "FATAL ERROR, couldn't open input include file $inc: $!; stopped";
        print STDERR " include $inc \n";
        print OUT "# Start of $inc \n" if $DEBUG > 0 ;
        while ( <INC> ) {
           print OUT $_ ;
        }
        close(INC);
        print OUT "# End of $inc \n" if $DEBUG > 0 ;
      }
     print OUT $_ ;

   }

   close(OUT);
   close(IN);
   $inp = $inpi ;

}
