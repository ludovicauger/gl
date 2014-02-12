#!/usr/bin/perl
# mXCdp.pl,  Ole Vignes, met.no, 2009.
# A standalone program for graphical monitoring of mini-SMS.
# It communicates with the mSMS server via the HTTP protocol.
# It is supposed to run on the same host as the server,
# and be started by a command like: "Harmonie mxcdp",
# in order to inherit the right environment.
# If the mSMS server is not running, the monitor can still
# be used, but with reduced functionality.
# It will read the definition and checkpoint files, if found.
# See also https://hirlam.org/trac/wiki/HirlamSystemDocumentation/scripts/mXCdp
# -----------------------------------------------------------------------------

BEGIN {
   $msmsdir = "$ENV{HM_LIB}/msms";
   push @INC,$msmsdir;
   push @INC,$ENV{PERLTKDIR} if (exists $ENV{PERLTKDIR});
}

use Tk;
use Tk::Tree;
use Tk::Dialog;
use Tk::ROText;
use Tk::Balloon;
use Html;
use LWP::UserAgent;
use HTTP::Status;
use FileHandle;
use File::Basename;
use Time::HiRes qw( gettimeofday tv_interval );

## Check proper invocation
die "Usage: Harmonie mon\n" unless (exists $ENV{EXP} and exists $ENV{HM_DATA});
$exp = $ENV{EXP};
$HX_DATA = $ENV{HM_DATA};

## Get options
$DEBUG = 0;
while( $_ = $ARGV[0],/^-./ ) {
   shift;
   if (/^-d(\d+)$/) { $DEBUG=$1; next; }
   if (/^-d/) { $DEBUG = shift || 1; next; }
   die "Unknown option: '$_'\n";
}

## Initialize
$ppid = &mygetppid;       # my parent pid
$mSpidf = 'mSMS.pid';     # mSMS pid-file
###$wsfile = '.webserver';   # file giving URL of server
$msms = $ENV{PLAYFILE} if (exists $ENV{PLAYFILE});
## export mXCdp_fork=0 in Env_system if the child worker causes problems on some systems
$Fork_child = ( exists $ENV{mXCdp_fork} ? $ENV{mXCdp_fork} : 1 );
$Child_timeout = 30;      # max seconds to wait for child response
$Parent_timeout = 600;    # how long the child waits for a parent request before it dies

## Give mSMS some time to start if we were invoked from Start script
my $maxtry = 15;
for (my $ntry=0; $ntry<$maxtry; $ntry++) {
   if (-s $mSpidf) {    # the scheduler is running
      sleep 1;  #in case http server initialization takes a while
      if ( not $msms and open(PID,$mSpidf) ) {
	 chomp($mpID = <PID>);  # first line is mSMS pid
	 chomp($msms = <PID>);  # second line is suite def name
	 chomp($webhome = <PID>);  # third line is URL of server
	 close(PID);
      }
      last;
   }
   last if $ppid;       # started with "Harmonie mon"
   sleep 1;
}

## Check suite definition file
if ($msms) {
   $die_msg = "mXCdp aborts because no definition file was found"
       . " for playfile '$msms' in $HX_DATA" unless( -s "$msms.def" );
} else {
   # Determine suite def file from most recently modified checkpoint file
   my $minckpfage = 99999;
   my $ckpf = '';
   for my $file ( <$HX_DATA/*.check> ) {
      my $age = -M $file;
      if ( $age < $minckpfage ) {
	 $minckpfage = $age;
	 $ckpf = $file;
      }
   }
   if ($ckpf =~ m|.+/(.+)\.check$|) {
      $msms = $1;
   } else {
      $die_msg = "mXCdp aborts because no scheduler is running"
	  . " and no checkpoint file was found in $HX_DATA";
   }
}   

## Open debug file if necessary
if ($DEBUG > 0) {
   open(DBFILE,">mXCdp$ppid.db") || die "Could not open debug file.\n";
   DBFILE->autoflush(1);
}

## We make our own specialization of LWP::UserAgent that asks for
## username/password if a "document" is protected.
{
   package mXCdpAgent;
   @ISA = qw(LWP::UserAgent);

   sub new {
      my $self = LWP::UserAgent::new(@_);
      $self;
   }
   sub get_basic_credentials {
      my($self, $realm, $uri) = @_;
      if ($main::wuser and $main::wpasswd) {
	 return ($main::wuser,$main::wpasswd);
      } elsif ( Tk::Exists($main::XMW) ) {
	 if ( &main::XpromptAuth($realm,\$main::wuser,\$main::wpasswd) ) {
            return ($main::wuser, $main::wpasswd);
	 } else {
	    $main::wuser = $main::wpasswd = '';
            return (undef, undef);
	 }
      } else {
	 return (undef, undef);
      }
   }
}

## Is the server running?
$webhome = &WgetServerURL();
$wrunning = ($webhome =~ /^http/ ? 1 : 0);

## Initialize client-server communication
&settimes();
$WUA = new mXCdpAgent();
$WUA->agent("mXCdp$ppid");
if ($wrunning) {
   $wrunning = &WsendRequest('',\&WevalPL);
}
unless ($wrunning or $die_msg) {
   # No running server, read the definition file
   &Init($exp,$msms);
   &ParseDef($DEFFILE);
}

## Try to fork a worker to do (some of) the http requests
use Socket;
use IO::Handle;
use Fcntl qw(F_GETFL F_SETFL O_NONBLOCK);
use POSIX qw(:errno_h :sys_wait_h);
$EOM = "\t\r\n";   # end of message on socket
$SPID = -1;
if ( $Fork_child and socketpair(CHILD,PARENT,AF_UNIX,SOCK_STREAM,PF_UNSPEC) ) {
   CHILD->autoflush(1);
   PARENT->autoflush(1);
   $SPID = fork();
   $SPID = -1 unless (defined $SPID);
   if ( $SPID > 0 ) {
      ## This is the parent
      close PARENT;
      # we need to read the child responses non-blocking
      my $flags = fcntl(CHILD, F_GETFL, 0) or die "Can't get flags for socket: $!\n";
      $flags = fcntl(CHILD, F_SETFL, $flags|O_NONBLOCK) or die "Can't set flags for socket: $!\n";
      # try to detect it if the child dies for some reason
      $SIG{CHLD} = \&WcheckChild;
   } elsif ( $SPID == 0 ) {
      ## This is the child. It also reads parent requests non-blocking.
      close CHILD;
      my $flags = fcntl(PARENT, F_GETFL, 0) or die "Child can't get flags for socket: $!\n";
      $flags = fcntl(PARENT, F_SETFL, $flags | O_NONBLOCK) or die "Child can't set flags for socket: $!\n";
      $WUA->agent("mXCdp${ppid}_child");
      &WchildMainLoop();
   }
}

## Start graphics
$folo = 1 - $wrunning;
$xmon = &Xinit() or die "mXCdp graphics initialization failed - abort!\n";

## Users should get a window also in case of severe errors
if ($die_msg) {
   alert($die_msg);
   die "$die_msg\n";
}

## Open and read the checkpoint file
&readCKPF($CKPFILE,1,1,0);
$ckpf_size = (stat($CKPFILE))[7];

unless ($wrunning) {
   &WnoServer();
   &WrecoverData();
   &XfastUpdate();
   if ( -s $mSpidf ) {
      $text = "The mSMS server does not accept HTTP connections.";
      $but2 = "View $msms.log";
      $tail = 1;
   } elsif ( -s $CKPFILE ) {
      $text = "The mini-SMS scheduler is not running.";
      $but2 = "Start scheduler now";
   } else {
      $text = "The mSMS scheduler failed in the preparation step.";
      $but2 = "View mSMS.log";
      $tail = 0;
   }
   my $pressed = $XMW->Dialog(-title => "No contact with server",
			      -text  => $text,
			      -bitmap => 'info',
			      -buttons => [ 'OK', $but2 ])->Show;
   if ( $pressed eq 'Start scheduler now' ) {
      &XstartmSMS(0);
   } elsif ( $pressed =~ /^View (\S+)$/ ) {
      &XviewFile($1,$tail);
   }
}

## Initialization before main loop
$wuser = $wpasswd = '';
$minSleep = 30;
$maxSleep = 570;
$Sleep = $minSleep;
$last_activity = time;
$alarmed_aborted = 1;
$noresp = 0;

## Main loop
while ( $xmon ) {
   &SrunningActions();
   ## Follow log files and checkpoint file more frequently
   for (my $i=0; $i<int($Sleep/3); $i++) {
      &Xupdate(3);
      &settimes();
      $idle = $nowtime - $last_activity;
      last if ($Sleep > $minSleep and $idle < $minSleep);
   }
   $oldSleep = $Sleep;
   if ( $idle < $Sleep ) {
      $Sleep = $minSleep;
   } elsif( $idle > 2*$Sleep ) {
      $Sleep = 2*$Sleep;
      $Sleep = $maxSleep if ($Sleep > $maxSleep);
   }
   print STDERR "$curlog: Poll interval set to $Sleep\n" if ($Sleep != $oldSleep);
}
# close checkpoint file
&readCKPF($CKPFILE,0,0,1);

# remember geometry of the toplevel windows, ++
if ( open(XRC,">$ENV{HOME}/.mxcdprc") ) {
   print XRC "\$xmgeometry = '$xmgeometry';\n" if defined($xmgeometry);
   print XRC "\$xvgeometry = '$xvgeometry';\n" if defined($xvgeometry);
   print XRC "\$xsgeometry = '$xsgeometry';\n" if defined($xsgeometry);
   print XRC "\$xlast_search = '$xlast_search';\n" if defined($xlast_search);
   print XRC "\$xtrfont = '$xtrfont';\n" if defined($xtrfont);
   close(XRC);
}
# tell the child to die if it is still alive
if ( $SPID > 0 ) {
   print STDERR "$curlog: Telling child to terminate\n";
   syswrite(CHILD,"DIE$EOM");
   close CHILD;
   waitpid($SPID,0);
   &settimes();
   print STDERR "$curlog: Child terminated, exit!\n";
}
# exit main program

#==============================================================================
# Routines related to client/server communication

sub WgetServerURL {
# check if the mini-SMS server accepts HTTP connections
   my $webhome,$dum;
   if (-s $mSpidf) {
      if ( open(PID,$mSpidf) ) {
	 $dum = <PID>; $dum = <PID>;  # skip first two lines
	 chomp($webhome = <PID>);  # third line is URL of server
	 close(PID);
      }
   } else {
      $webhome = "$HX_DATA/";
   }
   return $webhome;
}

sub WsendRequest {
# send a request to the server
   my($uri,$funref,$content) = @_;
###   local $DEBUG=3;
###   local *DBFILE = *STDERR;
   my $url = $webhome . $uri;
   my $method = ( $content ? 'POST' : 'GET' );
   my $req;
   my $suxs = 1;
   my $use_child = ($SPID > 0 and $uri eq '_state' ? 1 : 0);
   if ( $use_child ) {
      $req = $method . '|' . $url . '|' . $content . $EOM;
      print DBFILE $req if ($DEBUG > 2);
      unless ( syswrite(CHILD,$req) ) {
	 print STDERR "$curlog: child write failed: $!\n";
	 $SPID = -1;
	 $use_child = 0;
      }
   }
   if ( not $use_child ) {
      $req = new HTTP::Request($method,$url);
###      $req->protocol("HTTP/1.1");
###      $req->header('Connection' => 'close');
      $req->content($content) if $content;
      print DBFILE "Sent request: '$url'\n" if ($DEBUG>0);
   }
   if ($xmon) {
      $xcommind->configure(-image=>'comm_active');
      &XfastUpdate();
   }
   $content = '';   # response content from now on
   my $ret = 0;
   my $t0 = [gettimeofday];
   if ( $use_child ) {
      ## read the child socket non-blocking
      my $buffer = '';
      my $buflen = 64*1024;
      my $sleep = 0.25;
      my $now = time;
      my $maxtime = $now + $Child_timeout;
      while ( $now < $maxtime ) {
	 $ret = sysread(CHILD, $buffer, $buflen);
	 if ( not defined($ret) and $! == EAGAIN ) {
	    ## Nothing to read yet, keep GUI responsive
	    &XfastUpdate();
	    select(undef,undef,undef,$sleep);
	    print DBFILE "sleeping $sleep waiting for socket\n" if ($DEBUG>5);
	 } elsif ( not $ret ) {
	    ## the child must have died
	    print STDERR "$curlog: child seems dead, stop using it.\n";
	    $SPID = -1;
	    close CHILD;
	    $content = 'ERROR';
	    last;
	 } else {
	    ## The socket has content to be read
	    $content .= $buffer;
	    print DBFILE "buffer='$buffer'\n" if ($DEBUG>2);
	    my $index = index($content,$EOM);
	    if ($index > 0) {
	       $content = substr($content,0,$index);
	       last;
	    }
	 }
	 $now = time;
      }
      print DBFILE "final content='$content'\n" if ($DEBUG>2);
      $content = 'TIMEOUT' if ($now >= $maxtime);
      $suxs = 0 if ($content =~ /^(ERROR|TIMEOUT)/);
   } else {
      ## the old way (SPID=-1) if not forking or fork failed
      my $resp = $WUA->request($req);
      print DBFILE $resp->status_line . "\n" if ($DEBUG>5);
      print DBFILE $resp->as_string . "++++++++++\n" if ($DEBUG>5);
      unless ($resp->is_success) {
	 my $msg = "Error for request '$url':\n" . $resp->status_line . "\n";
	 print STDERR $msg;
	 print DBFILE $msg if ($DEBUG>0);
	 $suxs = 0;
      }
      $content = $resp->content();
   }
   my $elapsed = tv_interval($t0);
   &settimes();
   print STDERR "$curlog: request '$uri' took $elapsed sec.\n";

   ## invoke routine to handle the response
   &{$funref}($content) if $suxs;

   if ($xmon) {
      $xcommind->configure(-image=>'no_comm');
      &XfastUpdate();
   }
   $noresp = 0;
   return $suxs;
}

sub WchildMainLoop {
# serve the parent until timeout or told to DIE
###   local $DEBUG = 3;
   if ($DEBUG > 0) {
      close DBFILE;
      open(DBFILE,">mXCdp_child$ppid.db");
      DBFILE->autoflush(1);
      print DBFILE "Child entering main loop.\n";
   }
   # Trap the most common signals
   for my $signal ( 'TERM','QUIT','XCPU','INT','ILL','TRAP','BUS','SEGV' ) {
      $SIG{$signal} = sub {
	 close PARENT;
	 print STDERR "!!! Child ($$) got signal: $_[0], exiting!\n";
	 CORE::exit(0);
      };
   }
   ## Enter main loop
   my $buflen = 64*1024;
   my $sleep = 0.5;
   while (1) {
      # look for a parent request, non-blocking
      my $cmd = '';
      my $buffer = '';
      my $now = time;
      my $maxtime = $now + $Parent_timeout;
      while ( $now < $maxtime ) {
	 my $ret = sysread(PARENT, $buffer, $buflen);
	 if ( not defined($ret) and $! == EAGAIN ) {
	    ## Nothing to read yet, take a break
	    select(undef,undef,undef,$sleep);
	    print DBFILE "child sleeping $sleep\n" if($DEBUG>5);
	 } elsif ( not $ret ) {
	    ## eof on socket, parent must have died
	    print DBFILE "child thinks master is dead, exit!\n" if $DEBUG;
	    close PARENT;
	    CORE::exit(0);
	 } else {
	    ## The socket has content to be read
	    $cmd .= $buffer;
	    my $index = index($cmd,$EOM);
	    if ( $index > 0 ) {
	       $cmd = substr($cmd,0,$index);
	       print DBFILE "cmd='$cmd'\n" if($DEBUG>2);
	       last;
	    }
	 }
	 $now = time;
      }
      if ($now >= $maxtime) {
	 print DBFILE "Timeout waiting for parent request.\n" if $DEBUG;
	 close PARENT;
	 CORE::exit(0);
      }
      my($method,$url,$content) = split('\|',$cmd);
      print DBFILE "method='$method', url='$url', content='$content'\n" if($DEBUG>2);
      if ( $method eq 'GET' or $method eq 'POST' ) {
	 $req = new HTTP::Request($method,$url);
###         $req->protocol("HTTP/1.1");
###         $req->header('Connection' => 'close');
         $req->content($content) if $content;
	 print DBFILE "Sent request: '$url'\n" if $DEBUG;
	 my $resp = $WUA->request($req);
	 print DBFILE $resp->status_line . "\n" if ($DEBUG>5);
	 print DBFILE $resp->as_string . "++++++++++\n" if ($DEBUG>5);
	 if ($resp->is_success) {
	    $content = $resp->content();
	 } else {
	    $content = 'ERROR ' . $resp->status_line;
	    print DBFILE "$content\n" if $DEBUG;
	 }
         # return response
	 syswrite(PARENT,$content.$EOM);
	 print DBFILE "content='$content'\n" if($DEBUG>2);
      } elsif ( $method eq 'DIE' ) {
	 print DBFILE "Got DIE, terminating!\n" if $DEBUG;
	 close PARENT;
	 CORE::exit(0);
      }
   }
}

sub WcheckChild {
# health-check the child after receiving signal 'CHLD'
   my $state = 'UNKNOWN';
   select(undef,undef,undef,0.25);
   if ( kill 0, $SPID ) {
      my $kid = waitpid $SPID, WNOHANG;
      $state = ($kid == 0 ? 'ALIVE' : 'ZOMBIE');
   } elsif ( $! == ESRCH ) {
      $state = 'DEAD';
   }
   print STDERR "$curlog: got signal: $_[0], state: $state\n";
   unless ( $state eq 'ALIVE' ) {
      &settimes;
      print STDERR "$curlog: stop using child $SPID\n";
      close CHILD;
      waitpid $SPID, 0;
      $SPID = -1;
   }
}

sub WevalPL {
# evaluate a response from the server
   my $content = $_[0];
   if ($DEBUG>0) {
      for my $line (split("\n",$content)) {
	 if ($line =~ /^[\$\@\%\&]\w/) {
	    print DBFILE "Eval: '$line'\n" if ($DEBUG>5);
	    eval $line;
	    print DBFILE "$@\n" if ($@);
	 } else {
	    print DBFILE "No eval on: '$line'\n" if ($DEBUG>5);
	 }
      }
   } else {
      eval $content;
      print STDERR "$@\n" if ($@);
   }
}

sub WevalFile {
# evaluate the content of a file
   my $file = $_[0];
   my $size = -s $file;
   if ($size > 0) {
      eval qx(cat $file);
      print DBFILE "$@\n" if ($@ and $DEBUG>0);
      print STDERR "$curlog: response file of size $size evaluated.\n";
   }
   unlink $file unless($DEBUG>5);
}

sub WgetState {
# handle response of _state request
   my $content = $_[0];
   if ($content =~ /^F:(.+)$/) {
      my $file = $1;
      my $size = -s $file;
      if ( $size > 0 ) {
	 open(FH,$file);
	 $content = <FH>;
	 close(FH);
      }
      unlink $file unless($DEBUG>5);
   }
   my $n = 0;
   for my $line (split(';',$content)) {
      if ($line =~ /^S:(.+)$/) {
# update status for suite/family/task
	 my($num,$nvarv,$nstat) = split(',',$1);
	 my $path = $VarNumber[$num];
	 my $ovarv = $VAR_V{$path};
	 my $ostat = $VAR_state{$path};
	 if ( $nvarv != $ovarv or $nstat != $ostat ) {
	    $VAR_V{$path} = $nvarv;
	    $VAR_state{$path} = $nstat;
	    XshowEmoticon($path,$nvarv);
	    XnodeStC($path,$STSGNF[$nvarv]);
	 }
      } elsif ($line =~ /^R:(.+)$/) {
# update repeat counter
	 my($num,$rvar,$key,$state) = split(',',$1);
	 my $path = $VarNumber[$num];
	 $VAR_V{"$path:$rvar"} = $key;
	 Xrepeat($path);
      } elsif ($line =~ /^M:(.+)$/) {
# update meter
	 my($num,$meter,$val,$start,$end) = split(',',$1);
	 my $path = $VarNumber[$num];
	 $VAR_V{"$path:$meter"} = $val;
	 $METERS{$path}{$meter}[0] = $start;
	 $METERS{$path}{$meter}[1] = $end;
	 Xmeterchanges();
##      } else {
##	 print STDERR "Unrecognized line: '$line'\n";
      }
      $n++;
##      XfastUpdate() unless ($n % 50);
   }
}

sub WcheckServer {
## Check if the mSMS server is up and running
   return 0 unless ( -s $mSpidf );
###   return 0 unless ( -s $wsfile );
   $webhome = &WgetServerURL();
   if ($webhome =~ /^http/) {
      return &WsendRequest('',\&WevalPL);
   } else {
      return 0;
   }
}

sub WnoServer {
# actions to take when the server dies
   if (defined $XMW) {
      &XshowComm(-1);
      $xmfileExit -> configure(-state => 'disabled');
      $xmfileStart -> configure(-state => 'normal');
      $xmctrlQ -> configure(-state => 'disabled');
      $xmctrlH -> configure(-state => 'disabled');
      $xmctrlSD -> configure(-state => 'disabled');
      $xmctrlLC -> configure(-state => 'disabled');
   }
   &readCKPF($CKPFILE,0,0,1);
}

sub WnewServer {
# actions to take when a new server is detected
   if (defined $XMW) {
      &XshowComm(0);
      $xmfileExit -> configure(-state => 'normal');
      $xmfileStart -> configure(-state => 'disabled');
      $xmctrlQ -> configure(-state => 'normal');
      $xmctrlH -> configure(-state => 'normal');
      $xmctrlSD -> configure(-state => 'normal');
      $xmctrlLC -> configure(-state => 'normal');
   }
   &readCKPF($CKPFILE,1,1,0);
   $noresp = 0;
}

sub WrecoverData {
   ## Look for data saved by terminated scheduler
   local(*SD);
   my $savefile = ".mSMS_saved";
   if ( open(SD,"<$savefile") ) {
      while( my $line = <SD> ) {
	 eval $line;
	 print STDERR "$@\n" if $@;
      }
      close(SD);
      print STDERR "$curlog: restored data from '$savefile'\n";
   } else {
      print STDERR "$curlog: could not open '$savefile'\n";
   }
}

sub WshFlags {
# tell server about script tracing selection
   my $flags = $_[0];
   $ENV{SH_FLAGS} = $flags;   #not used by mXCdp, but ...
   my $content = "\$ENV{'SH_FLAGS'}='$flags'";
   &WsendRequest('_ctrl/eval',\&WevalPL,$content);
}

sub alert {
# pop up a message window (as in JavaScript)
   my $text = $_[0];
   my $bitmap = $_[1] || 'error';
   my $title = $_[2] || "$exp alert:";
   if ( defined($XMW) ) {
      $XMW->Dialog(-title => $title,
		   -text  => $text,
		   -bitmap => $bitmap,
		   -buttons => [ 'OK' ])->Show;
   } else {
      print STDERR "$text\n";
   }
}

sub mygetppid {
# find the pid of the process that launched us (getppid returns 1)
   my $ppid = '';
   my $inode = (stat(STDOUT))[1];
   local(*DH);
   if ( opendir(DH,$HX_DATA) ) {
      while( my $file = readdir(DH) ) {
	 if ( $file =~ /^mXCdp(\d+)\.log$/ ) {
	    my $pid = $1;
	    if ( (stat($file))[1] == $inode ) {
	       $ppid = $pid;
	       last;
	    }
	 }
      }
      closedir(DH);
   }
   return $ppid;
}

sub AllSameStatus {
# check whether all children of a node have the same status, recursively
   my($path,$nstat) = @_;
   if ($VAR_V{$path} != $nstat) {
       return 0;
   } elsif (exists $Manually_submitted{$path}) {
      return 0;
   } elsif ($VAR_state{$path} == 1) {
      return 0;
   } elsif ($VAR_T{$path} eq 'S') {
      for my $child ( split(' ',$SUBNODES{$path}) ) {
	 if ( not &AllSameStatus($child,$nstat) ) {
	    return 0;
	 }
      }
   }
   return 1;
}

## =========================================================
## Modified versions of routines from mXCdp.plib and mSMS.pl
## =========================================================

sub SrunningActions {
# maintain and healthcheck the client/server connection
   my $size = (stat($CKPFILE))[7];
   if ($size < $ckpf_size) {
      # assume the checkpoint file was rewritten, reread it
      print STDERR "$curlog: CKPFILE shrunk, reread.\n";
      &readCKPF($CKPFILE,0,0,1);   # close it
      &readCKPF($CKPFILE,1,1,0);   # open and read it
   }
   $ckpf_size = $size;
   if ($wrunning) {
      # ask the server for the current state of families and tasks
      unless ( &WsendRequest('_state',\&WgetState) ) {
	 return unless $xmon;
	 if (not -s $mSpidf or $noresp > 2) {
	    if (not -s $mSpidf) {
	       alert("The mSMS server has terminated.",'info');
	    } else {
	       alert("The mSMS server has not responded for a while, it may have died.",'info');
	    }
	    $wrunning = 0; $folo = 1;
	    &WnoServer();
	    &WrecoverData();
	 } else {
	    $noresp++;
	    $xcommind->configure(-image=>'comm_unknown');
	    &XfastUpdate();
	 }
      }
   } else {
      $wrunning = &WcheckServer();
      if ( $wrunning ) {
	 alert("Found a listening mSMS server, reconnecting.",'info');
	 $folo = 0;
	 &WnewServer();
	 # force repaint
	 for ( keys %VAR_V ) { $VAR_V{$_} = $STSGNF{unknown}; }
	 &WsendRequest('_state',\&WgetState);
      } else {
	 $folo = 1;
	 &WnoServer();  # redundant(?)
      }
   }
}

# ------------------------------------------------------------------------------
sub Xhelp {
## Xhelp: called when help menu activated
## synopsis: Xhelp($helpfile)
## author: Gerard Cats, 20 January 2001
   my ( $file, $root ) = @_;
   my ( $openlevel ) = 1; # close all subsections below this level
   $file = "$ENV{HL_SDOC}/help.html" if ( defined($ENV{HL_SDOC}) and not defined($file) );
   $root = "Help" unless defined( $root );
   unless ( defined($file) and -s $file ) {
      my $pressed =
          $XMW->Dialog(-title => "$SuiteList: Error:",
                       -text  => "Cannot read help file `$file'\n".
                                 "(default '\$HL_SDOC/help.html')",
                       -bitmap => 'error',
                       -buttons => [ 'Help',
                                     'Set HL_SDOC and retry',
                                     'Set help file title',
                                     'Cancel' ])->Show;
          if ( $pressed eq 'Set HL_SDOC and retry') {
             XEnv("HL_SDOC");
          } elsif ( $pressed eq 'Help' ) {
             XhelpHelp("Help");
          } elsif ( $pressed eq 'Set help file title') {
                XEntry( 'a full path', \$file,
                        "Help file title:\n",
                        "Enter title",
                          [ sub { my $ref=\$file; Xhelp($$ref) } ]
                      );
      }
      return 0;
   }

# open and read the file
   if (not open(FILE, "<$file") ) {
      $XMW->Dialog(-title => "$SuiteList: Error:",
                -text  => "Cannot open help file $file",
                -bitmap => 'error',
                -buttons => [ 'OK' ])->Show;
      return 0;
}
   my $text = join("",<FILE>);
   close(FILE);

# remove comments (nesting not allowed ????)
   $text =~ s/<!--.*?-->//g;

# create list of subjects, levels of them (h1...7)

   my ( @headings, @levels, @tags );
   my ( $tag, $index, $inhdr) = ( "", 0, 0 );

   my @html =  split (/(<.*?>)/,$text);  # split html in segments
   foreach ( @html ) {

# remember last tag (name anchor) before header
      /^<\s*a\s+name\s*=\s*"(.*?)">/i && do {
		$tag = "#$1"; next };
# enter header
      /^<\s*h([1-7])/i && do {
		$levels[$index]   = $1;
		$headings[$index] = "";
		$inhdr = 1;
		next };
# leave header
      /^<\s*\/h([1-7])/i && do {
		$inhdr = 0;
		$tags[$index]     = $tag;
		$index ++;
		next };
# inside header
      $inhdr && do {
		$headings[$index] .= $_;
		next };
   }

   my $nhdrs = $index;

# treat remaining html in the headers and canonicalise whitespace
   for ( @headings ) {
      s/<.*?>//g;
      s/^\s+//; s/\s+$//; s/\s+/ /g ;
   }
# use the Tree widget for displaying; separator =\t (\t is safe because canonic)
   my $sep = "\t";
   my $tl = $XMW -> Toplevel;
   $tl->title("$root subjects");
   my $tree = $tl->Scrolled('Tree', -scrollbars=>'osoe', -drawbranch=>1,
                                    -separator=>$sep,
                                    -height=>30, -width=>40,
                                    -itemtype=>'window');

# add nodes, to start with the root
   $tree->add($sep,-itemtype=>'text',-text=>"$root subjects");
   my ( @path ) = ("");
   my ( $level, $path ) = ( 0, "" );
   my @toclose =();
   my $show = sub { my ($w,$s, $tref ) = @_;
                    $tl -> title("processing request - wait");
                    ShowText( $text, $XMW, "$file$s" );
                    $tl -> title("$root subjects");
                  };
   for( my $index = 0; $index < $nhdrs; $index ++ ) {
      my $subj = $headings[$index];
      $level = $levels[$index];
# ensure path components are consecutive - fill missing in-between levels
      $#path = $level;
      foreach my $i (1  ..  $level - 1 ) {
         next if $path[$i];
         $path[$i] = '-header missing at this level-';
         $path = join($sep,@path[0..$i]);
         my $widg = $tree -> Label(-text=>$path[$i], -anchor => 'w' );
         $widg->pack(-expand=>1, -anchor => 'w', -fill=>'x');
         $tree->add($path, -widget=>$widg, -anchor => 'w' );
         push (@toclose, $path) if ( $level > $openlevel );
      }
# add to tree
      $path[$level] = $subj;
      $path = join($sep,@path);
      my $widg = $tree -> Label(-textvariable => \$subj, -anchor => 'w', -background=>"yellow");
      $widg->pack(-expand=>1, -anchor => 'w', -fill=>'none');
      $widg->bind('<Button-1>'=> [ $show, $tags[$index], \$subj ] );
      $tree->add($path, -widget=>$widg);
      push (@toclose, $path) if ( $level > $openlevel );
   }
   $tree->pack(-side=>'top', -expand=>1, -fill=>'both', -padx=>5, -pady=>5);
   $tree->autosetmode();
   foreach (@toclose) {
      $tree->close($_) if ( $tree->getmode($_) eq 'close' );
   }
}
# ------------------------------------------------------------------------------
sub XhelpHelp {
## XhelpHelp: display help for help (!)
## synopsis: XhelpHelp($request_type)
## author: Gerard Cats, 20 January 2001
my $type = shift;
   my $text = <<EOD unless $type;
<h1>
The mini-SMS help system
</H1>

The components of the mini-SMS help system are:
<a name="help"><h2>Help file</h2>
The first is a help-file. It contains more extensive help on
mini-SMS. It is accessed through the
Subjects button in the Help menu.
The location and format of the help file is discussed below.

<a name="support"><h2>Support file</h2>
The second component consists of support information. It is
accessed through the Local Support and General Support
buttons on each node. They are intended to provide the
neccesary support information, esp. the names of persons
to be contacted in case of problems with that node. The
Local Support is for local installations, and local
failures. This support may be needed in urgent matters.
The General Support is for general questions about
the system (usually not an urgent answer needed).
The location of the support files is discussed below.

<a name="documentation"><h2>Documentation per node</h2>
The third component is the Documentation button with
each node. It gives access to a WWW documentation
system, by invoking netscape for a given file. For
this to work, the user must have a U/Linix workstation
and netscape must already be active there.
<p>The following link should lead you to the root of
the documentation system. If it doesn't, please adjust
your suite definition file: add the following line to
it, before the first suite line:
<pre>
edit _mSMS_DocURL <i>root of the documentation system</i>
</pre>
and restart mini-SMS.
<ul>
<li><a href="$_mSMS_DocURL{'/'}">Go to: $_mSMS_DocURL{'/'}</a>
</ul>
Note the different form of the cursor on links that require
netscape. This is to remind you that these links will only
work if you are on a Unix/Linux system, with netscape
active. (Currently, if this kind of link is successful,
netscape will raise a window, but it is not always the
URL window that is raised. If the link seemingly did not
work, inspect the other netscape windows on your system).

EOD
  $text .= <<EOD if ( not $type or $type eq "Help" or $type eq "Support");
<hr>
<a name="Location"></a><h1>Location of the help and support files</h1>

By default, the help and support files are files in
a directory given by the environment variable \$HL_SDOC.
(Current value: $ENV{HL_SDOC}; it can be set with the
`Modify Environment' button in the COntrol menu).
If you click
<ul>
<li><a href="$ENV{HL_SDOC}/help.html">for Help</a>
<li><a href="$ENV{HL_SDOC}/support.html">for Support</a>
<li><a href="$ENV{HL_SDOC}/localsupport.html">for Local Support</a>
</ul>
you will get something
if \$HL_SDOC is properly set, and the files are there
with their default names.
<p>
If you press one of the buttons in the mXCdp
window, and the file
cannot be found, you will be given the option
to set the environment variable \$HL_SDOC. After that, you may
try to access the file again.

EOD
  $text .= <<EOD if ( not $type or $type eq "Help");
<hr>
<h1>Help file</h1>
<h2>Location</h2>

For the location of the Help file, see <a href="#Location">above</a>.
If you press one of the buttons in the mXCdp
window, and the file
cannot be found, you are given the option to
set the environment variable HL_SDOC. But you may also try
to set the full file title.
<h2>Format</h2>
The format of this file is HTML. The
Subjects button in the Help menu
lists all headers in this file.

EOD
  $text .= <<EOD if ( not $type or $type eq "Support");
<hr>
<h1>Support files</h1>
<h2>Location</h2>

For the location of the support files, see also <a href="#Location">above</a>.
The titles of these files are
\$HL_SDOC/localsupport and \$HL_SDOC/support.html, for
the Local and General Support, resp.
<h2>Format</h2>
The format of this file is html, with some limitations,
as described ....
EOD

# show
   ShowText($text, $XMW);
}
# ------------------------------------------------------------------------------
sub Xinit {
# Xinit: initialize graphical monitoring
# synopsis: $success = Xinit()
# author: Ole Vignes, 8 November 2000

   # Initialization of global variables
   @XbgColor =
     ('brown','yellow','blue','cyan','green','orange','red','black','magenta');
#    unknown complete queued submitted active suspended aborted shutdown halted
   @XfgColor =
     ('white','black','white','black','black','black','white','white','black');
   $XdefBgColor = "cyan";  # colour of buttons, etc.
   $XawaitEntryOK = 0;	# set to 1 when waiting for user input
   $XnotifyLabel = 0;	# complete/aborted label in notification window
   $XnotifyLabel_aborting = 0;	# report running jobs/active mini-SMS in notification window
   $XnotifyExitButton = 0;	# Exit mini-SMS button in the notification window
#   $Xaborting_prev	# remember the aborting state - to avoid X events if no change occurred
   use Cwd;
   $xpsfile = cwd . "/out.ps";	# output file default title
   @xAutoCloseDepth = (0, 0, 1);# auto-close nodes when complete or queued at depth 2
				# set zeroth element to 1 to auto-close all
   my $path;
   my $state;

   $XMW = Tk::MainWindow->new;
   $XMW->title("mXCdp/mSMS; suite def: $msms; suite: $SuiteList");

# Read in user preferences if any
   if ( open(XRC,"$ENV{HOME}/.mxcdprc") ) {
      while(<XRC>) {
	 chomp;
	 eval;
      }
      close(XRC);
   }
# Give the main windows sizes relative to the screensize
   unless( defined($xmgeometry) ) {
      my $height = int($XMW->screenheight * 0.90);
      my $width  = int($XMW->screenwidth  * 0.40);
      my $xoff   = int($XMW->screenwidth  * 0.05);
      my $yoff   = int($XMW->screenheight * 0.05);
      $xmgeometry = "${width}x${height}-${xoff}+${yoff}";
   }
   unless( defined($xvgeometry) ) {
      my $height = int($XMW->screenheight * 0.90);
      my $width  = int($XMW->screenwidth  * 0.45);
      my $xoff   = int($XMW->screenwidth  * 0.05);
      my $yoff   = int($XMW->screenheight * 0.05);
      $xvgeometry = "${width}x${height}+${xoff}+${yoff}";
   }
#
   unless( defined($xtrfont) ) {
      $xtrfont = 'Verdana 9';
   }

# Appearance
   $XMW -> optionAdd("*Entry.background", $XdefBgColor); # "userDefault";
   $XMW -> optionAdd("*Button.background", $XdefBgColor); # "userDefault";
   ## Frame for menu buttons
   $xfmenu = $XMW->Frame(-relief=>'raised', -borderwidth=>2);
   $xfmenu->pack(-side=>'top', -fill=>'x');

   ## File menu
   $xmfile = $xfmenu->Menubutton(-text=>'File', -underline=>0, -tearoff => 0);

   $xmfile->command(-label=>'Quit graphical interface',
                    -command=>[ \&Xquit, "mXCdp" ],
                    -accelerator=>'Ctrl-q', -underline=>0);
   $XMW->bind('<Control-q>'=>[ \&Xquit ]);

   $xmfileExit =
   $xmfile->command(-label=>'Stop mini-SMS scheduler',
                    -command=>[ \&Xquit, "mSMS" ],
                    -underline=>1);
   $xmfileStart =
   $xmfile->command(-label=>'Restart mini-SMS scheduler',
                    -command=>[ \&XstartmSMS, 1 ],
                    -underline=>1);
   $xmfileStart -> configure(-state => 'disabled');

   $xmfileShowM = $xmfile -> Menu(-title => "View files");
   $xmfileShowM -> add('command',-label => "$msms stdout/err",
		       -command => [ \&XHLstdoutFiles ],
		       -underline => 0,
		       );

   $xmfileShowM -> add('command',-label => "suite definition",
                              -command => [ \&ShowFile, "$msms.html", $XMW ],
		       -underline => 0,
		       );
   $xmfileShowM -> add('command',-label => "mSMS log",
		       -command => [ \&XviewFile, "mSMS.log" ],
		       -underline => 0,
		       );
   $xmfileShowM -> add('command',-label => "checkpoint",
		       -command => [ \&XviewFile, "$msms.check" ],
		       -underline => 0,
		       );
   $xmfile -> cascade(-label=>"View files", -menu => $xmfileShowM, -underline => 0);
   $xmfile->pack(-side=>'left');

   ## Control menu
   $xmctrl = $xfmenu->Menubutton(-text=>'Control', -underline=>0);
   $xmctrlQ  =
   $xmctrl->command(-label=>'Resume normal execution',
                    -command=>[ \&XStC, "/", "queued" ], -underline=>0);
   $xmctrlH  =
   $xmctrl->command(-label=>'Halt',
                    -command=>[ \&XStC, "/", "halted" ], -underline=>0);
   $xmctrlSD =
   $xmctrl->command(-label=>'Shut down',
                    -command=>[ \&XStC, "/", "shutdown" ], -underline=>5);

   $xmctrlTR = $xmctrl->Menu(-title => "Script tracing");
   $xmctrlTR -> add('command',-label => "none (off)",
		    -command => [ \&WshFlags, '' ], -underline => 0 );
   $xmctrlTR -> add('command',-label => "executed lines (set -x)",
		    -command => [ \&WshFlags, 'x' ], -underline => 0 );
   $xmctrlTR -> add('command',-label => "verbose (set -vx)",
		    -command => [ \&WshFlags, 'vx' ], -underline => 0 );
   $xmctrlTR -> add('command',-label => "verbose + dump environment (set -vx; env)",
		    -command => [ \&WshFlags, 'vx;env' ], -underline => 0 );
   $xmctrl -> cascade(-label=>"Script tracing", -menu => $xmctrlTR, -underline => 0);

   $xmctrlLC =
   $xmctrl->command( -label => 'Set update frequency',
		     -command=> [ \&XEntry, "an integer >= $minSleep", \$main::Sleep,
				 "Interval between two server requests (seconds):\n",
				 "set update frequency"
				 ] );
   $xmctrlDL =
   $xmctrl->command( -label => 'Set debug level',
		     -command=> [ \&XEntry,'an integer >= 0',\$main::DEBUG,"Debug level\n",'Set debug level',
				  [ sub {
				     if ($DEBUG > 0 and tell(DBFILE) < 0) {
					open(DBFILE,">mXCdp$ppid.db") or alert("Could not open mXCdp$ppid.db for output");
					DBFILE->autoflush(1);
				     }
				     my $url = '_ctrl/set?d=' . $DEBUG;
				     &WsendRequest($url,\&WevalPL) if $wrunning; } ] ] );
# autoexit
   $xmctrl->command(-label=>'auto exit after ...',
                    -command=> [ \&XEntry, 'an integer >= 0', \$Exitafter,
                    "auto-exit after (seconds):\n",
                    "set auto exit" ],
                    -underline=>0);

# autoabort (not a command line option, choose a reasonable default)
   $xautoabort = $Exitafter ? $Exitafter * 30 : $Die;
   $xmctrl->command(-label=>'auto abort after ...',
                    -command=> [ \&XEntry, 'an integer >= 0', \$xautoabort,
                    "auto-abort after (seconds):\n",
                    "set auto abort" ],
                    -underline=>0);

# change environment
   $xmctrlE  =
   $xmctrl->command(-label=>'modify Environment (also in server)',
                    -state => "normal",
                    -command=>[ \&XEnv ], -underline=>7);
   $xmctrlV  =
   $xmctrl->command(-label=>'modify Variable (also in server)',
                    -state => "normal",
                    -command=>[ \&XVar ], -underline=>7);

   $xmctrl->pack(-side=>'left');

   ## View menu
   $xmview = $xfmenu->Menubutton(-text=>'View', -underline=>0);
   $xmviewTW = $xmview->command(-label=>'Dependency graph',
                    -command=>[ \&XdependencyTree ], -underline=>0);

   $xmviewACD = $xmview -> Menu(-title => "auto-close depth");
   $xmviewACD -> add( 'checkbutton', -label => "no auto-closing",
                       -variable => \${xAutoCloseDepth[0]},
                       -onvalue => -1,
                       -command => sub{ @xAutoCloseDepth[0..7] = (-1,0,0,0,0,0,0) } );
   foreach my $lev ( 1 .. 7) {
      $xmviewACD -> add( 'checkbutton', -label => "depth = $lev",
                          -variable => \${xAutoCloseDepth[$lev]},
                           -command => sub{ $xAutoCloseDepth[0] = 0 } );
   }
   $xmviewACD -> add( 'checkbutton', -label => "auto-close all",
                       -variable => \${xAutoCloseDepth[0]},
                       -onvalue => 1,
                       -command => sub{ @xAutoCloseDepth[0..7] = (1,1,1,1,1,1,1,1) } );
   $xmview -> cascade( -label => "auto-close nodes", -menu => $xmviewACD);
   $xmviewcolour = $xmview -> Menu(-title => "colour scheme");
   foreach my $stat ( 0 .. 8) {
      $xmviewcolour -> add( 'command', -label => $STSGNF[$stat],
                                  -background => $XbgColor[$stat],
                                  -foreground => $XfgColor[$stat]);
   }
   $xmview -> cascade( -label => "colour scheme", -menu => $xmviewcolour);
   $xmviewFN =
       $xmview->command( -label => 'Change (family/task) font',
			 -command=> [ \&XEntry,"a valid font name", \$xtrfont,
				      "Font name for family/task tree:\n", "set font name",
				      [ sub {
					 for my $path (keys %Xnode) {
					    $Xnode{$path}->configure(-font=>$xtrfont);
					 } } ] ], -underline=>0);
   $xmview->pack(-side=>'left');

   ## Help menu
   $xmhelp = $xfmenu->Menubutton(-text=>'Help', -underline=>0);
   $xmhelp->command(-label=>'mini-SMS Subjects', -command=>[ \&Xhelp ],
                    -accelerator=>'Ctrl-h', -underline=>0);
   $xmhelp->command(-label=>'Help facilities', -command=>[ \&XhelpHelp ]);
   my $hl_sdoc = $ENV{HL_SDOC};
   if ( -d $hl_sdoc ) {
      my @otherhelp = <$hl_sdoc/*>;
      foreach ( @otherhelp ) {
         next if m($hl_sdoc/help\.html);
         if ( m($hl_sdoc/\(.+\)\(\.[hH][tT][mM][lL]?\)$) && -s "$hl_sdoc/$1$2" ) {
            $xmhelp->command(-label=>"$1 Subjects", -command=>[ \&Xhelp, "$hl_sdoc/$1$2", $1 ] );
         }
      }
   }
   $XMW->bind('<Control-h>'=>[ \&Xhelp ]);
   $xmhelp->pack(-side=>'right');

## add communication indicator images
   $XMW->Pixmap('no_comm',-file => "$msmsdir/no_comm.xpm");
   $XMW->Pixmap('comm_active',-file => "$msmsdir/comm_active.xpm");
   $XMW->Pixmap('comm_unknown',-file => "$msmsdir/comm_unknown.xpm");
   $XMW->Pixmap('no_server',-file => "$msmsdir/no_server.xpm");
   $XMW->Pixmap('smile',-file => "$msmsdir/smile.xpm");
   $XMW->Pixmap('frown',-file => "$msmsdir/frown.xpm");
   $XMW->Pixmap('tense',-file => "$msmsdir/tense.xpm");
   my $img = ( $wrunning ? 'no_comm' : 'no_server' );
   $xcommind = $xfmenu->Menubutton(-image=>$img);
   $xcommind->pack(-padx=>25,-side=>'left');
   $xballoon = $XMW->Balloon(-background=>'LightYellow',-initwait=>50);

   ## The Tree widget is used for the suite/family/task tree
   %Xnode = ();                 # widget references
   $xtree = $XMW->Scrolled('Tree', -scrollbars=>'sw', -drawbranch=>1,
			   -relief=>'flat',
                           -separator=>'/', -indent=>40, -itemtype=>'window');

   foreach ( my $i = 0; $i <= $VarNumber; $i ++  ) {
      my $path = $VarNumber[$i];
      next unless $VAR_T{$path} eq 'S' or  $VAR_T{$path} eq 'T';
      my ($parent,$name) = ($path =~ /^(.*)\/(.+)$/);
      my $nstat;
      if ( $VAR_state{$path} == 1 ) {
         $nstat = $STSGNF{suspended};
      } else {
         $nstat = $VAR_V{$path};
      }
      if ($path eq "/") { $name = "mini-SMS" };
      my $f1 = $xtree->Frame(-relief=>'flat')->pack(-expand=>1,-fill=>'both',-padx=>0,-pady=>0);
      my $f2 = $f1->Frame(-relief=>'raised',-borderwidth=>1);
      $Xnode{$path} = $f2->Label(-text=>" $name ",
				 -font=>$xtrfont,
				 -background=>$XbgColor[$nstat],
				 -foreground=>$XfgColor[$nstat]);
      $f2->pack(-expand=>0,-fill=>'none',-side=>'left',-padx=>0,-pady=>0);
      $Xnode{$path}->pack(-side=>'left', -expand=>0, -fill=>'none',-pady=>0);

# ornaments: repeat index, bindings
      Xrepeat($path) if (exists $REPEAT{$path});
      XbindNode( $Xnode{$path}, $path );

      $xtree->add($path, -widget=>$f1);
      # this should be unnecessary, but was introduced to try to get
      # the width of the tree widget correctly computed
      if ( $VAR_T{$path} eq 'S' ) {
	 $xtree->setmode($path,'open');
	 $xtree->open($path);
      }
   }
# add meters
   for $path ( keys %METERS ) {
      my $nm = 0;	#number of meters for this node
      my $last;
      for $meter ( sort keys %{$METERS{$path}} ) {
         $nm ++;
         $last = $meter;
         my ( $start, $end, $threshold ) = @{$METERS{$path}{$meter}};
         $xmeter{"$path:$meter"}[0] = $Xnode{$path} -> parent -> parent ->
            Scale( -from => $start, -to => $end,
               -variable => \$xmeter{"$path:$meter"}[1],
                  -width => 8, -length => 60, -sliderlength => 10,
                  -label => "$meter",
           -tickinterval => $end - $start,
                  -state => $folo ? "disabled" : "normal",
                 -orient => "horizontal" ) ->
            pack( -side => "left");
         $xmeter{"$path:$meter"}[1] =  $VAR_V{"$path:$meter"};
         $xmeter{"$path:$meter"}[2] =  $threshold - 1;
         $xmeter{"$path:$meter"}[3] =  $start;
         $xmeter{"$path:$meter"}[4] =  $end;
      }
# remember the default trough colour (which corresponds to previous_value
# below the threshold)
      $xtroughcolor = $xmeter{"$path:$last"}[0] -> cget("-troughcolor");
# if there is only one meter, do not display its name, to reduce vertical size
      $xmeter{"$path:$last"}[0] -> configure( -label => undef ) if $nm == 1;
   }

# allow node selection by clicking left of the node
   $xtree -> bind( '<Button-1>' => [ \&XselectNode ] );
   $xtree -> bind( '<ButtonRelease-1>' => sub { my $w = shift;
                                                $w -> select( 'clear' );
                                                $w -> anchor( 'clear' );
                                              } );
# display selected node
   $xselNode = $XMW -> Frame(-relief=>'ridge',
                             -borderwidth => 3,
                            )->pack(-fill=>'both', -side=> 'bottom');
   $xselNode -> Label( -textvariable => \$xSelectedNode ) -> pack ( -side => 'top' );
   $xtree->pack(-side=>'top', -expand=>1, -fill=>'both', -padx=>5, -pady=>5);
   $xtree->autosetmode();

   $XMW->geometry($xmgeometry);
   $XMW->OnDestroy(sub { $xmon = 0; }); # if killed via window manager
   # Register changes to the main window geometry
   $XMW->bind('<Configure>'=>[ sub{ my $w = shift; unless ($w->parent) {
				    $xmgeometry = sprintf "%dx%d+%d+%d",
				    $w->Width,$w->Height,$w->x,$w->y; } } ] );

   return 1;
}
# ------------------------------------------------------------------------------
sub XbindNode{
# XbindNode: establish the standard bindings to nodes
# synopsis: XbindNode($widget, $path)
# author: Gerard Cats, 27 December 2001
   my $widget = shift;
   my $path = shift;
   $widget -> bind( '<Button-1>' =>[ \&Xpopup1, $path ]);
   $widget -> bind( '<Double-1>' =>[ \&XselectNode, $path ]);
   $widget -> bind( '<Button-2>' =>[ \&XselectNode, $path ]);
   $widget -> bind( '<Button-3>' =>[ \&Xpopup3, $path ]);
}
# ------------------------------------------------------------------------------
sub XdependencyTree{
# XdependencyTree: Plot the tree of dependencies between all variables
# synopsis: XdependencyTree($mode)
# author: Gerard Cats, 27 December 2001
# $mode: if 'key', position the display with the key in the top left corner
#	otherwise, place the selected node, or '/' if none, in the centre
#	if 'smaller' or 'larger': change the scaling of the tree graph
#	if 'redraw': redraw completely
#	if 'hideArrows': hide the arrows (or recalculate them if absent)
# Method: based on MyTRIGGER and VarParent, find the x-positions of the
#	nodes, ensuring that dependencies run from left to
#	right, unless the dependencies go 'upstream' in the list of nodes.
#	x-postions are arranged in columns. Place the nodes as highly as
#	possible in their columns.
#	The following lines are plotted:
#	Green:	describing parent/child relations; always run from left
#		to right, no arrowheads
#	Black:	dependencies as per trigger lines; run from left to right,
#		unless there is an upward dependency; hence arrowheads
#	Yellow:	dependencies as per 'complete' lines; all directions
#		are possible; arrowheads
#	The rest is hard code to get something on the screen...
   my $mode = shift;
   my $xsep = 8;	# separation between the nodes
   my $ysep = 1.5;	# separation between the nodes
   my $pixx = 14;	# units on canvas
   my $pixy = 42;	# units on canvas

   if ( $mode eq 'hideArrows' ) {
      if ( $xThideArrows ) {
         $XTW -> delete( "trigger", "complete" ) if ( Tk::Exists( $XTW ) );
      } else {
         $mode = 'redraw';
      }
   }
   if ( $mode eq 'redraw' ) {
      $XTW -> toplevel -> destroy;
      $xThideArrows = 0;
   }
   unless ( Tk::Exists( $XTW ) ) {
      $xTscale = 0.4 unless $xTscale;	# default scale for the canvas
      local @brother  = ();	# the youngest but elder brother (or sister...)
      local @parents  = [];	# the parents
      local @children = [];	# the children
      foreach ( my $i = 1; $i <= $VarNumber; $i ++  ) {
         $children[$_] = [];
         $parents[$_]  = [];
      }
      if ( $xTpedigree ) {
# the list of dependencies is that of the direct parents
         foreach ( my $i = 1; $i <= $VarNumber; $i ++  ) {
            $parents[$i] = [ $VarParent[$i] ];
         }
      } else {
# the list of dependencies is that of the triggers, plus the direct parents
         foreach ( my $i = 1; $i <= $VarNumber; $i ++  ) {
            $parents[$i] = [ @{$MyTRIGGER[$i]}, $VarParent[$i] ];
         }
      }
# invert the relations
      foreach ( my $i = 1; $i <= $VarNumber; $i ++  ) {
         foreach ( @{$parents[$i]} ) { push @{$children[$_]},  $i }
# treat 'complete' lines as if triggers - but note: commented out
#        foreach my $a ( @{$MyCOMPLETE[$i]} ) {
#           push @{$children[$a]},  $i unless grep m(^$i$), @{$children[$a]};
#        }
      }
# for each node, find the longest path ("depth") from the root node
# this depth can then be used to get the x-position of the node
      local @depth = ( 0 );	# depth (-> x-position) of the nodes, 0->0
      XdepthStep___(0);
	sub XdepthStep___{		# the travelling salesman, recursive
	   my $i = shift;
	   foreach my $j ( @{$children[$i]} ) {
	      next if $j <= $i;	# no backward references to avoid circles
	      next if $depth[$j] > $depth[$i] + 1;	# there is a longer route
	      $depth[$j] = $depth[$i] + 1;
	      XdepthStep___($j);
	   }
	# move the parent to its nearest child
	   return unless scalar @{$children[$i]};
	   my $dn = $VarNumber;
	   foreach my $j ( @{$children[$i]} ) {
	      $dn = $depth[$j] if $depth[$j] < $dn;
	   }
	   $depth[$i] = $dn - 1 if $dn > $depth[$i] + 1;
	}
# invert the parents relation, and remember the nearest senior brother
      @children = ();		# the list of dependencies
      foreach ( my $i = 1; $i <= $VarNumber; $i ++  ) {
         $brother[$i] = ( @{$children[$VarParent[$i]]} )[-1];
         push @{$children[$VarParent[$i]]},  $i;
      }
# determine the number of columns
      my $ndepths = 0;
      foreach ( my $i = 0; $i <= $VarNumber; $i ++  ) {
         $ndepths = $depth[$i] if $depth[$i] > $ndepths;
      }
# find the heights (y-positions) of the nodes
# method: XheightStep___ calculates recursively the position of node $_[0]
#	The first leaf (node without children) it finds will be
#	assigned height 1.
#	At each depth, the highest position taken by a node is recorded in hmax
#	The first leaf sets this to 0 on its own depth, and to a small
#	number on all other depths, so as to allow other leaves to grow higher
#	Each node is checked to be positioned below the last position
#	taken on the applicable depth. Also, it is checked to be
#	below its immediately preceding brother ('brother'/'sister') node.
#	The position of a node with children (so a non-leaf) is
#	calculated from the positions of its children.
#	If this position is in conflict with the requirements that it
#	must be below hmax and below its senior brother, the entire
#	branch from this node is moved downward with an appropriate amount

      local @h = ();		# heights of the nodes
      local @hmax; 		# allowable maximum height for each depth
      my $small = -$VarNumber;	# some very small number
      XheightStep___(0);
	sub XheightStep___{	# get the y-position of node $i
	   my $i = shift;
	   my $itree = 0;
	   my ( $child1, $childn );
	   foreach my $j ( @{$children[$i]} ) {
	      $child1 = $j unless defined $child1;
	      $childn = $j;
	      next if $j <= $i;	# no backward references to avoid circles
	      XheightStep___($j);
	   }
	   my $y;		# my height
	   my $d = $depth[$i];
	   if ( $child1 ) {
	# take the middle of the extreme positions
	      $y = 0.5 * ( $h[$child1] + $h[$childn] );
	   } else {
	# initialise hmax if not done yet
	       unless ( scalar @hmax ) {
	         foreach ( my $j = 0; $j <= $ndepths; $j++ ) { $hmax[$j] = $small }
	         $hmax[$d] = 0;
	      }
	      $y = $hmax[$d] + 1;
	   }
	# get maximum value for this depth;
	# ensure the node is lower than its senior brother
	   my $dn = $hmax[$d] + 1;	# maximum height for this depth
	   foreach ( ( $brother[$i] ) ) { $dn = $h[$_] + 1 if $dn < $h[$_] + 1}
	   $h[$i] = $y;
	   XmoveBranchDown___( $i, $dn - $y ) if ( $dn > $y);
	# move the brother down if leaves on the same or earlier depth
	   my $sb = $i; my $sd = $d;	# a brother and its depth
	   my $hpb = $h[$i];		# parents depth
	   while ( 1 ) {
	      $sb = $brother[$sb];
	      last if $depth[$sb] >  $sd || @{$children[$sb]};
	      $h[$sb] = $hpb - 1;
	      $hpb = $h[$sb];
	      $sd = $depth[$sb];
	      $hmax[$sd] = $h[$sb] if $hmax[$sd] < $h[$sb];
	   }
	   $hmax[$d] = $h[$i];
	}
	sub XmoveBranchDown___{		# move node $i and its branch downward
	   my ( $i, $distance ) = @_;
	   $h[$i] += $distance;
	   $hmax[$depth[$i]] = $h[$i] if $h[$i] > $hmax[$depth[$i]];
	   foreach my $j ( @{$children[$i]} ) {
	       XmoveBranchDown___( $j, $distance);
	   }
	}
   my $tlw = $XMW -> Toplevel;
   $tlw -> withdraw;
   $tlw -> title("Dependency graph");
   my $frame = $tlw -> Frame(-relief=>'raised', -borderwidth=>2);
   $frame->pack(-side=>'top', -fill=>'x');
   ## file menu
   my $xTfile = $frame -> Menubutton(-text=>'File', -underline=>0, -tearoff => 0);
   $xTfile -> command( -label => 'postscript...',
                     -command => [ \&XEntry, 'a writable file', \$xpsfile,
                                   "Write postscript to file:\n",
                                   "enter postscript file title",
                                    [ sub{ my $ref = \$xpsfile;
                                          $XTW -> postscript( -file => $$ref ) }
                                    ]
                                 ] );
   $xTfile -> command( -label => 'close',
                     -command => sub{ $XTW -> toplevel -> withdraw } );
   $xTfile -> pack (-side => 'left' );

   ## View menu
   my $xTview = $frame -> Menubutton(-text=>'View', -underline => 0 );
   $xTview -> command( -label => 'Scale by 0.8',
                     -command => sub{ $xTscale *= 0.8;
                                      $XTW -> Subwidget("canvas") -> scale("all", 0, 0, 0.8, 0.8 );

                                      &XdependencyTree( "smaller" ) } );
   $xTview -> command( -label => 'Scale by 1.25',
                     -command => sub{ $xTscale *= 1.25;
                                      $XTW -> Subwidget("canvas") -> scale("all", 0, 0, 1.25, 1.25 );
                                      &XdependencyTree( "larger" ) } );
   $xTview -> checkbutton(-label => 'Pedigree format',
                       -variable => \$xTpedigree,
                        -command => [ \&XdependencyTree, 'redraw' ] );
   if ( $xTpedigree ) {
      $xTview -> checkbutton(-label => 'Hide arrows',
                          -variable => \$xThideArrows,
                           -command => [ \&XdependencyTree, 'hideArrows' ] );
   }
   $xTview -> pack (-side => 'left' );

   ## key
   $frame -> Button( -text => 'Key', -command => [ \&XdependencyTree, 'key' ] )
          -> pack (-side => 'right' );
   ## The graph
   $XTW = $tlw -> Scrolled('Canvas',
                                      ) -> pack( -expand => 1,-fill => 'both');
# for each node, determine the text and its width
# for each depth, determine the width of the column
      my @colW = ();
      foreach ( my $i = 0; $i <= $VarNumber; $i ++  ) {
         my $t = $VarNumber[$i];
         $t = '/mini-SMS' if $t eq '/';
         $t =~ s(.*[:/])();
         my $w = length( $t ) + 4;
         my $d = $depth[$i];
         $colW[$d] = $w if $w > $colW[$d];
      }
# make the x-positions of the nodes, accumulative
      my @colX = ( 0 );
      foreach ( my $i = 1; $i <= $ndepths; $i ++  ) {
         $colX[$i] = $colX[$i - 1] + ( $colW[$i - 1] + $xsep ) * $pixx;
      }
# loop over the nodes
      foreach ( my $i = 0; $i <= $VarNumber; $i ++  ) {
         my $t      = $VarNumber[$i];
         my $type   = $VAR_T{$t};
         my $status = $VAR_V{$t};
         if ( $VAR_state{$t} == 1 ) {
            $status = $STSGNF{suspended};
         }
         my $fg     = $XfgColor[$status];
         my $bg     = $XbgColor[$status];
            $t = 'mini-SMS' if $t eq '/';	# text to be shown
            $t =~ s(.*[:/])();
         my $d = $depth[$i];
         my $n = $h[$i] * ( 1 + $ysep ) * $pixy;
         my $s = $n + $pixy;
         my $w = $colX[$d];
         my $e = $w + $colW[$d] * $pixx;
# oder of plotting: bounding rectangle, arrows and lines, text, and Label
# the node rectangles
# A rectangle is created as a rectangle with text, with a Label placed
# over it. The Label is there because I (GC) failed to bind mouse-events
# to the rectangle. On the other hand, the rectangle plus text is there
# because the Label does not show on postscript
         $XTW -> createRectangle( $w, $n, $e, $s, -tags => "b$i" );
         if ( $i ) {
# the complete lines, not for the root node
            unless ( $xThideArrows ) {
               foreach ( @{$MyCOMPLETE[$i]} ) {
                  my $dp = $depth[$_];
                  my $yp = $h[$_] * ( 1 + $ysep ) * $pixy + 0.5 * $pixy;
                  my $xp = $colX[$dp] + $colW[$dp] * $pixx;
                  $XTW -> createLine ( $xp, $yp, $w, 0.5 * ( $n + $s ),
                                      -width => 3,
                                       -fill => 'yellow',
                                      -arrow => 'last',
                                       -tags => 'complete',
                                     );
               }
            }
# the parent/child relations, not for the root node
            my $p  = $VarParent[$i];
            my $dp = $depth[$p];
            my $yp = $h[$p] * ( 1 + $ysep ) * $pixy + 0.5 * $pixy;
            my $xp = $colX[$dp] + $colW[$dp] * $pixx;
            $XTW -> createLine ( $xp, $yp, $w, 0.5 * ( $n + $s ),
                                 -width => 2,
                                  -fill => 'green',
                            );
# the trigger lines, not for the root node
            unless ( $xThideArrows ) {
               foreach ( @{$MyTRIGGER[$i]} ) {
                  my $dp = $depth[$_];
                  my $yp = $h[$_] * ( 1 + $ysep ) * $pixy + 0.5 * $pixy;
                  my $xp = $colX[$dp] + $colW[$dp] * $pixx;
                  $XTW -> createLine ( $xp, $yp, $w, 0.5 * ( $n + $s ),
                                       -arrow => 'last',
                                        -tags => 'trigger',
                                     );
               }
            }
         }
# the nodes: foreground text
# not needed anymore in recent versions of Tk
#        $XTW -> createText($w, 0.5 * ( $n + $s ), -anchor => 'w', -text => $t, -tags => "f$i" );
# the nodes: the control button (a Label)
         $xTnode[$i] =  $XTW -> Label( -text => $t, -anchor => 'w' );
         $XTW -> createWindow( $w + 2, 0.5 * ( $n + $s ) + 1,
                               -width => $colW[$d] * $pixx - 2,
                              -height => $pixy - 1,
                              -anchor => 'w',
                              -window => $xTnode[$i] );
         if ( $type eq 'S' or $type eq 'T' ) {
            $XTW -> itemconfigure( "b$i", -fill => $bg );
            $XTW -> itemconfigure( "f$i", -fill => $fg );
            $xTnode[$i] -> configure( -foreground => $fg, -background => $bg);
            XbindNode( $xTnode[$i], $VarNumber[$i] );
         } else {
            my $ref = \$VAR_V{$VarNumber[$i]};
            $xTnode[$i] -> bind( '<Enter>' => [ sub{
				my ($w, $r, $i ) = @_;
				$xTnode[$i] -> configure( -text => $$r );
				$XTW -> itemconfigure( "f$i", -text => $$r );
						   }, $ref, $i ] );
            $xTnode[$i] -> bind( '<Leave>' => [ sub{
                        	my ($w, $t, $i ) = @_;
				$xTnode[$i] -> configure( -text => $t );
				$XTW -> itemconfigure( "f$i", -text => $t );
						   }, $t, $i ] );
         }
      }
  ## the legend
      my ( $bw, $bn, $be, $bs ) = $XTW -> bbox("all");
# 'Key'
      $bw -= $pixx * 11 + $pixx * 2 + 6;
      $XTW -> createText( $bw, $bn, -anchor => 'nw',
              -text => 'Key:', -tags => "key" );
# Lines and arrows
      $bn += $pixy + 3;
      unless ( $xThideArrows ) {
         $bn += $pixy;
         $XTW -> createLine ( $bw, $bn, $bw + $pixx * 5, $bn,
                              -arrow => 'last',
                               -tags => 'trigger',
                            );
         $XTW -> createText( $bw + $pixx * 5 + 10, $bn, -anchor => 'w',
                               -tags => 'trigger',
                               -text => 'trigger' );
      }
      $bn += $pixy;
      $XTW -> createLine ( $bw, $bn, $bw + $pixx * 5, $bn,
                           -width => 2,
                            -fill => 'green',
                         );
      $XTW -> createText( $bw + $pixx * 5 + 10, $bn, -anchor => 'w',
              -text => 'parent - child' );
      unless ( $xThideArrows ) {
         $bn += $pixy;
         $XTW -> createLine ( $bw, $bn, $bw + $pixx * 5, $bn,
                              -width => 3,
                               -fill => 'yellow',
                              -arrow => 'last',
                               -tags => 'complete',
                            );
         $XTW -> createText( $bw + $pixx * 5 + 10, $bn, -anchor => 'w',
                               -tags => 'complete',
                               -text => 'complete' );
      }
      $bn += $pixy * 0.5;
# Nodes (plus an indication of what happens when selected)
      my @selected = qw/s e l e c t e d h/;
      foreach my $stat ( 0 .. $#STSGNF ) {
         $XTW -> createRectangle( $bw, $bn, $bw + $pixx * 11, $bn + $pixy,
              -fill => $XbgColor[$stat] );
         $XTW -> createText( $bw, $bn + 0.5 * $pixy, -anchor => 'w',
              -text => $STSGNF[$stat], -fill => $XfgColor[$stat],  -tags => "text11" );
         $XTW -> createRectangle( $bw + $pixx * 11 + 6, $bn, $bw + $pixx * 11 + $pixx * 2 + 6, $bn + $pixy,
              -fill => $XfgColor[$stat] );
         $XTW -> createText( $bw + $pixx * (11+2*0.5) + 3, $bn + 0.5 * $pixy,
              -text => $selected[$stat], -fill => $XbgColor[$stat] );
         $bn += $pixy;
      }
# 'a variable'
      $XTW -> createRectangle( $bw, $bn, $bw + $pixx * 11, $bn + $pixy);
      $XTW -> createText( $bw, $bn + 0.5 * $pixy, -anchor => 'w',
              -text => 'a variable', -tags => "text11" );

  ## scale the initial widget
      $XTW -> Subwidget("canvas") -> scale("all", 0, 0, $xTscale, $xTscale );
   }

# this concludes the creation of the canvas. Now start its presentation..

   if ( $mode eq "smaller" || $mode eq "larger" || $mode eq "redraw" ) {
# truncate long strings (currently only in the tags = text11 ( i.e. in the key))
      foreach my $strl ( 11 ) {
         my $fits = $strl * $xTscale / 0.4;
         foreach ( $XTW -> find( "withtag", "text$strl" ) ) {
            $xTtext{$_} = $XTW -> itemcget( $_, -text) unless $xTtext{$_};
            $XTW -> itemconfigure( $_,
                 -text => substr( $xTtext{$_}, 0, $fits ) );
         }
      }
   }
# show the window, placed around the selected node or as per $mode
   my $i = defined( $xSelectedNode ) ? $VarNumber{$xSelectedNode} : 0;
   my $path = $VarNumber[$i];
   my $nstat;
   if ( $VAR_state{$path} == 1 ) {
      $nstat = $STSGNF{suspended};
   } else {
      $nstat = $VAR_V{$path};
   }
   my $i  = $VarNumber{$path};
   my $fg = $XfgColor[$nstat];
   my $bg = $XbgColor[$nstat];
   if ( $xSelectedNode eq $path ) {
      $fg = $XbgColor[$nstat];
      $bg = $XfgColor[$nstat];
   }
   $xTnode[$i] -> configure( -foreground => $fg, -background => $bg );
   $XTW -> itemconfigure( "b$i", -fill => $bg );
   $XTW -> itemconfigure( "f$i", -fill => $fg );
   $XTW -> toplevel -> deiconify;
   $XTW -> toplevel -> raise;
   my ( $w, $n, $e, $s ) = ( $XTW -> bbox("all") );
   $XTW -> configure( -scrollregion => [ $w, $n, $e, $s ] ) ;
   my ( $x, $y );
   if ( $mode eq 'key' ) {	# place the key to the top left
      my @wnse = $XTW->coords("key");
      $x = ( $wnse[0] - $w ) / ( $e - $w );
      $y = ( $wnse[1] - $n ) / ( $s - $n );
   } else {			# place the selected node in the centre
      my @wnse = $XTW->coords("b$i");
# if the Label version is used: my @xy = $XTW->coords("b$i");
#	and replace $wnse[2] + $wnse[0] by 2*$xy[0], etc
      $x = ( $wnse[2] + $wnse[0] - 2 * $w - $XTW -> cget(-width ) )
                    / ( 2 * ( $e - $w ) );
      $y = ( $wnse[3] + $wnse[1] - 2 * $n - $XTW -> cget(-height) )
                    / ( 2 * ( $s - $n ) );
   }
   $XTW -> Subwidget("canvas") -> xview('moveto', $x );
   $XTW -> Subwidget("canvas") -> yview('moveto', $y );
}
# ------------------------------------------------------------------------------
sub XEdit {
## XEdit: open an editor window for file, submit a command if OK
## synopsis: XEdit($File, $mode, $sub )
## $mode will be used to save the file (if -1, it will not be used)
## $sub will be submitted if the OK button is pressed
## author: Gerard Cats, 16 January 2001
   my ($file, $mode, $arrayref) = @_;
   my $info;
   my $window = $XMW -> Toplevel;
   $window->title("edit $file");
   my $saved = 0;
   my $f = $window -> Frame              -> pack(-side => 'top', -fill => 'x');
   $f -> Label(-text => "Filename:")     -> pack (-side => 'left', -anchor => 'w');
   $f -> Entry(-textvariable => \$file,) -> pack(-side => 'left', -anchor => 'w',
                                                 -fill => 'x',    -expand => 1);
   $f -> Button(-text => 'Quit', -command => sub { $window -> destroy } )
                                         -> pack(side => 'right');
   $window -> Label(-textvariable => \$info, -relief => 'ridge' )
                                         -> pack(side=> 'bottom', -fill => 'x');
   my $t = $window -> Scrolled("Text")   -> pack(-side => 'bottom',
                                                 -fill => 'both', -expand => 1);

   local(*FH);
   my $save = sub { $info = "trying to save '$file'";
                    $saved = 0;
                    if ( -s $file ) {
                         $window -> bell;
                         my $pressed =
                         $XMW->Dialog( -title => "$file: Question:",
                                       -text  => "Overwrite existing $file",
                                       -bitmap => 'question',
                                       -buttons => [ 'OK', 'Cancel' ])->Show;
                         return 0 unless ( $pressed eq 'OK');
                    }
                    unless ( open (FH, ">$file" ) )  {
                         $info = "Could not save $file: $!";
                         $window -> bell;
                         return 0;
                    }
                    $info = "Saving '$file'";
                    print FH $t -> get ("1.0", "end");
                    close(FH);
                    if ( $mode >= 0 ) {chmod $mode, $file};
                    $saved = 1;
                    $info = "Saved; press 'OK' to continue";
                    return 1;
                  };
   my $load = sub { $info = "Loading '$file'...";
                    unless ( open (FH, "<$file" ) ) {
                         $info = "Could not open $file: $!";
                         $window -> bell;
                         return 0;
                    }
                    $t -> delete ("1.0", "end");
                    while (<FH>) { $t -> insert("end", $_); }
                    close(FH);
                    $saved = 0;
                    $info = "'$file' loaded";
                  };
   my $sv = $f -> Button(-text => 'Save', -command => $save ) -> pack(side => 'right');
   my $ld = $f -> Button(-text => 'Load', -command => $load ) -> pack(side => 'right');
   $f -> Button(-text => 'OK',
                -command => sub { $sv -> invoke();
                                  return unless $saved;
                                  $window -> destroy;
# execute sub, if given
                                  if ( $arrayref ) {
                                     my ($sub, @args) = @$arrayref;
                                     &$sub(@args);
                                  }
                                }
         ) -> pack(side => 'right');
   $ld -> invoke();
}
# ------------------------------------------------------------------------------
sub XEntry {
# XEntry: window for user input
# synopsis: $ok = XEntry($type, \$value, $text, $title, [ \&sub, args ]);
# author: Gerard Cats, 8 January 2001
# $type = 'integer > value', (or <, or real), or text
# $text to appear in the window
# $title to become the title window
# sub to be executed when OK is pressed

#  cannot have more than 1 open at a time
   return 0 if $XawaitEntryOK;

   my ( $type, $scalarref, $text, $title, $arrayref ) = @_;
   my $val = $$scalarref;
   my $tl = $XMW->Toplevel();
   my $width = length( $$scalarref || " ");
   $width = 96 if ( $width > 96 );
   $width = 54 if ( $width < 54 );

   $tl->OnDestroy(sub { $XawaitEntryOK --; }) ; # if killed via window manager
   $tl->title("$SuiteList: $title");
   $tl->iconname("mXCdp input");
# text
   my $content = $tl -> Scrolled("Text", -width=> $width, -height => 10,
                       -scrollbars => 'oe' ) ->
                pack(-expand => 1, -fill => 'both');
   my $w = $content -> insert('end',
                "=====================================================\n" .
                "WARNING: mSMS will wait for you to press OK or Cancel\n" .
                "=====================================================\n" .
                                    "\n$text");
   $content -> windowCreate('end', -window => $w);

   my $entry = $content -> Entry(-width => $width, -textvariable => \$val );

   $w = $entry -> pack(-side=>'left');
   $content -> windowCreate('end', -window => $w);

   $w = $content -> insert('end',"\nPress OK when happy with the " .
                                   "displayed value\n(must be $type)\n");
   $content -> windowCreate('end', -window => $w);

   $content -> configure(-state => 'disabled');
# Reset button
   $tl->Button(-text=>"Reset", -command=>sub { $val = $$scalarref;
      }) ->pack(-side=>'right', -after => $content, -padx=>5, -pady=>5);
# Cancel button
   $tl->Button(-text=>"Cancel", -command=>sub { $tl->destroy();
      }) ->pack(-side=>'right', -after => $content, -padx=>5, -pady=>5);
# OK button

   my $OK = sub {  # define the callback to be invoked
# check user input is acceptable
         my $ok = 1;
# basic type
         if ($type =~ /int/ ) {
             $ok = 0 unless ( $val =~ /^[+-]?[0-9]+$/ );
         } elsif ( $type =~ /date/ ) {
             $ok = 0 unless isadate($val);
         } elsif ( $type =~ /real/ ) {
             $ok = 0 unless ( $val =~ /^[+-]?[0-9]*\.?[0-9]*$/ );
         } elsif ( $type =~ /full\s*path/ ) {
             $ok = 0 unless ( $val =~ /^\// );
         } elsif ( $type =~ /writable file/ ) {
             $ok = 0 unless ( -w $val ||
                   ( ! -e $val &&
                      -w ( dirname($val) || ( $val =~ '^/' ? '/' : '.' ) ) ) );
         } elsif ( $type =~ /identifier/ ) {
             $val =~ s/^\s*(.*?)\s*$/$1/; # remove initial and trailing white space
             $ok = 0 unless ( $val =~ /^[a-z_A-Z]+\w*$/ );
         }
# range (>, >=, <, <=, or simultaneous -note: 'AND', not 'OR')
         if ( $ok && $type =~ /(<=?)\s*([+-]?[0-9]*\.?[0-9]*)/) {
            my ($op, $limit) = ($1, $2);
            if ($op eq '<=' ) {
               $ok = 0 unless $val <= $limit;
            } else {
               $ok = 0 unless $val <  $limit;
            }
         }
         if ( $ok && $type =~ /(>=?)\s*([+-]?[0-9]*\.?[0-9]*)/) {
            my ($op, $limit) = ($1, $2);
            if ($op eq '>=' ) {
               $ok = 0 unless $val >= $limit;
            } else {
               $ok = 0 unless $val >  $limit;
            }
         }
         unless ( $ok ) {

           $XMW->Dialog(-title => "$SuiteList: Error:",
                         -text  => "$val is not $type",
                         -bitmap => 'error',
                         -buttons => [ 'OK' ])->Show;
            return 0;
         }

# set result
         $$scalarref = $val;

# destroy window
         $tl->destroy();

# execute sub, if given
         if ( $arrayref ) {
            my ($sub, @args) = @$arrayref;
            &$sub(@args);
         }

         return 1;
      };
   $tl->Button(-text=>"        OK        ",
               -foreground => "white",
               -background => "blue",
               -command => [ sub { return unless &$OK } ] )
         ->pack(-side=>'left', -fill => 'x', -after => $content, -padx=>5, -pady=>5);

# set the focus to the entry
   $entry -> focus;
   $entry -> icursor('end');
   $entry -> bind("<Return>", $OK);

# ring a bell, repeatedly if the user is asleep
   $tl -> bell;
   $tl -> repeat(30000, sub { $tl -> bell } );

# lock out further calls to myself
   $XawaitEntryOK ++;
}
# ------------------------------------------------------------------------------
sub XEnv {
# XEnv: allow the user to set/change an environment variable
# synopsis: XEnv(name) or XEnv()
# author: Gerard Cats, 8 January 2001
# if called with a valid name, request the value for that environment variable
# else, request the name and call again, but now with a name
  my $name = shift;
  my $value;
  if ( defined ($name) && $name =~ /^[a-z_A-Z]+\w*$/ ) {
      $value = $ENV{$name} || "";
      XEntry('text', \$value,
             "value of environment variable $name\n",
             "modify \$$name",
	     [ sub { my $ref = \$value;
		     $ENV{$name} = $$ref;
		     my $content = "\$ENV{'$name'}='$ENV{$name}'";
		     &WsendRequest('_ctrl/eval',\&WevalPL,$content);
	       } ]
            );
   } else {
      XEntry('an identifier',
             \$name,
             "after you entered the name of the variable,\n" .
             "a new window will ask you to enter its value.\n",
             "Enter name of environment variable",
	     [ sub { my $ref = \$name; XEnv($$ref); } ]
            );
   }
}
# ------------------------------------------------------------------------------
sub Xmeterchanges {
# Xmeterchanges: record, and where needed, display changes to the smsmeters
# synopsis: &Xmeterchanges
# author: Gerard Cats, 2 November 2001
# $xmeter{$name}[0]: the scale widget to display and change the meter value
# $xmeter{$name}[1]: the variable for the scale widget
# $xmeter{$name}[2]: value after previous call to Xmeterchanges
# $xmeter{$name}[3]: startvalue after previous call to Xmeterchanges
# $xmeter{$name}[4]: endvalue after previous call to Xmeterchanges
# the current trough colour corresponds to the value in $xmeter{$name}[2]
# more elegant would be to have a -command on $xmeter, but this is
# not recommended for efficiency
   return unless $xmon;
   for $path ( keys %METERS ) {
      for $meter ( keys %{$METERS{$path}} ) {
         my $name = "$path:$meter";
         my $val  = $VAR_V{$name};
         my ( $start, $end, $threshold ) = @{$METERS{$path}{$meter}};

         if ( $xmeter{$name}[2] == $xmeter{$name}[1] ) {
# no change by the user, but there may be a change from the scheduler
	    unless ( $start == $xmeter{$name}[3] and $end == $xmeter{$name}[4] ) {
	       $xmeter{$name}[0]->configure( -from => $start, -to => $end,
					     -tickinterval => $end - $start);
	       $xmeter{$name}[3] = $start;
	       $xmeter{$name}[4] = $end;
	    }
            unless ( $val == $xmeter{$name}[1] ) {
# adjust range if there is an excess
               if ( $val > $end ) {
                  $xmeter{$name}[0] -> configure( -to => $val,
                                       - tickinterval => $val - $start);
                  $xmeter{$name}[1] = $METERS{$path}{$meter}[1] = $val;
               }
               $xmeter{$name}[1] =  $val;
            }
         } else {
# the user changed something - take precedence over changes from the scheduler
            $val = $VAR_V{$name} = $xmeter{$name}[1];
         }
         my $prev = $xmeter{$name}[2];
         next if $val == $prev; # optimisation: avoid void actions
         $xmeter{$name}[2] = $val;

# change the trough colour if the threshold is crossed
         if ( $prev < $threshold && $threshold <= $val ) {
            $xmeter{$name}[0] -> configure(-troughcolor => "green");
         } elsif ( $prev >= $threshold && $threshold > $val ) { # by the user?
            $xmeter{$name}[0] -> configure(-troughcolor => $xtroughcolor );
         }
      }
   }
}
# ------------------------------------------------------------------------------
sub XVar {
# XVar: allow the user to set/change a variable
# synopsis: XVar(name) or XVar()
# author: Gerard Cats, 8 January 2001
# if called with a valid name, request the value for that  variable
# else, request the name and call again, but now  with a name
  my $name = shift;
  if ( defined ($name) && $name =~ /^[a-z_A-Z]+\w*$/ ) {
      XEntry('text', \$$name,
             "value of variable $name\n",
             "modify \$$name",
	     [ sub { my $content = "\$$name='$$name'";
		     &WsendRequest('_ctrl/eval',\&WevalPL,$content);
	       } ]
            );
   } else {
      XEntry('an identifier',
             \$name,
             "after you entered the name of the variable,\n" .
             "a new window will ask you to enter its value.\n",
             "Enter name of variable"
             , [ sub {  my $ref = \$name; XVar($$ref); } ]
            );
   }
}
# ------------------------------------------------------------------------------
sub XHLstdoutFiles {
# XHLstdoutFiles: make a list of (HARMONIE) stdout files, and show in the html window
# synopsis: &XHLstdoutFiles
# author: Gerard Cats, 7 February 2001
   my $prefix = "HL_";
   my $text;
   if ( defined ($ENV{STDOUT_PREFIX}) ) {
      $prefix = $ENV{STDOUT_PREFIX};
   }
   my @ls = ( <$prefix*>, <*/$prefix*>);
   if ( @ls ) {
      $text="";
      foreach ( @ls ) {
         $text .= "<a href=\"$_\">$_</a><br>";
      }
   } else {
      $text="no files match the prefix ($prefix)";
   }
   ShowText($text, $XMW);
}
# ------------------------------------------------------------------------------
sub Xrepeat {
# Xrepeat: write the text in a repeat node widget
# synopsis: Xrepeat($value, $path)
# author: Gerard Cats, 7 January 2001
   return unless $xmon;
   my ($path) = @_;
   if (exists $Xnode{$path} and exists $REPEAT{$path} ) {
      my ($rvar,$rstart,$rend,$rint) = split(/\s+/,$REPEAT{$path});
      my ($base, $text) = ($path =~ /^(.*)\/(.+)$/);
      $rvar = "$path:$rvar";
      if ($VAR_T{$rvar} eq 'D' ) {
         $text .= sprintf ": %8.8i", $VAR_V{$rvar};
      } elsif ($VAR_T{$rvar} eq 'I' && 0 <= $VAR_V{$rvar} && $VAR_V{$rvar} < 10) {
         $text .= ": 0$VAR_V{$rvar}";
      } else {
         $text .= ": $VAR_V{$rvar}";
      }
      my $len = length($text);
      $Xnode{$path}->configure(-text=>$text,-width=>$len);
   }
}
# ------------------------------------------------------------------------------
sub XnodeStC {
# XnodeStC: register a node status change in the graphical monitor
# synopsis: XnodeStC($path,$status[,$noac])
# author: Ole Vignes, 9 November 2000
   return unless $xmon;
   my($path,$status,$noac) = @_;
   my ($nstat, $item);
   return unless (exists $Xnode{$path});
   if ( $VAR_state{$path} == 1 ) {
      $nstat = $STSGNF{suspended};
   } else {
      $nstat = $STSGNF{$status};
   }
   my $i  = $VarNumber{$path};
   my $fg = $XfgColor[$nstat];
   my $bg = $XbgColor[$nstat];
   if ( $xSelectedNode eq $path ) {
      $fg = $XbgColor[$nstat];
      $bg = $XfgColor[$nstat];
   }
   $Xnode{$path}->configure(-background=>$bg, -foreground=>$fg);
   if ( Tk::Exists( $xTnode[$i] ) ) {
      $xTnode[$i] -> configure( -foreground => $fg, -background => $bg );
   }
   if ( Tk::Exists( $XTW ) ) {
      $XTW -> itemconfigure( "b$i", -fill => $bg );
      $XTW -> itemconfigure( "f$i", -fill => $fg );
   }

   return if $noac;

# Automatic open / close of families
   if ( $VAR_T{$path} eq 'S' && $path ne "/" ) {
      $_ = $path;
      my $depth = s(/)()g;
      if ( $xAutoCloseDepth[$depth] || $xAutoCloseDepth[0] > 0 ) {
         if ( &AllSameStatus($path,$STSGNF{'complete'}) or
	      &AllSameStatus($path,$STSGNF{'queued'}) ) {
	    $xtree->setmode($path,'close');
	    $xtree->close($path);
         } elsif ( $status eq 'submitted' or $status eq 'active' or $status eq 'aborted') {
	    $xtree->setmode($path,'open');
	    $xtree->open($path);
         }
      }
   }

# for the root only:
  if ( $path eq "/" ) {

# alarm if complete or aborted
     if ( $status eq "complete" or ($wrunning and $status eq "aborted" and not $alarmed_aborted) ) {
        $XMW -> bell;
        if ( Tk::Exists( $XnotifyLabel ) ) {
           $XnotifyLabel -> configure( -text => "mini-SMS became $status at\n$curlog",
                                 -background => $XbgColor[$nstat],
                                 -foreground => $XfgColor[$nstat],
                    );
           if ( $aborting ) {
              $XnotifyLabel_aborting -> configure( -text => "Some jobs are still running" );
              $XnotifyExitButton     -> configure(-state => "disabled") if $folo == 0;
           } else {
              $XnotifyLabel_aborting -> configure( -text => "" );
              $XnotifyExitButton     -> configure(-state => "normal") if $folo == 0;
           }
        } else {
           my $tl = $XMW -> Toplevel;
           $tl -> title("$SuiteList: report status");
           $tl -> geometry('400x180');
           my $f = $tl -> Frame -> pack(-side=>'bottom', -fill =>'x');

           $XnotifyLabel = $f -> Label( -text => "mini-SMS became $status at\n$curlog",
                                  -background => $XbgColor[$nstat],
                                  -foreground => $XfgColor[$nstat],
                    ) -> pack(-side=>'top', -padx=>5, -pady=>5);
           my $text = "";
           $text = "Allow running jobs to finish" if $status eq 'aborted';
           $XnotifyLabel_aborting = $f -> Label( -text => $text,
                    ) -> pack(-side=>'top', -padx=>5, -pady=>5);
           $f -> Button(-text=>"Close", -command=>sub { $tl->destroy() })
              -> pack(-side=>'right', -padx=>5, -pady=>5);
           if ( $folo == 0 ) {
	      my $prog = ( $status eq 'complete' ? 'mXCdp' : 'mSMS' );
              $XnotifyExitButton =
              $f -> Button(-text=>"Exit $prog", -command=>sub { &Xquit($prog); $tl->destroy() })
                 -> pack(-side=>'left', -expand => 1, -fill =>'x', -padx=>5, -pady=>5);
              $XnotifyExitButton->configure(-state => "disabled") if ( $status eq 'aborted' );
           }
        }
	$alarmed_aborted = 1 if ($status eq 'aborted');
     } else {			# status was changed, not to 'complete' or 'aborted'
# resumed after complete or abort?
        if ( Tk::Exists( $XnotifyLabel_aborting ) ) {
           $XnotifyLabel_aborting -> configure( -text => "but mini-SMS was re-activated" );
           $XnotifyExitButton -> configure(-state => "disabled") if (Tk::Exists($XnotifyExitButton) and $folo == 0);
        }
        # only warn again if we have been active in the meantime
        if ($wrunning and $status eq 'active') {
	   $alarmed_aborted = 0;
	   my $content = "\$mail_sent=0;\n";
	   WsendRequest('_ctrl/eval',\&WevalPL,$content);
	}
     }
# update control menu buttons
     if ( $folo == 0 ) {
        foreach (qw(queued shutdown halted)) {
           $item = $xmctrlQ  if /queued/;
           $item = $xmctrlSD if /shutdown/;
           $item = $xmctrlH  if /halted/;
           $item -> configure(-state=>"normal");
           $item -> configure(-state=>"disabled") if ($STSGNF{$_} == $VAR_V{"/"});
        }
     }
  }
}
# ------------------------------------------------------------------------------
sub Xupdate {
# Xupdate: handle pending X events and sleep for the specified time
# synopsis: Xupdate($sleep)  # $sleep is given in seconds
# author: Ole Vignes, 9 November 2000
   return unless $xmon;
   my $sleep = shift;
   my $sl    = $sleep;		# $sleep may be modified for auto-exiting

   my $xsleep = 0.25;           # seconds to sleep in X event loop
   my $mxev = 200;              # max no. of events to process before sleeping
   my $totev = 0;               # sum total of events during this invocation
   my $start = time;            # number of seconds since 01.01.1970
   my $now = 0;                 # force at least one pass
##   my $prevSRA = $start;	# previous call to SrunningActions
   if ($DEBUG > 5) { print DBFILE "Xupdate: entered with sleep = $sleep\n"; }

   # check open files for new content
   XtailFiles();

   # follow the checkpoint file
   readCKPF($CKPFILE,0,1,0);

# update notification label
   if ( $aborting != $Xaborting_prev ) {
      if ( Tk::Exists( $XnotifyLabel_aborting ) ) {
         if ( $VAR_V{"/"} == $STSGNF{complete} or $VAR_V{"/"} == $STSGNF{aborted} ) {
            if ( $VAR_V{"/"} == $STSGNF{aborted} && $aborting ) {
                  $XnotifyLabel_aborting -> configure( -text => "Some jobs are still running" );
               $XnotifyExitButton     -> configure(-state => "disabled") if $folo == 0;
            } else {
               $XnotifyLabel_aborting -> configure( -text => "" );
               $XnotifyExitButton     -> configure(-state => "normal") if $folo == 0;
            }
         }
      }
      $Xaborting_prev = $aborting;
   }

# start auto-exit timer if complete, or aborted after no further status changes
   $autox = 0;
   if ( defined($Exitafter) && $VAR_V{"/"} == $STSGNF{complete} ) {
      $sl = $Exitafter;
      $autox = 1;
   } elsif ( ( ! $aborting ) && defined($xautoabort) && $VAR_V{"/"} == $STSGNF{aborted} ){
      $sl = $xautoabort;
      $autox = 1;
   }
   if ($DEBUG > 5) { print DBFILE "Xupdate: to sleep $sl seconds\n"; }

# sleep, wait for user input if required, but keep on processing events
# this loop is also the auto-exit timer
   while ( $now < $start + $sl  || $XawaitEntryOK > 0) {
      my $nev = 0;
      while ( $xmon && $nev<$mxev && Tk->DoOneEvent(2) ) { $nev++; }
      $totev += $nev;
      if ($DEBUG > 10) { print DBFILE "Xupdate: processed $nev events\n"; }
      select(undef,undef,undef,$xsleep); # Sleep 250 millisec
      $now = time;
# but reset auto-exit timer if the user did do something
      if ($totev > 10) {
	 $autox = 0;
	 $last_activity = $now;
	 $sl = 0;
      }
   }

# record meter changes
##   &Xmeterchanges;

# check open files for new content
##   XtailFiles();

   if ($DEBUG > 5) { print DBFILE
      "Xupdate: exited after ",$now-$start," seconds, $totev events\n"; }
   if ($DEBUG > 1 and $autox) { print DBFILE
      "Xupdate: auto-exit activated, after ",$now-$start," seconds\n"; }
}
# ------------------------------------------------------------------------------
sub XfastUpdate {
# consume all pending events
   return unless $xmon;
   my $nev=0;
   my $mxev=10000;
   while ( $nev < $mxev && Tk->DoOneEvent(2) ) { $nev++; }
}
# ------------------------------------------------------------------------------
sub XtailFiles {
# XtailFiles: check open files for new content and display it
# synopsis: XtailFiles()
# author: Ole Vignes, 24 November 2000
   my ($file,$aref,$rotext,$line);
   local(*FH);
   while ( ($file,$aref) = each %Xtaildata ) {
      (*FH,$rotext) = @$aref;
      if ( Tk::Exists($rotext) ) { # $rotext is not destroyed
	    my ($y1,$y2) = $rotext->yview; # visible portion of file
	    while ($line = <FH>) {
	       $rotext->insert('end',$line);
	    }
	    # scroll to end only if at end before update
	 $rotext->yview('end') if ($y2 > 0.99999);
      } else {
	 close(FH);
	 delete $Xtaildata{$file};
      }
   }
}
# ------------------------------------------------------------------------------
sub Xpopup1 {
## Xpopup1: popup a menu of choices for families/tasks at mouse-1
## synopsis: Xpopup1($widget, $path )
## author: Gerard Cats, 21 November 2000
   my $w = shift;               # widget we were invoked from
   my $p = shift;		# path
   my $Ev = $w->XEvent;
   my ($j, $ns);
   my $status = $STSGNF[$VAR_V{$p}];
   my $state = $folo?"disabled":"normal";

# HELP files
   my $skw = $_mSMS_supportkw{$p} || basename($p);
   unless ( $isf = $_mSMS_supportfile{$p} ) {
      $isf = "$ENV{HL_SDOC}/support.html" if $ENV{HL_SDOC};
   }
   unless ( $lsf = $_mSMS_localsupportfile{$p} ) {
      $lsf = "$ENV{HL_SDOC}/localsupport.html" if $ENV{HL_SDOC};
   }

   my $url = $_mSMS_DocURL{$p} || "https://hirlam.org/UG/HL_Documentation";
   if ( $url =~ /\.html?$/i ){
      $url .= "#aborted" if ( $status eq "aborted" );
   }

   my $susp = -1;
   if (exists $Xnode{$p}) {

# do not allow tear-off to ensure the menu is reconfigured when invoked
      $xmpop = $XMW->Menu(-tearoff => 0);
      if ( $VAR_state{$p} == 1 ) {
         $susp = $VAR_V{$p};
         $ns = $STSGNF[$susp];
         $xmpop->add('command',-label=>"resume, to status $ns",
               -background => $XbgColor[$susp],
               -foreground => $XfgColor[$susp],
               -state => $state,
               -command=> [ \&XStC,"$p","$ns" ] );
      } else {
	 my $s = $STSGNF{suspended};
         $xmpop->add('command',-label=>"suspend",
               -background => $XbgColor[$s],
               -foreground => $XfgColor[$s],
               -state => $state,
               -command=> [ \&XStC,"$p","suspended" ] );
      }

# the cascading menu for assistance (this may be torn off)
      $xmpopDoc = $xmpop -> Menu(-title => "$SuiteList: $p: Assistance");
      $xmpopDoc -> add('command', -label => 'Local Support',
                    -command=> [ \&XShowSupport, $lsf, $skw ] );
      $xmpopDoc -> add('command', -label => 'General Support',
                    -command=> [ \&XShowSupport, $isf, $skw ] );
      if ( $status eq "aborted" ) {
         $xmpopDoc -> add('command', -label => 'Documentation',
                       -background => $XbgColor[$VAR_V{"$p"}],
                       -foreground => $XfgColor[$VAR_V{"$p"}],
                       -command=> [ \&ShowFile, $url, $XMW ] );
      } else {
         $xmpopDoc -> add('command', -label => 'Documentation',
                       -command=> [ \&ShowFile, $url, $XMW ] );
      }

      $xmpop->add('cascade',-label=>"HELP", -menu => $xmpopDoc);

# (re)q option if this is a family
      if ( $VAR_T{$p} eq 'S' ) {
	 my $url = '_ctrl/set?t=' . $p . '&s=9';
         $xmpop->add('command',-label=>"(re-)queue all",
                               -state => $state,
                               -command=> [ \&WsendRequest, $url, \&WevalPL ] );
# kill or (re)submit option if there is a smscmd
      } elsif ( $VAR_T{$p} eq 'T' ) {
	 if ( $VAR_V{$p} == $STSGNF{active} ) {
	    my $url = '_kill?t=' . $p;
	    $xmpop->add('command',-label=>"kill job",
			-state => $state,
			-command=> [ \&WsendRequest, $url, \&WevalPL ] );
	 } elsif ( $VAR_V{$p} != $STSGNF{submitted} ) {
	    $xmpop->add('command',-label=>"submit job",
			-state => $state,
			-command=> [ \&XSubmit,"$p",0 ] );
	 }
      }
# the cascading menu to change statusses
      $xmpopStC = $xmpop -> Menu(-tearoff => 0);
      my $lstate;
      for $j (0 .. $#STSGNF ) {
         $ns = $STSGNF[$j];
         if ( $j == $VAR_V{$p} || $j == $susp || ( $susp >= 0 && $ns eq "suspended" ) ) {
            $lstate = "disabled";
         } else {
            $lstate = $state;
         }
         if ( $ns eq "halted" || $ns eq "shutdown" ) {
            $xmpopStC->add('command',-label=>"$ns",
			-state=>$lstate,
			-command=> [ \&XStC,"$p","$ns" ] ) if ($p eq "/");
         } else {
            $xmpopStC->add('command',-label=>"$ns",
			-state=>$lstate,
			-command=> [ \&XStC,"$p","$ns" ] );
         }
      }

      $xmpop->add('cascade',-label=>"Change status to ...",
                            -state => $state,
                            -menu => $xmpopStC);

# modify `repeat' variables
      if ( exists($REPEAT{$p}) && $VAR_T{$p} ne 'C' && $VAR_T{$p} ne 'E' ) {
         my ($rvar,@values) = split(' ',$REPEAT{$p});
         my @names = ( "start value", "stop value", "increment");
         my $var = "$p:$rvar";
         my $type = 'an integer';
         $type = 'a date' if ( $VAR_T{$var} eq 'D');
         $xmpop->add('command',-label=>"change loop variable ($rvar)",
		     -state=>$state,
                     -command=> [ \&XEntry, $type, \$VAR_V{$var},
                                  "$var:\n", "modify $var"
                                  , [ sub { my $content = "\$VAR_V{'$var'}='$VAR_V{$var}'\n" .
						"\$ret=&Srepeat('$p',-1)";
					    &WsendRequest('_ctrl/eval',\&WevalPL,$content); } ]
                                ]
                    );
         $xmpopLCM = $xmpop -> Menu(-tearoff => 0); # loop control menu

         foreach my $i ( 0..2 ) {
            $type = 'an integer > 0' if ($i == 2);
            $xmpopLCM->add('command',-label=>$names[$i],
			   -command=> [ \&XEntry, $type, \$values[$i],
					"$var:\n", "modify $var"
					, [ sub {
					   $REPEAT{$p} = "$rvar $values[0] $values[1] $values[2]";
					   my $content = "\$REPEAT{'$p'}='$REPEAT{$p}'";
					   &WsendRequest('_ctrl/eval',\&WevalPL,$content); }
					  ]
				      ]
			   );
         }
         $xmpop->add('cascade',-label=>"Change loop control (unsafe!)",
                               -menu => $xmpopLCM,
                               -state => $state);
      }

# post the menu
      $xmpop->Post($Ev->X,$Ev->Y);
   }
}
# ------------------------------------------------------------------------------
sub Xpopup3 {
## Xpopup3: popup a menu of choices for families/tasks at mouse-3
## synopsis: Xpopup3($widget, $path )
## author: Ole Vignes, 17 November 2000
   my $w = shift;               # widget we were invoked from
   my $Ev = $w->XEvent;
   my $path = shift;		# the path
   if (exists $Xnode{$path}) {
      $xmpop = $XMW->Menu(-tearoff => 0);
      if ($VAR_T{$path} eq 'T') {
	 $xmpop->add('command',-label=>'View jobfile',
                        -command=>[ sub { XviewFileI($path,0,0) } ] );
	 $xmpop->add('command',-label=>'View logfile',
                        -command=>[ sub { XviewFileI($path,1,0) } ] );
      }
      $xcpath = $path;
      $xmpop->add('command',-label=>'View variables',
                  -command=>[ sub { XviewVars($xcpath) } ] );
      $xmpop->Post($Ev->X,$Ev->Y);
   }
}
# ------------------------------------------------------------------------------
sub XselectNode {
## XselectNode: (de)select a node
## synopsis: XselectNode($widget, $path )
## author: Gerard Cats, 18 December 2001
   my $path = shift;		# widget we were invoked from, or path
   if ( ref( $path ) ) {	# assume it is widget if it is a reference
      my $w = $path;
      $path = shift;		# and then this is the path, if given
      unless ( defined($path) ) {	# else: derive from where clicked
         my $Ev = $w->XEvent;
         $path = $w->GetNearest($w->y + $Ev->y);
      }
   }
# (de)colour the (de)selected node:
   my $setcol = sub { my $path = shift;
                      my $scheme = shift;
                      my $nstat = $VAR_V{$path};
                      if ( $VAR_state{$path} == 1 ) {
                         $nstat = $STSGNF{suspended};
                      }
                      my $bg = $XfgColor[$nstat];
                      my $fg = $XbgColor[$nstat];
                      if ( $scheme eq 'normal' ) {
                        $fg = $XfgColor[$nstat];
                        $bg = $XbgColor[$nstat];
                      }
                      my $i = $VarNumber{$path};
                      if ( Tk::Exists( $xTnode[$i] ) ) {
                         $xTnode[$i] -> configure( -foreground => $fg, -background => $bg );
                      }
                      if ( Tk::Exists( $XTW ) ) {
                         $XTW -> itemconfigure( "b$i", -fill => $bg );
                         $XTW -> itemconfigure( "f$i", -fill => $fg );
                      }
                      return unless Tk::Exists( $Xnode{$path} );
                      $Xnode{$path} -> configure ( -foreground =>$fg,
                                                   -background =>$bg )
                    };
# configure the buttons for the selected node
   my $ablbut = sub { my $state = shift;
                      foreach ( $xselNode -> children() ) {
                         if ( $_ -> class() eq 'Button' ) {
                            $_ -> destroy();
                         }
                      }
                      return if $state eq 'disabled';
                      if ( $VAR_T{$path} eq 'T' ) {
                         $xselNode -> Button (
                            -command =>[ sub { XviewFileI($path,1,1) } ],
                            -text    => "Output...",
                          ) -> pack ( -side => 'left' );
                         $xselNode -> Button (
                            -command =>[ sub { XviewFileI($path,0,1) } ],
                            -text    => "Script...",
                          ) -> pack ( -side => 'left' );
                      }
                      $xselNode -> Button (
                         -command => \&XdependencyTree,
                         -text    => "Triggers...",
                       ) -> pack ( -side => 'left' );
                      $xselNode -> Button (
                         -command =>[ sub {XviewVars($path) } ],
                         -text    => "Info...",
                       ) -> pack ( -side => 'left' );
                    };
   if (exists $Xnode{$path}) {
# if this node was already selected, de-select it
      if ( $xSelectedNode eq $path ) {
         $xSelectedNode = undef;
         &$setcol( $path, 'normal');
         &$ablbut ( 'disabled');
      } else {
# de-select a previously selected node
         &$setcol( $xSelectedNode, 'normal') if ( $xSelectedNode );
# select the node
         $xSelectedNode = $path;
         &$setcol( $path, 'invert');
         &$ablbut ( 'normal');
      }
   }
}
# ------------------------------------------------------------------------------

=head1 NAME

XShowSupport - display support information from an html file

=head1 SYNOPSIS

XShowSupport($SupportInfoFile, $keyword );

=head1 DESCRIPTION

This routine reads file $SupportInfoFile and
thene extracts the information between keyword $keyword
and the next keyword. It also extracts the <address>-es
between keyword $keyword and the first keyword after
the first address. It does the same for keyword "general_support".
The extracted information is rudimentarily formatted and displayed.

A keyword in the file is recognised only if it is in a name anchor
(<a name="keyword">). If a keyword cannot be found, an alias
is looked for. The format of a specification is

	alias "$kw_req" = "$kw_in_file"

where kw_req is the keyword you ask for, $kw_in_file is
what can be found in the file.
(Note: quotes and the like are significant in the string).
This string may appear anywhere in the file. If you do not
want it seen by a browser, put it inside an html comment.
Aliases may be `chainded', but chains must be progressively
ordered within the file. So the first alias may appear
anywhere, but if this alias is to a second alias, the second
alias must be after the first. This ordering requirement
inhibits circular aliases.

The addresses are assumed to be those of contact persons
for those parts of the system that are identified by the
keyword.

A typical format of the SupportInfo file is:

	<html>
	<body>
	<a name="General_Support"></a>
	General support for the HARMONIE system is available
	from
	<address>Gerard,<br>tel +12,<br>e-mail:gerard@dotcom</address>
	<a name="systemtest"></a>
	<!-- alias "test" = "systemtest" -->
	<!-- alias "systest" = "test" but this should preceed the previous line-->
	<H2>Test the system</H2>
	If you try to test a complicated system, you cannot do without
	an e-mail to the contact person.
	<a name="systemrun"></a>
	<h2>Run the system</h2>
	If you run the system, make sure you have tested it. The
	test must be supported by the support contact.
	<address>Gerard,<br>tel +12,<br>e-mail:gerard@dotcom</address>
	who, during holidays, is backed up by
	<address>Gerard also,<br>tel +12,<br>e-mail:gerard@dotcom</address>
	</body>
	</html>

try this file, assuming it is called C<ctext.html>, by typing:

	XShowSupport("ctext.html", "systest");

	XShowSupport("ctext.html", "systemrun");

Because the aliases are in the wrong order, the first of these
will not work. Then change the order of the two aliases, and try
again....

=head1 AUTHOR

Gerard Cats, 3 January 2001

=cut

#` (emacs highlighting is confused by the pod stuff)

sub XShowSupport {
## XShowSupport: Display support information, directed by a keyword
## synopsis: XShowSupport($supportfile, $keyword)
## author: Gerard Cats, 3 January 2001
   my ($file, $keyword) = @_;
   if (not $file) {
      my $pressed =
      $XMW->Dialog(-title => "$SuiteList: HL_SDOC not set:",
                -text  => "No support file title given. ".
                          "Default location is in \$HL_SDOC but HL_SDOC ".
                          "was not set. You may set HL_SDOC and try again.",
                -bitmap => 'error',
                -buttons => [ 'Help', 'set HL_SDOC', 'Cancel' ]) -> Show ;
      XEnv("HL_SDOC") if ( $pressed eq 'set HL_SDOC');
      XhelpHelp("Support") if ( $pressed eq 'Help');
      return 0;
   }
   if (not -s $file) {
      $XMW->Dialog(-title => "$SuiteList: Error:",
                -text  => "Cannot read support file $file",
                -bitmap => 'error',
                -buttons => [ 'OK' ])->Show;
      return 0;
   }
   if (not open(FILE, "<$file") ) {
      $XMW->Dialog(-title => "$SuiteList: Error:",
                -text  => "Cannot open support file $file",
                -bitmap => 'error',
                -buttons => [ 'OK' ])->Show;
      return 0;
   }

   my $out = ""; # output accumulator
   my $text;

# read the file in full
   local $_ = join("",<FILE>);
   close(FILE);

KEYWORD:
   for my $kw ( $keyword, "General_Support") {
      my $gs = ( $kw eq "General_Support" );
      my $alias = "";	# alias to the current keyword
      my @aliases = ();	# list of aliases to the keyword
# scan until the keyword is found
ALIAS:
      my ($tail) = /<\s*a\s+name="$kw"\s*>(.*)/si;
      $tail || do {
# not found - try alias
         if ( /alias\s+"$kw"\s*=\s*"(.+?)"/gis ) {
# (in here, the g in gis is to enforce the ordering of aliases;
#  if you remove the g, the code below still detects circularity)
            $alias = $1;
            if ( grep /^$kw $/, @aliases ) {
               $out .="\ncircular alias $alias in file $file\n";
               $out .= "\taliases inspected:\n\t@aliases\n" if ( @aliases );
               next KEYWORD;
            }
            push @aliases, "$kw ";
            $kw = $alias;
            goto ALIAS;
         }
         $out .= "\nkeyword $kw not found in support file $file\n";
         $out .= "\taliases inspected:\n\t@aliases\n" if ( @aliases );
         next KEYWORD;
      };

# remove the initial </a> (left over from the keyword match)
      $tail =~ s/<\/a>//i;

      if ( $gs ) {
         $out .= "<hr>";
         $out .= "<H1>General support and information</H1>";
      }

# extract text to be displayed
      ($text) = ( $tail =~ /(.*?)(<\s*a\s+name|<\/?address|$)/si);
# add to accumulator
      $out .= "<H5>Description</H5>";
      $out .= $text;

# extract addresses to be displayed
      ($text) = ( $tail =~ /(<\s*address>.*?)(?:<a name=|$)/si);
# add to accumulator
      if ( $text ) {
         $out .= "<h5>Contact Person</h5>$text";
      } else {
         $out .= "no contact person listed\n";
      }
   }

# display
   ShowText($out, $XMW);
}
# ------------------------------------------------------------------------------
sub XStC {
## XStC: change status by user interaction; parents become 'unknown'
## synopsis: XStC($Path, $NewS)
## author: Gerard Cats, 21 November 2000
   return unless $xmon;
   my ( $Path, $NewS ) = @_;
   my $OldS = $VAR_state{$Path};
   my $url = '_ctrl/set?t=' . $Path . '&s=' . $STSGNF{$NewS};
   WsendRequest($url,\&WevalPL);
   if ( $VAR_T{$Path} eq 'T' and $NewS eq 'queued' and $OldS == 0 ) {
      XnewManualSubmit($Path);
   }
}
# ------------------------------------------------------------------------------
sub XSubmit {
## XSubmit: submit job for task $Task
## synopsis: XSubmit($Task,$level)
## author: Gerard Cats, 16 January 2001
   return unless $wrunning;
   my($Task,$level) = @_;
   $smscmd{$Task} = '' if ($level == 0);
   if ( $smscmd{$Task} ) {
##      my $pressed = $XMW->Dialog(-title => "$SuiteList: submit $Task?",
##                   -text  => "submit $Task with command\n$smscmd{$Task}",
##                   -bitmap => 'question',
##                   -buttons => [ 'OK', 'Cancel' ])->Show;
      my $pressed = 'OK';
      if ( $pressed eq 'OK' ) {
         foreach ( qw/active submitted/ ) {
            if ( $_ eq $STSGNF[$VAR_V{$Task}] ) {
               $XMW -> bell;
               $XMW->Dialog(-title => "$SuiteList: Error:",
                         -text  => "Cannot submit $Task\nbecause it is already $_",
                         -bitmap => 'error',
                         -buttons => [ 'OK' ])->Show;
               return;
            }
         }
	 XnewManualSubmit($Task);
	 if ( Jsubmit($Task,1,1) ) {
	    $smscmd{$Task} = '';
         } else {
	    $XMW->Dialog(-title => "$SuiteList: Internal error:",
			 -text  => "Cannot submit $Task, please try again",
			 -bitmap => 'error',
			 -buttons => [ 'OK' ])->Show;
	    delete $Manually_submitted{$Task};
	    &XshowEmoticon($Task,$VAR_V{$Task});
	 }
      }
   } else {
      if ( Jsubmit($Task,0,1) ) {
	 my $content = "\$smscmd\{'$Task'\}\n";
	 &WsendRequest('_eval',\&WevalPL,$content);
         XSubmit($Task,1);
      } else {
         $XMW->Dialog(-title => "$SuiteList: Internal error:",
		      -text  => "Could not submit $Task, please try again",
		      -bitmap => 'error',
		      -buttons => [ 'OK' ])->Show;
      }
   }
}
# ------------------------------------------------------------------------------
sub XviewFile {
## XviewFile: view a text file in a separate window
## synopsis: XviewFile($file,$tail)  # refresh continuously if $tail
## author: Ole Vignes, 14 November 2000
   my ($file,$tail,$title) = @_;
   my $is_cmd = 0;
   $is_cmd++ while ($file =~ m/ /g);
   local(*FH);
   my $rotext;
   if (not $is_cmd and not -r $file) {

# try an earlier file
      $_ = $file;
TRY:  while ( s/[2-9]$/$& - 1/e ) {
         if ( -s $_ ) {
            my $base = basename( $_ );
            return 0 if ( $XMW->Dialog(-title => "$SuiteList: Warning:",
                  -text  => "Cannot read $file",
                 -bitmap => 'warning',
                -buttons => [ 'Cancel', "show $base instead" ])->Show eq 'Cancel' );
            $file = $_;
            last TRY;
         }
      }
      if (not -r $file) {
         $XMW->Dialog(-title => "$SuiteList: Error:",
                      -text  => "Cannot read $file",
                     -bitmap => 'error',
                    -buttons => [ 'OK' ])->Show;
         return 0;
      }
   }
   if (not $is_cmd and not -s $file and not $tail) {
      $XMW->Dialog(-title => "$SuiteList: Empty file:",
                -text  => "$file is empty",
                -bitmap => 'info',
                -buttons => [ 'OK' ])->Show;
      return 0;
   }
   $title  = $title || $file;
   if (exists $Xtaildata{$file}) {
      my $aref = $Xtaildata{$file};
      (*FH,$rotext) = @$aref;
      if ( Tk::Exists($rotext) ) {
	 $rotext->toplevel->deiconify;
	 $rotext->toplevel->raise;
	 return 0;
      } else {
	 close(FH);
	 delete $Xtaildata{$file};
      }
   }
   my $tl = $XMW->Toplevel();
   $tl->title("$SuiteList: $title");
   $tl->iconname("mXCdp file");
   $tl->geometry($xvgeometry);
   $tl->bind('<Configure>'=>[ sub{ my $w=shift; if (ref($w) eq 'Tk::Toplevel') {
				   $xvgeometry = sprintf "%dx%d+%d+%d",
				   $w->Width,$w->Height,$w->x,$w->y; } } ] );
   $tl->OnDestroy( sub {
       if (exists $XsearchData{$file}) {
	   $XsearchData{$file}[0]->destroy;
	   delete $XsearchData{$file};
      }
   } );
   $rotext = $tl->Scrolled("ROText", -scrollbars=>'oe',-background=>'white');
   $rotext->pack(-expand=>1, -fill=>'both', -padx=>5, -pady=>5);
   my $fb = $tl->Frame(-relief=>'flat')->pack(-side=>'bottom',-fill=>'x');
   $fb->Button(-text=>'Top',-command=>sub { $rotext->yview('moveto',0) })->pack(-side=>'left',-padx=>8,-pady=>3);
   $fb->Button(-text=>'Bottom',-command=>sub { $rotext->yview('moveto',1) })->pack(-side=>'left',-padx=>8,-pady=>3);
   $fb->Button(-text=>'PgUp',-command=>sub { $rotext->yview('scroll',-1,'pages') })->pack(-side=>'left',-padx=>8,-pady=>3);
   $fb->Button(-text=>'PgDn',-command=>sub { $rotext->yview('scroll',1,'pages') })->pack(-side=>'left',-padx=>8,-pady=>3);
   $fb->Button(-text=>'Search...',-command=>[ \&XsetupSearch, $rotext, $file ])->pack(-side=>'left',-padx=>8,-pady=>3);
   $fb->Button(-text=>'Close',-command=>sub { $xvgeometry = $tl->geometry; $tl->destroy() })->pack(-side=>'right',-padx=>8,-pady=>3);
   if ( open(FH,"$file") ) {
      FH->autoflush(1);
      FH->blocking(0);
      if ($tail) {
	 # save filehandle and textwidget reference
	 $Xtaildata{$file} = [ *FH, $rotext ];
      }
      while( my $line = <FH> ) {
	 $rotext->insert('end', $line);
      }
      close(FH) unless $tail;
   } else {
      my $error = $!;
      $XMW->Dialog(-title => "$SuiteList: Error:",
		   -text  => "Failed on '$file': $error",
		   -bitmap => 'error',
		   -buttons => [ 'OK' ])->Show;
   }
}
# ------------------------------------------------------------------------------
sub XviewFileI {
## XviewFileI:  Interface between path variable and XviewFile
## synopsis: XviewFileI($path,$type,$all)
## $type=0 for jobfile, =1 for output (to be tailed)
## author: Gerard Cats, 22 March 2002
## The pupose of this interface is to provide reasonable default file titles
## Normally, file titles will be derived from variables xjobfile ($type=0) or
## xoutfile ($type=1). But these variables are not always set, in particular
## in case this is a follow run. In such case the default file title will be
## tried. The default is $path.job$SMSTRYNO, $path.$SMSTRYNO, resp., with the
## initial slash in $path removed (so in the current working directory).
## If SMSTRYNO is not available, 2 and 1 will be tried.
   my ( $path, $type, $all ) = @_;
   ## Must ask the server for some (dynamic) info here
   if ($wrunning) {
      my $content = "\$SMSTRYNO\{'$path'\}\n"
	  . "\$xjobfile\{'$path'\}\n" . "\$xoutfile\{'$path'\}\n"
	  . "\$VIEW_CMD\{'$path'\}\n";
      &WsendRequest('_eval',\&WevalPL,$content);
      delete $VIEW_CMD{$path} unless ($VIEW_CMD{$path});  #Remove empty string
   }
   my($file,$smstryno,$str,$pre,$suf) = (0,$SMSTRYNO{$path} || 2,"","","");
   my $joboutdir = $ENV{JOBOUTDIR} or "";
   $joboutdir .= '/' if ( $joboutdir and substr($joboutdir,-1) ne '/' );
   if ( $type == 0 ) {
      $suf = "-q";
      $file = $xjobfile{$path} . $suf;
      $str = "job";
   } else {
      $file = $xoutfile{$path};
      $pre = $joboutdir;
   }
   if ( $all and $smstryno > 1 ) {
      # Create a popup menu of all the SMSTRYNO files
      my @list = ();
      for (my $i=$smstryno; $i>0; $i--) {
	 my $f = $file;
	 $f =~ s/$smstryno$suf$/$i$suf/ if ($i < $smstryno);
	 if ( -r $f ) {
	    push @list, $f;
	 } elsif ( exists $VIEW_CMD{$path} and $VAR_V{$path} == $STSGNF{'active'} ) {
	    push @list, $VIEW_CMD{$path};
	 }
      }
      if ($#list > 0) {
	 $xmpop = $XMW->Menu(-tearoff => 0);
	 for my $f (@list) {
	    my $label = ( -r $f ? basename($f) : 'Running job' );
	    $xmpop->add('command',-label=>$label,
			-background => $XdefBgColor,
                        -command=>[ sub { XviewFile($f,$type) } ] );
	 }
	 my $ev = $xselNode->XEvent;
	 $xmpop->Post($ev->X,$ev->Y);
	 return;
      }
   }
   if ( not -r $file and exists $VIEW_CMD{$path} and $VAR_V{$path} == $STSGNF{'active'} ) {
      $file = $VIEW_CMD{$path};
   }
   unless ( $file ) {
      $path =~ s|^/||;
      while ( not -s $file and $smstryno > 0 ) {
	 $file = "$pre$path.$str$smstryno$suf";
	 $smstryno --;
      }
   }
   XviewFile($file, $type);
}
# ------------------------------------------------------------------------------
sub XsetupSearch {
## XsetupSearch: setup a search dialog window
## synopsis: XsetupSearch($widget,$file)
## author: Ole Vignes, 24 October 2001
## $widget must be a (RO)Text widget reference
   my ($w,$file) = @_;
   my ($search,$case,$regexp) = ('','-nocase','');
   my $tl;
   return unless (Tk::Exists($w));
   if (exists $XsearchData{$file}) {
       $tl = $XsearchData{$file}[0];
       $tl->deiconify;
       $tl->raise;
       return 0;
   }
   $search = $xlast_search if defined($xlast_search);
   $w->tagConfigure('match',foreground=>'white',-background=>'red');
   $tl = $XMW->Toplevel();
   $XsearchData{$file} = [ $tl, '0.0', 0 ];  #toplevel,position,length
   $tl->title("Search:");
   $tl->iconname("mXCdp search");
   $tl->OnDestroy(sub {delete $XsearchData{$file}; $xlast_search = $search; $w->tagDelete('match');});
   my @pad = ('-padx',5,'-pady',5);
   my $ft = $tl->Frame()->pack(-side=>'top',-fill=>'x',@pad);
   my $fm = $tl->Frame()->pack(-side=>'top',-fill=>'x',@pad);
   my $fb = $tl->Frame()->pack(-side=>'bottom',-fill=>'x',@pad);
   my $l = $ft->Label(-text=>'Search for: ')->pack(-side=>'left');
   my $e = $ft->Entry(-textvariable=>\$search)->pack(-side=>'left',-expand=>1,-fill=>'x');
   my $bmc = $fm->Checkbutton(-text=>'Case sensitive',
			      -variable=>\$case,
			      -onvalue=>'',-offvalue=>'-nocase',
			      )->pack(-side=>'left');
   my $bmr = $fm->Checkbutton(-text=>'Regular expression',
			      -variable=>\$regexp,
			      -onvalue=>'-regexp',-offvalue=>'',
			      )->pack(-side=>'right');
   my $bbf = $fb->Button(-text=>'Forwards',
			 -command=>[\&XdoSearch,$w,$file,\$search,'-forwards',\$case,\$regexp])->pack(-side=>'left');
   my $bbb = $fb->Button(-text=>'Backwards',
			 -command=>[\&XdoSearch,$w,$file,\$search,'-backwards',\$case,\$regexp])->pack(-side=>'left');
   my $bbc = $fb->Button(-text=>'Close',
			 -command=>sub {$xsgeometry=$tl->geometry;$tl->destroy;})->pack(-side=>'right');
   # find a reasonable placement of the window
   if (defined $xsgeometry) {
       $tl->geometry($xsgeometry);
   } else {
       $tl->geometry("+250+250");
   }
}
# ------------------------------------------------------------------------------
sub XdoSearch {
## XdoSearch: search a file for a text string
## synopsis: XdoSearch($widget,$file,$pattern,$dir,$case,$regexp))
## author: Ole Vignes, 24 October 2001
    my($w,$file,$rsearch,$dir,$rcase,$rregexp) = @_;
    my($end,$pos,$len,$newpos,$newlen,@args);

    return unless ( Tk::Exists($w) and exists $XsearchData{$file} );

    $pos = $XsearchData{$file}[1];
    $len = $XsearchData{$file}[2];
    $w->tagRemove('match',$pos,"$pos + $len c");
    if ( $dir eq '-forwards' ) {
	$pos = "$pos + 1 char";
    } else {
	$pos = "$pos - 1 char";
    }
    for ($dir,$$rcase,$$rregexp,'-count',\$newlen,'--',$$rsearch,$pos) {
	push @args,$_ if ($_ ne '');
    }
    $newpos = $w->search(@args);
    if ($newpos ne '') {
	$w->tagAdd('match',$newpos,"$newpos + $newlen c");
	$w->see($newpos);
	$XsearchData{$file}[1] = $newpos;
	$XsearchData{$file}[2] = $newlen;
    } else {
	$XMW->Dialog(-title=>'Not found!',
		     -text=>"No match for: '$$rsearch'",
		     -bitmap=>'info',
		     -buttons=>[ 'OK' ])->Show;
    }
}
# ------------------------------------------------------------------------------
sub XviewVars {
## XviewVars: view (some) internal variables for a family or task
## synopsis: XviewVars($path)
## author: Ole Vignes, 13 November 2000
   return unless $xmon;
   my $path = shift;
   my ($hash,$key,$val);
   my $tl = $XMW->Toplevel();
   $tl->title("$SuiteList: $path");
   $tl->geometry($xvgeometry);
   $tl->iconname("mXCdp vars");
   $tl->Button(-text=>"Close", -command=>sub { $tl->destroy() })
       ->pack(-side=>'bottom', -fill =>'x', -padx=>5, -pady=>5);
   my $rotext = $tl->Scrolled("ROText", -scrollbars=>'e',
                              -background=>'white');
   $rotext->pack(-expand=>1, -fill=>'both', -padx=>5, -pady=>5);
# this node
   $rotext->insert('end', "Node:\t$path (node number $VarNumber{$path})\n" );
# subnodes
   if ( defined ( $SUBNODES{$path} ) ) {
      my $subnodes = $SUBNODES{$path}; $subnodes =~ s/\s+/\n\t/g; $subnodes =~ s/^\s*//;
      $rotext->insert('end', "\nsubnodes:\n\t" .
                             "$subnodes\n" );
   }
# trigger
   if ( defined ( $TRIGGER{$path} ) ) {
      my ($line, $condition) = split(/\s+/,$TRIGGER{$path},2);
      $condition =~ s/\s\s+/\n\t/g;
      $rotext->insert('end', "\ntrigger on line $line of the suite definition file:\n\t" .
                             "$condition\n" );
   }
# time barriers
   $rotext->insert('end', "\nrun time(s) (start end int): $TIME{$path}") if defined $TIME{$path};
   $rotext->insert('end', "\nrun date(s) (dd.mm.yyyy):    $DATE{$path}") if defined $DATE{$path};
   $rotext->insert('end', "\nrun day(s):                  $DAY{$path}")  if defined $DAY{$path};

# repeat
   if ( defined ( $REPEAT{$path} ) ) {
      my ($rvar,$rstart,$rend,$rint) = split(/\s+/,$REPEAT{$path});
      $rotext->insert('end', "\nrepeat variable $rvar: value = $VAR_V{\"$path:$rvar\"},\n" .
                             "\tstart = $rstart, end = $rend, interval = $rint");
      $rotext->insert('end', $rint == 1 ? ' day' : ' days' ) if ( $VAR_T{"$path:$rvar"} eq 'D' );
      $rotext->insert('end', "\n");
   }
# meters
   if ( exists $METERS{$path} ) {
      for $meter ( keys %{$METERS{$path}} ) {
	 my ( $start, $end, $threshold ) = @{$METERS{$path}{$meter}};
	 $rotext->insert('end', "\nmeter $meter: value = $VAR_V{\"$path:$meter\"},\n" .
			 "\tstart = $start, end = $end, threshold = $threshold\n");
      }
   }
# complete
   if ( defined ( $COMPLETE{$path} ) ) {
      my ($line, $condition) = split(/\s+/,$COMPLETE{$path},2);
      $condition =~ s/\s\s+/\n\t/g;
      $rotext->insert('end', "\n'complete' condition on line $line of the suite definition file:\n\t" .
                             "$condition\n" );
   }
   foreach $hash ('DEF','ECM', 'VAR_V','VAR_T','VAR_state','_mSMS_supportkw' ) {
      if (exists $$hash{$path}) {
         $val = $$hash{$path};
         $key = ( $val =~ /\n/ ? "$hash =\n" : "$hash =" );
         $val =~ s/\n\s*/\n /g;
         $rotext->insert('end', "$key $val\n\n");
      }
   }
   local(%ecm) = ();
   JfindEdit($path,"/");
   $rotext->insert('end', "ecm =\n");
   while (($key,$val) = each %ecm) {
      $rotext->insert('end', " $key = $val\n");
   }
}
# ------------------------------------------------------------------------------
sub Xquit {
## Xquit: end graphical monitoring, or end mini-SMS
## synopsis:  &Xquit("mXCdp") or Xquit("mSMS")
## author: Ole Vignes, 9 November 2000
   return unless $xmon;
   my $level = shift;
   my @buttons = ( 'OK', 'Cancel' );
   if ( $level eq "mSMS" ) {
      if ( ($XMW->Dialog(-title => "$SuiteList: stop mSMS?",
                         -text  => 'Do you really want to stop mini-SMS?',
                         -bitmap => 'warning',
                         -buttons => \@buttons)->Show
           ) eq 'OK' ) {
	 &WaskKillActive();
         print STDERR "$curlog: mini-SMS to be ended on user request.\n";
	 &WsendRequest('_ctrl/exit',\&WevalPL);
	 unless ($wrunning) {
	    &WnoServer();
	    &WrecoverData();
	 }
	 $folo = 1 - $wrunning;
      }
   }
   if ( $level eq "mXCdp" ) {
      if ( $wrunning ) {
	 @buttons = ( 'OK', 'Stop also mini-SMS', 'Cancel' );
      }
      $symbol = 'info';
      my $exit = 0;
      my $text = "This will stop the graphical user interface.\n";
      my $pressed = ($XMW->Dialog(-title => "$SuiteList: stop mXCdp?",
				  -text  => $text,
				  -bitmap => $symbol,
				  -buttons => \@buttons)->Show
	            );
      return if ( $pressed eq 'Cancel');
      if ( $pressed eq 'Stop also mini-SMS' ) {
	 &WaskKillActive();
         print STDERR "$curlog: mini-SMS to be ended on user request.\n";
	 $xSelectedNode = "Telling mini-SMS scheduler to die ...";
	 &XfastUpdate();
	 &WsendRequest('_ctrl/exit',\&WevalPL);
      }
      print STDERR "$curlog: mini-XCdp to be ended on user request.\n";
      $xmgeometry = $XMW->geometry;
      $xmon = 0;
      $XMW->destroy;
      undef $XMW;
   }
}
# ------------------------------------------------------------------------------
sub WaskKillActive {
## Ask user whether to kill active jobs before scheduler exits
## If yes, ask scheduler to kill them, one by one
   return unless $xmon;
  %KILL_CMD = ();
  my $content = "\%KILL_CMD\n";
  &WsendRequest('_eval',\&WevalPL,$content);
  my @active = keys %KILL_CMD;
  if ( @active ) {
    if ( ($XMW->Dialog(-title => "Clean up?",
		       -text  => "Ask scheduler to kill active tasks?",
		       -bitmap => 'question',
		       -buttons => [ 'Yes','No' ])->Show) eq 'Yes' ) {
      for my $task ( @active ) {
	my $url = '_kill?t=' . $task;
	&WsendRequest($url,\&WevalPL);
      }
      ## Should we check whether it worked?
      sleep 5;
      &WsendRequest('_state',\&WgetState);
    }
  }
}
# ------------------------------------------------------------------------------
sub XstartmSMS {
## Restart mini-SMS from the monitor
   return unless $xmon;
   my $ask = $_[0];
   if ( -e $mSpidf ) {
      my $text = "Found $mSpidf in $HX_DATA. This indicates that mSMS is already running, unless it was killed. If you are absolutely sure mSMS is not running, you may proceed.";
      if ( ($XMW->Dialog(-title => "$SuiteList: remove $mSpidf?",
			 -text  => $text,
			 -bitmap => 'info',
			 -buttons => [ 'OK','Cancel' ])->Show) eq 'OK' ) {
	 unlink $mSpidf;
      } else {
	 return 0;
      }
   }
   if ( $ask ) {
      my $text = "This will try to restart the mini-SMS scheduler " .
	  "from the last written checkpoint file.\n";
      return unless( ($XMW->Dialog(-title => "$SuiteList: restart mSMS?",
				   -text  => $text,
				   -bitmap => 'info',
				   -buttons => [ 'OK','Cancel' ])->Show)
		     eq 'OK' );
   }
   print STDERR "$curlog: trying to restart mini-SMS from checkpoint file.\n";
   my $cmd;
   if ( -s "$HX_DATA/mSMS.job" ) {
      if ( open(FH,">$HX_DATA/.msmsopts") ) {
	 my $msmsopts = "--monitored --halted";
	 $msmsopts .= " --debug $DEBUG" if $DEBUG;
	 print FH "$msmsopts\n";
	 close(FH);
	 sleep 1;
      }
      $cmd = ". $HX_DATA/.mSMS_env_sh ; env __mSMS__=0 JOBOUTDIR=$HX_DATA perl -S Submit.pl -d $HX_DATA $HX_DATA/mSMS.job";
   } else {
      $ENV{mXCdp} = 'DISABLE';   # no second monitoring window!!
      my $msmsopts = "--monitored --halted --debug $DEBUG --play $msms";
      my $perl = $ENV{PERL_TK} || 'perl';   # perl with Tk not really needed for mSMS
      $cmd = "nohup $perl -S mSMS.pl $msmsopts >mSMS.log 2>&1 &";
   }
   print STDERR "Exec: '$cmd'\n";
   system($cmd);
   $XMW->Busy;
   my $maxtry = 20;
   for( my $ntry=0; $ntry<$maxtry; $ntry++ ) {
      last if ( -e $mSpidf );
      sleep 2;
   }
   sleep 3;
   $XMW->Unbusy;
   unless ( -e $mSpidf ) {
      alert("The mini-SMS server did not seem to start.");
      return;
   }
   $webhome = &WgetServerURL();
   print DBFILE "webhome is '$webhome'\n" if ($DEBUG > 0);
   $wrunning = ($webhome =~ /^http/ ? 1 : 0);
   $folo = 1 - $wrunning;
   unless ( $wrunning ) {
      alert("mini-SMS seems to have started, but does not accept connections!");
      return;
   }
   $alarmed_aborted = 1;
   $XMW->Busy;
   &WnewServer();
   &WsendRequest('',\&WevalPL);  # to be consistent with server
   for ( keys %VAR_V ) { $VAR_V{$_} = $STSGNF{unknown}; }  # force repaint
   &WsendRequest('_state',\&WgetState);  # no delay here
   $XMW->Unbusy;
## Warn about tasks with uncertain state
   my $nwarn = 0;
   for (my $i=1; $i<=$VarNumber; $i++) {
      my $path = $VarNumber[$i];
      next unless $VAR_T{$path} eq 'T';
      my $state = $STSGNF[$VAR_V{$path}];
      if ( $state eq 'unknown' ) {
	 &XwarnUnknown($path); $nwarn++;
      } elsif ($state eq 'submitted') {
	 &XwarnSubmitted($path); $nwarn++;
      } elsif( $state eq 'active' ) {
	 &XwarnActive($path); $nwarn++;
      }
   }
   if ( $nwarn > 0 ) {
      my $text = "mini-SMS was restarted in the halted state (pink). Sort out the inconsistencies" .
	  " before resuming. To do so, press 'OK' now and resume by choosing" .
	  " 'Control' -> 'Resume normal execution' from the menu when finished cleaning up.";
      my $pressed = $XMW->Dialog(-title => "Server halted",
				 -text  => $text,
				 -bitmap => 'info',
				 -buttons => [ 'OK' ])->Show;
   } else {
      ## No need to start halted when no warnings (?)
      &XStC('/','queued');
   }
}
# ------------------------------------------------------------------------------
sub XpromptAuth {
# prompt the monitoring user for authentication details (username,password)
   return unless $xmon;
   my ($realm,$user,$pwd) = @_;
   print DBFILE "enter XpromptAuth, realm='$realm'\n" if ($DEBUG>8);
   my $ret;
   my $tl = $XMW->Toplevel(-title=>'Authentication required');
   my $fun = $tl->Frame(-borderwidth=>0)->pack(-anchor=>'w',-padx=>10,-pady=>5);
   my $lun = $fun->Label(-text=>'Username: ')->pack(-side=>'left');
   my $eun = $fun->Entry(-textvariable => $user)->pack(-side=>'right');
   my $fpw = $tl->Frame(-borderwidth=>0)->pack(-anchor=>'w',-padx=>10,-pady=>5);
   my $lpw = $fpw->Label(-text=>'Password: ')->pack(-side=>'left');
   my $epw = $fpw->Entry(-textvariable => $pwd, -show=>'*')->pack(-side=>'right',-fill=>'x');
   my $fbt = $tl->Frame(-borderwidth=>0)->pack(-anchor=>'w',-padx=>10,-pady=>5,-fill=>'x');
   my $bok = $fbt->Button(-text=>'OK',-command=>sub{$tl->destroy();$ret=1;})->pack(-side=>'left');
   my $bcl = $fbt->Button(-text=>'Cancel',-command=>sub{$tl->destroy();$ret=0;})->pack(-side=>'right');
   while( Tk::Exists($tl) ) {
      Xupdate(3);
   }
   print DBFILE "return '$ret' from XpromptAuth, user='$$user' and pw='$$pwd'\n" if ($DEBUG>8);
   return $ret;
}
# ------------------------------------------------------------------------------
sub XshowComm {
# show status of client/server communication (icon and tooltip) 
   return unless $xmon;
   my($state) = @_;
   my($text,$img);
   if ($state < 0) {
      $text = "mini-SMS is currently not running";
      $img = 'no_server';
   } else {
      $text = "mini-SMS is alive on $webhome";
      $img = ($state ? 'comm_active' : 'no_comm');
   }
   $xcommind->configure(-image=>$img);
   $xballoon->attach($xcommind,-state=>'balloon',-balloonmsg=>$text);
}
# ------------------------------------------------------------------------------
sub XnewManualSubmit {
# register a new manual submit, remove old ones complete or aborted
    return unless $xmon;
    my($Task) = @_;
    # New successful submit, remove old emoticons
    for my $task ( keys %Manually_submitted ) {
	if ($VAR_V{$task} == $STSGNF{complete} or $VAR_V{$task} == $STSGNF{aborted}) {
	    my $xemoticon = $Xemoticon{$task};
	    $xemoticon->destroy if ( Tk::Exists($xemoticon) );
	    delete $Xemoticon{$task};
	    delete $Manually_submitted{$task};
	}
    }
    $Manually_submitted{$Task} = 1;
    &XshowEmoticon($Task,$STSGNF{queued});
}
# ------------------------------------------------------------------------------
sub XshowEmoticon {
# display emoticon for manually submitted tasks that complete or abort
    return unless $xmon;
    my($path,$status) = @_;
    my %image = ( 'complete'=>'smile','aborted'=>'frown' );
    my $xemoticon = $Xemoticon{$path};
    if ( exists $Manually_submitted{$path} ) {
	my $image = $image{$STSGNF[$status]} || 'tense';
	if ( Tk::Exists($xemoticon) ) {
	    $xemoticon->configure(-image=>$image);
	} else {
	    $Xemoticon{$path} = $Xnode{$path}->parent->parent->Label(-image=>$image)
		->pack(-side=>'left',-fill=>'y');
	}
    } else {
	$xemoticon->destroy if ( Tk::Exists($xemoticon) );
	delete $Xemoticon{$path};
    }
    &XfastUpdate();
}
# ------------------------------------------------------------------------------
sub XwarnUnknown {
#
   my $task = shift;
   my $text = "Task '$task' has status 'unknown'. This is likely caused by a" .
       " lost signal between the task and mini-SMS. You must sort this out" .
       " manually.";
   my $pressed = $XMW->Dialog(-title => "Unknown task status",
			      -text => $text,
			      -bitmap => 'question',
			      -buttons => [ 'Requeue task','OK (resolve later)' ])->Show;
   if ($pressed eq 'Requeue task') {
      &XStC($task,'queued');
   }
}
# ------------------------------------------------------------------------------
sub XwarnSubmitted {
#
   my $task = shift;
   my $text = "Task '$task' has status 'submitted'. You should check manually" .
       " whether this is correct. If the task started execution after mini-SMS" .
       " was last terminated, you must correct the status manually. If the task is" .
       " still active you must wait until it finishes, and then set it to either " .
       " 'complete' or 'aborted'." .
       " If it is already finished, you can do the same right now. Check the log file!" .
       " If there is no log file and the job is not submitted, set it to 'queued'.";
   my $pressed = $XMW->Dialog(-title => "Uncertain task status",
			      -text => $text,
			      -bitmap => 'question',
			      -buttons => [ 'OK' ])->Show;
}
# ------------------------------------------------------------------------------
sub XwarnActive {
#
   my $task = shift;
   my $text = "Task '$task' had status 'active' when mini-SMS last terminated." .
       " Please check whether this is correct. If the task finished in the mean time," .
       " this signal is likely to be lost, and you must manually give the task the" .
       " correct status to continue. Check the log file!";
   my $pressed = $XMW->Dialog(-title => "Uncertain task status",
			      -text => $text,
			      -bitmap => 'question',
			      -buttons => [ 'OK' ])->Show;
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

sub Jsubmit {
# hand job submission over to the scheduler
   my($Task,$Allowsubmission,$Manual) = @_;
   local($ret);
   my $content;
   $content = "\$ret=&Jsubmit('$Task',$Allowsubmission,$Manual);\n";
   $content .= "\$VAR_V{'$Task'}\n\$SMSTRYNO{'$Task'}\n";
   WsendRequest('_ctrl/eval',\&WevalPL,$content);
   print DBFILE "Jsubmit('$Task',$Allowsubmission,$Manual) returned '$ret'\n"
       if ($DEBUG > 1);
   XnodeStC($Task,$STSGNF[$VAR_V{$Task}]);
   return $ret;
}

sub settimes{
# settimes: fill $nowtime, $curdate, $curtime, and $curlog
# synopsis: &settimes
# author: Gerard Cats, 06 July 2000
   my @days = ( "sunday", "monday", "tuesday", "wednesday", "thursday", "friday", "saturday");
   my @months = ( "january", "february", "march", "april", "may", "june", "july", "august", "september", "october", "november", "december");

# time variables:
# nowtime:	internal clock, as per Unix timer
# lasttime:	previous value of nowtime
# wallcock:	wall clock, as per Unix timer
# lastwallc:	previous wallclock at which nowtime changed

   $lasttime	= $nowtime ? $nowtime : time;
   $wallclock	= time;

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
   $R_ECM{DATE}		="$mday.$mon.$year";
   $R_ECM{DAY}		=$days[$wday];
   $R_ECM{DD}		=$mday;
   $R_ECM{DOW}		=$wday;
   $R_ECM{DOY}		=$yday;
   $R_ECM{MM}		=$mon;
   $R_ECM{MONTH}	=$months[$mon-1];
   $R_ECM{YYYY}		=$year;
   $R_ECM{SMSDATE}	=$curdate;
   $R_ECM{SMSTIME}	="$hour:$min";
}
# ----------------------------------------------------------------------------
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
sub Init {
# Init: initialise variables
# synopsis: Init("exp","msms");
# Simplified version: Ole Vignes, December 2006

   my($exp,$play) = @_;

   $VarNumber = 0;
   @VarNumber = ( '/' );
   %VarNumber = ( '/' => 0 );
   %VAR_T = ();
   %VAR_V = ();
   %VAR_state = ();
   %VAR_index = ();
   %REPEAT = ();

# keywords for STatus SiGNiFicance
   $STSGNF{"unknown"}	= 0;
   $STSGNF{"complete"}	= 1;
   $STSGNF{"queued"}	= 2;
   $STSGNF{"submitted"}	= 3;
   $STSGNF{"active"}	= 4;
   $STSGNF{"suspended"}	= 5;
   $STSGNF{"aborted"}	= 6;
   $STSGNF{"shutdown"}	= 7;
   $STSGNF{"halted"}	= 8;
   @STSGNF = ( "unknown"  , "complete", "queued"   ,
               "submitted", "active"  , "suspended",
               "aborted"  , "shutdown", "halted"   );

# root start value and type: start queued
   $VAR_V{'/'}		= $STSGNF{"queued"};
   $VAR_T{'/'}		= "S";			# status
   $VAR_state{'/'}	= 0;			# not suspended

# files
   $DEFFILE = "$HX_DATA/$play.def";	# suite definition file
   $CKPFILE = "$HX_DATA/$play.check";	# checkpoint file
}
# ----------------------------------------------------------------------------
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
   unless ( s/^\s*([0-9]{1,2}|\*)\.([0-9]{1,2}|\*)\.([0-9]{1,4}|\*)\s*$/$3$2$1/ ) {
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
   XnodeStC( $path, $_ );
# void for the root node:
   ErrMsg(3,"rootnode cannot start $_; line nr $.\n")
          if $path eq "/";
# and also for suites
   ErrMsg(3,"suite ($path) cannot start $_; line nr $.\n")
          if $path =~ m(^\s*/[^/]*\s*$);
# suspended? need the monitor to resume!
   ErrMsg(3,"$path cannot start suspended without the monitor; line nr $.\n")
          if ( /suspended/ && ! $xmon );
# families: only suspended is allowed:
   ErrMsg(3,"family $path cannot start $_; line nr $.\n")
          if ! /suspended/ && $VAR_T{$path} eq "S";
# only allow suspended or complete
   ErrMsg(3,"task $path cannot start $_; line nr $.\n")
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
   if ($var eq SMSLOG )		{$LOGFILE=$val;}
   if ($var eq SMSCHECK )	{$CKPFILE=$val;}
   if ($var eq SMSCHECKOLD )	{$CKPFIL2=$val;}

# _mSMS_values are kept for possible later use
   if ( $var =~ /^_mSMS_/ ) {
# if it is a URL, append it to the value already there, unless it is fully qualified
      if ( $var =~ /URL/ ) {
         unless ( $val =~ /^(?:https?:|file:)/i ) {
            my $old = $$var{$path};
            if ( $old =~ /\/$/ ) {		# must be a directory
               $val = "$old$val";
            } elsif ( $old =~ /\.html?$/i ) {	# assume it is an html (htm?) file
               $old =~ s/\/?[^\/]*$//;
               $val = "$old/$val";
            } else {				# assume it is a directory
               $val = "$old/$val";
            }
         }
      }
      $$var{$path} = $val;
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
      unless ( /[+-]?[0-9]+/ ) {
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
   local ($type, $rvar, $rstart, $rend, $rint);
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
                      if ( $t =~ /([0-9]{1,2}):([0-9]{2})/ ) {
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
   $VarNumber[ ++ $VarNumber ]	= $Var;
   $VarNumber{$Var} 		= $VarNumber;
   $VarParent[ $VarNumber ]	= $VarNumber{$parent || '/'};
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
      if (/^\s*task *([^\s]*)/)	{ if ($taskopen) { $path=dirname($path);}
				  $DEF{$path} .= "task $path/$1\n";
				  NewNode($1,"T");
				  $taskopen = 1;
				  Ledit("TASK $1");  # convert %TASK%
				next;}
      if (/^\s*endtask/)	{ if ($taskopen) {
				    $taskopen = 0;
				    $path=dirname($path);
                                  } else {
				    ErrMsg(3,"line $.: endtask without task");
				  }
				next; }
      if (/^\s*endfamily/)	{ if ($taskopen) {
				    $taskopen = 0;
				    $path=dirname($path);
				  }
				  $path=dirname($path);
                                  if ( $path =~ /^\/*$/) {
				    ErrMsg(3,"line $.: $path: endfamily without family");
				  }
				next;}
      if (/^\s*endsuite/)	{ if ($suiteopen) {
				    $suiteopen = 0;
				    $path="/";
                                  } else {
				    ErrMsg(3,"line $.: endsuite without suite");
				next; }
				}
      if (s/^\s*trigger\s+//)	{ Ltrigger($_); next;}
      if (s/^\s*complete\s+//)	{ Lcomplete($_); next;}
      if (s/^\s*repeat\s+//)	{ Lrepeat($_); next;}
      if (s/^\s*date\s+//)	{ Ldate($_); next;}
      if (s/^\s*day\s+//)	{ Lday($_); next;}
      if (s/^\s*defstatus\s+//)	{ Ldefstatus($_); next;}
      if (s/^\s*time\s+//)	{ Ltime($_); next;}
      if (s/^\s*edit\s+//)	{ Ledit($_); next;}
      if (s/^\s*meter\s+//)	{ Lmeter($_); next;}
# add other commands to their node
      $DEF{$path} .="$_\n";
   }
   close(DEFFILE);
}
# ----------------------------------------------------------------------------
sub readCKPF {
   my($file,$qopen,$qread,$qclose) = @_;
   if ($qopen) {
       open(CKPFILE,"<$file") || return 0;
   }
   if ($qread) {
      my %newStat = ();
      while ( <CKPFILE> ) {
	 next if /^\s*eval\s+/;
	 my($path, $status, $rep) = split(/\s+/);
	 my $type = $VAR_T{$path};
	 if ( $type eq S || $type eq T ) {  # avoid doing this for non-status vars
	    if ($STSGNF[$status] eq 'suspended') {
	       $VAR_state{$path} = 1;
	    } else {
	       $VAR_state{$path} = 0;
	       $VAR_V{$path} = $status;
	    }
	 } else {
	     $VAR_V{$path} = $status;
	 }
	 if ( $rep eq "%rep%" ) {       # this is a repeated path
	    my($rpath,$rvar) = split (':',$path);
	    Srepeat($rpath,1);          # repeat without advancing
	 }
# invoke the monitor for the node, not for the variable
	 $status = $VAR_V{$path} if ( $path =~ s/:.*// );
	 XshowEmoticon($path,$status);
	 $newStat{$path} = $STSGNF[$status];
# update repeat variable
	 Xrepeat($path) if (exists $REPEAT{$path});
# what about meters?
	 if ( not $qopen ) {
# propagate status upwards
	    next if ($STSGNF[$status] eq 'suspended');  # breaks propagation
	    next if (exists $Manually_submitted{$path});  # this also
	    next if ($STSGNF[$status] eq 'aborted' and exists $MaxFailed{$path}
		     and $MaxFailed{$path} > 0);  # and this
	    my $i = $VarNumber{$path};
	    do {
	       $i = $VarParent[$i];
	       my $path = $VarNumber[$i];
	       last if ($STSGNF[$status] eq 'aborted' and exists $MaxFailed{$path}
			and $MaxFailed{$path} > 0);
	       my $maxstat = 0;
	       for my $child ( split(' ',$SUBNODES{$path}) ) {
		  if ($VAR_V{$child} > $maxstat) {
		     $maxstat = $VAR_V{$child};
		  }
	       }
	       $VAR_V{$path} = $maxstat;
	       $newStat{$path} = $STSGNF[$maxstat];
	    } while ($i);
	 }
      }
      ## Now perform the status changes (avoid blinking)
      for my $path (keys %newStat) {
	 XnodeStC($path,$newStat{$path},$qopen);
      }
   }
   close(CKPFILE) if $qclose;
   return 1;
}
# ----------------------------------------------------------------------------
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
   $VAR_state{$path} = 0;	# nothing peculiar yet
   $VAR_T{$path}   = $Type;	# type
   $DEF{$path}     = "";	# no suite definition lines for this node yet
   $SUBNODES{$p}  .= " $path";	# add to subnodes
   if ( $path ne "/" ) {
      $ECM{$path}  = "";	# default is no edit commands, unless root
   }
   $SUBNODES{$path}= "";	# default is no subnodes

# for tasks only:
   if ( $Type eq T ) {
      $ECM{$path}     .= "SMSNAME $path\n";
      $SMSTRYNO{$path} = 0;
      $smscmd{$path} = "";
   }

# for support and help
   $_mSMS_supportkw{$path}        = $Base;			# default is basename
   $_mSMS_DocURL{$path}           = $_mSMS_DocURL{$p};		# inherit
   $_mSMS_supportfile{$path}      = $_mSMS_supportfile{$p};	# inherit
   $_mSMS_localsupportfile{$path} = $_mSMS_localsupportfile{$p};# inherit
}
# ------------------------------------------------------------------------------
sub Srepeat{
# Srepeat: treat a repeat in a node
# synopsis: Srepeat($Path,[$NoAdvance])  # do not advance if NoAdvance != 0
   my $Path = shift(@_);
   my $NoAdv  = shift(@_) || 0;
   my ($repeat,$rvar,$rstart,$rend,$rint);
   my ($var);
   $repeat = $REPEAT{$Path};
   if ( $repeat) {
      ($rvar,$rstart,$rend,$rint) = split(/\s+/,$repeat);
      $var = "$Path:$rvar";
      if ( $NoAdv or $VAR_V{$Path} == $STSGNF{"complete"} ) {
# avoid advancing (notably: if this is a recovery from CKPFILE)
         if ( $NoAdv > 0 ) {
            $VAR_state{$var} = 0;
         } elsif ( $NoAdv == 0 ) {
            if ( $VAR_T{$var} eq 'D' ) {  # increment date
               $VAR_V{$var} = newdate($VAR_V{$var}, $rint);
            } elsif ( $VAR_T{$var} eq I ) {  # increment integer
               $VAR_V{$var} = $VAR_V{$var} + ($rint);
	    } else {  # increment string or enum
	       my @a = split(',',$rint);
	       my $ix = $VAR_index{$var};
	       $VAR_index{$var}++;
	       $VAR_V{$var} = $a[($ix+1)%$rend];
            }
         }
	 if ( $VAR_T{$var} eq C or $VAR_T{$var} eq E ) {
	    # type string/enum needs special handling
	    if ( $VAR_index{$var} >= $rend ) {
	       my @a = split(',',$rint);
	       $VAR_index{$var} = 0;
	       $VAR_V{$var} = $a[0];
	    }
	 } else {
	    if ( $VAR_V{$var} > $rend ) {   # this loop is complete
	       $VAR_V{$var} = $rstart;      # reset counter
	    }
	 }
         if ($DEBUG > 4 ) {
            print DBFILE "Srepeat: new counter value $var=$VAR_V{$var}\n";
         }
      }
   }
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
# isadate: check whether a date string is a proper date
# synopsis: isadate($string) || die;
# author: Gerard Cats, 8 January 2001
   local($_)=shift;
   my ($y, $m, $d ) = /^([0-9]{1,4})(0[1-9]|1[012])(0[1-9]|[12][0-9]|3[01])$/;
   return 0 unless $y;                          # 0 AD never existed
   return 0 if ( $d == 31 && grep /$m/, ("02","04","06","09",11));
   return 1 unless ( $m == 2);
   return 0 if ( $d == 30);
   return 1 unless ( $d == 29);
   return 0 unless ( $y % 4 == 0);
   return 1 unless ( $y % 100 == 0);
   return 0 unless ( $y % 400 == 0);
   return 1;
}
