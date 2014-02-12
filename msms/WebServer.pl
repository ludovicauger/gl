# WebServer.pl
# A collection of routines for communication between
# mini-SMS, which acts as a HTTP server, and clients.
# There are two types of clients:
# 1. mXCdp, which is written in perl.
# 2. Browsers that can handle JavaScript.
# The implementation is based on the libwww modules,
# which should be included in all fairly recent perl installations. 
# Author: Ole Vignes, met.no. Created 2006, revived 2009.
# See also https://hirlam.org/trac/wiki/HirlamSystemDocumentation/scripts/mXCdp
# -----------------------------------------------------------------------------

sub Winit {
# Winit: initialize web server
# synopsis: success = Winit()
   use HTTP::Daemon;

   $wForkingServer = 0;  # the server never forks
##   $wForkingServer = 1;  # the server forks to handle information requests

   if ( exists $ENV{mSMS_WEBPORT} ) {
      if ( $ENV{mSMS_WEBPORT} <= 0 ) {
	 print STDERR "Web monitoring disabled by user.\n";
	 return 0;
      } else {
	 $wLocalPort = $ENV{mSMS_WEBPORT};
      }
   }
   if ( $wLocalPort < 1024 ) {
      ## Choose server port at random between 10000 and 30000
      $wLocalPort = int( 10000 + 20000 * rand() );
   }

   ## Create web server object
   my $maxtry = 10;   # max attempts to find a non-used port
   for( my $ntry = 0; $ntry < $maxtry; $ntry++ ) {
      $wServ = HTTP::Daemon->new( LocalPort => $wLocalPort,
				  Blocking => 0 );
      last if $wServ;
      $wLocalPort++;
   }
   if ( not $wServ ) {
      print STDERR "$@\n";
      print STDERR "Could not create HTTP server - web monitoring disabled!\n";
      return 0;
   }
   $wURL = $wServ->url;
   $ENV{mSMS_URL} = $wURL;
   my $host = qx(hostname); chomp($host);
##   print STDERR "Listening for HTTP connections on $wURL\n";  #removed for security

   ## This is to let the mXCdp client know how to contact us
   chomp($webHome = qx(pwd));
   $wsfile = "$webHome/mSMS.pid";
   open(WS,">>$wsfile");
   print WS "$wURL\n";
   close(WS);
###   chmod(0600,$wsfile);   # Only readable by user
   $weblog = "$webHome/http.log";
   open(WEBLOG,">$weblog");
   WEBLOG->autoflush(1);
##??   chmod(0600,$weblog);

   ## Look for data saved from earlier run
   if ($monitored) {
      local(*SD);
      my $savefile = ".mSMS_saved";
      if ( open(SD,"<$savefile") ) {
	 while( my $line = <SD> ) {
	    eval $line;
	    print WEBLOG "$@\n" if $@;
	 }
	 close(SD);
	 print WEBLOG "$curlog: restored data from '$savefile'\n";
      } else {
	 print WEBLOG "$curlog: could not open '$savefile'\n";
      }
   }
   return 1;
}
# -----------------------------------------------------------------------------

sub Wserve {
# Serve clients (regularly)
# synopsis: success = Wserve()
   my $peer;
   my $maxreq = 10;
   my $nreq = 0;

   # Consume all pending requests (non-blocking)
   my $wConn = $wServ->accept();
   while ( defined($wConn) ) {
      $wReq = $wConn->get_request;
      if ( defined($wReq) ) {
	 $wconntime = $nowtime;
	 &Wprocess($wConn,$wReq);
	 $nreq++;
	 if ($Sleep > 2) { $Sleep = 2; }
      } else {
	 print WEBLOG "Error: " . $wConn->reason . "\n";
	 return 0;
      }
      return 1 if ($nreq >= $maxreq);
      $wConn = $wServ->accept();
   }
   return 1;
}
# -----------------------------------------------------------------------------

sub Wfork {
# simple wrapper around fork of children
# synopsis: pid = Wfork()
   return undef unless $wForkingServer;
   my $pid = fork();
   if (defined $pid) {
      if ($pid == 0) {
	 $wchild = 1;
	 ## children must restore die handler so that mSMS.pid is not removed
	 $SIG{__DIE__} = 'DEFAULT';
      }
   } else {
      print WEBLOG "Fork to handle request failed, master takes over!\n";
   }
   return $pid;
}
# -----------------------------------------------------------------------------

sub Wprocess {
# Process a single request from a client
# synopsis: Wprocess(connection,request)
   use HTTP::Status;
   use HTTP::Response;

   my($conn,$req) = @_;
   my $method = $req->method;
   my $uri = $req->uri;
   my $exp = $ENV{EXP};
   $uri =~ s|^http:[^:]+:\d+||;
   my $agent = $req->header('User-Agent');
   print WEBLOG "$curlog: $method $uri  $agent\n";
   print WEBLOG $req->as_string if ($DEBUG > 1);
   ## The mXCdp and msms_client speaks perl, others speak JavaScript 
   my $lang = ( $agent =~ /^(mXCdp|msms_client)/ ? 'PL' : 'JS' ); 

   ## Handle the various possible requests that we understand.
   ## Fork a child to handle those that only ask for information.
   ## Controlling requests are handled by the master process.
   my $resp = HTTP::Response->new( RC_OK );
   my $get = "$webHome$uri";
   if ( $uri eq '/' ) {
      return if ( Wfork() );  # Handled by child
      &WsetupClient($lang,$req,$resp,$exp,$msms);
   } elsif ( $uri eq '/_tree' ) {
      return if ( Wfork() );
      &WinitTree($req,$resp,$exp,$msms,1);  ## JS only
   } elsif ( $uri eq '/_state' ) {
      return if ( Wfork() );
      &Wstate($lang,$req,$resp,1);
   } elsif ( $uri eq '/_eval' and $method eq 'POST' ) {
      return if ( Wfork() );
      &WevalPL($req,$resp,0);   ## PL only
   } elsif ( $uri =~ m{/_(log|job)\?t\=(.+)$} ) {
      return if ( Wfork() );
      &WsendFile($req,$resp,$1,$2);
   } elsif ( $uri =~ m{/_kill\?t\=(.+)$} ) {
      return unless ( &WcheckAuth($req,$resp) );
      &WkillJob($req,$resp,$1);
   } elsif ( $uri =~ m{/_tail\?t\=([^&]+)&p\=(\d+)$} ) {
      &WtailFile($req,$resp,$1,$2);   ## JS only
   } elsif ( $uri =~ m{/_ctrl/set\?t\=([^&]+)&s\=([-\d]+)$} ) {
      &WsetStatus($lang,$req,$resp,$agent,$1,$2);
   } elsif ( $uri =~ m{/_ctrl/set\?t\=([^&]+)&m\=(\w+)$} ) {
      &WsetMeter($lang,$req,$resp,$1,$2);
   } elsif ( $uri =~ m{/_ctrl/set\?t\=([^&]+)&a\=(.+)$} ) {
      &WtreatCDP($lang,$req,$resp,$1,$2);
   } elsif ( $uri eq '/_ctrl/eval' and $method eq 'POST' ) {
      return unless ( &WcheckAuth($req,$resp) );
      &WevalPL($req,$resp,1);   ## PL only
   } elsif ( $uri =~ m{/_ctrl/set\?d\=(\d+)$} ) {
      return unless ( &WcheckAuth($req,$resp) );
      $DEBUG = $1;
      if ($DEBUG > 2 and tell(DBFILE) < 0) {
	 if ( open(DBFILE,">$msms.db") ) {
	    DBFILE->autoflush(1);
	 } else {
	    print STDERR "Could not open $msms.db for output\n";
	 }
      }
   } elsif ( $uri eq '/_ctrl/exit' ) {
      $xexit = &WexitSMS($lang,$req,$resp);
   } elsif ( -e $get ) {
      return if ( Wfork() );
      $conn->send_file_response($get);
      die("\n") if ($wchild);
      return;
   } else {
      return if ( Wfork() );
      if ($DEBUG > 1) {
	 my $content = &Wdebug($req,$resp);
	 $resp->content($content);
      } else {
	 print WEBLOG "   error for uri='$uri'\n";
	 $conn->send_error( RC_FORBIDDEN );
	 die("\n") if ($wchild);
	 return;
      }
   }
   print WEBLOG $resp->as_string . "++++++++++\n" if ($DEBUG>5);
   $conn->send_response($resp);
   die("\n") if ($wchild);   # forked children die here
}
# -----------------------------------------------------------------------------

sub WevalPL {
# Evaluate perl code sent from mXCdp client
# synopsis: WevalPL(request,response,control)
   my($req,$resp,$ctrl) = @_;
   my $content = '';
   for my $line ( split("\n",$req->content) ) {
      if ($line =~ /^\$([^\s=]+)\s*=\s*(.+)$/) {
	 # Modify a variable in the server
	 my $name = $1;
	 while ( $name =~ /[+-]$/ ) { chop $name; }
	 if ($ctrl) {
	    eval $line;
	    print WEBLOG "$@\n" if $@;
	    my $val = eval "\$$name";
	    $content .= "\$$name = '$val';\n";
	 } else {
	    print WEBLOG "ERROR: Eval of '$line' needs url '_ctrl/eval'\n";
	 }
      } elsif ($line =~ /^\$([^\s=]+)\s*$/) {
	 # Information request only
	 my $name = $1;
	 my $val = eval $line;
	 print WEBLOG "$@\n" if $@;
	 $content .= "\$$name = '$val';\n";
      } elsif ($line =~ /^\@(\w+)$/) {
	 $content .= Data::Dumper->Dump([\@{$1}],["*$1"]) . "\n";
      } elsif ($line =~ /^\%(\w+)$/) {
	 $content .= Data::Dumper->Dump([\%{$1}],["*$1"]) . "\n";
      } else {
         print WEBLOG "ERROR: Illegal eval request '$line'\n";
      }
   }
   $resp->header('Content-Type','text/plain');
   $resp->content($content);
}
# -----------------------------------------------------------------------------

sub WkillJob {
# Kill a job if possible
# synopsis: WsendFile(request,response,path)
   my($req,$resp,$task) = @_;
   my $content = "1;";
   if ( exists $KILL_CMD{$task} ) {
      system $KILL_CMD{$task};
      print WEBLOG "$curlog: " . $KILL_CMD{$task} . "\n";
   } else {
       $content = "alert('No method to kill $task implemented, supply in Env_submit!');\n";
   }
   $resp->header('Content-Type','text/plain');
   $resp->content($content);
}
# -----------------------------------------------------------------------------

sub WsendFile {
# Send a (job or log) file to a client
# synopsis: WsendFile(request,response,type,path)
   my($req,$resp,$type,$path) = @_;
   my $file = ($type eq 'job' ? $xjobfile{$path} : $xoutfile{$path});
   $resp->header('Content-Type','text/html');
   my $content = "<html><head>\n";
   if ( -s $file ) {
      $content .= "<title>$file</title>\n</head>\n<body>\n";
      $content .= "<pre>\n";
      open(FH,$file);
      while(my $line = <FH>) {
         $content .= $line;
      }
      my $pos = tell(FH);
      close(FH);
      $content .= "</pre>\n";
      if ($type eq 'log' and $VAR_V{$path} == $STSGNF{active}) {
	 $content .= "<script type=\"text/javascript\">top.left.tailpos = $pos;</script>\n";
	 $content .= "<hr id=\"_end\" style=\"border:1px dashed #888\">\n";
      }
   } else {
      $content .= "<title>Not found</title>\n</head>\n<body>\n";
      $content .= "<h2>File $file not found on the server!</h2>\n";
   }
   $content .= "</body>\n</html>\n";
   $resp->content($content);
}
# -----------------------------------------------------------------------------

sub WsetStatus {
# Change status of task or family on client request
# synopsis: WsetStatus(language,request,response,path,signal)
   my($lang,$req,$resp,$agent,$path,$num) = @_;
   if ($DEBUG > 5) { print DBFILE "WsetStatus: $lang $agent $path $num\n"; }

   return unless ( &WcheckAuth($req,$resp) );
   $resp->header('Content-Type','text/plain');

   my $suspend_resume = ( $VAR_state{$path} == 1 or
			  $num == $STSGNF{suspended} );

   if ($num > 8) {
      # (re-)queue all
      SubnodesStC($path,"queued");
   } else {
      if ($num < 0) {
	 # resume
	 $num = $VAR_V{$path};
      }
      my $news = $STSGNF[$num];

      if ( $VAR_T{$path} eq T ) {
# if the change was away from aborted: reduce SMSTRYNO
#why?	 $SMSTRYNO{$path}=0 if ( $VAR_V{$path} == $STSGNF{aborted} );
# if the change was to aborted: set SMSTRYNO to avoid repeated submission
	 if ($agent eq 'msms_client') {
	    $WSIGNAL{"$path.$news"} = $req->content;
	    return;   # handle by Stask later
	 }
	 local %ecm=();               # collect edit commands for this node
	 JfindEdit($path,"/");
	 if ( $news eq "aborted" and $SMSTRYNO{$path} < $ecm{"%SMSTRIES%"} ) {
	    $SMSTRYNO{$path} = $ecm{"%SMSTRIES%"}
	 }
      }
      SnodeStC($path, $news);
# set all parents to 'unknown', unless this is a suspend/resume request
      SparentsStC( $path, "unknown" ) unless ($suspend_resume);
   }
## Action to take in client
   my $content;
   if ($lang eq 'JS') {
      $content = "refresh();";
##   } else {
##      $content = "&SrunningActions();";
   }
   $resp->content($content);
   if ($DEBUG > 5) { print DBFILE "WsetStatus: exit OK\n"; }
}
# -----------------------------------------------------------------------------

sub WsetMeter {
# Update meter
# synopsis: WsetMeter(language,request,response,path,meter)
   my($lang,$req,$resp,$path,$meter) = @_;

   $resp->header('Content-Type','text/plain');

   my($val,$newstart,$newend) = split(' ',$req->content);
   $val += 0;   # remove leading zeroes
   my ( $start, $end, $threshold ) = @{$METERS{$path}{$meter}};
   my $name = "$path:$meter";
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
      print DBFILE "WsetMeter: $name increased, to $_; other parms: $start, $end, $threshold\n";
   }
}

# -----------------------------------------------------------------------------

sub WtreatCDP {
# Treat a CDP action request
# synopsis: WtreatCDP(language,request,response,path,cdp)
   my($lang,$req,$resp,$path,$cdp) = @_;

   $resp->header('Content-Type','text/plain');

   my $action = $req->content;
##?? what more??
}

# -----------------------------------------------------------------------------

sub WexitSMS {
# exit mini-SMS server
# synopsis: success = WexitSMS(language,request,response)
   my($lang,$req,$resp) = @_;
   my $content;
   return 0 unless ( &WcheckAuth($req,$resp) );
   &WsaveData();
   $resp->header('Content-Type','text/plain');
   if ($lang eq 'JS') {
      $content = "running = false;\n";
   } else {
      $content = "\$wrunning = 0;\n";
   }
   $resp->content($content);
   return 1;
}
# -----------------------------------------------------------------------------

sub WsaveData {
# save some data in case the scheduler is restarted from a monitor later
   local(*SD);
   use Data::Dumper;
   $Data::Dumper::Indent = 0;
   $Data::Dumper::Useqq = 1;
   my $savefile = ".mSMS_saved";
   unlink $savefile;
   if ( open(SD,">$savefile") ) {
      foreach my $hash ('SMSTRYNO','xjobfile','xoutfile','smscmd') {
	 print SD Data::Dumper->Dump([\%{$hash}],["*$hash"]) . "\n";
      }
      close(SD);
      print WEBLOG "$curlog: saved data in '$savefile'\n";
   } else {
      print WEBLOG "$curlog: failed to save data in '$savefile'\n";
   }
}
# -----------------------------------------------------------------------------

sub Wdebug {
# send back some information, for debugging purposes
# synopsis: content = Wdebug(request,response)
   my($req,$resp) = @_;
   my $method = $req->method;
   my $uri = $req->uri;
   $resp->header('Content-Type','text/html');
   my $content = "<html><head></head><body>\n" .
       "Something went wrong!<br>\n" .
       "Your method was '$method'<br>\n" .
       "Your uri was '$uri'<br>\n";
   for my $h ($req->header_field_names) {
      my $f = $req->header($h);
      $content .= "Header item '$h' was '$f'<br>\n";
   }
   $content .= "</body></html>\n";
   return $content;
}
# -----------------------------------------------------------------------------

sub WsetupClient {
# Initialize a client on first connection
# synopsis: WsetupClient(language,request,response,experiment,playfile)
   my ($lang,$req,$resp,$exp,$play) = @_;
   my $content = '';
   local(*FH);
   if ($lang eq 'JS') {
      $resp->header('Content-Type','text/html');
      $content = <<EOD;
<html><head>
<title>mSMS Web monitor: $exp</title>
</head>
<frameset cols="25%,75%">
   <frame src="_tree" name="left">
   <frame src="$play.html" name="right">
</frameset>
</html>
EOD
   } elsif ($lang eq 'PL') {
      # send data to be eval'ed in client
      $resp->header('Content-Type','text/plain');
      use Data::Dumper;
      $Data::Dumper::Indent = 0;
      $Data::Dumper::Useqq = 1;
      foreach my $scalar ('msms','SuiteList','VarNumber','CKPFILE',
			  'monitored','Exitafter') {
	 $content .= Data::Dumper->Dump([${$scalar}],[$scalar]) . "\n" if defined(${$scalar});
      }
      foreach my $array ('STSGNF','VarNumber','VarParent','MyCOMPLETE') {
	 $content .= Data::Dumper->Dump([\@{$array}],["*$array"]) . "\n";
      }
      foreach my $hash ('STSGNF','VarNumber','VAR_V','VAR_T','VAR_state','VAR_index','REPEAT',
			'TIME','DATE','DAY','TRIGGER','COMPLETE','SUBNODES',
			'METERS','DEF','ECM','R_ECM','MaxFailed') {
	 $content .= Data::Dumper->Dump([\%{$hash}],["*$hash"]) . "\n";
      }
      foreach my $evar ('HM_SDOC','STDOUT_PREFIX','JOBOUTDIR') {
	 $content .= "\$ENV\{$evar\}='".$ENV{$evar}."';\n" if exists $ENV{$evar};
      } 
      if (length($content) > 128*1024) {
	 ## The response is too long, put it in a file
	 my $file = '_mXCdp_init' . time;
	 if ( open(FH,">$file") ) {
	    print FH $content;
	    close(FH);
	    $content = "&WevalFile('$file');";
	 }
      }
   }
   $resp->content($content);
}
# -----------------------------------------------------------------------------

sub WinitTree {
# Set up the suite/family/task tree for a JavaScript client
# synopsis: WinitTree(request,response,experiment,playfile,running)
   my ($req,$resp,$exp,$play,$running) = @_;
   $resp->header('Content-Type','text/html');
   ## The graphics is handled by the Yahoo User Interface library
   my $content = <<EOD;
<html><head>
<!-- Combo-handled YUI CSS files: -->
<link rel="stylesheet" type="text/css" href="http://yui.yahooapis.com/2.6.0/build/assets/skins/sam/skin.css"> 
<!-- Combo-handled YUI JS files: --> 
<script type="text/javascript" src="http://yui.yahooapis.com/combo?2.6.0/build/yahoo-dom-event/yahoo-dom-event.js&2.6.0/build/container/container-min.js&2.6.0/build/menu/menu-min.js&2.6.0/build/treeview/treeview-min.js"></script>
<link rel="stylesheet" type="text/css" href="lib/msms/WebClient.css">
<script type="text/javascript" src="lib/msms/WebClient.js"></script>
</head>
<body class="yui-skin-sam">
<div id="menubarContainer"></div><p>
<div id="treeContainer"></div>
<script type="text/javascript">
function makeMenubar() {
  var aMData = [
    { text:"File", submenu:{ id:"filemenu", itemdata:[
      { text:"Stop mini-SMS", url:"javascript:exit()" },
      { text:"Refresh", url:"javascript:refresh()" },
      { text:"Set refresh interval", url:"javascript:setRFint()" } ] }
    },
    { text:"Control", submenu:{ id:"ctrlmenu", itemdata:[
      { text:"Halt", url:"javascript:status('/',8)" },
      { text:"Resume", url:"javascript:status('/',2)" },
      { text:"Shutdown", url:"javascript:status('/',7)" } ] }
    },
    { text:"View", submenu:{ id:"viewmenu", itemdata:[
      { text:"Template definition file", url:"javascript:showFile('$play.html')" },
      { text:"mini-SMS scheduler log", url:"javascript:showFile('$play.log')" },
      { text:"Scheduler stdout/stderr", url:"javascript:showFile('mSMS.log')" },
      { text:"SMS definition file", url:"javascript:showFile('$play.def')" },
      { text:"Checkpoint file", url:"javascript:showFile('$play.check')" },
      { text:"Colour scheme", url:"javascript:showColors()" } ] }
    },
    { text:"Help", submenu:{ id:"helpmenu", itemdata:[
      { text:"On mini-SMS", url:"javascript:help()" } ] }
    }
  ]
  mbar = new YAHOO.widget.MenuBar("menubar",{ itemdata: aMData, autosubmenudisplay: true })
  mbar.render(document.getElementById("menubarContainer"))
}
var EXP = '$exp';
var running = $running;
var NODE = new Array();
var tree, root, msms;
function makeTree() {
   if (NODE.length > 0) return;
   var tc = document.getElementById("treeContainer");
   tree = new YAHOO.widget.TreeView(tc);
   root = tree.getRoot();
   var obj = { label: 'mini-SMS', id: '_', href: '#_' };
   msms = new YAHOO.widget.TextNode(obj,root,false);
   NODE["_"] = msms;
EOD
   foreach ( my $i = 0; $i <= $VarNumber; $i++ ) {
      my $path = $VarNumber[$i];
      next unless $VAR_T{$path} eq 'S' or  $VAR_T{$path} eq 'T';
      next if ($path eq "/");
      my ($parent,$name) = ($path =~ /^(.*)\/(.+)$/);
      $parent = '/' unless $parent;
      $content .= "   addNode('$parent','$name','$VAR_T{$path}');\n";
   }
   $content .= <<EOD;
   tree.draw();
   tree.subscribe("labelClick",nodeClick);
   initContextMenu();
   YAHOO.util.Event.addListener(document.body,"click",anyClick);
   refresh();
}
YAHOO.util.Event.onContentReady("menubarContainer",makeMenubar);
YAHOO.util.Event.onContentReady("treeContainer",makeTree);
</script>
<p>
<button id="blog" type="button" onClick="showLog()">Output</button>
<button id="bjob" type="button" onClick="showJob()">Script</button>
</body></html>
EOD
   $resp->content($content);
}
# -----------------------------------------------------------------------------

sub Wstate {
# Give a web client the current state of all families and tasks
# synopsis: Wstate(language,request,response,running)
   my ($lang,$req,$resp,$running) = @_;
   $resp->header('Content-Type','text/plain');
   my $content = '';
   foreach ( my $i = 0; $i <= $VarNumber; $i++  ) {
      my $path = $VarNumber[$i];
      next unless $VAR_T{$path} eq 'S' or  $VAR_T{$path} eq 'T';
      my $nstat = $VAR_state{$path};
      my $nvarv = $VAR_V{$path};
      if ($lang eq 'JS') {
	 $content .= "setStatus('$path',$nvarv,$nstat);\n";
      } else {
	 $content .= "S:$i,$nvarv,$nstat;";
      }
      if (exists $REPEAT{$path}) {
	 my($rvar,$rstart,$rend,$rint) = split(' ',$REPEAT{$path});
	 my $key = $VAR_V{"$path:$rvar"};
	 if ($lang eq 'JS') {
	    $content .= "setRepeat('$path','$rvar','$key');\n";
	 } else {
	    $content .= "R:$i,$rvar,$key;";
	 }
      }
      if (exists $METERS{$path}) {
	 for my $meter (keys %{$METERS{$path}}) {
	    my $val = $VAR_V{"$path:$meter"};
	    my ($start,$end) = @{$METERS{$path}{$meter}}[0,1];
	    if ($lang eq 'JS') {
	       $content .= "setMeter('$path','$meter','$val','$start','$end');\n";
	    } else {
	       $content .= "M:$i,$meter,$val,$start,$end;";
	    }
	 }
      }
   }
   $running = 0 if ( $VAR_V{'/'} == $STSGNF{complete} or
		     $VAR_V{'/'} == $STSGNF{aborted} );
   if ($lang eq 'JS') {
      $content .= "tid = setTimeout('refresh()',rfint);\n" if $running;
   } elsif (length($content) > 64*1024) {
      ## The response is too long, put it in a file
      my $file = '_mXCdp_state' . time;
      if ( open(FH,">$file") ) {
	 print FH $content;
	 close(FH);
	 $content = "F:$file";
      }
   }
   $resp->content($content);
}
# -----------------------------------------------------------------------------

sub WtailFile {
# Give a web client new content from a log file (JS only)
# synopsis: Wtailfile(request,response,path,position)
   my($req,$resp,$path,$pos) = @_;
   my $file = $xoutfile{$path};
   $resp->header('Content-Type','text/plain');
   my $content = '';
   if ( -s $file ) {
      open(FH,$file);
      if ( seek(FH,$pos,0) ) {
	 my $text = '';
	 while(my $line = <FH>) {
	    $text .= $line;
	 }
	 $newpos = tell(FH);
	 $text =~ s/\'/\\\'/g;   # escape quotes
	 my $atend = ($VAR_V{$path} == $STSGNF{active} ? 'false' : 'true' );
	 $text =~ s/\n/\\n\\\n/g;   # handle newlines properly
	 $content .= "tailpos = $newpos;\n";
	 $content .= "var tailtext = '$text';\n";
	 $content .= "tailLog($atend,tailtext);\n";
	 print WEBLOG "Sent a block of length: "
	     . length($text) . ", pos from $pos to $newpos\n";
      } else {
	 $content .= "alert('Could not seek to $pos in $file');\n";
      }
      close(FH);
   }
   $resp->content($content);
}
# -----------------------------------------------------------------------------

sub WcheckAuth {
# Check username and password for a protected operation
# The user must create a .htpasswd file in her exp. directory to enable this
# synopsis: success = WcheckAuth(request,response)
   my($req,$resp) = @_;
   my($cred,$usf,$pwf);
   my $ok = 1;
   my $pwfile = "$webHome/.htpasswd";   # rsync'ed there
   if ( -s $pwfile ) {                  # the user wants authentication
      $ok = 0;
      my($user,$pw) = $req->authorization_basic;
      if (defined $user) {
	 open(PW,$pwfile);
	 while ($cred = <PW>) {
	    ($usf,$pwf) = ($cred =~ /^(\w+):(.+)$/);
	    if ($usf eq $user) {
	       my $pwc = crypt($pw,substr($pwf,0,2));
	       print WEBLOG "Got user='$user', pwc='$pwc'\n";
	       if ($pwc eq $pwf) {
		  $ok = 1;
		  last;
	       } else {
		  print WEBLOG "pwc='$pwc', pwf='$pwf'\n";
	       }
	    }
	 }
	 close(PW);
      }
   }
   unless ($ok) {
      $resp->code(HTTP::Status::RC_UNAUTHORIZED);
      $resp->header("WWW-Authenticate", qq(Basic Realm="mSMS login"));
   }
   return $ok;
}

# -----------------------------------------------------------------------------
1;   # to make require succeed
