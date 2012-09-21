# CollectLogs.pl
# A previous family name is in environment variable FROM (may contain "../" and "./").
# Collect all log files from that previous family at the same depth
# of path as the family of this task.  Write them to $CYCLEDIR/HM_$FROM_$DTG.html
# if $CYCLEDIR is a directory, else to HM_$FROM_$DTG
# The files $CYCLEDIR/HM_$FROM_$DTG.html are copied to $ARCHIVE
# author: Gerard Cats, 29 June 2000. 
# Modified and simplified for Harmonie by Trygve Aspelien (met.no) in September 2010.

use File::Find;
push @INC,split(":",$ENV{PATH});

# get the required environment variables
foreach $var ( qw/ DTG SMSNAME FROM CYCLEDIR JOBOUTDIR HM_DATA /) {
   die "$var not in the environment; stopped" unless (exists $ENV{$var});
   $$var=$ENV{$var};
}

# a delay to allow files to be completed
sleep 5;

# find all files that qualify

$base = $SMSNAME;
$base =~ s(/[^/]+/[^/]+$)();
foreach $dir ( ($JOBOUTDIR, $HM_DATA ) ) {
   $path = $dir . $base . "/$FROM";
   while ( $path =~ m~/\.\.?/~ ) {		# treat /./ and /../
      $path =~ s~[^/]+/\.\./~~;
      $path =~ s~/\./~/~;
   }
   push @path, $path;
}

find(\&wanted,@path);

# open the document: $doc, with a header

# if CYCLEDIR is legal, keep the logfile there; else in cwd:
$from = $FROM;
$from =~ s~\.\.~~g; $from =~ s~/~~g;
$doc="HM_$from"."_$DTG.html";
$doc="$CYCLEDIR/".$doc if ( -d $CYCLEDIR );

open(DOC,">$doc") || die "$0: cannot open $doc: $!; stopped";
print DOC html_head("loggings from $DTG");
&DOC_intro;

# make a sorted list of all files found
@files=keys(%mtime);
@sorted=sort({$mtime{$a}-$mtime{$b}} @files);

# Print a list of the sorted files
print DOC "<UL>\n";
foreach $file (@sorted) {
   print DOC "<LI>", html_hrefA($file), "\n";
}
print DOC "</UL>\n";

# create a list of failures (nb overridden if a later succes was reported!)
%failures=();
$nfailed=0;

FILE:
foreach $file (@sorted) {

   # read the file, remember failure as shown by `ERROR:SMSABORT_HM'
   $thisfailed=0;
   print DOC "<HR>";
   open(LOG,"<$file") || ( print DOC "cannot open $file\n" && next FILE );
   $task=$file; $task =~ s/\.[0-9]+$//;
   print DOC html_HDR(3,$file);
   print DOC "<PRE>\n";
   while (<LOG>) {
      print DOC;
      $thisfailed=1 if ( /^ERROR:SMSABORT_HM$/ );
   }
   print DOC "</PRE>\n";
   close(LOG);

   # update the list of failed tasks; remove file if successful
   if ( $thisfailed  ) {
      $nfailed++ if ( ! defined( $failures{$task} ) );
      $failures{$task} = $file;
   } else {
      $nfailed-- if ( $nfailed && defined( $failures{$task} ) );
      delete $failures{$task};
   }
}

# trailers, and close file

if ( $nfailed ) {
   print DOC html_HDR(1,"failed");
   print DOC "(a failure is not listed if a later attempt was successful)\n";
   print DOC "<UL>\n";
   while (($task,$file) = each %failures ) {
      print DOC "<LI>", html_hrefA($file), "\n" if ( $file );
      print STDERR "$task failed\n";
   }
   print DOC "</UL>\n";
} else {
  print DOC "\nFamily $from was complete!\n";
}
print DOC &html_tail;
close(DOC);

# Archive if in a Date:Hour loop. Other logs are in HM_DATA
if ( $DTG =~ /^\d{10}$/ ) {
  print "Archiving $doc in $ENV{ARCHIVE}\n";
  system("mkdir -p $ENV{ARCHIVE}") unless (-d $ENV{ARCHIVE});
  system("mv $doc $ENV{ARCHIVE}");
}

$nfailed = 0 if $ENV{noABTonABT};
if ( $nfailed ) {
   print "##########################################################################\n";
   print "# NOTE: CollectLogs aborts because one or more tasks failed, not because #\n";
   print "# there was a problem in CollectLogs itself. If you resubmit your failed #\n";
   print "# task(s) through mXCdp, you should also requeue or resubmit CollectLogs #\n";
   print "# to continue and to have the new logs properly collected and archived.  #\n";
   print "##########################################################################\n";
}
exit $nfailed;
# ------------------------------------------------------------------------------
sub wanted{
# wanted: to be used to find files: fill %mtime: $mtime{$file}=<modification time>
# synopsis: &wanted
# author: Gerard Cats, 30 June 2000
  $mtime{$File::Find::name}=(stat(_))[9] if ( -f $_ && /\.[0-9]+$/ );
}
# ------------------------------------------------------------------------------

sub DOC_intro{
# DOC_intro: write the introduction section to file DOC
# synopsis: &DOC_intro
# author: Gerard Cats, 30 June 2000
   print DOC "<H1>log files of HARMONIE cycle $DTG</H1>\n";
   print DOC "Files are ordered according to last modification time. Reference to\n";
   print DOC html_hrefA("failed");
   print DOC "jobs (if any) is at the end of this document.\n";
}
# ------------------------------------------------------------------------------
sub html_hrefA{
# html_hrefA: make a link to within the same document
# synopsis: $line=html_hrefA($name)
# author: Gerard Cats, 30 June 2000
  my $name=shift(@_);
  local $ref=$name;
  $ref =~ s(/)(%2F)g;
  return '<A HREF="#',$ref,'">',$name,"</A>\n";
}
# ------------------------------------------------------------------------------
sub html_HDR{
# html_HDR: insert a header, with a target
# synopsis: $lines=html_HDR($level,$name)
# author: Gerard Cats, 30 June 2000
  my $lev=shift(@_);
  my $name=shift(@_);
  local $ref=$name;
  $ref =~ s(/)(%2F)g;
  return "<H$lev>", '<A NAME="',$ref,'">',$name,"</A></H$lev>\n";
}
# ------------------------------------------------------------------------------
sub html_head{
# html_head: write the html headers
# synopsis: $lines=html_head($title);
# author: Gerard Cats, 30 June 2000
  my $title=shift(@_);
  return "<HTML><HEAD><TITLE>$title</TITLE></HEAD>\n".
   '<BODY TEXT="#000000" BGCOLOR="#E0E0FF" LINK="#0000A0" VLINK="#A00000" ALINK="#808000">'."\n".
   '<FONT SIZE=+2><A HREF="https://hirlam.org"><I>Hirlam.org</I></A></FONT>'."\n";
}
# ------------------------------------------------------------------------------
sub html_tail{
# html_tail: write the html headers
# synopsis: $line=&html_tail;
# author: Gerard Cats, 30 June 2000
  return "</BODY></HTML>\n";
}
