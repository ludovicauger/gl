#!/usr/bin/perl
# $Id: Submit.pl 4885 2007-01-24 19:13:26Z xiaohua $

# analyse the arguments
$usage="usage: $0 -o outputfile jobfile\n";
while ( $#ARGV >=0 )  {
   $_ = $ARGV[0];
   if ( s/^-// ) {
      if    ( /^o/	) { ( $jobout = $ARGV[1], shift ) if defined $ARGV[1] }
   } else {
      die $usage if $jobfile;
      $jobfile = $_;
   }
   shift;
}
die $usage unless ( $jobfile && -s $jobfile );

# get the optional environment variables (possibly overridden by what is in the jobfile)

$RCP = $ENV{ RCP } || "rcp";
$RSH = $ENV{ RSH } || "rsh";

# read the jobfile and extract environment variables
open( JOBF, "<$jobfile" ) or die "Cannot read $jobfile: $!\n";
@job = <JOBF>;
close JOBF;

# extract the exported variables from jobfile
foreach ( @job ) {
   if  ( m~(\w+)=(.*)\sexport\s+(\w+)\s*($|#)~ and $1 eq $3 ) {
      my ($var, $val ) = ( $1, $2 );
      $val  =~ s~\s*$~~;	# remove trailing white space
      $$var = $val;
   }
}
# get the required environment variables

foreach $var ( qw/ HM_LIB HM_DATA COMPCENTRE / ) {
   $$var=$ENV{$var} || die "$var not in the environment\n";
}

$__mSMS__ = $ENV{__mSMS__};

use Cwd;

$hm_lib = "$HM_LIB/scr";
$submission = $ENV{SUBMISSION} || "$hm_lib/submission.db";
unless ( do $submission ) {
   die "could not compile submission data: $@\n" if $@;
   die "could not load submission data: $!\n";
}

# skip completed job, note END section at bottom
exit if $complete;

# substitutions

# process headers and trailers
$headers  = Edit( $headers,  %edit );
$trailers = Edit( $trailers, %edit );

# write the jobfile
open( JOBF, ">$jobfile-q" ) or die "Cannot write $jobfile-q: $!\n";
print JOBF $headers;
foreach ( @job ) {
# if the line is to export a variable, export the new value
   if  ( m~(\w+)=(.*)\s+export\s(\w+)\s*($|#)~ and $1 eq $3 ) {
      print JOBF "$1=$$1 export $1\n";
   } else {
      print JOBF $_;
   }
}
print JOBF $trailers;
close JOBF;
chmod 0744, "$jobfile-q";

# the submission sequence
$submit  = Edit( $submit,  %edit );

# submit job
if ( $ENV{ DEBUG } > 8 ) {
   print "submit is $submit\n";
   die "job not submitted because DEBUG exceeds 8\n";
} else {
   print "To submit: $submit\n";
   system( $submit ) && die "system( $submit ) failed: $?\n";
}

# ------------------------------------------------------------------------------
sub Edit{
# Edit: edit a string (NB: no recursion yet!)
# synopsis: $edited = Edit ( $unedited)
# author: Gerard Cats, 15 April 2004
   my $string = shift;
   my %edit   = @_;
   while (($key,$val) = each %edit ) {
      $string =~ s~%$key%~$val~g;
   }
   return $string;
}
# ------------------------------------------------------------------------------
# Exit:
# Upon exit, some information may have to be passed to (mini-)SMS:
# 1. If aborted, signal that
# 2. if OK, but $complete is set to non-zero, the job does not have to
#	be executed at all. In that case, signal 'complete'
# author: Gerard Cats, 18 April 2004

END {
   if ( $? ) {			# Error exit
      if ( $__mSMS__ ) {	# tell mini-SMS about abort
         my $smsname = $SMSNAME; $smsname =~ s~/~%~g;
         open SGN, ">$SMSFLAGDIR/$smsname.active";
         close SGN;
         if ( open( JOBOUT, ">$jobout" ) ) {
            print JOBOUT "SMS-> aborted\n";
            close JOBOUT;
         }
         open SGN, ">$SMSFLAGDIR/$smsname.aborted";
         close SGN;
      }
   } elsif ( $complete ) {	# the job will be skipped
      if ( $__mSMS__ ) {	# tell mini-SMS about complete
         my $smsname = $SMSNAME; $smsname =~ s~/~%~g;
         open SGN, ">$SMSFLAGDIR/$smsname.active";
         close SGN;
         if ( open( JOBOUT, ">$jobout" ) ) {
            print JOBOUT "SMS-> complete\n";
            close JOBOUT;
         }
         open SGN, ">$SMSFLAGDIR/$smsname.complete";
         close SGN;
      }
   }
}
