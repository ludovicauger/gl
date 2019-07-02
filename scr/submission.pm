# $Id$
# define the  jobs and their submission sequences
#------------------------------------------------
# Gerard Cats, July 2004
# Daniel Santos-Muñoz, 2014

push @INC, split(":",$ENV{PATH});
eval 'require "Env_submit"' ;
if ( $@ ) { print STDERR "$@\n"; }

require $ENV{HM_LIB}.'/suites/'.$ENV{PLAYFILE}.'.pm';

$instructions = <<EOI;
This file is the data file to be used by "Submit.pl".
A job file will be constructed and this job file will be submitted
with the string $submit (in which the title of the job file to be
submitted must be $jobfile-q).
Both the job file title and $submit will be edited according to
the hash in %edit (strings of the form %$key% will be replaced by
$value. This currently will not be done recursively).
The constructed job file will look like:

headers
input job file (with substituted export variables)
trailers

headers and trailers are given below. They are also edited according
to %edit.
headers and trailers are constructed by a subroutine because
they are multi-line and perhaps multi-complex.

You are allowed to change the environment variables. E.g. if COFLAGS
is exported in the input job file by a line exactly matching:
COFLAGS="-d 2004/12/31" export COFLAGS
then assigning $COFLAGS = "\"-d 2004/12/30\""  will result in the line
COFLAGS="-d 2004/12/30" export COFLAGS
in the $jobfile-q file. Note that you have to explicitly set the surrounding
quotes by including quoted quotes (\") when you set $COFLAGS. This, of
course, is needed for all environment variables of which the value contains
shell metacharacters.

First a set of defaults for $submit, %edit, etc. will be given,
then overrides per job are allowed. For this, jobs are identified by
$ECF_NAME.

EOI

# The following jobs can be skipped

$complete = 0 ;

# Get the ensmember, and its dtgbeg
my $dtgbeg = $ENV{DTGBEG};
if ( defined $ENSMBR and $ENSMBR >= 0 ) {
  $ensmbr = $ENSMBR;
  $dtgbeg = &Env('DTGBEG',$ensmbr);
} else {
  $ensmbr = -1;
}
# Get the ensmember, and its dtgbeg2
my $dtgbeg2 = $ENV{DTGBEG2};
if ( defined $ENSMBR and $ENSMBR >= 0 ) {
  $dtgbeg2 = &Env('DTGBEG2',$ensmbr);
}

# No assimilation during first cycle
my $dtg = sprintf("%08d%02d",$YMD,$HH);
if ( ( $dtg eq $dtgbeg and
     (&Env('ANAATMO',$ensmbr) eq '3DVAR' or
      &Env('ANAATMO',$ensmbr) eq '4DVAR' or
      &Env('ANAATMO',$ensmbr) eq 'LETKF' or
      &Env('ANASURF',$ensmbr) eq 'CANARI_OI_MAIN' or
      &Env('ANASURF',$ensmbr) eq 'CANARI_EKF_SURFEX 'or 
      &Env('ANASURF',$ensmbr) eq 'OI' or
      &Env('ANASURF',$ensmbr) eq 'EKF' ) 
     ) or 
   ( $dtg eq $dtgbeg2 and &Env('ANAATMO',$ensmbr) eq 'LETKF' and &Env('LETKF_LAG',$ensmbr) eq 'yes' ) )
   { 
  $complete = 1 if ($ECF_NAME =~ m~Analysis/AnUA~ && ! ($ECF_NAME =~ m~Analysis/AnUA/Fetch_assim_data~));
  $complete = 1 if ($ECF_NAME =~ m~Analysis/AnSFC~);
  $complete = 1 if ($ECF_NAME =~ m~StartData/Bator~);
  $complete = 1 if ($ECF_NAME =~ m~LSmixBC~);
  $complete = 1 if ($ECF_NAME =~ m~StartData/Pertobs_ecma~);
  $complete = 1 if ($ECF_NAME =~ m~Analysis/Addsurf~);
  $complete = 1 if ($ECF_NAME =~ m~PostAnalysis~);
  $complete = 1 if ($ECF_NAME =~ m~/odb2ascii~);
  $complete = 1 if ($ECF_NAME =~ m~Perturbations/RunBgpert~);
  $complete = 1 if ($ECF_NAME =~ m~Perturbations/ListenMbr~);
  $complete = 1 if ($ECF_NAME =~ m~Perturbations/BlendBgpert~);
  $complete = 1 if ($ECF_NAME =~ m~MakeCycleInput/Hour/Cycle/Observations~);
  $complete = 1 if ($ECF_NAME =~ m~MakeCycleInput/Hour/Cycle/Additive_inflation~);
  $complete = 1 if ($ECF_NAME =~ m~Obsmonitor~);

} else {
  $complete = 1 if ((( &Env('ANASURF',$ensmbr) !=~ /\b(none|fgcopy)\b/ and $is_coldstart eq 'no' ) or 
                     ( $ensmbr >= 0 and &Env('ANASURF',$ensmbr) =~ /\b(none|fgcopy)\b/
                       and &Env('ENSCTL',$ensmbr) != $ensmbr and $is_coldstart eq 'no' )
                    ) and ($ECF_NAME =~ m~Prep_ini_surfex~ )) ;

  $compete = 1 if ( &Env('PERTSURF',$ensmbr) eq 'model' and $is_coldstart eq 'yes' and $ECF_NAME =~ m~PertSFC~) ;

  $complete = 1 if ($ECF_NAME =~ m~Festat~ && $dtg ne $ENV{DTGEND} ) ;
  $complete = 1 if ($ECF_NAME =~ m~Forecasting/Dfi~);   # Turn off ALARO fdfi after cold start
}

# TITAN+ gridPP stuff
if ( &Env('ANASURF',$ensmbr) eq 'OI' or &Env('ANASURF',$ensmbr) eq 'EKF' ){
  $complete = 1 if ($ECF_NAME =~ m~t2m/netatmo2titan~ && &Env('NETATMO_OBS_T2M',$ensmbr) == 0 ) ;
  $complete = 1 if ($ECF_NAME =~ m~t2m/bufr2titan~ && &Env('SYNOP_OBS_T2M',$ensmbr) == 0 ) ;
  $complete = 1 if ($ECF_NAME =~ m~rh2m/netatmo2titan~ && &Env('NETATMO_OBS_RH2M',$ensmbr) == 0 ) ; 
  $complete = 1 if ($ECF_NAME =~ m~rh2m/bufr2titan~ && &Env('SYNOP_OBS_RH2M',$ensmbr) == 0 ) ;
  $complete = 1 if ($ECF_NAME =~ m~sd/bufr2titan~ && &Env('SYNOP_OBS_SD',$ensmbr) == 0 ) ;
}

# Check on building obsmon
if ( &Env('OBSMONITOR',$ensmbr) !~ m~obstat~ ){
  $complete = 1 if ($ECF_NAME =~ m~Make_obsmon~ ) ;
}

# An ensemble experiment with a warmup period runs only control(s) during that period
if ( exists $ENV{WARMUP_PERIOD} and $ensmbr >= 0 ) {
  my $ensctl = &Env('ENSCTL',$ensmbr);
  if ( $ensctl != $ensmbr ) {
    my $warmup = $ENV{WARMUP_PERIOD} * 24;
    my $dtgwarm = qx(mandtg $ENV{DTGBEG} + $warmup); chomp $dtgwarm;
    $complete = 1 if ( $dtg < $dtgwarm );
  }
}
# a sample algorithm (how to vary LL with time of day: long forecast at main hours only)
# note that still LL may be overwritten by a command-line argument
if ( $ENV{SIMULATION_TYPE} eq 'climate' ) {
  if ( $dtg > 0 ) {
    $LL=`export DTG=$dtg ; Update_LL 2>&1`;
  }
} else {
  $LL = qx( DTG=$dtg; HH2LL.pl $HH $ensmbr );
}
chomp $LL;

# Set boundary jobs that have nothing to do complete immediately,
# without invoking background or batch jobs
if ( $ECF_NAME =~ m|Boundaries/(.*)/?LBC(\d+)/| ) {
  $mll = $2;
  $mbr = $1;
  if ( $mbr =~ /^Mbr(\d{3})/ ) {
    $mbr = $1;
  } else {
    $mbr = -1;
  }
  $bdint = &Env('BDINT',$mbr);
  $mll=$LBCN + $mll * $bdint ;
  $cll = $LL + $bdint - $LL % $bdint ;
  $complete = 1 if ($mll > $cll);
}

#Set member tasks complete if HH is not in their HH_LIST list
if ( not $complete and $ECF_NAME =~ m|/Mbr\d{3}/| ) {
  $complete = 1;
  my @cycles = &expand_list(&Env('HH_LIST',$ensmbr),"%d");
  for (my $i=0; $i<=$#cycles; $i++) {
    if ( $HH == $cycles[$i] ) {
      $complete = 0;
      last;
    }
  }
}

if ( $complete ) {
  print STDERR "$ECF_NAME was set complete by submission.db\n";
  goto THE_END;
}

# defaults:

$host = 0;	# run on this host ($host is the host number)


# default jobout title
unless ( defined $jobout ) {
  die "jobout is undefined\n";
  $jobout = "$ECF_NAME.$ECF_TRYNO";
}


#
# Fetch the host dependent settings in Env_submit
#
my $job_list = &get_job($ECF_NAME);
if ( ref($job_list) eq 'HASH' ) {
  my %is_special = map {$_=>1} ('SUBMIT','HOST','RUNHOST','KILL','VIEW','EOJ','TRAILER');
  $submit_commands = '';
  for my $role ( sort keys %{ $job_list } ) {
    unless ( exists $is_special{$role} ) {
      $submit_commands .= $job_list->{$role} . "\n";
    }
  }
  $submit = $job_list->{'SUBMIT'};
  $host = $job_list->{'HOST'};
  $runhost = $job_list->{'RUNHOST'};
  $kill_cmd = $job_list->{'KILL'};
  $view_cmd = $job_list->{'VIEW'};
  $eoj = $job_list->{'EOJ'};
  $trailer = $job_list->{'TRAILER'};
} else {
  ## Old style return_job, should be cleaned away
  die "Not interested in this old crap\n";
  ##($submit_commands,$submit,$host,$RUNHOST,$kill_cmd) = &get_job($ECF_NAME) ;
}

# Some jobs MUST be run on the local host, in the background
if ( $ECF_NAME =~ m~InitRun|LogProgress~ ) {
   $submit = "$jobfile-q > $jobout 2>&1 &";
   $host = 0;
}

#
# Create jobout directories
#

if ( $host == 0 ) {
   @joboutdir=split('/', $jobout);
   $#joboutdir -= 1;	# last element in path is the filename, not a directory
   foreach ( @joboutdir ) {
      $j_h .= $_ . '/';
      unless ( -d $j_h ) {
         undef $!;
         mkdir $j_h, 0755; if ( $! ) {print STDERR "Could not mkdir $j_h: $!\n"; exit 1}
      }
   }
} else {
   @joboutdir=split('/', $jobout_host1);
   $#joboutdir -= 1;	# last element in path is the filename, not a directory
   $j_h = join('/',@joboutdir);
   print STDERR "ssh $runhost 'mkdir -p $j_h'\n";        
   system ("ssh $runhost 'mkdir -p $j_h'");        
}

# Env_system and PseudoEnvironment for this host
$Env_system = ${"HM_LIB$host"} . "/Env_system";

# Create headers

$headers = &Headers ( $ECF_NAME,$submit_commands,$kill_cmd,$view_cmd,$eoj );

# Handle different forecast lengths, $LL is computed above
$headers.= "LL=$LL\n" if ($LL ne '');

# create trailers

$trailers = &Trailers( $ECF_NAME,$trailer );

 THE_END:

1;

# ------------------------------------------------------------------------------
sub Headers{
# Headers: template for headers
# synopsis: $jobheaders = Headers( $JOB )
# author: Gerard Cats, 15 April 2004
   my $job = shift;
   my $submit_headers = shift;
   my $kill_command = shift;
   my $view_command = shift;
   my $eoj_command = shift;
   my $HH=sprintf "%2.2d", $HH;
   my $lines = "";
   $lines .= <<EOH;
#!/bin/bash
EOH

   $lines .= $submit_headers;
   $lines .= "initcmd=\"kill=$kill_command&&view=$view_command\"\n";
   $lines .= "killcmd=\"$kill_command\"\n";
   $lines .= "eojcmd=\"$eoj_command\"\n";
   $lines .= <<EOH;
ulimit -S -s unlimited || ulimit -s
ulimit -S -m unlimited || ulimit -m
ulimit -S -d unlimited || ulimit -d
EOH

   return $lines;
}
# ------------------------------------------------------------------------------
sub Trailers{
# Trailers: template for trailers
# synopsis: $jobheaders = Trailers( $JOB )
# author: Gerard Cats, 15 April 2004
   my($job,$trailer) = @_;
   my $lines = "";
   if ($trailer) {
     $lines .= "$trailer\n";
   }
   return $lines;
}
# ------------------------------------------------------------------------------
sub return_job {
  my $family = shift;

  # Defaults
  unless ( exists $job_list{$family} ) { $family = 'default'; } ;
  $job_list{$family}{'RUNHOST'} ||= $RUNHOST;
  $job_list{$family}{'SUBMIT'}  ||= "$jobfile-q > $jobout 2>&1 &";
  $job_list{$family}{'KILL'}    ||= 'KillPid $$';

  return $job_list{$family};   # Note: hash reference

}
# ------------------------------------------------------------------------------
sub build_list {
  push @_, 'scalar','par' unless(@_);
  foreach $f ( @_) {
    $my_list = $f."_list";
    $my_job  = $f."_job";
    foreach $job ( @{ $my_list } ) {
      for my $key ( keys %{ $my_job } ) {
        $job_list{$job}{$key} = ${$my_job}{$key} ;
      }
    }
  }
}

1;	# to succeed do file
