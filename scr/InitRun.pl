#!/usr/bin/perl
# $Id: InitRun.pl 5001 2007-03-13 15:58:01Z towil $

# Usage: $0 Env_system
# create hostDescriptions.h and create directories on other hosts
# fill those directories with the files defining the experiment
# this script is supposed to be executed from its parent, InitRun.sms

# Gerard cats, July 2004

$env_system = shift;
die "Usage: $0 Env_system\n" unless -x $env_system;

# get the required environment variables

foreach $var ( qw/ EXP HM_WD HOST0 HM_REV HOST_INSTALL 
                   HARMONIE_CONFIG
                   RSYNC_EXCLUDE BUILD_ROOTPACK MAKEUP/ ) {
   die "$var not in the environment\n" unless defined $ENV{ $var };
   $$var= $ENV{ $var };
}
# get the optional environment variables

$RCP = $ENV{ RCP } || "rcp";
$RSH = $ENV{ RSH } || "rsh";
$RSYNC = $ENV{ RSYNC } || "rsync";

$HM_CMODS = $ENV{ HM_CMODS };		# leave empty if empty!
# Process info from HM_CLA (the user-supplied variable settings
# on the Hirlam command line, should override everything else)

foreach ( split /\s+/, $ENV{ HM_CLA } ) {
   my ($var, $val ) = split /=/;
   if ($var eq 'LL') {
      $var = 'LLMAIN';
      s/^LL=/LLMAIN=/;
   }
   $hm_cla .= "$_\nexport $var\n" if $var =~ m~^\w+$~;
}

# extract info from Env_system and create host descriptions file
# --------------------------------------------------------------

# loop over hosts

$n = 0;
while ( $ENV{ "HOST$n" } ) {
   $host = $ENV{ "HOST$n" };

# extract relevant information from Env_system

# the method to this is to execute Env_system for this host, and
# then echo the requested variables, separated by \; (which is unlikely to
# occur in any of the variables)

   ( $hm_data[ $n ], $hm_lib[ $n ], $mkdir[ $n ] ) =
      split "\;",
      `FAKEHOST=yes SMSHOST=$host; . $env_system  >&2; echo \$HM_DATA\\;\$HM_LIB\\;\$MKDIR\\;`;

# this host
# ---------
   if ( $n == 0 ) {

# open hostDescriptions.h
      open HD, ">$hm_lib[ $n ]/sms/hostDescriptions.h" or die "cannot open hostDescriptions.h:$!\n";

# remote hosts
# ------------
   } else {

# make directories
      system "$RSH $host '$mkdir[ $n ] $hm_data[ $n ]'";
      system "$RSH $host '$mkdir[ $n ] $hm_lib[ $n ]'";
   }

# hostDescriptions
# ----------------
   print HD "# $n\t$host\n";
   print HD "HM_DATA$n=$hm_data[ $n ]\texport HM_DATA$n\n";
   print HD "HM_LIB$n=$hm_lib[ $n ]\texport HM_LIB$n\n";

   $n ++;
}

# add info from HM_CLA
print HD "# Hirlam Command Line Arguments HM_CLA\n";
print HD $hm_cla;

close HD;

# create the sandboxes on all hosts where the system needs to be installed
# ------------------------------------------------------------------------

# loop over hosts

$n = 0;
while ( $ENV{ "HOST$n" } ) {
   my $s = "";
   $host = $ENV{ "HOST$n" };

   if ( $HOST_INSTALL =~ m~(^|:)$n(:|$)~ ) {	# : separated list

      if ( $n == 0 ) {

         if ( ! -e "$HM_WD/experiment_is_locked" ) {

            $s .= "cd $hm_lib[ $n ]\n";
            # extract all unless the user thinks it is not necessary
            if ( $MAKEUP eq 'yes' ) { $EXCLUDE_SRC = "" ; } else { $EXCLUDE_SRC="--exclude=/src" } ;
           
            $s .= "$RSYNC -vau $RSYNC_EXCLUDE $EXCLUDE_SRC $HM_REV/ .;" ;
            # extract src if we are going to build a rootpack
            $s .= "$RSYNC -vau $RSYNC_EXCLUDE $HM_REV/src ./rep_src ; " if ( $BUILD_ROOTPACK eq 'yes' && $MAKEUP eq 'no') ;

         } ;

      }else {
         $s .= "$RSH $host '" unless $n == 0;	# remote execution
         $s .= "cd $hm_lib[ $n ]\n";

# extract src if we are going to build a rootpack
      $s .= "$RSYNC -vau $RSYNC_EXCLUDE $HM_REV/src ./rep_src    ; " if ( $n == 0 && $BUILD_ROOTPACK eq 'yes' && $MAKEUP eq 'no' ) ;
# on hosts different from HOST0, overwrite with files in HM_LIB on HOST0; these
# already include the system-wide and user mods
      $s .= "$RSYNC -vau --exclude=$HARMONIE_CONFIG $RSYNC_EXCLUDE $HOST0:$hm_lib[ 0 ]/ .\n" ;
      $s .= "'" ;			# close remote execution string

      } ;

      unless ( $s eq "" ) { System( $s ) && die; } ;

   }
#  on HOST0, overwrite with system-wide and user mods
   if ( $n == 0 ) {
      $s  = "";
      $s .= "$RSYNC -vau $RSYNC_EXCLUDE $HM_CMODS/ .\n" if $HM_CMODS;
      $s .= "$RSYNC -va  $RSYNC_EXCLUDE $HM_WD/ .\n";
      System( $s ) && die;
   }
   $n ++;
}

#-------------------------------------------------------------------------------
sub System{
# System: invoke a system and treat errors
# usage: $status = System( command ) && exit $status;
# Gerard Cats,  8 March 2005
   my $s = system( @_ );
   if ( $s ) {
      my ($exit, $sign, $core) = ( $? >> 8, $? & 127, $? & 128 );
      print STDERR "system(", join(' ',@_), ")failed: exit code=$exit, signal $sign\n"
   }
   return $s;
}
