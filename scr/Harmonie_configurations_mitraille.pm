#!/usr/bin/perl -w

use strict;
#
# Configurations for mitraillette
#

sub Harmonie_configurations_mitraille{
  my $config=shift;

  my %config_defs = (

    'AH1S' => {
      'description' => 'AH1S hydrostatic adiabatic E001 with semi-lagrangian 3 time-level advection',
      'namelist'    => 'nam001_fr_3tlsl',
      'LMPOFF'      => 'false',
      'NEINI'       => '0 2',
      'namsubst' => {
         XLOPT_SCALAR => 'LOPT_SCALAR',
         substr6      => 'MBX_SIZE',
         substrA      => 'NB_PROCA',
         substrB      => 'NB_PROCB',
         substrC      => 'NB_PROCT',
         substr2      => 'LMP_OFF',
         substr4      => 'NE_INI',
      },
      'forecast'  => {
         'CNMEXP' => 'ALAD',
         'NCONF'  => '001',
         'VERS'   => 'meteo',
         'MODEL'  => 'aladin',
         'TSTEP'  => '216',
         'NSTOP'  => 'h3',
         'ADVEC'  => 'sli',
      },
      'input' => {
         'FRAN_20080710r0_analyse+0000' => 'ICMSH${CNMEXP}INIT',
         'FRAN_20080710r0_ope_COUPL0000' => 'ELSCF${CNMEXP}ALBC000',
         'FRAN_20080710r0_ope_COUPL0003' => 'ELSCF${CNMEXP}ALBC001',
      },
      'output' => {
        'ICMSH${CNMEXP}+0003' => '${CNMEXP}_ADIAB_${NEINI}_${LMPOFF}_dmA${NBPROCA}B${NBPROCB}003',
      }
   },
  ) ;

  #
  # List available configurations if the requested is not recognized
  #

  if ( ! exists $config_defs{$config} && $config ne "undefined" ) {

    print "\nCould not find mitraillette configuration: $config \n";
    print "Available are:\n\n";

    for my $key ( sort keys %config_defs ) {
      print "  $key\n";
      if ( exists $config_defs{$key}{'description'} ) {
        print "   $config_defs{$key}{'description'}\n";
      };
    } ;
    exit 1 ;
  };
  return %config_defs;
}

sub create_mitraillette_job{
  use strict;

  #
  # Creaton of mitraillette jobs
  #
  # Arguments : CONFIGURATION_NAME PROCESSOR_SET(11,41,22)
  # 

  my $config  = shift;
  my $proc = shift;

  if ( $proc ne "11" && $proc ne "41" && $proc ne "22" ) {
    print "Invalid procmode: $proc\n";
    print "Allowed are:\n";
    print "            11\n";
    print "            41\n";
    print "            22\n";
    exit;
  }

  my $HM_LIB=$ENV{'HM_LIB'};
  unless(defined($HM_LIB)) { print "ERROR: HM_LIB is not set!\n"; exit}
  my $HM_DATA=$ENV{'HM_DATA'};
  unless(defined($HM_DATA)) { print "ERROR: HM_DATA is not set!\n"; exit}
  my $ARCHIVE_ROOT=$ENV{'ARCHIVE_ROOT'};
  unless(defined($ARCHIVE_ROOT)) { print "ERROR: ARCHIVE_ROOT is not set!\n"; exit}

  ##############################################################################
  #
  #  Machine dependent
  #
  #############################################################################
  my $MBX_SIZE=64000000;
  my $LOPT_SCALAR=".true.";
  my ($bddir,$ECP);
  if ( $ENV{'COMPCENTRE'} eq "ECMWF" ) {
    $bddir="ec:hirlam/mitraillette/data/";
    $ECP="ecp";
  }else{
    # bddir must be set for your own mitraillette boundaries
    $bddir="";
    $ECP="cp";
  }
  ############################################################################

  my %conf_def=&Harmonie_configurations_mitraille($config);
  my @lmpoffs=split(" ",$conf_def{$config}{'LMPOFF'});
  my @ninis=split(" ",$conf_def{$config}{'NEINI'});

  # Open job
  mkdir("scr",0755);
  my $mitjob_file="scr/Run_mitraillette";
  open MITJOB, "> $mitjob_file" or die "cannot open $mitjob_file \n";
  # Generate job header
  print MITJOB "#!/bin/bash\n";
  print MITJOB "#Autogenerate job for configuration ".$config." for procmode: $proc\n\n";
  print MITJOB ". header.sh\n";
  print MITJOB ". functions.ksh\n\n";

  print MITJOB "#Binary to test\n";
  print MITJOB "BINARY=\$BINDIR/\$MODEL\n\n";

  my $NBPROCA=int(substr($proc,0,1));
  my $NBPROCB=int(substr($proc,1,1));
  my $NBPROCT=$NBPROCA*$NBPROCB;
  
  foreach my $LMP_OFF ( @lmpoffs ) {
    foreach my $NE_INI ( @ninis ) {
 
      print MITJOB "\necho \"#************** START ****************\"\n";
      print MITJOB   "echo \"#LMP_OFF=$LMP_OFF\"\n";
      print MITJOB   "echo \"#   NINI=$NE_INI\"\n";
      print MITJOB   "echo \"#*************************************\"\n";
      print MITJOB   "echo\n";

      print MITJOB "WRK=\$HM_DATA\n";
      print MITJOB "cd \$WRK\n";
      print MITJOB "WDIR=${config}_${proc}\n";
      print MITJOB "[ -d \$WDIR ] && rm -rf \$WDIR\n";
      print MITJOB "Workdir \$WDIR\n";

      print MITJOB "trap \"Trapbody \$WDIR ; exit 1\" 0\n\n";

      print MITJOB "\n#Processor dependent variables\n";
      print MITJOB "NBPROCA=$NBPROCA\n";
      print MITJOB "NBPROCB=$NBPROCB\n";
      print MITJOB "NBPROCT=$NBPROCT\n";

      print MITJOB "# Where to store output\n";
      print MITJOB "export CYCLE=\$EXP\n";

      print MITJOB "\n#Variables to be used in substitution\n";
      print MITJOB "LMP_OFF=$LMP_OFF\n";
      print MITJOB "NE_INI=$NE_INI\n";
      print MITJOB "MBX_SIZE=$MBX_SIZE\n";
      print MITJOB "LOPT_SCALAR=$LOPT_SCALAR\n";
      print MITJOB "ZOPT=\"\"\n";

      print MITJOB "\n#DR_HOOK settings\n";
      print MITJOB "export DR_HOOK=0\n";
      print MITJOB "export DR_HOOK_IGNORE_SIGNALS=-1\n";


      print MITJOB "\necho \"Substitute namelist\"\n";
      if (defined($conf_def{$config}{'namsubst'})){
        print MITJOB "sed ";
        for my $nams ( sort keys %{ $conf_def{$config}{'namsubst'} } ) {
          print MITJOB "-e \"s/".$nams."/\$".$conf_def{$config}{'namsubst'}{$nams}."/\" \\\n";
        }
        print MITJOB "$HM_LIB/nam/mitraillette/".$conf_def{$config}{'namelist'}." > fort.4\n";
      }
      print MITJOB "\n#Forecast variables\n";
      for my $fc ( sort keys %{ $conf_def{$config}{'forecast'} } ) {
        print MITJOB "export $fc=".$conf_def{$config}{'forecast'}{$fc}."\n";
      }
      print MITJOB "\necho \"Copying boundary and initial files\"\n";
      for my $input ( sort keys %{ $conf_def{$config}{'input'} } ) {
        print MITJOB "$ECP $bddir/$input ".$conf_def{$config}{'input'}{$input}."\n";
     }

      print MITJOB "\necho \"Starting forecast model\"\n";
      print MITJOB "\necho \"==============================================================================\"\n";
      print MITJOB "\$MPPEXEC \$BINARY -c\${NCONF} -v\${VERS} -m\${MODEL} -e\${CNMEXP} -t\${TSTEP} -f\${NSTOP} -a\${ADVEC} \$ZOPT 2>&1";
      print MITJOB "\necho \"==============================================================================\"\n";

      print MITJOB "\n\necho \"Saving ouput\"\n";
      for my $output ( sort keys %{ $conf_def{$config}{'output'} } ) {
        mkdir("$ARCHIVE_ROOT",0755);
        print MITJOB "cp $output $ARCHIVE_ROOT/".$conf_def{$config}{'output'}{$output}."\n";
      }

      print MITJOB "\n\n#Namelist used\n";
      print MITJOB "echo ' Namelist used'\n";
      print MITJOB "echo\n";
      print MITJOB "cat fort.4\n";

      print MITJOB "\n\n#Cat logfiles\n";
      print MITJOB "if [ -a NODE.001_01 ]; then\n";
      print MITJOB "  for file in NODE*; do\n";
      print MITJOB "    echo ' Listing for the parallelised part: file ' \$file\n";
      print MITJOB "    echo\n";
      print MITJOB "    cat \$file\n";
      print MITJOB "  done\n";
      print MITJOB "fi\n\n"; 

      print MITJOB "echo ' File ifs.disp '\n";
      print MITJOB "echo\n";
      print MITJOB "cat ifs.disp\n";

      print MITJOB "\necho ' File ifs.stat '\n";
      print MITJOB "echo\n";
      print MITJOB "cat ifs.stat\n";

      print MITJOB "echo \" Present files in the workdir \$WDIR\"\n";
      print MITJOB "echo\n";
      print MITJOB "ls -l\n";

      print MITJOB "\n# Clean up\n";
      print MITJOB "cd ..\n";
      print MITJOB "rm -fr \$WDIR\n";

      print MITJOB "\necho \"#*************** END *****************\"\n";
    }
  }

  print MITJOB "\n# Normal exit\n";
  print MITJOB "trap - 0\n";

  # Make job executable
  chmod(0755, $mitjob_file);
}
return 1;
