use warnings;
use strict;

my $gems_ghg = $ENV{GEMS_GHG};
my $gems_grg = $ENV{GEMS_GRG};
my $gems_aero = $ENV{GEMS_AERO};
my $gems_trac = $ENV{GEMS_TRAC};
my $namgfl=0;

my $ghg_nam = $ENV{GHG_NAM};
my $grg_nam = $ENV{GRG_NAM};
my $aero_nam = $ENV{AERO_NAM};
my $aeroml_extra_nam = $ENV{AEROML_EXTRA_NAM};
my $uvml_extra_nam = $ENV{UVML_EXTRA_NAM};
my $trac_nam = $ENV{TRAC_NAM};

my $nghg = $ENV{NGHG};
my $nch4 = $ENV{NCH4};
my $ngrg = $ENV{NGRG};
my $naero = $ENV{NAERO};
my $naeroml_extra = $ENV{NAEROML_EXTRA};
my $nuvml_extra = $ENV{NUVML_EXTRA};
my $ntrac = $ENV{NTRAC};

my $nghgsfc = $ENV{NGHGSFC};
my $naerosfc = $ENV{NAEROSFC};
my $naeroaod = $ENV{NAEROAOD};
my $naeropm = $ENV{NAEROPM};

my $ghg_sfc_nam = $ENV{GHG_SFC_NAM};
my $ghg_tc_nam = $ENV{GHG_TC_NAM};
my $lco2diu = $ENV{LCO2DIU};
my $LNEE_ONLINE = $ENV{LNEEONLINE};
my $grg_tc_nam = $ENV{GRG_TC_NAM};
my $aero_sfc_nam = $ENV{AERO_SFC_NAM};
my $aero_aod_nam = $ENV{AERO_AOD_NAM};
my $aero_pm_nam = $ENV{AERO_PM_NAM};
my $trac_tc_nam = $ENV{TRAC_TC_NAM};

my $gems_co2_flux_setup = $ENV{GEMS_CO2_FLUX_SETUP};

my $lfire = $ENV{LFIRE};

my $var;
my $val;

for (<>) {
  if (m/NAMGFL/) {
    print "\&NAEAER\n";
    print "\/\n";
    print "\&NAMGFL\n";
    $gems_ghg =~ s/!/\n/g; print $gems_ghg;
    $gems_grg =~ s/!/\n/g; print $gems_grg;
    $gems_aero =~ s/!/\n/g; print $gems_aero;
    $gems_trac =~ s/!/\n/g; print $gems_trac;
    print "LFIRE=".$lfire.",\n";
    $namgfl=1
  }
  elsif (m/NAEPHY/) {
    print "\&NAEPHY\n";
    print "LECO2DIU=".$lco2diu.",\n";
    print "LNEEONLINE=".$LNEE_ONLINE.",\n";
    $gems_co2_flux_setup =~ s/!/\n/g; print $gems_co2_flux_setup
  }
  elsif (m/NFP3DFS/) { chomp($_);
    if (m/^(\w+)=(\d+)/) {
      $var=$1;
      $val=$2;
    }
    print $var."=".($val+$nghg+$nch4+$ngrg+$naero+$naeroml_extra+$nuvml_extra+$ntrac).",\n"
  }
  elsif (m/NFP3DFP/) { chomp($_);
    if (m/^(\w+)=(\d+)/) {
      $var=$1;
      $val=$2;
    }
    print $var."=".($val+$nghg+$nch4+$ngrg+$naero+$ntrac).",\n"
  }
  elsif (m/NFPPHY/) { chomp($_);
    if (m/^(\w+)=(\d+)/) {
      $var=$1;
      $val=$2;
    }
    print $var."=".($val+$nghgsfc+$nghg+$ngrg+$naerosfc+$naeroaod+$naeropm+$ntrac).",\n"
  }
  elsif (m/MFP3DFS/) { chomp($_);
    print $_.${ghg_nam}.${grg_nam}.${aero_nam}.${aeroml_extra_nam}.${uvml_extra_nam}.${trac_nam}."\n"
  }
  elsif (m/MFP3DFP/) { chomp($_);
    print $_.${ghg_nam}.${grg_nam}.${aero_nam}.${trac_nam}."\n"
  }
  elsif (m/MFPPHY/) { chomp($_);
    print $_.${ghg_sfc_nam}.${ghg_tc_nam}.${grg_tc_nam}.${aero_sfc_nam}.${aero_aod_nam}.${aero_pm_nam}.${trac_tc_nam}."\n"
  }
  else {
    print $_
  }
}

if ($namgfl eq 0) {
    print "\&NAEAER\n";
    print "\/\n";
    print "\&NAMGFL\n";
    $gems_ghg =~ s/!/\n/g; print $gems_ghg;
    $gems_grg =~ s/!/\n/g; print $gems_grg;
    $gems_aero =~ s/!/\n/g; print $gems_aero;
    $gems_trac =~ s/!/\n/g; print $gems_trac;
    print "LFIRE=".$lfire.",\n"
}
