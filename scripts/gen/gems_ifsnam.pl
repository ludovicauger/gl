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
my $trac_nam = $ENV{TRAC_NAM};

my $nghg = $ENV{NGHG};
my $nch4 = $ENV{NCH4};
my $ngrg = $ENV{NGRG};
my $naero = $ENV{NAERO};
my $ntrac = $ENV{NTRAC};

my $nghgsfc = $ENV{NGHGSFC};
my $naerosfc = $ENV{NAEROSFC};

my $ghg_sfc_nam = $ENV{GHG_SFC_NAM};
my $ghg_tc_nam = $ENV{GHG_TC_NAM};
my $lco2diu = $ENV{LCO2DIU};
my $grg_tc_nam = $ENV{GRG_TC_NAM};
my $aero_sfc_nam = $ENV{AERO_SFC_NAM};
my $trac_tc_nam = $ENV{TRAC_TC_NAM};

my $gems_co2_flux_setup = $ENV{GEMS_CO2_FLUX_SETUP};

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
    $namgfl=1
  }
  elsif (m/NAEPHY/) {
    print "\&NAEPHY\n";
    print "LECO2DIU=".$lco2diu.",\n";
    $gems_co2_flux_setup =~ s/!/\n/g; print $gems_co2_flux_setup
  }
  elsif (m/NFP3DFS/) { chomp($_);
    if (m/^(\w+)=(\d+)/) {
      $var=$1;
      $val=$2;
    }
    print $var."=".($val+$nghg+$nch4+$ngrg+$naero+$ntrac).",\n"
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
    print $var."=".($val+$nghgsfc+$nghg+$ngrg+$naerosfc+$ntrac).",\n"
  }
  elsif (m/MFP3DFS/) { chomp($_);
    print $_.${ghg_nam}.${grg_nam}.${aero_nam}.${trac_nam}."\n"
  }
  elsif (m/MFP3DFP/) { chomp($_);
    print $_.${ghg_nam}.${grg_nam}.${aero_nam}.${trac_nam}."\n"
  }
  elsif (m/MFPPHY/) { chomp($_);
    print $_.${ghg_sfc_nam}.${ghg_tc_nam}.${grg_tc_nam}.${aero_sfc_nam}.${trac_tc_nam}."\n"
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
    $gems_trac =~ s/!/\n/g; print $gems_trac
}
