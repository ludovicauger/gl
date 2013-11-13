use warnings;
use strict;

my $namgfl=0;

my $chem_list = $ENV{CHEM_LIST};
my $nchem = $ENV{NCHEM};
#no postprocessing
my $nchem_p = 0;
my $nchem_phy = $ENV{NCHEMSFC};

my $chem_tc_nam = $ENV{CHEM_TC_NAM};
my $chem_sfc_nam = $ENV{CHEM_SFC_NAM};
my $chem_nam = $ENV{CHEM_NAM};
my $chem_nam_p = "";

my $var;
my $val;

for (<>) {
  if (m/NAMGFL/) {
    print "\&NAMGFL\n";
    $chem_list =~ s/!/\n/g; print $chem_list;
    $namgfl=1
  }
  elsif (m/NFP3DFS/) { chomp($_);
    if (m/^(\w+)=(\d+)/) {
      $var=$1;
      $val=$2;
    }
    print $var."=".($val+$nchem).",\n"
  }
  elsif (m/NFP3DFP/) { chomp($_);
    if (m/^(\w+)=(\d+)/) {
      $var=$1;
      $val=$2;
    }
    print $var."=".($val+$nchem_p).",\n"
  }
  elsif (m/NFPPHY/) { chomp($_);
    if (m/^(\w+)=(\d+)/) {
      $var=$1;
      $val=$2;
    }
    print $var."=".($val+$nchem_phy).",\n"
  }
  elsif (m/MFP3DFS/) { chomp($_);
    print $_.${chem_nam}."\n"
  }
  elsif (m/MFP3DFP/) { chomp($_);
    print $_.${chem_nam_p}."\n"
  }
  elsif (m/MFPPHY/) { chomp($_);
    print $_.${chem_sfc_nam}.${chem_tc_nam}."\n"
  }
  else {
    print $_
  }
}

if ($namgfl eq 0) {
    print "\&NAMGFL\n";
    $chem_list =~ s/!/\n/g; print $chem_list
}
