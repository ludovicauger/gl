#!/usr/bin/perl -w

use strict;
#
# Configurations for HARMONIE
#

sub Harmonie_configurations{
  my $config=shift;
  my $domain=shift;
  my $vertlev=shift;
  my $mode=shift;

  my %config_defs = (

    # Standard ALADIN 3DVAR
    'ALADIN_3DVAR' => {
      'description' => 'Harmonie 3DVAR aladin',
      'PHYSICS'     => 'aladin',
      'SURFACE'     => 'old_surface',
      'DYNAMICS'    => 'h',
      'ANAATMO'     => '3DVAR',
      'ANASURF'     => 'CANARI',
      'DFI'         => 'idfi',
      'HOST_MODEL'  => 'ifs',
      'DOMAIN'      => 'SCANDINAVIA_5.5',
      'VLEV'        => 'HIRLAM_60',
    },

    # 4DVAR
    'ALADIN_4DVAR' => {
      'description' => 'Harmonie 4DVAR',
      'PHYSICS'     => 'aladin',
      'SURFACE'     => 'old_surface',
      'DYNAMICS'    => 'h',
      'ANAATMO'     => '4DVAR',
      'ANASURF'     => 'CANARI',
      'ANASURF_MODE'=> 'after',
      'DFI'         => 'idfi',
      'HOST_MODEL'  => 'ifs',
      'DOMAIN'      => 'SCANDINAVIA',
      'VLEV'        => 'HIRLAM_60',
    },

    # ALADIN with SURFEX 3DVAR and OI_MAIN
    'ALADIN_3DVAR_SURFEX' => {
      'description' => 'ALADIN with surfex using 3DVAR and CANARI_OI_MAIN',
      'PHYSICS'     => 'aladin',
      'SURFACE'     => 'surfex',
      'DYNAMICS'    => 'h',
      'ANAATMO'     => '3DVAR',
      'ANASURF'     => 'CANARI_OI_MAIN',
      'DFI'         => 'fdfi',
      'HOST_MODEL'  => 'ifs',
      'DOMAIN'      => 'SCANDINAVIA', 
      'VLEV'        => 'HIRLAM_60',
    },

    # ALADIN with SURFEX and OI_MAIN
    'ALADIN_SURFEX' => {
      'description' => 'ALADIN with surfex and surface DA only',
      'PHYSICS'     => 'aladin',
      'SURFACE'     => 'surfex',
      'DYNAMICS'    => 'h',
      'ANAATMO'     => 'blending',
      'ANASURF'     => 'CANARI_OI_MAIN',
      'DFI'         => 'fdfi',
      'HOST_MODEL'  => 'ifs',
      'DOMAIN'      => 'SCANDINAVIA',
      'VLEV'        => 'HIRLAM_60',
    },

    # ALADIN
    'ALADIN' => {
      'description' => 'ALADIN with old surface and surface DA only',
      'PHYSICS'     => 'aladin',
      'SURFACE'     => 'old_surface',
      'DYNAMICS'    => 'h',
      'ANAATMO'     => 'blending',
      'ANASURF'     => 'CANARI',
      'DFI'         => 'fdfi',
      'HOST_MODEL'  => 'ifs',
      'DOMAIN'      => 'SCANDINAVIA',
      'VLEV'        => 'HIRLAM_60',
    },

    # AROME with 3D-VAR
    'AROME_3DVAR' => {
      'description' => 'Standard AROME settings with DA',
      'PHYSICS'     => 'arome',
      'DYNAMICS'    => 'nh',
      'SURFACE'     => 'surfex',
      'ANAATMO'     => '3DVAR',
      'ANASURF'     => 'CANARI_OI_MAIN',
      'DFI'         => 'none',
      'HOST_MODEL'  => 'ifs',
      'DOMAIN'      => 'DENMARK',
      'VLEV'        => '65',
    },

    # AROME no 3D-VAR but default blending of upper air from boundaries
    'AROME' => {
      'description' => 'Standard AROME settings without upper air DA',
      'PHYSICS'     => 'arome',
      'SURFACE'     => 'surfex',
      'DYNAMICS'    => 'nh',
      'ANAATMO'     => 'blending',
      'ANASURF'     => 'CANARI_OI_MAIN',
      'DFI'         => 'none',
      'HOST_MODEL'  => 'ifs',
      'DOMAIN'      => 'DENMARK',
      'VLEV'        => '65',
    },

    # Default ALARO with blending
    'ALARO' => { 
      'description' => 'Standard ALARO settings without upper air DA',
      'PHYSICS'     => 'alaro',
      'DYNAMICS'    => 'h',
      'SURFACE'     => 'surfex',
      'ANAATMO'     => 'blending',
      'ANASURF'     => 'CANARI_OI_MAIN',
      'DFI'         => 'fdfi',
      'HOST_MODEL'  => 'ifs',
      'DOMAIN'      => 'SCANDINAVIA_5.5',
      'VLEV'        => '65',
    },

    # AROME no 3D-VAR but default blending of upper air from boundaries
    'AROME_CLIMSIM' => {
      'description' => 'AROME climate simulation',
      'SIMULATION_TYPE' => 'climate',
      'PLAYFILE'    => 'climsim',
      'BDSTRATEGY'  => 'era',
      'PHYSICS'     => 'arome',
      'SURFACE'     => 'surfex',
      'DYNAMICS'    => 'nh',
      'ANAATMO'     => 'none',
      'ANASURF'     => 'none',
      'DFI'         => 'none',
      'HOST_MODEL'  => 'ifs',
      'DOMAIN'      => 'DENMARK',
      'BDINT'       => '6',
      'VLEV'        => '65',
    },


    # Standard ALARO 3DVAR
    'ALARO_3DVAR' => {
      'description' => 'Harmonie 3DVAR aladin',
      'PHYSICS'     => 'alaro',
      'SURFACE'     => 'surfex',
      'DYNAMICS'    => 'h',
      'ANAATMO'     => '3DVAR',
      'ANASURF'     => 'CANARI_OI_MAIN',
      'DFI'         => 'idfi',
      'HOST_MODEL'  => 'ifs',
      'DOMAIN'      => 'SCANDINAVIA_5.5',
      'VLEV'        => '65',
    },
  ) ;

  #
  # List available configurations if the requested is not recognized
  #

  if ( ! exists $config_defs{$config} && $config ne "undefined" ) {

    print "\nCould not find configuration: $config \n";
    print "Available are:\n\n";

    for my $key ( sort keys %config_defs ) {
          print "  $key\n";
          if ( exists $config_defs{$key}{'description'} ) {
            print "   $config_defs{$key}{'description'}\n";
            delete $config_defs{$key}{'description'} ;
          };
          if ( $mode == 1 )  {
          for my $role ( sort keys %{ $config_defs{$key} } ) {
            print "     $role=$config_defs{$key}{$role}\n";
          } ;
          print "\n";
          } ;
    } ;
    if ( $mode == 2 )  {
      print "\nYou are using the Harmonie_testbed. Make sure that your testbed configuration has the hash config defined to a valid configuration.\n";
      print "Maybe you wanted a mitraillette configuration? In that case try to set MITRAILLETTE=yes.\n";
    }
    exit 1 ;
  };

  # Substitute command line arguments
  unless ( $domain eq "undefined" ) {
    $config_defs{$config}{'DOMAIN'}=$domain ;
  }
  unless ( $vertlev eq "undefined" ) {
    $config_defs{$config}{'VLEV'}=$vertlev ;
  }

  return %config_defs;
}
return 1;
