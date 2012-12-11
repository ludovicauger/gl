!! $Id$

!! Copyright (C) 2011-2012 met.no.
!! 
!! This file is part of CONRAD.
!!
!! CONRAD is free software: you can redistribute it and/or modify
!! it under the terms of the GNU General Public License as published by
!! the Free Software Foundation, either version 2 of the License, or
!! (at your option) any later version.
!!
!! CONRAD is distributed in the hope that it will be useful,
!! but WITHOUT ANY WARRANTY; without even the implied warranty of
!! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!! GNU General Public License for more details.
!!
!! You should have received a copy of the GNU General Public License
!! along with CONRAD.  If not, see <http://www.gnu.org/licenses/>.

!>
!! @file conrad_print.F90
!! @author Martin S. Gronsleth <martinsg@met.no>
!! @date Thu Sep 22 20:20:41 2011
!! 
!! @brief File containing routines for printing conrad products to
!!  STDOUT
!! 
!! 
!<

!>
!! @brief Routines for printing conrad products to STDOUT
!! 
!<

module conrad_print
  use conrad_types
  use conrad_statuscodes
  use conrad_vars,only:COUT,CERR
  implicit none

  public

  character(LEN=20),private::modname='CONRAD_PRINT' !< module name

  !> 
  !! Interface for the various printing routines
  !<
  interface printConradProduct
     module procedure printConradCartesianProductMeta
     module procedure printConradFlag
     module procedure printConradCartesianSlice
     module procedure printConradPolarProductMeta
     module procedure printConradPolarSlice
  end interface

contains

  !> 
  !! Printing of conrad flag values. XML like
  !! @todo Write proper XML output, optionally to file
  !<
  subroutine printConradFlag(conradFlag)
    type(conrad_flags)::conradFlag !<conrad flag @see conrad_flags
    write(COUT,*) "<conradflag>"
    write(COUT,*) " <flag ","is_nodata          =",conradflag%is_nodata,">"
    write(COUT,*) " <flag ","is_blocked         =",conradflag%is_blocked           ,">"
    write(COUT,*) " <flag ","block_percent      =",conradflag%block_percent        ,">"
    write(COUT,*) " <flag ","is_seaclutter      =",conradflag%is_seaclutter        ,">"
    write(COUT,*) " <flag ","is_groundclutter   =",conradflag%is_groundclutter     ,">"
    write(COUT,*) " <flag ","is_otherclutter    =",conradflag%is_otherclutter      ,">"
    write(COUT,*) " <flag ","clutter_probability=",conradflag%clutter_probability  ,">"
    write(COUT,*) " <flag ","is_drizzle         =",conradflag%is_drizzle           ,">"
    write(COUT,*) " <flag ","is_rain            =",conradflag%is_rain              ,">"
    write(COUT,*) " <flag ","is_largedrops      =",conradflag%is_largedrops        ,">"
    write(COUT,*) " <flag ","is_rainhail        =",conradflag%is_rainhail          ,">"
    write(COUT,*) " <flag ","is_sleet           =",conradflag%is_sleet             ,">"
    write(COUT,*) " <flag ","is_hail            =",conradflag%is_hail              ,">"
    write(COUT,*) " <flag ","is_drysnow         =",conradflag%is_drysnow           ,">"
    write(COUT,*) " <flag ","is_slush           =",conradflag%is_slush             ,">"
    write(COUT,*) " <flag ","is_crystals        =",conradflag%is_crystals          ,">"
    write(COUT,*) "</conradflag>"
  end subroutine printConradFlag

  !> 
  !! Print conrad Cartesian slice
  !! @param slice conrad Cartesian slice @see conrad_cartesianslice
  !! 
  !<
  subroutine printConradCartesianSlice(slice)
    type(conrad_cartesianslice),intent(in)::slice!< slice
    write(COUT,*) "<conradcartesiaslice"
    write(COUT,*) " elevation_angle   =",slice%elevation_angle
    write(COUT,*) " start_epoch       =",slice%start_epoch
    write(COUT,*) " end_epoch         =",slice%end_epoch
    write(COUT,*) " alpha             =",slice%alpha
    write(COUT,*) " beta              =",slice%beta
    write(COUT,*) " radar_sensibility =",slice%radar_sensibility
    write(COUT,*) " radar_constant    =",slice%radar_constant
    write(COUT,*) " azimuth_speed     =",slice%azimuth_speed
    write(COUT,*) " is_doppler_mode   =",slice%is_doppler_mode
    write(COUT,*) " mean_freq         =",slice%mean_freq
    write(COUT,*) " beamwidth         =",slice%beamwidth
    write(COUT,*) " x_size            =",slice%x_size
    write(COUT,*) " y_size            =",slice%y_size
    write(COUT,*) " x_pix_size        =",slice%x_pix_size
    write(COUT,*) " y_pix_size        =",slice%y_pix_size
    write(COUT,*) " buffer_size       =",slice%buffer_size
    write(COUT,*) " flags_size        =",slice%flags_size
    write(COUT,*) ">"
    write(COUT,*) "</conradcartesiaslice>"
  end subroutine printConradCartesianSlice

  !>  
  !! Print conrad polar slice
  !! @param slice conrad polar slice
  !! @see conrad_polarslice
  !<
  subroutine printConradPolarSlice(slice)
    type(conrad_polarslice),intent(in)::slice!< slice
    write(COUT,*) "<conradpolarslice"
    write(COUT,*) " elevation_angle=",slice%elevation_angle
    write(COUT,*) " start_epoch       =",slice%start_epoch
    write(COUT,*) " end_epoch         =",slice%end_epoch
    write(COUT,*) " alpha             =",slice%alpha
    write(COUT,*) " beta              =",slice%beta
    write(COUT,*) " radar_sensibility =",slice%radar_sensibility
    write(COUT,*) " radar_constant    =",slice%radar_constant
    write(COUT,*) " azimuth_speed     =",slice%azimuth_speed
    write(COUT,*) " is_doppler_mode   =",slice%is_doppler_mode
    write(COUT,*) " mean_freq         =",slice%mean_freq
    write(COUT,*) " beamwidth         =",slice%beamwidth
    write(COUT,*) " n_of_bins         =",slice%n_of_bins
    write(COUT,*) " n_of_rays         =",slice%n_of_rays
    write(COUT,*) " rangestep         =",slice%rangestep
    write(COUT,*) " anglestep         =",slice%anglestep
    write(COUT,*) " buffer_size       =",slice%buffer_size
    write(COUT,*) " flags_size        =",slice%flags_size
    write(COUT,*) ">"
    write(COUT,*) "</conradpolarslice>"
  end subroutine printConradPolarSlice

  !> 
  !! Print conrad cartesian product meta info
  !! @param conrad conrad cartesian product type
  !! @see conrad_cartesian_meta
  !<
  subroutine printConradCartesianProductMeta(conrad)
    type(conrad_cartesian_meta),intent(in)::conrad !< conrad product
    write(COUT,*) "<conradcartesianmeta"
    write(COUT,*) " file_type=",trim(conrad%file_type)
    write(COUT,*) " file_epoch=",conrad%file_epoch
    !write(COUT,*) " file_product=",trim(conrad%product_type)
    write(COUT,*) " product_epoch=",conrad%product_epoch
    write(COUT,*) ">"
    write(COUT,*) " <conrad_radarinfo"
    write(COUT,*) "  sitename=",trim(conrad%radarinfo%sitename)
    write(COUT,*) "  wmoid=",conrad%radarinfo%wmoid
    write(COUT,*) "  base_alt=",conrad%radarinfo%base_alt
    write(COUT,*) "  antenna_height=",conrad%radarinfo%antenna_height
    write(COUT,*) "  radar_lat_sphere=",conrad%radarinfo%radar_lat_sphere
    write(COUT,*) "  radar_lon_sphere=",conrad%radarinfo%radar_lon_sphere
    write(COUT,*) "  radar_lat_wgs84 =",conrad%radarinfo%radar_lat_wgs84
    write(COUT,*) "  radar_lon_wgs84 =",conrad%radarinfo%radar_lon_wgs84
    write(COUT,*) " />"
    write(COUT,*) " <conradcartesian"
    write(COUT,*) "  scan_start_epoch=",conrad%cartesian%scan_start_epoch
    write(COUT,*) "  scan_end_epoch=",conrad%cartesian%scan_end_epoch
    write(COUT,*) "  n_of_slices=",conrad%cartesian%n_of_slices
    write(COUT,*) " />"
    write(COUT,*) "</conradcartesanmeta>"
  end subroutine printConradCartesianProductMeta

  !> 
  !! Print conrad polar product meta info
  !! @param conrad conrad polar product meta type
  !! @see conrad_polar_meta
  !<
  subroutine printConradPolarProductMeta(conrad)
    type(conrad_polar_meta),intent(in)::conrad !< conrad product
    write(COUT,*) "<conradpolarmeta"
    write(COUT,*) " file_type=",trim(conrad%file_type)
    write(COUT,*) " file_epoch=",conrad%file_epoch
    !write(COUT,*) " file_product=",trim(conrad%product_type)
    write(COUT,*) " product_epoch=",conrad%product_epoch
    write(COUT,*) ">"
    write(COUT,*) " <conrad_radarinfo"
    write(COUT,*) "  sitename=",trim(conrad%radarinfo%sitename)
    write(COUT,*) "  wmoid=",conrad%radarinfo%wmoid
    write(COUT,*) "  base_alt=",conrad%radarinfo%base_alt
    write(COUT,*) "  antenna_height=",conrad%radarinfo%antenna_height
    write(COUT,*) "  radar_lat_sphere=",conrad%radarinfo%radar_lat_sphere
    write(COUT,*) "  radar_lon_sphere=",conrad%radarinfo%radar_lon_sphere
    write(COUT,*) "  radar_lat_wgs84 =",conrad%radarinfo%radar_lat_wgs84
    write(COUT,*) "  radar_lon_wgs84 =",conrad%radarinfo%radar_lon_wgs84
    write(COUT,*) " />"
    write(COUT,*) " <conradpolar"
    write(COUT,*) "  scan_start_epoch=",conrad%polar%scan_start_epoch
    write(COUT,*) "  scan_end_epoch=",conrad%polar%scan_end_epoch
    write(COUT,*) "  n_of_slices=",conrad%polar%n_of_slices
    write(COUT,*) " />"
    write(COUT,*) "</conradcartesanmeta>"
  end subroutine printConradPolarProductMeta

end module conrad_print
