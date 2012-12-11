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
!! @file conrad_types.F90
!! @author Martin S. Gronsleth <martinsg@met.no>
!! @date Thu Mar  3 19:16:17 2011
!! 
!! @brief This file defines the internal data types in conrad.
!<

!>
!! @brief This module defines the internal data types in conrad.
!!
!! It is based on the internal c-structs of PRORAD, developed by
!! Morten Salomonsen, and wrapped to Fortran types by Christoffer A.
!! Elo at met.no.
!! Currently, the conrad types supports only a minimal subset of the
!! full Meteo-France BUFR specification, ie. only the values needed in
!! BATOR. 
!! 
!! Intentionally, basic SI units will be used if available (eg. [m]
!! instead of [km]). 
!! 
!! @note The current types are likely to change.
!!
!! @note The use of epoch seconds in 32 bit will stop working around 2038-01-19.
!!
!! @note Logical values are coded with integer(kind=1) (actually
!! integer(kind=kindOfByteInt), correponding to C char. This in order
!! to support unset/missing values.
!!   0 correspond to false
!!   1 correspond to true
!!   anything else represent unset/missing.
!! Setting kindOfByteInt to a higher values in conrad_kinds.F90 might
!! improve speed (data alignment).
!!
!! @todo Should all vars be explicitly initialized here?
!! @verbatim
!! Changelog
!! 2011-03-03 Initial version (MartinG)
!! 2011-04-12 Changed defined range for clutter_probability from [0..1]
!!            to [0..100] and kept data type integer
!!            (thanks Tomislav Kovacic)
!! 2011-05-10 Changed definition (unit) of anglestep, so the value
!!            can be coded directly to the BUFR file. 
!!            Changed from [deg] to [deg*1000]. 
!!            (Thanks to Carlos Guerrero for noticing)
!! 2011-06-xx Added support for combined product (Vr and dBZ)
!!            (MartinG)
!! 2011-06-30 Added definition of how radial winds are encoded, ie.
!!            according to the PANT standar; Positive Away, Negative
!!            Towards. (MartinG)
!! 2012-03-08 Added areaname field, as this is used in eg. ODIM H5.
!!            (MartinG)
!! 2012-03-29 Added utility types, that can be used in conversion
!!            functions (eg. in conrad_conv.F90) (MartinG)
!! @endverbatim
!<

module conrad_types
  use conrad_kinds,only:kindOfInt,kindOfReal,kindOfByteInt,charLen
  use conrad_constants
  implicit none
  public

  !> 
  !! Type defining general radar info
  !<
  type conrad_radarinfo
     !> Name of radar site, eg. Hurum
     character(len=charLen) ::sitename 
     !> Name of radar area, eg. noosl, searl, etc. If full areaname
     !! is not known, indicate two-character country code
     !! (as per ISO 3166-1 alpha-2). 
     character(len=charLen) ::areaname
     integer(kind=kindOfInt)::wmoid    !< WMO ID, five digits
     real(kind=kindOfReal)  ::base_alt !< altitude of tower base [m]
     !> antenna height abover tower base [m]
     real(kind=kindOfReal)  ::antenna_height 
     real(kind=kindOfReal)  ::radar_lat_sphere !< [deg]
     real(kind=kindOfReal)  ::radar_lon_sphere !< [deg]
     real(kind=kindOfReal)  ::radar_lat_wgs84 !< [deg]
     real(kind=kindOfReal)  ::radar_lon_wgs84 !< [deg]
     !> Radar hardware system, eg. Gematronics, ...
     character(len=charLen) ::radar_system
     !> Radar sofware system, eg. Rainbow, ...
     character(len=charLen) ::radar_software
  end type conrad_radarinfo

  !>
  !! @brief Type defining flag values.
  !!
  !! Uses data type corresponding to C char for logical values,
  !! since we need the possibility for a missing value indicator, ie
  !! a "unset" value.
  !! Fortran integer(kind=1) correspond to C char.
  !! INTEGER(1) is signed. Values are in range -2^7 to (2^7-1), or
  !! -128 to 127.
  !! @todo synchronize with actual MFBUFR flags
  !<
  type conrad_flags
     sequence
     !> Flag used for pixel values outside the range of the radar
     integer(kind=KindOfByteInt)::is_nodata            = CUNSET
     !> bloced data
     integer(kind=KindOfByteInt)::is_blocked           = CUNSET
     !> sea clutter
     integer(kind=KindOfByteInt)::is_seaclutter        = CUNSET
     !> ground clutter
     integer(kind=KindOfByteInt)::is_groundclutter     = CUNSET
     !> other clutter
     integer(kind=KindOfByteInt)::is_otherclutter      = CUNSET
     !> block percent
     integer(kind=kindOfInt)    ::block_percent        = imiss !<[0..100]
     !> clutter probability
     integer(kind=kindOfInt)    ::clutter_probability  = imiss !<[0..100]

     ! Classification (as in Meteo-France BUFR)
     
     integer(kind=KindOfByteInt)::is_drizzle    = CUNSET !< drizzle   
     integer(kind=KindOfByteInt)::is_rain       = CUNSET !< rain      
     integer(kind=KindOfByteInt)::is_largedrops = CUNSET !< largedrops
     integer(kind=KindOfByteInt)::is_rainhail   = CUNSET !< rainhail  
     integer(kind=KindOfByteInt)::is_sleet      = CUNSET !< sleet     
     integer(kind=KindOfByteInt)::is_hail       = CUNSET !< hail      
     integer(kind=KindOfByteInt)::is_drysnow    = CUNSET !< drysnow   
     integer(kind=KindOfByteInt)::is_slush      = CUNSET !< slush     
     integer(kind=KindOfByteInt)::is_crystals   = CUNSET !< crystals  
  end type conrad_flags

  !> 
  !! Type defining a Cartesian PPI slice
  !!
  !! Picture layout for the Cartesian version:
  !! Indicis of the buffer array is put according to the placement
  !! illustrated below (north is up).
  !!
  !! @verbatim
  !! 1,            2,      3,.......,512
  !! 512*1+1,      512*1+2,.........,512*1+512
  !! 512*2+1,      512*2+2,.........,512*2+512
  !! .
  !! .
  !! .
  !! 512*(512-1)+1,512*(512-1)+2,...,512*(512-1)+512
  !! @endverbatim
  !!
  !! The flags array follows the same structure.
  !! Note that BATOR may have a cut-off (radial range), so that
  !! ie. buffer(1) will not be considered
  !<
  type conrad_cartesianslice
     !> Data type: CONRAD_DATATYPE_DBZ=reflectivity,
     !! CONRAD_DATATYPE_VR=radial wind
     character(len=charLen)  ::datatype   = cmiss
     real(kind=kindOfReal)   ::elevation_angle !< [deg]

     integer(kind=kindOfInt) ::start_epoch !< [sec]
     integer(kind=kindOfInt) ::end_epoch   !< [sec]

     real(kind=kindOfReal)   ::alpha !< u=ax+b [dBZ or m/s]
     real(kind=kindOfReal)   ::beta  !< u=ax+b [dBZ or m/s]

     ! These are put in the slice, in case the could change with
     ! scanning strategy (MartinG):

     !> Minimum detectable signal [dBZ] at 1 km range.
     !! Aka noise power from zero check at 1 km range.
     !! Typically a negative number, eg. -52 dBZ
     real(kind=kindOfReal)   ::radar_sensibility

     !> Radar constant [dBZ]. Defined from the radar equation, 
     !! represented as C in the following equation:
     !! @verbatim
     !! Z_dB = C_dB + P_dBm + 20*log(r)
     !! @endverbatim
     !! Negative number, eg. -70 dBZ
     real(kind=kindOfReal)   ::radar_constant 

     real(kind=kindOfReal)   ::azimuth_speed !< [deg/s]
     integer(kind=KindOfByteInt)::is_doppler_mode !< Doppler scan or not

     real(kind=kindOfReal)   ::mean_freq !< Mean frequency [Hz]
     real(kind=kindOfReal)   ::beamwidth !< 3dB beamwidth [Deg]

     real(kind=kindOfReal)   ::zr_a !< Z to R conversion factor []
     real(kind=kindOfReal)   ::zr_b !< Z to R conversion exponent []

     integer(kind=kindOfInt) ::x_size !< no of pixel in x direction
     integer(kind=kindOfInt) ::y_size !< no of pixel in y direction
     real(kind=kindOfReal)   ::x_pix_size !< pixel size in x direction [m]
     real(kind=kindOfReal)   ::y_pix_size !< pixel size in y direction [m]


     !> Array holding pixel values [0..255]. Real value given by the
     !! alpha and beta values, ie. u=alpha*buffer(i)+beta [dBZ or m/s]
     !! Note that a pixel value of zero (0) has a special meaning,
     !! and the formula u=alpha*buffer(i)+beta does not apply;
     !! For reflectivity, a pixel value zero means "no echo measured",
     !! ie a good measurement of clear sky.
     !! For radial wind, a pixel value zero means "no measurement",
     !! ie the measurement cannot be used. 
     !! For radial wind, values coded according to the PANT standard;
     !! Positive Away, Negative Towards. 
     integer(kind=kindOfInt),allocatable ::buffer(:)
     !> Size of buffer. Should be set when allocating array
     integer(kind=kindOfInt)             ::buffer_size 
     !> Array holding flag values. @see conrad_flags
     type(conrad_flags),allocatable      ::flags(:)
     !> Size of flags array. Should be set when allocating array
     integer(kind=kindOfInt)             ::flags_size

     !> Minimum pixel value representning an observation
     !> The value represent the minimum n in the equation
     !>   u=alpha*n+beta
     !> Initialized to default value, can be overridden by user,
     !> but must be within the range 
     !> [CONRAD_OBS_N_MIN..CONRAD_OBS_N_MAX]
     integer(kind=kindOfInt)             ::pix_obs_min = imiss
     
     !> Maximum pixel value representning an observation
     !> The value represent the maximum n in the equation
     !>   u=alpha*n+beta
     !> Initialized to default value, can be overridden by user,
     !> but must be within the range 
     !> [CONRAD_OBS_N_MIN..CONRAD_OBS_N_MAX]
     integer(kind=kindOfInt)             ::pix_obs_max = imiss

     !character(len=charLen)              ::projalias
     !character(len=charLen)              ::projdef
     !character(len=charLen)              ::projdef_org
     !real(kind=kindOfReal)               ::north_ucs
     !real(kind=kindOfReal)               ::east_ucs
     !real(kind=kindOfReal)               ::south_ucs
     !real(kind=kindOfReal)               ::west_ucs
     !real(kind=kindOfReal)               ::north_east_lat
     !real(kind=kindOfReal)               ::north_east_lon
     !real(kind=kindOfReal)               ::south_west_lat
     !real(kind=kindOfReal)               ::south_west_lon
     !real(kind=kindOfReal)               ::north_west_lat
     !real(kind=kindOfReal)               ::north_west_lon
     !real(kind=kindOfReal)               ::south_east_lat
     !real(kind=kindOfReal)               ::south_east_lon
  end type conrad_cartesianslice

  !> 
  !! Type defining a polar PPI slice
  !! 
  !<
  type conrad_polarslice
     !integer(kind=kindOfInt)::sliceno
     !> Data type: CONRAD_DATATYPE_DBZ=reflectivity,
     !! CONRAD_DATATYPE_VR=radial wind
     character(len=charLen)  ::datatype   = cmiss

     real(kind=kindOfReal)   ::elevation_angle !< [deg]

     integer(kind=kindOfInt) ::start_epoch !< unix epoch [sec]
     integer(kind=kindOfInt) ::end_epoch !< unix epoch [sec]

     real(kind=kindOfReal)   ::alpha !< u=ax+b [dBZ or m/s]
     real(kind=kindOfReal)   ::beta  !< u=ax+b [dBZ or m/s]

     ! These are put in the slice, in case the could change with
     ! scanning strategy (MartinG):

     !> Minimum detectable signal [dBZ] at 1 km range.
     !! Aka noise power from zero check at 1 km range.
     !! Typically a negative number, eg. -52 dBZ
     real(kind=kindOfReal)   ::radar_sensibility

     !> Radar constant [dBZ]. Defined from the radar equation, 
     !! represented as C in the following equation:
     !! @verbatim
     !! Z_dB = C_dB + P_dBm + 20*log(r)
     !! @endverbatim
     !! Negative number, eg. -70 dBZ
     real(kind=kindOfReal)   ::radar_constant 

     real(kind=kindOfReal)   ::azimuth_speed !< [deg/s]
     integer(kind=KindOfByteInt)::is_doppler_mode !< Doppler scan or not

     real(kind=kindOfReal)   ::mean_freq !< Mean frequency [Hz]
     real(kind=kindOfReal)   ::beamwidth !< 3dB beamwidth [Deg]

     real(kind=kindOfReal)   ::zr_a !< Z to R conversion factor []
     real(kind=kindOfReal)   ::zr_b !< Z to R conversion exponent []

     real(kind=kindOfReal)   ::stoprange !< stop range

     integer(kind=kindOfInt) ::n_of_bins !< num of bins in each ray
     integer(kind=kindOfInt) ::n_of_rays !< num of rays
     real(kind=kindOfReal)   ::rangestep !< radial size of range bins [m]

     !> angle step size [deg/1000] (=milli degrees).
     !! Ie. for 1 deg, put 1000.
     real(kind=kindOfReal)   ::anglestep 

     !> Array holding pixel values [0..255]. Real value given by the
     !! alpha and beta values, ie. u=alpha*buffer(i)+beta [dBZ or m/s]
     !! Note that a pixel value of zero (0) has a special meaning,
     !! and the formula u=alpha*buffer(i)+beta does not apply;
     !! For reflectivity, a pixel value zero means "no echo measured",
     !! ie a good measurement of clear sky.
     !! For radial wind, a pixel value zero means "no measurement",
     !! ie the measurement cannot be used. 
     !! For radial wind, values coded according to the PANT standard;
     !! Positive Away, Negative Towards. 
     integer(kind=kindOfInt),allocatable ::buffer(:)
     !> Size of buffer. Should be set when allocating array
     integer(kind=kindOfInt)             ::buffer_size 
     !> Array holding flag values. @sa conrad_flags
     type(conrad_flags),allocatable      ::flags(:)
     !> Size of flags array. Should be set when allocating array
     integer(kind=kindOfInt)             ::flags_size

     !real(kind=kindOfReal),allocatable   ::startangles(:)
     !integer(kind=kindOfInt)             ::startangles_size
     !real(kind=kindOfReal)               ::startangle

     !> Minimum pixel value representning an observation
     !> The value represent the minimum n in the equation
     !>   u=alpha*n+beta
     !> Initialized to default value, can be overridden by user,
     !> but must be within the range 
     !> [CONRAD_OBS_N_MIN..CONRAD_OBS_N_MAX]
     integer(kind=kindOfInt)             ::pix_obs_min = imiss
     !> Maximum pixel value representning an observation
     !> The value represent the maximum n in the equation
     !>   u=alpha*n+beta
     !> Initialized to default value, can be overridden by user,
     !> but must be within the range 
     !> [CONRAD_OBS_N_MIN..CONRAD_OBS_N_MAX]
     integer(kind=kindOfInt)             ::pix_obs_max = imiss
  end type conrad_polarslice

  !> 
  !! Type holding a Cartesian product
  !<
  type conrad_cartesian
     integer(kind=kindOfLong) ::scan_start_epoch !< unix epoch [sec]
     integer(kind=kindOfLong) ::scan_end_epoch   !< unix epoch [sec]
     !> Number of slices. (this might be less than the actual
     !! allocated size of the buffer array)
     integer(kind=kindOfInt)  ::n_of_slices      
     !> Array holding the slices; one slice per elevation. 
     !! @sa conrad_cartesianslice
     type(conrad_cartesianslice), allocatable ::slices(:)
  end type conrad_cartesian

  !> 
  !! Type holding a polar product
  !<
  type conrad_polar
     integer(kind=kindOfLong) ::scan_start_epoch !< unix epoch [sec]
     integer(kind=kindOfLong) ::scan_end_epoch !< unix epoch [sec]
     !> Number of slices. (this might be less than the actual
     !! allocated size of the buffer array)
     integer(kind=kindOfInt)  ::n_of_slices
     !> Array holding the slices; one slice per elevation. 
     !! @sa conrad_polarslice
     type(conrad_polarslice),allocatable ::slices(:)
  end type conrad_polar

  !> 
  !! This is the nested type that contains the complete conrad
  !! Cartesian product. This is the type you want to fill with data.
  !<
  type conrad_cartesian_meta
     character(len=charLen)    ::file_type !< @todo Use this?
     !> Time stamp of file, unix epoch [sec].
     !! @todo conrad currently doesn't define a
     !! file format. This is used to hold the input file time stamp.
     integer(kind=kindOfInt)   ::file_epoch 
     !> Product time stamp. unix epoch [sec]
     integer(kind=kindOfInt)   ::product_epoch
     type(conrad_radarinfo)    ::radarinfo !< @sa conrad_radarinfo
     type(conrad_cartesian)    ::cartesian !< @sa conrad_cartesian
  end type conrad_cartesian_meta

  !> 
  !! This is the nested type that contains the complete conrad polar
  !! product. This is the type you want to fill with data.
  !<
  type conrad_polar_meta
     character(len=charLen)  ::file_type !< @todo Use this?
     !> Time stamp of file. @todo conrad currently doesn't define a
     !! file format. This is used to hold the input file time stamp.
     integer(kind=kindOfInt) ::file_epoch
     !> Product time stamp. unix epoch [sec]
     integer(kind=kindOfInt) ::product_epoch
     type(conrad_radarinfo)  ::radarinfo !< @sa conrad_radarinfo
     type(conrad_polar)      ::polar     !< @sa conrad_polar
  end type conrad_polar_meta

  !> 
  !! This is the nested type that contains the complete conrad polar
  !! product for both wind and reflectivity. 
  !<
  type conrad_polar_comb_meta
     character(len=charLen)  ::file_type !< @todo Use this?
     !> Time stamp of file. @todo conrad currently doesn't define a
     !! file format. This is used to hold the input file time stamp.
     integer(kind=kindOfInt) ::file_epoch
     !> Product time stamp. unix epoch [sec]
     integer(kind=kindOfInt) ::product_epoch
     type(conrad_radarinfo)  ::radarinfo !< @sa conrad_radarinfo
     type(conrad_polar)      ::polar_z   !< @sa conrad_polar
     type(conrad_polar)      ::polar_vr  !< @sa conrad_polar
  end type conrad_polar_comb_meta

  !> 
  !! This is the nested type that contains the complete conrad
  !! Cartesian product for both wind and reflectivity. 
  !<
  type conrad_cartesian_comb_meta
     character(len=charLen)  ::file_type !< @todo Use this?
     !> Time stamp of file. @todo conrad currently doesn't define a
     !! file format. This is used to hold the input file time stamp.
     integer(kind=kindOfInt) ::file_epoch
     !> Product time stamp. unix epoch [sec]
     integer(kind=kindOfInt) ::product_epoch
     type(conrad_radarinfo)  ::radarinfo   !< @sa conrad_radarinfo
     type(conrad_cartesian)  ::cartesian_z !< @sa conrad_cartesian
     type(conrad_cartesian)  ::cartesian_vr !<@sa conrad_cartesian
  end type conrad_cartesian_comb_meta

  ! ------------------------------------------------------------------
  ! Utility types used in conversion functions etc, not part of
  ! conrad core types
  ! ------------------------------------------------------------------

  !> 
  !! Derived type to defining a (pixelvalue,flagvalue) tuple
  !<
  type pixel_flag_tuple
     sequence
     integer(kind=kindOfInt)::pix  !< pixel
     type(conrad_flags)     ::flag !< flag
  end type pixel_flag_tuple

  !> 
  !! Derived type defining a ray
  !<
  type ray
     sequence
     real(kind=kindOfReal)::angle = rmiss !< angle
     type(pixel_flag_tuple),allocatable::t(:) !< pixelflag tuple
  end type ray
  
  !> 
  !! Derived type defining a polar slice
  !<
  type polar_slice
     sequence
     real(kind=kindOfReal)  ::elev      = rmiss !< elev
     integer(kind=kindOfInt)::n_of_rays = imiss !< nb. of rays
     type(ray),allocatable::rays(:)             !< rays array
  end type polar_slice

end module conrad_types

