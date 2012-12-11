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
!! @file conrad_constants.F90
!! @author Martin S. Gronsleth <martinsg@met.no>
!! @date Thu Mar  3 19:16:17 2011
!! 
!! @brief This file contains constants used by the conrad library.
!! Specifically, it contains missing number indicators.
!! 
!<

!>
!! @brief This module contains constants used by the conrad library.
!! Specifically, it contains missing number indicators.
!! 
!! @verbatim
!! Changelog
!! 2011-03-03 Initial (MartinG)
!!
!! @endverbatim
!<

module conrad_constants
  use conrad_kinds
  implicit none
  public

  ! ***
  ! Missing value indicators
  ! ***

  !> Missing value indicator for kindOfByteInt
  integer(kind=kindOfByteInt),parameter::bmiss = -1 
  !> Missing value indicator for kindOfInt
  integer(kind=kindOfInt),    parameter::imiss = -1 
  !> Missing value indicator for kindOfReal
  real(kind=kindOfReal),      parameter::rmiss = -1.0 
  !> Missing value indicator for char
  character(len=4),           parameter::cmiss = "****" 

  ! ***
  ! Extended boolean variables
  ! ***

  !> Representing logical TRUE 
  integer(kind=kindOfByteInt),parameter::CTRUE  = 1
  !> Representing logical FALSE
  integer(kind=kindOfByteInt),parameter::CFALSE = 0
  !> Representing UNSET for conrad logical variables
  integer(kind=kindOfByteInt),parameter::CUNSET = bmiss

  ! ***
  ! Log levels
  ! ***
  integer(kind=kindOfInt),parameter::NULL    = 0 !< loglevel
  integer(kind=kindOfInt),parameter::CRITICAL= 1 !< loglevel
  integer(kind=kindOfInt),parameter::ERROR   = 2 !< loglevel
  integer(kind=kindOfInt),parameter::WARN    = 3 !< loglevel
  integer(kind=kindOfInt),parameter::INFO    = 4 !< loglevel
  integer(kind=kindOfInt),parameter::INFO2   = 5 !< loglevel
  integer(kind=kindOfInt),parameter::INFO3   = 6 !< loglevel
  integer(kind=kindOfInt),parameter::DEBUG   =10 !< loglevel
  integer(kind=kindOfInt),parameter::DEBUG2  =12 !< loglevel
  integer(kind=kindOfInt),parameter::LOOP1   =20 !< loglevel
  integer(kind=kindOfInt),parameter::LOOP2   =30 !< loglevel

  ! ***
  ! CONRAD internal data types
  ! ***
  !> conrad type identifier for radial wind product (vr)
  character(len=*),parameter::CONRAD_DATATYPE_VR  = 'vr'
  !> conrad type identifier for reflectivity product (dbz)
  character(len=*),parameter::CONRAD_DATATYPE_DBZ = 'dbz'


  ! ***
  ! CONRAD internal format ranges
  ! ***

  !> Minimum pixel value that correspond to minimum observable value
  integer(kind=kindOfInt),parameter::CONRAD_OBS_N_MIN  =   1
  !> Maximum pixel value that correspond to maximum observable value
  integer(kind=kindOfInt),parameter::CONRAD_OBS_N_MAX  = 255
  !> Minimum pixel value allowed to be coded
  integer(kind=kindOfInt),parameter::CONRAD_DATA_N_MIN =   0
  !> Maximum pixel value allowed to be coded
  integer(kind=kindOfInt),parameter::CONRAD_DATA_N_MAX = 255

  !! CONRAD codes radial winds as PANT (Positive Away, Negative
  !! Towards)
  !! CONRAD_RADIAL_WIND_SIGN_TOWARDS_RADAR=-1

  ! ***
  ! Physical 
  ! ***

  !> Speed of light (m/s) (in vacuum)
  real(kind=kindOfReal),parameter  ::SPEED_OF_LIGHT=299792458


end module conrad_constants
