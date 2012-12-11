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
!! @file conrad_config.F90
!! @author Martin S. Gronsleth <martinsg@met.no>
!! @date Mon Feb 13 20:05:45 2012
!! 
!! @brief conrad configuration/settings
!! 
!! 
!<

!>
!! Module containing conrad configuration/settings
!! 
!! @verbatim
!! Changelog
!! 2012-02-10 Initial (MartinG)
!! @endverbatim
!<

module conrad_config
  use conrad_kinds,only:kindOfInt,kindOfReal,kindOfByteInt,charLen
  use conrad_constants,only:bmiss,imiss,rmiss,cmiss,&
       &CTRUE,CFALSE,CUNSET,&
       &NULL,CRITICAL,ERROR,WARN,INFO,INFO2,&
       &DEBUG,DEBUG2,LOOP1,LOOP2,&
       &CONRAD_OBS_N_MIN,CONRAD_OBS_N_MAX

  implicit none
  save
  private
  public::conrad_settings
  public::conrad_BUFR_settings! for conrad_mfbufr.F90

  !> 
  !! conrad BUFR settings
  !<
  type conrad_BUFR_settings
     !> Originating center:
     integer(kind=kindOfInt) ::originatingCenter    = 85
     !> Originating sub-center (not currently used):
     integer(kind=kindOfInt) ::originatingSubCenter = 0 
     !> Total allocation size for each BUFR message: Leave this unset
     !! to let conrad calculate an appropriate value based on
     !! n_of_adv_vecs and known header size(s)
     integer(kind=kindOfInt) ::jwork                = imiss 

     !> Number of advection vectors. Meteo-France default is 256
     integer(kind=kindOfInt) ::n_of_adv_vecs        = 256

     !> If set CFALSE, use conrad ranges for radial wind encoding,
     !! which should be the preferred way.
     !! This is fully supported by the BUFR format, using the
     !! following fields:
     !! @verbatim
     !! 0 49 228 minimum pixel value
     !! 0 49 229 -Vcritical (or any minimal radial velocity >= -Vc)
     !! 0 49 228 Nb de niveaux. (Number of levels)
     !! 0 49 230 Vcritical (or any maximal radial velocity <= Vc)
     !! 0 49 231 Pas de codage. (resolution/gain/alpha)
     !! @endverbatim
     !! These fields are, however, not used by BATOR in eg. Harmonie
     !! 36h1.3, where hardcoded values for offset and gain is used,
     !! disregarding the fields above (viz., alpha=0.5,beta=59.75).
     !! If you want to rescale the radial wind values, and thereby
     !! possibly loose accuracy, set this value to CTRUE.
     !! The default value is CUNSET, and the user is forced to make a
     !! choice.
     integer(kind=kindOfByteInt)::legacy_wind_encoding = CUNSET
  end type conrad_BUFR_settings

  !> 
  !! Settings for the conrad module
  !<
  type conrad_settings
     !> input format
     character(len=charLen)    ::inputformat  = "NONE"
     !> output format
     character(len=charLen)    ::outputformat = "MFBUFR"
     !> Log level
     integer(kind=kindOfInt)   ::verbosity    = INFO 
     !> BUFR read settings
     type(conrad_BUFR_settings)::readBUFRsettings
     !> BUFR write settings
     type(conrad_BUFR_settings)::writeBUFRsettings

     !> Debug mode active or not. If true, will dump extra data to
     !! files etc
     logical                   ::debugMode     = .false.

     !> Unit to write log output to. Defaults to 6 (stdout):
     integer                   ::COUT = 6
     !> Unit to write log output to. Defaults to 6 (stdout):
     integer                   ::CWRN = 6
     !> Unit to write log error to. Defaults to 0 (stderr):
     integer                   ::CERR = 0
  end type conrad_settings

end module conrad_config
