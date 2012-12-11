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
!! @file conrad_formats.F90
!! @author Martin S. Gronsleth <martinsg@met.no>
!! @date Mon Feb 13 20:06:47 2012
!! 
!! @brief File containing conrad format specifiers
!<
!>
!! @brief Module holding conrad format specifiers
!!
!! @verbatim
!! Changelog
!! 2012-02-10 Initial (MartinG)
!! @endverbatim
!<
module conrad_formats
  use conrad_kinds,only:charLen
  implicit none
  save
  private
  public::FORMAT_MFBUFR_T,FORMAT_PRORADXML_T,FORMAT_OPERABUFR_T

  type FORMAT_MFBUFR_T
     character(len=charLen)::ident = 'MFBUFR'
  end type FORMAT_MFBUFR_T

  type FORMAT_PRORADXML_T
     character(len=charLen)::ident = 'PRORADXML'
  end type FORMAT_PRORADXML_T

  type FORMAT_OPERABUFR_T
     character(len=charLen)::ident = 'OPERABUFR'
  end type FORMAT_OPERABUFR_T

end module conrad_formats
