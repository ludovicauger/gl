!! $Id$

!! Copyright (C) 2010-2012, met.no.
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
!! @file parkind.F90
!! @author Martin S. Gronsleth <martinsg@met.no>
!! @date Wed Dec 15 21:43:03 2010
!! 
!! @brief Provides parameters used in BUFR encoding/decoding
!! See also Harmonie 35h1.2 src/xrd/module/parkind1.F90
!<

!> 
!! @brief Provides parameters used in BUFR encoding/decoding
!! See also Harmonie 35h1.2 src/xrd/module/parkind1.F90
!! 
!! @verbatim
!! Changelog:
!! 2010-12-15 Added this header (MartinG)
!! 2011-03-03 Copied to new libconrad (MartinG)
!! @endverbatim
!!
!<
module parkind
  implicit none
  public
  ! *** Data KINDs
  integer, parameter :: JPIM = selected_int_kind(9)  !< int 10^9
  integer, parameter :: JPIB = selected_int_kind(12) !< int 10^12
  integer, parameter :: JPRB = selected_real_kind(13,300) !< real kind

  ! See Harmonie 35h1.2 src/odb/pandor/module/bator_module.F90
  ! See Harmonie 35h1.2 src/odb/pandor/module/bator_init_mod.F90
  ! *** Missing data indicators
  !> int absent input
  integer(KIND=JPIM),parameter::NABSI = 999999 
  !> int absent output = nmdi 
  integer(KIND=JPIM),parameter::NABSO =  2147483647 
  !> real absent input
  real(KIND=JPRB),parameter   ::RABSI = 1.7000E+38_JPRB  
  !> real absent output = rmdi
  real(KIND=JPRB),parameter   ::RABSO = -2147483647_JPRB 

  character(len=6), parameter::CABSI = "***** " !< CHAR missing data indctr., local
  character(len=6), parameter::CABSO = "******" !< CHAR missing data indctr., local
  
end module parkind
