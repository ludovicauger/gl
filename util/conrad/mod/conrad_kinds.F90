!! $Id$
!!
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
!! @file conrad_kinds.F90
!! @author Martin S. Gronsleth <martinsg@met.no>
!! @date Sun Mar  6 21:49:36 2011
!! 
!! @brief This file defines the data types (kinds) used by the conrad
!! library.
!! 
!! 
!<

!>
!! @brief Modue defining Fortran kinds for the datatypes.
!! 
!<

module conrad_kinds
  implicit none
  public
  !> Extended boolean type (LOGICAL), supporting UNSET value.
  !! @see CTRUE, CFALSE, CUNSET
  integer,public,parameter :: kindOfByteInt = 1
  !> Integer kind
  integer,public,parameter :: kindOfInt     = 4
  !> Real kind
  integer,public,parameter :: kindOfReal    = 8
  !> Character length
  integer,public,parameter :: charLen       = 255
  !> Long kind
  integer,public,parameter :: kindOfLong    = 8
  
end module conrad_kinds
