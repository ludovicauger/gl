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
!! @file conrad_vars.F90
!! @author Martin S. Gronsleth <martinsg@met.no>
!! @date Wed Nov  2 16:10:17 2011
!! 
!! @brief File containing module hold variables common to all conrad-
!! core modules
!! 
!! 
!<

!>
!! @brief Module to hold variables common to all conrad-core modules
!!
!! @verbatim
!! Changelog
!! 2011-11-02 Initial (MartinG)
!! 2012-03-08 Added CWRN for warning output (MartinG)
!! @endverbatim
!! 
!<

module conrad_vars
  implicit none
  public
  save

  integer::COUT          !< Log output unit
  integer::CERR          !< Log error unit
  integer::CWRN          !< Log warning unit
  !integer::CPRN          !< Print output unit (used in conrad_print.F90)

end module conrad_vars
