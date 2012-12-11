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
!! @file conrad_statuscodes.F90
!! @author Martin S. Gronsleth <martinsg@met.no>
!! @date Sat Mar  5 20:50:34 2011
!! 
!! @brief This file contains error codes, status codes etc used by
!! the conrad module.
!! 
!! 
!<

!> 
!! @brief Status codes for conrad. Used as return values of
!! subroutines.
!!
!! The purpose of this module is to make the code more readable, and
!! to provide meaningful text corresponding to the error codes/status
!! codes.
!! This module does not depend on conrad, and can therefore be used
!! seperately.
!!
!! @verbatim
!! Changelog
!! 2011-03-05 Initial version (MartinG)
!! 2012-02-14 Change ERRBUFR{READ,WRITE}ERROR to the more generic
!!            ERR{READ,WRITE}ERROR (MartinG)
!! 2012-03-05 Added support for warnings (negative) (MartinG)
!! @endverbatim
!!
!>
module conrad_statuscodes
  implicit none
  public
  save

  private::defineStrings

  integer,parameter,private::modCharLen=255 !< character lenght

  ! Warnings
  integer,parameter :: WARNGENERAL           = -50 !< general warning

  integer,parameter :: WARNNOCHANGESMADE     = -10 !< no changes made

  integer,parameter :: WARNSANITYCHECK       = -20 !< sanity warning


  ! General status flags , i=0..99
  integer,parameter :: STATUSOK              = 0  !< status ok
  integer,parameter :: ERRUNKNOWNERROR       = 10 !< unknown error
  integer,parameter :: ERRUNKNOWNDATATYPE    = 50 !< unknown datatype

  ! File IO errors , i=100..149 
  integer,parameter :: ERRNOTOPEN            = 110 !< not open error
  integer,parameter :: ERROPENERROR          = 111 !< open error
  integer,parameter :: ERRALREADYOPENED      = 112 !< already open 
  integer,parameter :: ERRREADERROR          = 113 !< read error
  integer,parameter :: ERRWRITEERROR         = 114 !< write error
  integer,parameter :: ERRCLOSEERROR         = 115 !< close error
  integer,parameter :: ERRALREADYCLOSED      = 116 !< already open 

  !> Memory errors , i=150..199
  integer,parameter :: ERRALLOCATIONERROR    = 150 !< allocation error
  integer,parameter :: ERRARRAYTOOSMALL      = 151 !< array too small
  integer,parameter :: ERRBUFRARRAYTOOSMALL  = 152 !< BUFR array small
  integer,parameter :: ERRNOTALLOCATED       = 153 !< not allocated
  integer,parameter :: ERRNEGATIVESIZE       = 154 !< negative size

  !> Module usage errors , i=200..299
  integer,parameter :: ERRNOTINIT            = 210 !< not initialized
  integer,parameter :: ERRALREADYINITIALIZED = 211 !< already init.
  integer,parameter :: ERROUTPUTFORMAT       = 212 !< outputformat err
  integer,parameter :: ERRINPUTFORMAT        = 213 !< inputformat err


  integer,parameter :: ERRTYPEINCONSISTENCY  = 220 !< type inconsist.
  integer,parameter :: ERREMPTYPRODUCT       = 221 !< empty product
  integer,parameter :: ERRUNKNOWNPRODUCT     = 222 !< unknown prod.

  integer,parameter :: ERRLAYOUTINCONSISTENCY= 230 !< layout inconsist

  integer,parameter :: ERRDATATYPENOTSET     = 250 !< datatype not set
  integer,parameter :: ERRSANITYCHECK        = 251 !< sanity check

  integer,parameter :: ERRNOTIMPLEMENTED     = 299 !< not implemented


  ! Note: indexing from -50, in order to use error/warn code as index
  ! directly
  !> Array that holds error messages
  character(len=modCharLen),private::errorText(-50:299)

  !> Internal, error code strings defined or not
  logical,private                  ::stringsDefined = .false.

contains
  
  !> 
  !! Function that return the status text correponding to the status
  !! code provided.
  !! @param code status code
  !! 
  !! @return String containing status text.
  !< 
 function getStatusMsg(code)
    character(len=modCharLen)::getStatusMsg
    integer::code
    if(.not.stringsDefined) call defineStrings
    
    getStatusMsg = errorText(code)
    if(code > 0) getStatusMsg = "ERROR: "//trim(errorText(code))
    return
  end function getStatusMsg

  !> 
  !! Internal. Status text definitions.
  !! 
  !! @todo Define this list in a module static way, and avoid the
  !! use of "stringsDefined"
  !<
  subroutine defineStrings

    errorText(:) = "ERROR: Undefined status! This was not expected &
         &to happen. The status code passed is probably invalid."

    errorText(WARNGENERAL           ) = "General warning"

    errorText(WARNNOCHANGESMADE     ) = "No changes made"
    errorText(WARNSANITYCHECK       ) = "Sanity check warning"

    errorText(STATUSOK              ) = "Status OK"

    errorText(ERRUNKNOWNERROR       ) = "Unknown error"

    errorText(ERRUNKNOWNDATATYPE    ) = "Unknown data type"

    errorText(ERRNOTOPEN            ) = "File not open"
    errorText(ERROPENERROR          ) = "Error opening file"
    errorText(ERRALREADYOPENED      ) = "File already opened"
    errorText(ERRREADERROR          ) = "Read error"
    errorText(ERRWRITEERROR         ) = "Write error"

    errorText(ERRALLOCATIONERROR    ) = "Allocation error"
    errorText(ERRARRAYTOOSMALL      ) = "Array too small"
    errorText(ERRBUFRARRAYTOOSMALL  ) = "BUFR array too small"
    errorText(ERRNOTALLOCATED       ) = "Not allocated"
    errorText(ERRNEGATIVESIZE       ) = "Negative size requested"

    errorText(ERRNOTINIT            ) = "Module not initialized"
    errorText(ERRALREADYINITIALIZED ) = "Module already initialized"
    errorText(ERROUTPUTFORMAT       ) = "Unknown output format"
    errorText(ERRINPUTFORMAT        ) = "Unknown input format"

    errorText(ERRTYPEINCONSISTENCY  ) = "Type inconsistency"
    errorText(ERREMPTYPRODUCT       ) = "Empty product"
    errorText(ERRUNKNOWNPRODUCT     ) = "Unknown product"

    errorText(ERRLAYOUTINCONSISTENCY) = "Data layout inconsistency"

    errorText(ERRDATATYPENOTSET     ) = "Data type not set - &
         & choose CONRAD_DATATYPE_DBZ or CONRAD_DATATYPE_VR &
         &(defined in conrad_constants)"
    errorText(ERRSANITYCHECK        ) = "Sanity check failed"
   
    errorText(ERRNOTIMPLEMENTED     ) = "Not implemented"

    stringsDefined = .true.

    return
  end subroutine defineStrings
end module conrad_statuscodes
