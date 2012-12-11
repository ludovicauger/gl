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
!! @file minimalistic.F90
!! @author Martin S. Gronsleth <martinsg@met.no>
!! @date Tue May 15 14:32:07 2012
!! 
!! @brief Simple example code to show how to interact with the conrad
!! library.
!<

!>
!! program minimalistic
!<

program minimalistic
#ifdef PRORAD
  use conrad_kinds
  use conrad_types,only:conrad_polar_meta
  use conrad_constants,only:cmiss,rmiss,imiss,&
       &CFALSE,CTRUE,CUNSET,&
       &NULL,CRITICAL,ERROR,WARN,INFO,INFO2
  use conrad,only:conrad_settings,conradReset,&
       &conradInit,conradReport,&
       &conradOpenWrite,conradWrite,conradCloseWrite,&
       &conradOpenRead,conradRead,conradCloseRead
  use conrad_conv,only: makeSameNumberOfRangeBins

  use conrad_statuscodes        ! for status code constants etc

  implicit none

  ! Polar data structures
  type(conrad_polar_meta) ::conrad_polar !< conrad product

  character(len=255)          ::infile   !< input filename
  character(len=255)          ::outfile  !< output filename

  integer                     ::iret               !< return value
  integer                     ::verbosity =  INFO2 !< verbositylevel 
  character(len=20)           ::myname='minimalistic' !< program name
  type(conrad_settings)       ::conradSettings !< Settings for the

  infile =  "test.xml"
  outfile = "test.bfr"

  ! Setup conrad
  conradSettings%verbosity    = verbosity
  conradSettings%inputformat  = "PRORADXML"
  conradSettings%outputformat = "MFBUFR"
  conradSettings%writeBUFRsettings%legacy_wind_encoding = CFALSE
  call conradInit(conradSettings)

  ! Open, read and close input PRORAD XML file
  call conradOpenRead(infile,iret)
  write(*,*) myname, trim(getStatusMsg(iret))
  if (iret /= STATUSOK) stop 1

  call conradRead(conrad_polar,iret)
  write(*,*) myname, trim(getStatusMsg(iret))
  if (iret /= STATUSOK) stop 1

  call conradCloseRead(iret)
  write(*,*) myname, trim(getStatusMsg(iret))
  if (iret /= STATUSOK) stop 1

  ! Quirk to adapt to the MFBUFR format:
  call makeSameNumberOfRangeBins(conrad_polar,iret)
  if (iret /= STATUSOK) write(*,*) myname, trim(getStatusMsg(iret))
  if (iret > STATUSOK)  stop 1

  ! Open, write and close output PRORAD XML file
  call conradOpenWrite(outfile,iret)
  write(*,*) myname, trim(getStatusMsg(iret))
  if (iret /= STATUSOK) stop 1

  call conradWrite(conrad_polar,iret)
  write(*,*) myname, trim(getStatusMsg(iret))
  if (iret /= STATUSOK) stop 1

  call conradCloseWrite(iret)
  write(*,*) myname, trim(getStatusMsg(iret))
  if (iret /= STATUSOK) stop 1

#else
    write(*,*) 'Please recompile with PRORAD libraries'
    write(*,*) 'Add -DPRORAD to CENTREFLAGS in your config file'
    stop 1
#endif
end program minimalistic
