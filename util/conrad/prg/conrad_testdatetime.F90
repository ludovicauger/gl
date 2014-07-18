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
!! @file conrad_testdatetime.F90
!! @author Martin S. Gronsleth <martinsg@met.no>
!! 
!! @brief Program to test the datetime conversion library
!! 
!! 
!<

!> 
!! Program conrad_testdatetime
!<
program conrad_testdatetime
  use datetime_conversion,only:datetimeToEpochSecs,epochSecsToDatetime
  integer(kind=4)::epoch
  epoch=0
  !do epoch1=0,10000,1000
  do epoch=0,360,30
     call print(epoch)
  enddo

  write(*,*) "1322819597 is",epochSecsToDatetime(1322819597)
  call print(1322819597)
!!$ date -d "2000-01-01 00:00:00 UTC" +%s -u
!!k946684800

    call print(946684800-1)
    call print(946684800)
    call print(946684800+1)

!!$ date -d "2037-01-19 03:14:07 UTC" +%s -u
!!2115947647
    call print(2115947647)

!!$ date -d "2038-01-19 03:14:07 UTC" +%s -u
!!2147483647
!!    call print(2147483647)! Breakdown

  do epoch=0,2115947647
     call print(epoch)
     if(mod(epoch,100000) == 0) write(*,*) epoch, epochSecsToDatetime(epoch)
  enddo

contains 

  !> 
  !! Routine to test correspondence
  !< 
  subroutine print(epoch1)
    !integer(kind=4)::year,month,day,hour,minute,second
    integer(kind=4)::epoch1     !< epoch time
    integer(kind=4)::epoch2
    !integer(kind=4)::date1,time1,date2,time2
    integer(kind=4)::datetimearray1(6),datetimearray2(6)

    datetimearray1 =epochSecsToDatetime(epoch1)
    epoch2         =datetimeToEpochSecs(datetimearray1)
    datetimearray2 =epochSecsToDatetime(epoch2)

    if(epoch1 /= epoch2) stop 1
    !write(*,*) "epoch1,datetimearray1",epoch1,datetimearray1
    !write(*,*) "epoch2,datetimearray2",epoch2,datetimearray2
  end subroutine print
     
end program conrad_testdatetime
