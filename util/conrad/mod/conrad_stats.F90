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
!! @file conrad_stats.F90
!! @author Martin S. Gronsleth <martinsg@met.no>
!! @date Mon Apr 11 21:44:23 2011
!! 
!! @brief File conataining routines for gathering and printing
!! statistics on the conrad products
!! 
!<

!>
!! Module with routines for gathering and printing statistics on the
!! conrad product types.
!!
!! @verbatim
!! Changelog
!! 2011-04-11 Initial (MartinG)
!! 2012-02-14 Add support for polar product (MartinG)
!! 2012-03-08 Added areaname (MartinG)
!! 2012-05-09 Don't count flags with probability of zero (MartinG)
!! @endverbatim
!! @todo Implement methods for all conrad products (not only cartesian)
!<
module conrad_stats

  use conrad_types
  use conrad_statuscodes
  use conrad_kinds,only:kindOfInt,kindOfReal,charLen
  use conrad_constants,only:bmiss,imiss,rmiss,cmiss,&
       &CTRUE,CFALSE,CUNSET,&
       &NULL,CRITICAL,ERROR,WARN,INFO,INFO2,&
       &DEBUG,DEBUG2,LOOP1,LOOP2 
  use conrad_vars,only:COUT,CERR
  use datetime_conversion,only:epochSecsToDatetime
  implicit none
  private
  public::conradStatistics

  !> 
  !! Write statistics to file or unit
  !<
  interface conradStatistics
     module procedure conradCartStatisticsUnit,&
          &conradCartStatisticsFile,conradPolarStatisticsUnit,&
          &conradPolarStatisticsFile
  end interface

  !>
  !! Conrad product statistics type
  !<
  type conrad_prod_stats
     integer(kind=kindOfInt)::n_flags=0
     integer(kind=kindOfInt)::n_dbz  =0
     integer(kind=kindOfInt)::n_vr   =0

     integer(kind=kindOfInt)::n_is_nodata      =0
     integer(kind=kindOfInt)::n_is_blocked         =0
     integer(kind=kindOfInt)::n_block_percent      =0
     integer(kind=kindOfInt)::n_is_seaclutter      =0
     integer(kind=kindOfInt)::n_is_groundclutter   =0
     integer(kind=kindOfInt)::n_is_otherclutter    =0
     integer(kind=kindOfInt)::n_clutter_probability=0

     ! Classification (as in Meteo-France BUFR)
     integer(kind=kindOfInt)::n_is_drizzle   =0
     integer(kind=kindOfInt)::n_is_rain      =0 
     integer(kind=kindOfInt)::n_is_largedrops=0 
     integer(kind=kindOfInt)::n_is_rainhail  =0 
     integer(kind=kindOfInt)::n_is_sleet     =0 
     integer(kind=kindOfInt)::n_is_hail      =0 
     integer(kind=kindOfInt)::n_is_drysnow   =0 
     integer(kind=kindOfInt)::n_is_slush     =0 
     integer(kind=kindOfInt)::n_is_crystals  =0 
     
     integer(kind=kindOfInt)::n_activepix    =0
  end type conrad_prod_stats


  character(LEN=20),private ::modname = 'CONRAD_STATS' !< module name

contains

  !> 
  !! Reset statistics
  !! @param stats statistics type
  !! 
  !! @return 
  !<
  subroutine resetStats(stats)
    type(conrad_prod_stats),intent(inout)::stats
    type(conrad_prod_stats)::emptystats
    stats=emptystats
    return
  end subroutine resetStats

  !> 
  !! Routine for printing stats about a Cartesian conrad product
  !! @param conrad conrad cartesian product
  !! @param filename file name
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !<  
  subroutine conradCartStatisticsFile(conrad,filename,status)
    type(conrad_cartesian_meta),intent(in)::conrad
    character(len=255),intent(in) ::filename
    integer,optional,intent(out)::status

    character(len=28)::subname="conradCartStatisticsFile"
    integer::iunit = 13         !< unit
    integer::iret

    write(COUT,*) modname,subname,"Writing stats to ",trim(filename)

    open(UNIT=iunit, FILE=filename, STATUS='REPLACE')
    call conradStatistics(conrad,unit=iunit,status=iret)
    close(iunit)

    if(present(status)) then 
       status=iret
       return
    elseif(iret/=0) then
       write(CERR,*) modname,subname,"Error writing stats."
       stop 1
    endif
  end subroutine conradCartStatisticsFile

  !> 
  !! Routine for printing stats about a polar conrad product
  !! @param conrad conrad cartesian product
  !! @param filename file name
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !<  
  subroutine conradPolarStatisticsFile(conrad,filename,status)
    type(conrad_polar_meta),intent(in)::conrad
    character(len=255),intent(in) ::filename
    integer,optional,intent(out)::status

    character(len=28)::subname="conradPolarStatisticsFile"
    integer::iunit = 13         !< unit
    integer::iret
  
    write(COUT,*) modname,subname,"Writing stats to ",trim(filename)

    open(UNIT=iunit, FILE=filename, STATUS='REPLACE')
    call conradStatistics(conrad,unit=iunit,status=iret)
    close(iunit)

    if(present(status)) then 
       status=iret
       return
    elseif(iret/=0) then
       write(CERR,*) modname,subname,"Error writing stats."
       stop 1
    endif
  end subroutine conradPolarStatisticsFile

  !> 
  !! Routine for printing stats about the conrad product
  !! @param conrad conrad cartesian product
  !! @param unit Unit to write to 
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !<  
  subroutine conradCartStatisticsUnit(conrad,unit,status)
    type(conrad_cartesian_meta)::conrad
    integer,optional,intent(in)::unit
    integer,optional,intent(out)::status

    type(conrad_prod_stats)::stats !< for statistics
    type(conrad_flags)::flag    !< flag
    integer::islice             !< elevation loop counter
    integer::i                  !< loop var
    integer::iunit              !< unit to write to
    integer::buffersize         !< size of buffers
    character(LEN=28) ::subname='conradCartStatisticsUnit' 

    integer::datetime(6)        !< for date and time

    ! @todo Verify allocations

    if(.not.allocated(conrad%cartesian%slices)) stop 2

    if(size(conrad%cartesian%slices) < conrad%cartesian%n_of_slices)then
       write(CERR,*) modname,subname,"Error: Type inconsistency."
       if(present(status)) then
          status = ERRTYPEINCONSISTENCY
          return
       else 
          stop 1
       endif
    endif

    call resetStats(stats)

    ! Loop through conrad product and collect statistics

    ! Loop elevations:
    do islice=1,conrad%cartesian%n_of_slices

       if(.not.allocated(conrad%cartesian%slices(islice)%buffer) .or.&
            &.not.allocated(&
            & conrad%cartesian%slices(islice)%flags))then
          write(CERR,*) modname,subname,"Error: Not allocated."
          if(present(status)) then
             status = ERRALLOCATIONERROR
             return
          else 
             stop 1
          endif
       endif

       if(size(conrad%cartesian%slices(islice)%flags) &
            &< conrad%cartesian%slices(islice)%flags_size)then
          write(CERR,*) modname,subname,"Error: Type inconsistency."
          if(present(status)) then
             status = ERRTYPEINCONSISTENCY
             return
          else 
             stop 1
          endif
       endif

       ! Loop flag and pixel values
       buffersize=conrad%cartesian%slices(islice)%buffer_size
       if(conrad%cartesian%slices(islice)%flags_size /= &
            &buffersize) then
          write(CERR,*) modname,subname,"Error: Type inconsistency."
          stop 1
       endif

       do i=1,buffersize
          flag=conrad%cartesian%slices(islice)%flags(i)
          if(flag%is_nodata==CTRUE)&
               &stats%n_is_nodata      =stats%n_is_nodata+1
          if(flag%is_blocked         ==CTRUE)&
               &stats%n_is_blocked         =stats%n_is_blocked+1
          if(flag%block_percent       > .0  )&
               &stats%n_block_percent      =stats%n_block_percent+1
          if(flag%is_seaclutter      ==CTRUE)&
               &stats%n_is_seaclutter      =stats%n_is_seaclutter+1
          if(flag%is_groundclutter   ==CTRUE)&
               &stats%n_is_groundclutter   =stats%n_is_groundclutter+1
          if(flag%is_otherclutter    ==CTRUE)&
               &stats%n_is_otherclutter    =stats%n_is_otherclutter+1
          if(flag%clutter_probability/=imiss &
               &.and. flag%clutter_probability/=0)&
               &stats%n_clutter_probability=stats%n_clutter_probability+1
          ! Classification (as in Meteo-France BUFR)
          if(flag%is_drizzle   ==CTRUE)stats%n_is_drizzle   =stats%n_is_drizzle   +1
          if(flag%is_rain      ==CTRUE)stats%n_is_rain      =stats%n_is_rain      +1
          if(flag%is_largedrops==CTRUE)stats%n_is_largedrops=stats%n_is_largedrops+1
          if(flag%is_rainhail  ==CTRUE)stats%n_is_rainhail  =stats%n_is_rainhail  +1
          if(flag%is_sleet     ==CTRUE)stats%n_is_sleet     =stats%n_is_sleet     +1
          if(flag%is_hail      ==CTRUE)stats%n_is_hail      =stats%n_is_hail      +1
          if(flag%is_drysnow   ==CTRUE)stats%n_is_drysnow   =stats%n_is_drysnow   +1
          if(flag%is_slush     ==CTRUE)stats%n_is_slush     =stats%n_is_slush     +1
          if(flag%is_crystals  ==CTRUE)stats%n_is_crystals  =stats%n_is_crystals  +1

          ! @todo Make histogram of pixel values in bins?
          
          if(conrad%cartesian%slices(islice)%buffer(i) /= imiss)then
             stats%n_activepix = stats%n_activepix +1
          endif
       enddo       
    enddo

    iunit=6
    if(present(unit)) iunit = unit

    datetime=epochSecsToDatetime(conrad%product_epoch)
    write(COUT,*) modname,subname, "Writing statistics to unit ",iunit
    write(iunit,*) "== Statistics =="
    write(iunit,*) "sitename              ",trim(conrad%radarinfo%sitename)
    write(iunit,*) "areaname              ",trim(conrad%radarinfo%areaname)
    write(iunit,*) "WMOID                 ",conrad%radarinfo%wmoid
    write(iunit,*) "product_epoch         ",conrad%product_epoch
    write(iunit,'(1X,A,I4.4,I2.2,I2.2,"T",I2.2,I2.2,I2.2)')&
         & "YYYYDDMMTHHMMSS    ",datetime(1:6)
    write(iunit,'(1X,A,I4.4,I2.2,I2.2)') "YYYYDDMM                  ",datetime(1:3)
    write(iunit,'(1X,A,I2.2,I2.2,I2.2)') "HHMMSS                      ",datetime(4:6)
    write(iunit,*) "n_of_slices           ",conrad%cartesian%n_of_slices
    write(iunit,*) ""
    write(iunit,*) "n_activepix           ",stats%n_activepix
    write(iunit,*) ""
    write(iunit,*) "n_is_nodata           ",stats%n_is_nodata
    write(iunit,*) "n_is_blocked          ",stats%n_is_blocked         
    write(iunit,*) "n_block_percent       ",stats%n_block_percent      
    write(iunit,*) "n_is_seaclutter       ",stats%n_is_seaclutter      
    write(iunit,*) "n_is_groundclutter    ",stats%n_is_groundclutter   
    write(iunit,*) "n_is_otherclutter     ",stats%n_is_otherclutter    
    write(iunit,*) "n_clutter_probability ",stats%n_clutter_probability
    write(iunit,*) ""
    write(iunit,*) "n_is_drizzle          ",stats%n_is_drizzle   
    write(iunit,*) "n_is_rain             ",stats%n_is_rain      
    write(iunit,*) "n_is_largedrops       ",stats%n_is_largedrops
    write(iunit,*) "n_is_rainhail         ",stats%n_is_rainhail  
    write(iunit,*) "n_is_sleet            ",stats%n_is_sleet     
    write(iunit,*) "n_is_hail             ",stats%n_is_hail      
    write(iunit,*) "n_is_drysnow          ",stats%n_is_drysnow   
    write(iunit,*) "n_is_slush            ",stats%n_is_slush     
    write(iunit,*) "n_is_crystals         ",stats%n_is_crystals  

    if(present(status)) status=STATUSOK
    return
  end subroutine conradCartStatisticsUnit

  !> 
  !! Routine for printing stats about the conrad product
  !! @param conrad conrad cartesian product
  !! @param unit Unit to write to 
  !! @param status return code 0=ok, see conrad_statuscodes
  !! @see conrad_statuscodes
  !<  
  subroutine conradPolarStatisticsUnit(conrad,unit,status)
    type(conrad_polar_meta)::conrad
    integer,optional,intent(in)::unit
    integer,optional,intent(out)::status

    type(conrad_prod_stats)::stats !< for statistics
    type(conrad_flags)::flag    !< flag
    integer::islice             !< elevation loop counter
    integer::i                  !< loop var
    integer::iunit              !< unit to write to
    integer::buffersize         !< size of buffers
    character(LEN=28) ::subname='conradPolarStatisticsUnit' 

    integer::datetime(6)        !< for date and time

    ! @todo Verify allocations

    if(.not.allocated(conrad%polar%slices)) stop 2


    if(size(conrad%polar%slices) < conrad%polar%n_of_slices)then
       write(CERR,*) modname,subname,"Error: Type inconsistency."
       if(present(status)) then
          status = ERRTYPEINCONSISTENCY
          return
       else 
          stop 1
       endif
    endif


    call resetStats(stats)

    ! Loop through conrad product and collect statistics

    ! Loop elevations:
    do islice=1,conrad%polar%n_of_slices

       if(.not.allocated(conrad%polar%slices(islice)%buffer) .or.&
            &.not.allocated(&
            & conrad%polar%slices(islice)%flags))then
          write(CERR,*) modname,subname,"Error: Not allocated."
          if(present(status)) then
             status = ERRALLOCATIONERROR
             return
          else 
             stop 1
          endif
       endif

       if(size(conrad%polar%slices(islice)%flags) &
            &< conrad%polar%slices(islice)%flags_size)then
          write(CERR,*) modname,subname,"Error: Type inconsistency."
          if(present(status)) then
             status = ERRTYPEINCONSISTENCY
             return
          else 
             stop 1
          endif
       endif

       ! Loop flag and pixel values
       buffersize=conrad%polar%slices(islice)%buffer_size
       if(conrad%polar%slices(islice)%flags_size /= &
            &buffersize) then
          write(CERR,*) modname,subname,"Error: Type inconsistency."
          stop 1
       endif

       do i=1,buffersize
          flag=conrad%polar%slices(islice)%flags(i)
          if(flag%is_nodata==CTRUE)&
               &stats%n_is_nodata      =stats%n_is_nodata+1
          if(flag%is_blocked         ==CTRUE)&
               &stats%n_is_blocked         =stats%n_is_blocked+1
          if(flag%block_percent       > .0  )&
               &stats%n_block_percent      =stats%n_block_percent+1
          if(flag%is_seaclutter      ==CTRUE)&
               &stats%n_is_seaclutter      =stats%n_is_seaclutter+1
          if(flag%is_groundclutter   ==CTRUE)&
               &stats%n_is_groundclutter   =stats%n_is_groundclutter+1
          if(flag%is_otherclutter    ==CTRUE)&
               &stats%n_is_otherclutter    =stats%n_is_otherclutter+1
          if(flag%clutter_probability/=imiss &
               &.and. flag%clutter_probability/=0)&
               &stats%n_clutter_probability=stats%n_clutter_probability+1
          ! Classification (as in Meteo-France BUFR)
          if(flag%is_drizzle   ==CTRUE)stats%n_is_drizzle   =stats%n_is_drizzle   +1
          if(flag%is_rain      ==CTRUE)stats%n_is_rain      =stats%n_is_rain      +1
          if(flag%is_largedrops==CTRUE)stats%n_is_largedrops=stats%n_is_largedrops+1
          if(flag%is_rainhail  ==CTRUE)stats%n_is_rainhail  =stats%n_is_rainhail  +1
          if(flag%is_sleet     ==CTRUE)stats%n_is_sleet     =stats%n_is_sleet     +1
          if(flag%is_hail      ==CTRUE)stats%n_is_hail      =stats%n_is_hail      +1
          if(flag%is_drysnow   ==CTRUE)stats%n_is_drysnow   =stats%n_is_drysnow   +1
          if(flag%is_slush     ==CTRUE)stats%n_is_slush     =stats%n_is_slush     +1
          if(flag%is_crystals  ==CTRUE)stats%n_is_crystals  =stats%n_is_crystals  +1

          ! @todo Make histogram of pixel values in bins?
          
          if(conrad%polar%slices(islice)%buffer(i) /= imiss)then
             stats%n_activepix = stats%n_activepix +1
          endif
       enddo       
    enddo


    iunit=6
    if(present(unit)) iunit = unit

    datetime=epochSecsToDatetime(conrad%product_epoch)
    write(COUT,*) modname,subname, "Writing statistics to unit ",iunit
    write(iunit,*) "== Statistics =="
    write(iunit,*) "sitename              ",trim(conrad%radarinfo%sitename)
    write(iunit,*) "areaname              ",trim(conrad%radarinfo%areaname)
    write(iunit,*) "WMOID                 ",conrad%radarinfo%wmoid
    write(iunit,*) "product_epoch         ",conrad%product_epoch
    write(iunit,'(1X,A,I4.4,I2.2,I2.2,"T",I2.2,I2.2,I2.2)')&
         & "YYYYDDMMTHHMMSS    ",datetime(1:6)
    write(iunit,'(1X,A,I4.4,I2.2,I2.2)') "YYYYDDMM                  ",datetime(1:3)
    write(iunit,'(1X,A,I2.2,I2.2,I2.2)') "HHMMSS                      ",datetime(4:6)
    write(iunit,*) "n_of_slices           ",conrad%polar%n_of_slices
    write(iunit,*) ""
    write(iunit,*) "n_activepix           ",stats%n_activepix
    write(iunit,*) ""
    write(iunit,*) "n_is_nodata           ",stats%n_is_nodata
    write(iunit,*) "n_is_blocked          ",stats%n_is_blocked         
    write(iunit,*) "n_block_percent       ",stats%n_block_percent      
    write(iunit,*) "n_is_seaclutter       ",stats%n_is_seaclutter      
    write(iunit,*) "n_is_groundclutter    ",stats%n_is_groundclutter   
    write(iunit,*) "n_is_otherclutter     ",stats%n_is_otherclutter    
    write(iunit,*) "n_clutter_probability ",stats%n_clutter_probability
    write(iunit,*) ""
    write(iunit,*) "n_is_drizzle          ",stats%n_is_drizzle   
    write(iunit,*) "n_is_rain             ",stats%n_is_rain      
    write(iunit,*) "n_is_largedrops       ",stats%n_is_largedrops
    write(iunit,*) "n_is_rainhail         ",stats%n_is_rainhail  
    write(iunit,*) "n_is_sleet            ",stats%n_is_sleet     
    write(iunit,*) "n_is_hail             ",stats%n_is_hail      
    write(iunit,*) "n_is_drysnow          ",stats%n_is_drysnow   
    write(iunit,*) "n_is_slush            ",stats%n_is_slush     
    write(iunit,*) "n_is_crystals         ",stats%n_is_crystals  

    if(present(status)) status=STATUSOK
    return
  end subroutine conradPolarStatisticsUnit

end module conrad_stats
