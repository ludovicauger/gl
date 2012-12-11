!! $Id$

!! License of this code should be verified (MartinG)


!>
!! @file datetime_conversion.F90
!! @author Martin S. Gronsleth <martinsg@met.no>
!! @date Wed Jan 27 14:53:38 2010
!! 
!! @brief Contains routines for converting to/from unix time (epoch
!! seconds)
!<

!>
!! @brief Module to cope with conversion from date and time and unix
!! time (epoch seconds) Uses Julian calendar functions.
!!
!! - Convert a given date (UTC) to epoch seconds:
!!
!! @verbatim
!!  $ date -d "2000-01-01 00:00:00" "+%s.%N" -u
!!
!!  946684800.000000000
!!
!!  $ calc 946684800./86400.
!!
!!  10957 
!!
!! - Possibly the strict definition of J2000.0:
!!
!!  $ date -d "2000-01-01 11:58:55.816 " "+%s.%N" -u 
!!
!!  946727935.816000000
!!
!! - From epoch seconds to UTC:
!!
!!  $ secs=946684800
!!
!!  $ date -d "1970-01-01 $secs sec" "+%F %H:%M:%S.%N" -u
!!
!!  2000-01-01 00:00:00.000000000
!! @endverbatim
!!
!! @verbatim
!! Changelog:
!! 2011-03-03 Copied to new libconrad (MartinG)
!! 2011-12-02 Replaced conversion code (MartinG)
!! @endverbatim
!!
!<
module datetime_conversion
  implicit none
  private
  public::datetimeToEpochSecs,epochSecsToDatetime

  integer,private,parameter::longKind=8 !< data type for long
  integer,private,parameter::JPIM=4 !< date type for int

  integer,public::dtcverbose=0  !<verbosity level, can be set outside

  !> module name
  character(len=20),parameter,private::modname='DATETIME_CONVERSION'


  interface datetimeToEpochSecs
     module procedure datetimeToEpochSecsX,datetimeToEpochSecsDTA
  end interface

  interface epochSecsToDatetime
     module procedure epochSecsToDatetimeX
  end interface
contains

  !> 
  !! Convert epoch seconds (unix time) to date and time in UTC
  !! (Resolution is integer second)
  !! 
  !! @param epochSecs epoch seconds to convert
  !! 
  !! @return Array [YYYY,MM,DD,H,M,S]
  !<
  function epochSecsToDatetimeX(epochSecs)
    integer(kind=JPIM)::epochSecsToDatetimeX(6)
    integer(kind=JPIM),intent(in)::epochSecs

    integer(kind=JPIM) ::dummy(6)
    integer(kind=JPIM) ::year, month, day, hours, minutes,seconds
    integer(kind=JPIM) ::validdate,validtime

    character(len=20)::subname="epochSecsToDatetimeX"


    !validdate=19700101          !epochsec=0
    !time=000000                 !epochsec=0
    !call adddtg(basedate,basetime,tstep,validdate,validtime)
    call adddtg(19700101_JPIM,000000_JPIM,epochSecs,validdate,validtime)
    year    =validdate/10000_JPIM
    month   =(validdate-(year*10000_JPIM))/100_JPIM
    day     =(validdate-(year*10000_JPIM)-(month*100_JPIM))
    hours   =(validtime/10000_JPIM)
    minutes =(validtime-(hours*10000_JPIM))/100_JPIM
    !seconds =(hours*3600_JPIM)+(minutes*60_JPIM)+(validtime-(hours*10000_JPIM)-(minutes*100_JPIM))
    seconds =(validtime-(hours*10000_JPIM)-(minutes*100_JPIM))
    !time   =real(seconds)

    if(year < 1970 .or. year > 2038 .or.&
         & month < 1 .or. month > 12 .or.&
         & day < 1 .or. day > 31 .or.&
         & hours < 0 .or. hours > 24 .or.&
         & minutes < 0 .or. minutes > 59 .or.&
         & seconds < 0 .or. seconds > 59)then
       write(*,*) modname,subname,&
            &"Unexpected error in epochSecsToDatetimeX"
       stop 1
    endif
    dummy(1)=year
    dummy(2)=month
    dummy(3)=day
    dummy(4)=hours
    dummy(5)=minutes
    dummy(6)=seconds
    epochSecsToDatetimeX=dummy
  end function epochSecsToDatetimeX

  !> 
  !! Wrapper for datetimeToEpochSecsX. This accepts a datetime array
  !! with elements [YYYY,MM,DD,H,M,S]
  !! @param dta 
  !! 
  !! @return 
  !<
  function datetimeToEpochSecsDTA(dta)
    integer(kind=JPIM)::datetimeToEpochSecsDTA
    integer(kind=JPIM)::dta(6) 
    !write(*,*) myname,"dbg","...secsV dta:",dta
    datetimeToEpochSecsDTA&
         &=datetimeToEpochSecsX(&
         & dta(1)&
         &,dta(2)&
         &,dta(3)&
         &,dta(4)&
         &,dta(5)&
         &,dta(6))
  end function datetimeToEpochSecsDTA

  !> 
  !! 
  !! Convert date and time to epoch seconds
  !!   
  !! Uses Julian calendar routines 
  !! @param YYYY year, four digits
  !! @param MM   month
  !! @param DD   day
  !! @param H    hour
  !! @param M    minute
  !! @param S    second
  !! 
  !! @return epoch seconds
  !<
  function datetimeToEpochSecsX(YYYY,MM,DD,H,M,S)
    integer(kind=JPIM)::datetimeToEpochSecsX
    integer(kind=JPIM),intent(in)::YYYY,MM,DD,H,M,S
    integer(kind=JPIM)::date,days
    integer(kind=longKind)::secsSinceJ1900,secsToEpoch0
    integer(kind=JPIM),parameter:: secsInDay=86400
    character(len=22)::subname="datetimeToEpochSecsX"

    if(YYYY < 1900 .or. YYYY >= 2038 .or.&
         & MM < 1 .or. MM > 12 .or.&
         & DD < 1 .or. DD > 31) then
       write(*,*) modname,subname,&
            &"Error in input date &
            & YYYY, MM, DD, H, M, S : ",&
            & YYYY,MM,DD,H,M,S
       write(*,*) "(Code doesn't work past 2038-01-19 03:14:07 UTC)"
       stop 1
    endif

    date           = YYYY*10000_JPIM + MM*100_JPIM + DD
    days           = idat2c(date)
    secsSinceJ1900 = int(days,kind=longKind)*int(secsInDay,kind=longKind)&
         &+int(H,kind=longKind)*60*60 + int(M,kind=longKind)*60 &
         &+int(S,kind=longKind)

    ! Get seconds from J1900 to epoch zero
    date           = 1970_JPIM*10000_JPIM + 1_JPIM*100_JPIM + 1_JPIM
    days           = idat2c(date)
    secsToEpoch0   = int(days,kind=longKind)*int(secsInDay,kind=longKind)

    datetimeToEpochSecsX = int(secsSinceJ1900 - secsToEpoch0,kind=JPIM)
  end function datetimeToEpochSecsX

  
  !> 
  !! Converts Julian daynumber since 19000101 into gregorian YYYYMMDD.
  !! (This code can be found several places on the Internet, original
  !! source unknown)
  !! @param kd 
  !! 
  !! @return 
  !<
  function ic2dat(kd)
    implicit none

    integer(kind=JPIM),intent(in) :: kd
    integer(kind=JPIM)            :: ic2dat
    integer(kind=JPIM)            :: iy, im, id, l, n

    L  = KD + 68569 + 2415020
    N  = 4*L / 146097
    L  = L - ( 146097*N + 3 ) / 4
    IY = 4000 * ( L+1 ) / 1461001
    L  = L - 1461 * IY / 4 + 31
    IM = 80 * L / 2447
    ID = L - 2447 * IM / 80
    L  = IM / 11
    IM = IM + 2 - 12 * L
    IY = 100 * ( N- 49 ) + IY + L
    ic2dat=10000*iy+im*100+id
  end function ic2dat

  !> 
  !! Return new date YYYYMMDD and time HHMMSS by adding kfp (seconds,
  !! may be negative) to old values
  !! @param kdi 
  !! @param kti 
  !! @param kfp 
  !! @param kd 
  !! @param kt 
  !! 
  !! @return 
  !<
  subroutine adddtg(kdi,kti,kfp,kd,kt)
    implicit none
    integer(kind=JPIM),intent(in)  :: kdi,kti,kfp
    integer(kind=JPIM),intent(out) :: kd,kt
    integer(kind=JPIM),parameter   :: ispd=86400
    integer(kind=JPIM)             :: ic,id,ih,ir,im,is
    ! convert to century date
    ic=idat2c(kdi)

    ! split kfp into days and seconds
    id=kfp/ispd
    if(kfp.lt.0_JPIM)id=id-1
    is=kfp-id*ispd

    ! decode kti into seconds, and add to seconds from kti
    ih=kti/10000_JPIM
    ir=kti-ih*10000_JPIM
    im=ir/100_JPIM
    is=is + ir-im*100_JPIM + im*60_JPIM + ih*3600_JPIM

    ! split seconds into days and seconds
    ir=is/ispd
    id=id+ir
    is=is-ir*ispd

    ! add days, convert to yyyymmdd format
    ic=ic+id
    kd=ic2dat(ic)

    ! convert seconds to hhmmss format
    ih=is/3600_JPIM
    ir=is-ih*3600_JPIM
    im=ir/60_JPIM
    is=ir-im*60_JPIM
    kt=ih*10000_JPIM + im*100_JPIM + is
  end subroutine adddtg

  function idat2c(kd)
    implicit none
    integer(kind=JPIM) :: kd
    integer(kind=JPIM) :: iy,ir,im,id,idat2c
    ! for given kd(yyyymmdd) return day number since 19000101

    iy=kd/10000_JPIM
    ir=kd-iy*10000_JPIM
    if(iy.lt.100_JPIM)iy=iy+1900_JPIM
    im=ir/100_JPIM+1
    id=ir-im*100_JPIM

    if(im.le.3)then
       iy=iy-1_JPIM
       im=im+12_JPIM
    endif

    ir=iy/100_JPIM

    idat2c=365_JPIM*iy-693923_JPIM+iy/4_JPIM-ir+ir/4_JPIM&
         &+int(30.6001*im,kind=JPIM)+id
  end function idat2c

end module datetime_conversion
