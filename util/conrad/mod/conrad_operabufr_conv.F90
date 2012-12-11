!! $Id: conrad_operabufr_conv.F90 10490 2012-03-20 15:04:15Z martinsg $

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
!! @file conrad_operabufr_conv.F90
!! @author Eoin Whelan <eoin.whelan@met.ie>
!! @date Thu Mar  27 20:05:25 2011
!! 
!! @brief Provides functions to convert conrad types to (as
!! provided by iooperabufr.F90) to OPERA BUFR values (only)
!! I have shamelessly hacked Martin G's MF BUFR code
!<

!> 
!! @brief Provides functions to convert CONRAD values 
!! to OPERA (ODIM) BUFR (one-way conversion only - so far)
!!
!! @note This code is not meant to be used other than by the conrad
!! library and is subject to radical changes/rewrites/cleanups and
!! other structural changes. 
!! 
!! @verbatim
!! Changelog:
!! @endverbatim
!!
!!
!!
!<
#ifdef USE_ODIM
module conrad_operabufr_conv
  use conrad_constants,only:imiss,rmiss,cmiss,CTRUE,CFALSE,CUNSET,&
       &NULL,CRITICAL,ERROR,WARN,INFO,INFO2,INFO3,&
       &DEBUG,DEBUG2,LOOP1,LOOP2,&
       &CONRAD_OBS_N_MIN,CONRAD_OBS_N_MAX,&
       &CONRAD_DATATYPE_VR,CONRAD_DATATYPE_DBZ
  use conrad_vars,only:COUT,CERR,CWRN
  use conrad_kinds,only:kindOfInt,kindOfReal,kindOfByteInt,charLen
  use conrad_types,only:conrad_radarinfo,conrad_flags,&
       &conrad_polar_meta,&
       &conrad_polar,&
       &conrad_polarslice,&
       &conrad_polar_comb_meta
  use conrad_statuscodes
  use conrad_sanitychecks,only:productSanityCheck,&
       &conradSliceSanityCheck
  use parkind 

  use datetime_conversion,only:datetimeToEpochSecs,epochSecsToDatetime
  use conradfileio,only:array2matrixfile
  use iooperabufr,only:opera_OBS_N_MIN,opera_OBS_N_MAX
  use conrad_conv,only:conrad_slice_meta,&
       &conradVrVals2velocity,conradReflVals2dBZ,&
       &conradFlags2int,&
       &getWMOBlockNumber,getWMOStationNumber,getWMOFull,&
       &getAlpha,getBeta,getConradVrFromPixelValue

  implicit none
  private
  save

  !logical,parameter::dbg=.true.
  logical,parameter::dbg=.false. !< debug flag
  logical,public   ::cocdebugmode = .false. !< debug mode on or off
  !> Use legacy radial wind encoding or not
  logical,public   ::cmc_legacy_wind_encoding = .false.

  public::conrad2operabufrvalues

  ! Public for test programs:
  public::conrad2OPFlagVal
  public::getCenterIdFromCountryCode
  public::getCountryCodeFromCenterId

  interface conrad2operabufrvalues
     module procedure &
          &conradPolar2operabufrvalues
  end interface
  
  ! Shared code for Cartesian (not supported) and polar subroutines. Interface for
  ! for strict type checking.
  interface FillValues
     module procedure doFillValues
  end interface

  !> Subversion revision number
  character(len=30),parameter,private:: revision = "$Rev: 10490 $"
  !> Module name
  character(LEN=21),private        ::modname='CONRAD_operabufr_CONV'
  integer,public::cocverbosity = INFO !< verbose output (set outside)

  !> 
  !! Local type to hold BUFR specific data
  !! Yeah, some reduntant info here, I know... (MartinG)
  !<
  private::conrad_slice_meta

  !> dBZ threshold for Meteo-France flag
  real(kind=kindOfReal)       ::OPFlagdBZThres = 3
  character(len=256)          ::dbgfilename !< debug filename
  character(len=256)          ::dbgbasename !< debug filebase

contains
  
  ! ------------------------------------------------------------------
  ! Section 1 Main routines
  ! ------------------------------------------------------------------

  ! ------------------------------------------------------------------
  ! Section 1.1 CONRAD2operabufr routines
  ! ------------------------------------------------------------------

  ! ------------------------------------------------------------------
  ! Section 1.1.1 CONRAD2operabufr conversion subroutines 
  ! ------------------------------------------------------------------

  ! Conversion of values array

  !> 
  !! Routine for converting conrad internal types to OPERA
  !! BUFR values array. 
  !! The OPERA coding is according to tableVersion=??
  !! This routine converts polar data.
  !! 
  !! @param conrad conrad product 
  !! @param ielev elevation number
  !! @param values values array
  !! @param cvalues char array
  !! @param status status (0=ok)
  !! 
  !! @sa conradPolar2operabufrvalues
  !<
  subroutine conradPolar2operabufrvalues(conrad,values,cvalues,encKDATA,status)
    implicit none
    type(conrad_polar_meta),intent(in)  ::conrad
    real(KIND=JPRB),intent(out)         ::values(:) !< BUFR values array
    integer(KIND=KindOfInt),intent(out) ::encKDATA(:) !< BUFR values array
    character(len=80),intent(out)       ::cvalues(:) !< BUFR character array

    integer,optional,intent(out)::status !< conrad status
    integer::iret               !< return value

    character(len=27)::subname ="conradPolar2operabufrvalues"

    if(cocverbosity>=INFO2)write(COUT,*) modname,subname, revision

    if(present(status)) status=STATUSOK

    call FillValues(values=values,&
         &cvalues=cvalues,&
         &encKDATA=encKDATA,&
         &conrad=conrad,&
         &status=iret)
    if(iret/=STATUSOK)then
       write(CERR,*) modname,subname, trim(getStatusMsg(iret))
       if(present(status)) then
          status=iret
          return
       else
          stop 1
       endif
    endif

    return
  end subroutine conradPolar2operabufrvalues

  !> 
  !! Fill values array of OPERA BUFR product
  !! @param values 
  !! @param conrad
  !! @param buffer 
  !! @param flags 
  !! @param status 
  !! 
  !! @return 
  !<
  subroutine doFillValues(values,&
       &cvalues,&
       &encKDATA,&
       &conrad,&
       &status,initialize)
    real(KIND=JPRB),intent(inout)         ::values(:)   ! BUFR values array
    character(len=80),intent(inout)       ::cvalues(:)  ! BUFR character array
    integer(KIND=kindOfInt),intent(inout) ::encKDATA(:) ! array of repl facts 
    type(conrad_polar_meta),intent(in)    ::conrad
    integer,intent(out)                   ::status !<conrad return value
    logical,optional,intent(in)           ::initialize !< init values array

    real(KIND=JPRB),allocatable         ::cmpvalues(:) !< zlib compressed BUFR values array
    integer                             ::packs
    integer                             ::rest
    real(KIND=JPRB),allocatable         ::valbuffer(:) !< zlib compressed BUFR values array
    integer(kind=kindOfInt) ::epoch    !< epoch seconds
    integer                 ::nsubsets !< number of subsets

    integer                 ::i,j          !< counter

    integer                 ::datetimeArray(6) !< to hold date and
    character(len=16)       ::subname ="doFillValues"

    integer(kind=kindOfInt) ::fullWMOId

    integer:: nrOfElevationsInHeader
    integer::ioffset, valoffset, kdoffset

    logical::init

    ! Initiate values array
    init=.true.                 !initialize values array by default
    if(present(initialize))init=initialize
    if(init) values(:) =RABSI
    if(init) encKDATA(:) =0.0

    fullWMOId              =conrad%radarinfo%wmoid
    ! Data layout:
    ! conrad product contains x_size*y_size pixels.
    ! Code y_size subsets, each containing vectors of length x_size
    ! (for each dBZ, flag, Vr)
    nsubsets=1
    !                                ! each subset (for each
    !                                ! dBZ, flag, Vr)
    ! ***
    ! Populate OPERA BUFR header info
    ! ***
    values( 1)= 1 
    values( 2)= 1004.0 ! TYPE OF STATION IDENTIFIER
    values( 3)= 2064.0 ! STATION IDENTIFIER
    cvalues( 1)= 'PLC'
    cvalues( 2)= 'Dublin Airport'
    values( 4)=getWMOBlockNumber(fullWMOId)   ! WMO BLOCK NUMBER
    values( 5)=getWMOStationNumber(fullWMOId) ! WMO STATION NUMBER
    values( 6)=0.0                            ! TYPE OF STATION (CODE TABLE 2001)
    ! Use product_epoch to set header time info
    ! (start_epoch and end_epoch is used later)
    datetimeArray=epochSecsToDatetime(&
            &int(conrad%product_epoch,kind=4))
    if(cocverbosity>=LOOP1) write(COUT,*) modname,subname,&
            &"product_epoch:",conrad%product_epoch
    write(COUT,*) modname,subname,&
            &"product_epoch:",conrad%product_epoch
    values( 7)= real(datetimeArray(1),kind=JPRB) ! YEAR
    values( 8)= real(datetimeArray(2),kind=JPRB) ! MONTH
    values( 9)= real(datetimeArray(3),kind=JPRB) ! DAY 
    values(10)= real(datetimeArray(4),kind=JPRB) ! HOUR 
    values(11)= real(datetimeArray(5),kind=JPRB) ! MINUTE
    values(12)=conrad%radarinfo%radar_lat_sphere ! LATITUDE (HIGH ACCURACY)
    values(13)=conrad%radarinfo%radar_lon_sphere ! LONGITUDE (HIGH ACCURACY)
    values(14)=conrad%radarinfo%base_alt ! HEIGHT OF STATION (SEE NOTE 1)
  
    nrOfElevationsInHeader=conrad%polar%n_of_slices
    values(15)=nrOfElevationsInHeader
!!    values(15)=1
    ioffset=15
    kdoffset=2
    encKDATA(1)=           nint(values(1))
    encKDATA(2)=           nint(values(15))
    allocate(valbuffer(conrad%polar%slices(1)%n_of_bins*conrad%polar%slices(1)%n_of_rays))
    allocate(cmpvalues(conrad%polar%slices(1)%n_of_bins*conrad%polar%slices(1)%n_of_rays))
    do i=1 ,nrOfElevationsInHeader
!!    do i=1 ,1
      if(cocverbosity>=DEBUG) write(COUT,*) modname,subname&
          &, "start_epoch:",conrad%polar%scan_start_epoch
      if(cocverbosity>=DEBUG) write(COUT,*) modname&
        &, "end_epoch:  ",conrad%polar%scan_end_epoch
      ! Fill time info. @WARNING: Using mean:
      epoch = conrad%polar%scan_start_epoch + (conrad%polar%scan_end_epoch - &
          & conrad%polar%scan_start_epoch)/2

      if (conrad%polar%scan_start_epoch == 0&
          &.and. cocverbosity>=WARN) write(COUT,*) modname&
          &,subname,"WARNING: start_epoch == 0"

     if(cocverbosity>=DEBUG) write(COUT,*) modname,subname,&
          &"epoch mean: ", epoch
      datetimeArray=epochSecsToDatetime(&
            &int(conrad%polar%scan_start_epoch,kind=4))
      datetimeArray=epochSecsToDatetime(int(conrad%product_epoch,kind=4))
      values( ioffset +  1 ) = real(datetimeArray(1),kind=JPRB) ! YEAR
      values( ioffset +  2 ) = real(datetimeArray(2),kind=JPRB) ! MONTH
      values( ioffset +  3 ) = real(datetimeArray(3),kind=JPRB) ! DAY
      values( ioffset +  4 ) = real(datetimeArray(4),kind=JPRB) ! HOUR
      values( ioffset +  5 ) = real(datetimeArray(5),kind=JPRB) ! MINUTE
      values( ioffset +  6 ) = real(datetimeArray(6),kind=JPRB) ! SECOND
      datetimeArray=epochSecsToDatetime(&
            &int(conrad%polar%scan_end_epoch,kind=4))
      datetimeArray=epochSecsToDatetime(int(conrad%product_epoch,kind=4))
      values( ioffset +  7 ) = real(datetimeArray(1),kind=JPRB)              ! YEAR
      values( ioffset +  8 ) = real(datetimeArray(2),kind=JPRB)              ! MONTH
      values( ioffset +  9 ) = real(datetimeArray(3),kind=JPRB)              ! DAY
      values( ioffset + 10 ) = real(datetimeArray(4),kind=JPRB)              ! HOUR
      values( ioffset + 11 ) = real(datetimeArray(5),kind=JPRB)              ! MINUTE
      values( ioffset + 12 ) = real(datetimeArray(6),kind=JPRB)              ! SECOND
      select case(conrad%polar%slices(i)%datatype)
        case(CONRAD_DATATYPE_VR)
           values( ioffset + 13 ) = 40                                       ! TYPE OF PRODUCT
        case(CONRAD_DATATYPE_DBZ)
           values( ioffset + 13 ) =  0                                       ! TYPE OF PRODUCT
      endselect
      values( ioffset + 13 ) =  90.0                                         ! TYPE OF PRODUCT
      values( ioffset + 14 ) = real(conrad%polar%slices(i)%elevation_angle)  ! ANTENNA ELEVATION
      values( ioffset + 15 ) = real(conrad%polar%slices(i)%n_of_bins)        ! NUMBER OF BINS ALONG THE RADIAL
      values( ioffset + 16 ) = conrad%polar%slices(i)%rangestep              ! RANGE-BIN SIZE
      values( ioffset + 17 ) = 0.0                                           ! RANGE-BIN OFFSET
      values( ioffset + 18 ) = real(conrad%polar%slices(i)%n_of_rays)        ! NUMBER OF AZIMUTHS
      values( ioffset + 19 ) = conrad%polar%slices(i)%anglestep              ! ANTENNA BEAM AZIMUTH
      values( ioffset + 20 ) = 1.0                                           ! DELAYED DESCRIPTOR REPLICATION 
      encKDATA(kdoffset+1)=nint(values( ioffset + 20 ))
      values( ioffset + 21 ) = 0.0                                           ! TYPE OF PRODUCT
      values( ioffset + 22 ) = 0.0                                           ! COMPRESSION METHOD (0=ZLIB COMPRESSION)
      do j=1,conrad%polar%slices(i)%n_of_bins*conrad%polar%slices(i)%n_of_rays
        valbuffer(j)=real(conrad%polar%slices(i)%buffer(j))*conrad%polar%slices(i)%alpha + conrad%polar%slices(i)%beta
      enddo
      call compressbuffer(conrad%polar%slices(i)%buffer_size,valbuffer,cmpvalues,packs,rest)
      valoffset=1+(packs-1)*(65534+1)+rest+1
      values( ioffset + 22 + 1 : ioffset + 22 + 1 + valoffset )=cmpvalues(1:valoffset)
      encKDATA(kdoffset+2)=nint(values( ioffset + 22 + 1 ))                           ! DELAYED REPL 
      do j=1, packs
        encKDATA(kdoffset+j+2)=nint(values( ioffset + 22 + 2 + ((65534+1)*(j-1))))     ! DELAYED REPL 
      enddo
      kdoffset=kdoffset+packs+2
      ioffset=ioffset + 22 + valoffset
    enddo
!! let's do something with the data now ...
!!      conrad%polar%slices(1)%buffer_size
!!      conrad%polar%slices(1)%buffer
    if(cocdebugmode) then
       if(cocverbosity>=INFO) write(COUT,*) modname,subname,&
            &"debugMode active: Dumping values to file...NOT"
    endif!cocdebugmode
    status=0
  end subroutine doFillValues


  function conrad2OPFlagVal(buffer,flag)
    implicit none
    integer(kind=kindOfInt),intent(in)::buffer(:)
    type(conrad_flags),intent(in)     ::flag(:)

    integer::iflag(size(flag)) !< full 8 bit flag
    integer::iQualityFlag(size(flag)) !< quality flag (4 first bits)
    integer::iAttFlag(size(flag)) !< attenuation flag (4 last bits)

    real(KIND=JPRB)::conrad2OPFlagVal(size(flag))

    if(size(buffer) /= size(flag)) stop 9 ! Sanity check

    ! Set default values (in order to properly code missing value
    ! indicator if conrad flag is not set)
    iQualityFlag(:)=-1
    iAttFlag(:)    =-1

    ! @todo Convert block percent 
    ! conradFlagVal%block_percent 

    ! @todo Convert clutter probability
    ! conradFlagVal%clutter_probability


    ! @note only one of these flags can be set...:
    ! Shuffle to set priority...

    ! First, code pixels of clear echo to flag:
    ! cmnt: conradpix2opflag, see also opflag2conradpix
    ! @warning Not sure if one should code this to 0 or 4. Current
    !  code in bator does not use flag 4.
    ! @todo Do the correct thing with conrad pixel value of 0
    !if(buffer == 0) iQualityFlag= 4
    where(buffer == 0) iQualityFlag= 0

    ! Next, pixels with classification:
    where(flag%is_drizzle   ==CTRUE)iQualityFlag= 7
    where(flag%is_rain      ==CTRUE)iQualityFlag= 8
    where(flag%is_largedrops==CTRUE)iQualityFlag= 9
    where(flag%is_rainhail  ==CTRUE)iQualityFlag=10
    where(flag%is_sleet     ==CTRUE)iQualityFlag=11
    where(flag%is_hail      ==CTRUE)iQualityFlag=12
    where(flag%is_drysnow   ==CTRUE)iQualityFlag=13
    where(flag%is_slush     ==CTRUE)iQualityFlag=14
    where(flag%is_crystals  ==CTRUE)iQualityFlag=15

    ! Next, clutter flags:

    !! @warning The conrad is_otherclutter flag is (arbitrarily)
    !! coded as Meteo-France
    !! "Z> clutter of static map + 5 dB and low sigma"
    where(flag%is_otherclutter ==CTRUE)iQualityFlag= 2

    !! @warning The conrad is_groundclutter flag is (arbitrarily)
    !! coded as Meteo-France
    !! "Z> clutter of static map + 5 dB and low sigma"
    where(flag%is_groundclutter==CTRUE)iQualityFlag= 2
  
    where(flag%is_seaclutter   ==CTRUE)iQualityFlag= 6

    !! This code is commented out, since is_blocked doesn't translate
    !! to MF attenuation flag. Beam blockage is not the same as
    !! attenuation in the atmosphere. (discussed on meeting in Oslo
    !! in November 2011, MartinG)
    !! See also OP2CONRADFlagVal
    !!where(flag%is_blocked == CTRUE)
    !!   where(flag%block_percent >= 1 .and.flag%block_percent <= 100)
    !!      ! @todo Do the right thing with iAttFlag flag
    !!      ! @warning this conversion formula is wrong
    !!      iAttFlag=min(ceiling(&
    !!           &(15.*real(flag%block_percent))/100.),15)
    !!   elsewhere(flag%block_percent == 0)
    !!      ! @warning Blockage flag set, but block percent is 0, which is
    !!      ! nonsense. 
    !!      ! Redefine to max (100%), ie. 15, or min, ie. 0?
    !!      iAttFlag=0
    !!   elsewhere
    !!      ! No percentage set, arbitrarily set to max:
    !!      iAttFlag=15
    !!   endwhere ! block_percent
    !!endwhere! is_blocked

    ! Set to zero in order to code quality alone below
    where(iQualityflag >=0 .and. iAttFlag < 0) iAttFlag=0   

    ! Set to zero in order to code attflag alone 
    where(iAttFlag >=0 .and. iQualityflag < 0) iQualityflag=0   

    ! Note: Both flags must be set:
    ! @todo How to code eg. blocking/attenuation, without setting
    ! quality flag?
    ! Note: Fragile code, strictly depends on coding above...
    where(iAttFlag >= 0 .and. iQualityFlag >= 0) 
       ! Combine the flags and transfer:
       iflag=(ishft(iAttFlag,4)+ishft(iQualityFlag,0))
       conrad2OPFlagVal= iflag! implicit cast
    elsewhere
       conrad2OPFlagVal= RABSI
    endwhere

    ! Clean out flag values outside range:
    where(flag%is_nodata == CTRUE) conrad2OPFlagVal= RABSI

    return
  end function conrad2OPFlagVal

  !> 
  !! Return center id based on country code (as per ISO 3166-1 alpha-2)
  !! Eg. for 'no' or 'NO', return the Norwegian center id 88.
  !! @note There might be cases where one country can have more than
  !! one center id. This code will not cope with that.
  !! @param countryCode country code
  !! @param status status code
  !! 
  !! @return center id
  !! @sa getCountryCodeFromCenterId
  !<
  function getCenterIdFromCountryCode(countryCode,status)
    character(len=*)   ::countryCode !< country code
    integer,intent(out)::status   !< return value

    integer(kind=kindOfInt)::getCenterIdFromCountryCode
    character(len=32),parameter::subname = "getCenterIdFromCountryCode"

    status = STATUSOK
    getCenterIdFromCountryCode = -1
    select case (countryCode(1:2))
    case('no','NO')
       getCenterIdFromCountryCode = 88
    case('se','SE')
       getCenterIdFromCountryCode = 82
    case('dk','DK')
       getCenterIdFromCountryCode = 94
    case('en','EN')! UK Meteorological Office - Exeter (RSMC)
       getCenterIdFromCountryCode = 74 
    case('fr','FR') ! 84, 85 Toulouse (RSMC)
       getCenterIdFromCountryCode = 85
    case('fi','FI') ! Helsinki
       getCenterIdFromCountryCode = 86
    case('is','IS') ! 213 Reykjavik
       getCenterIdFromCountryCode = 213
    case('es','ES') ! 214 Madrid
       getCenterIdFromCountryCode = 214
    case('ch','CH') ! 215 Zurich
       getCenterIdFromCountryCode = 215
    case('hu','HU') ! 218 Budapest
       getCenterIdFromCountryCode = 218
    case('ie','IE') ! 233 Dublin
       getCenterIdFromCountryCode = 233
    case('nl','NL') ! 99 De Bilt
       getCenterIdFromCountryCode = 99 
    case default
       if(cocverbosity>=WARN)write(CWRN,*) modname,subname,&
            & "Center Id for ",trim(countryCode), "not known,&
            & please implement it in&
            & conrad_proradxml_workarounds.F90"
       status = WARNGENERAL
       return
    end select
  end function getCenterIdFromCountryCode

  !> 
  !! Returns (lower case) country code based on WMO/BUFR originating
  !! center id. (ISO 3166-1 alpha-2)
  !! @param centerId center id
  !! @param status status
  !! @return country code
  !! @sa getCenterIdFromCountryCode
  !<
  function getCountryCodeFromCenterId(centerId,status)
    integer(kind=kindOfInt)::centerId !< center Id
    integer,intent(out)    ::status   !< return value

    character(len=2)        ::getCountryCodeFromCenterId
    character(len=32),parameter::subname= "getCountryCodeFromCenterId"

    status = STATUSOK
    getCountryCodeFromCenterId = 'xx'    
    select case (centerId)
    case(88)
       getCountryCodeFromCenterId = 'no'
    case(82)
       getCountryCodeFromCenterId = 'se'
    case(94)
       getCountryCodeFromCenterId = 'dk'
    case(74)! UK Meteorological Office - Exeter (RSMC)
       getCountryCodeFromCenterId = 'en'
    case(84,85) ! 84, 85 Toulouse (RSMC)
       getCountryCodeFromCenterId = 'fr'
    case(86) ! Helsinki
       getCountryCodeFromCenterId = 'fi'
    case(213) ! 213 Reykjavik
       getCountryCodeFromCenterId = 'is'
    case(214) ! 214 Madrid
       getCountryCodeFromCenterId = 'es'
    case(215) ! 215 Zurich
       getCountryCodeFromCenterId = 'ch'
    case(218) ! 218 Budapest
       getCountryCodeFromCenterId = 'hu'
    case(233) ! 233 Dublin
       getCountryCodeFromCenterId = 'ie'
    case(99) ! 99 De Bilt
       getCountryCodeFromCenterId = 'nl'
    case default
       if(cocverbosity>=WARN)write(CWRN,*) modname,subname,&
            &"Country code for for center id ",centerId, &
            &" not known,&
            & please implement it in&
            & conrad_proradxml_workarounds.F90"
       status = WARNGENERAL
       return
    end select
  end function getCountryCodeFromCenterId

end module conrad_operabufr_conv
#endif 
