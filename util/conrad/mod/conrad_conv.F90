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
!! @file conrad_conv.F90
!! @author Martin S. Gronsleth <martinsg@met.no>
!! @date Mon Feb  6 14:15:57 2012
!! 
!! @brief conversion routines for conrad, that are not tied to a
!! specific file format.
!<

!>
!! @brief Provides conversion routines that are not file format specific.
!! 
!! @verbatim
!! Changelog:
!! 2012-02-06 Initial (MartinG)
!! 2012-03-05 Changed debug printouts for flags, conradFlags2int
!!            (MartinG)
!! 2012-03-13 Added replaceKeywords, a utility routine for setting
!!            nice output filenames by replacing keywords with conrad
!!            values (MartinG)
!! 2012-03-19 Introduced makeSameNumberOfRangeBins(), a routine to
!!            extend the product (if necessary), to have the same
!!            number of bins for all elevations. Added pixels are
!!            initialized with missing value and flag "is_nodata".
!!            (Uniform shape is a requirement for some output formats)
!!            (MartinG)
!! 2012-03-28 Introduced makeSameNumberOfRays(), a routine to reduce
!!            the number of rays (ie. angles, directions) so that 
!!            all slices have the same number. Not very general, but
!!            supports user defined combination functions. Provided
!!            here are combineInterpolate,combineMax,
!!            combineUseCenterline. Also extended conradFlags2int to
!!            include classification flags.
!!            
!! @endverbatim
!<

module conrad_conv
  use conrad_constants,only:imiss,rmiss,cmiss,CTRUE,CFALSE,CUNSET,&
       & NULL,CRITICAL,ERROR,WARN,INFO,INFO2,&
       & DEBUG,DEBUG2,LOOP1,LOOP2,&
       & CONRAD_OBS_N_MIN,CONRAD_OBS_N_MAX,&
       & CONRAD_DATA_N_MIN,CONRAD_DATA_N_MAX
  use conrad_vars,only:COUT,CERR,CWRN
  use conrad_kinds,only:kindOfInt,kindOfReal,kindOfByteInt,charLen
  use conrad_types,only:conrad_radarinfo,conrad_flags,&
       & conrad_cartesian_meta,conrad_polar_meta,&
       & conrad_polar_comb_meta,conrad_cartesian_comb_meta,&
       & pixel_flag_tuple,ray,polar_slice
  use conrad_statuscodes
  use conrad_sanitychecks,only:productSanityCheck,&
       & conradSliceSanityCheck
  use datetime_conversion,only:epochSecsToDatetime!,datetimeToEpochSecs
  use parkind 

  implicit none
  private
  save
  
  public::conrad_slice_meta
  public::conradReflVals2dBZ
  public::conradVrVals2velocity
  public::conradFlags2int
  public::getWMOBlockNumber,getWMOStationNumber,getWMOFull
  public::getAlpha,getBeta
  public::getConradVrFromPixelValue
  public::conradPixelReshape
  public::replaceKeywords
  public::getStartEndIdx
  public::getReplacementKeys
  public::makeSameNumberOfRangeBins
  public::makeSameNumberOfRays

  public::combineInterpolate,combineMax,combineUseCenterline !for debugging

  !> Interface to get radial velocity [m/s] value(s) from pixel
  !! value(s)
  interface getVrFromPixelValue
     module procedure doGetVrFromPixelValueAB,doGetVrFromPixelValueV
  end interface

  interface getConradVrFromPixelValue
     module procedure getConradVrFromPixelValue
  end interface

  interface replaceKeywords
     module procedure replaceKeywordsPol,replaceKeywordsCart
  end interface

  !> Subversion revision number
  character(len=30),parameter,private:: revision = "$Rev: 11219 $"
  !> Module name
  character(LEN=20),private        ::modname='CONRAD_CONV'
  integer,public::ccverbosity = INFO !< verbose output (set outside)

  !> Local type for reuse of code between Cartesian and polar BUFR
  !! converts. Not meant for anything else. This acts as an interface
  !! between the Cartesian and polar types of the conrad internal
  !! formats. It was chosen to be like this, in order to make the
  !! variable names of the two to be as meaningful as possible, and to
  !! avoid confusion/wrong use. This type is an internal (private)
  !! part of conrad, not meant to be used externally. (MartinG)
  type conrad_slice_meta
     !> 0:Cartesian, 1:polar
     integer(kind=kindOfInt)     ::coordGridType    =imiss
     !> Datatype. Valid options are CONRAD_DATATYPE_DBZ or
     !! CONRAD_DATATYPE_VR as defined in conrad_constants.F90
     character(len=charLen)      ::datatype         =cmiss
     type(conrad_radarinfo)      ::radarinfo
     real(kind=kindOfReal)       ::alpha            =rmiss
     real(kind=kindOfReal)       ::beta             =rmiss
     real(kind=kindOfReal)       ::elevation_angle  =rmiss
     integer(kind=kindOfInt)     ::nx_or_bins       =imiss
     integer(kind=kindOfInt)     ::ny_or_rays       =imiss
     real(kind=kindOfReal)       ::dx_or_rangestep  =rmiss
     real(kind=kindOfReal)       ::dy_or_anglestep  =rmiss
     integer(kind=kindOfInt)     ::pix_obs_min      =imiss
     integer(kind=kindOfInt)     ::pix_obs_max      =imiss
     integer(kind=kindOfInt)     ::product_epoch    =imiss
     integer(kind=kindOfInt)     ::start_epoch      =imiss
     integer(kind=kindOfInt)     ::end_epoch        =imiss
     real(kind=kindOfReal)       ::beamwidth        =rmiss
     real(kind=kindOfReal)       ::mean_freq        =rmiss
     real(kind=kindOfReal)       ::zr_a             =rmiss
     real(kind=kindOfReal)       ::zr_b             =rmiss
     integer(kind=kindOfByteInt) ::is_doppler_mode  =imiss
     real(kind=kindOfReal)       ::radar_constant   =rmiss
     real(kind=kindOfReal)       ::radar_sensibility=rmiss
  end type conrad_slice_meta

contains


  !> 
  !! @brief Convert conrad pixel values (0..255) to dBZ values
  !!
  !! Conversion formula for pixel value to dBZ value:
  !! @verbatim
  !! U=alpha*x+beta [dBZ]  (where the pixel value is x)
  !! @endverbatim
  !!
  !! @return  real dBZ values
  !<  
  function conradReflVals2dBZ(pixelval,flag,conradalpha,conradbeta)
    integer,intent(in)::pixelval(:)        !< pixel value 0..255
    type(conrad_flags),intent(in)::flag(:) !< flagvalue
    !> Conrad alpha value for pixel to dBZ  conversion (u=alpha*x+beta [dBZ])
    real(kind=kindOfReal),intent(in)::conradalpha
    !> Conrad beta value for pixel to dBZ  conversion (u=alpha*x+beta [dBZ])
    real(kind=kindOfReal),intent(in)::conradbeta
    real(KIND=kindOfReal)::conradReflVals2dBZ(size(pixelval))

    if(size(pixelval) /= size(flag)) stop 9 ! Sanity check

    where (pixelval == 0)         ! Conrad "no echo measured" value
       conradReflVals2dBZ = -40.  ! @TODO Better value here...?
    elsewhere (pixelval == imiss) ! Conrad missing number indicator
       conradReflVals2dBZ = 200.  ! @TODO Better value here...?
    elsewhere
       conradReflVals2dBZ =&
            & conradalpha*real(pixelval,kind=kindOfReal) + conradbeta
    endwhere

    ! Check flag, and possibly reset value:
    ! @TODO Do something sane here
    where(flag%is_nodata        ==CTRUE)conradReflVals2dBZ= 300.
    !where(flag%is_blocked       ==CTRUE)conradReflVals2dBZ=-101.
    where(flag%is_seaclutter    ==CTRUE)conradReflVals2dBZ=-102.
    where(flag%is_groundclutter ==CTRUE)conradReflVals2dBZ=-103.
    where(flag%is_otherclutter  ==CTRUE)conradReflVals2dBZ=-104.
    return
  end function conradReflVals2dBZ

  !> 
  !! @brief Convert conrad pixel values (0..255) to velocity values
  !! [m/s]
  !!
  !! Conversion formula for pixel value to m/s value:
  !! @verbatim
  !! U=alpha*x+beta [m/s]  (where the pixel value is x)
  !! @endverbatim
  !! @return  real m/s values
  !<  
  function conradVrVals2velocity(pixelval,flag,conradalpha,conradbeta)
    integer,intent(in)::pixelval(:)        !< pixel value 0..255
    type(conrad_flags),intent(in)::flag(:) !< flagvalue
    !> Conrad alpha value for pixel to dBZ  conversion (u=alpha*x+beta [dBZ])
    real(kind=kindOfReal),intent(in)::conradalpha
    !> Conrad beta value for pixel to dBZ  conversion (u=alpha*x+beta [dBZ])
    real(kind=kindOfReal),intent(in)::conradbeta

    real(KIND=kindOfReal)::conradVrVals2velocity(size(pixelval))

    if(size(pixelval) /= size(flag)) stop 9 ! Sanity check

    where(pixelval == 0)            ! Conrad "no echo measured" value
       conradVrVals2velocity = 100.    ! @TODO Better value here...?
    elsewhere(pixelval == imiss)  ! Conrad missing number indicator
       conradVrVals2velocity = 120.    ! @TODO Better value here...?
    elsewhere
       conradVrVals2velocity =&
            & conradalpha*real(pixelval,kind=kindOfReal) + conradbeta
    endwhere

    ! Check flag, and possibly reset value:
    ! @TODO Do something sane here
    where(flag%is_nodata    ==CTRUE)conradVrVals2velocity= 300.
    !where(flag%is_blocked       ==CTRUE)conradVrVals2velocity=-101.
    where(flag%is_seaclutter    ==CTRUE)conradVrVals2velocity=-102.
    where(flag%is_groundclutter ==CTRUE)conradVrVals2velocity=-103.
    where(flag%is_otherclutter  ==CTRUE)conradVrVals2velocity=-104.
    return
  end function conradVrVals2velocity

  !> 
  !! Code for changing code range for pixel values and setting new
  !! alpha and beta values.
  !!
  !! @warning NOT TESTED 
  !!
  !! @return 
  !<
  subroutine conradPixelReshape(conrad,&
       & new_n_min, new_n_max)
    type(conrad_polar_meta),intent(inout)::conrad !<conrad product
    !> New n_min value
    integer(kind=kindOfInt),intent(in)  ::new_n_min 
    !> New n_max value
    integer(kind=kindOfInt),intent(in)  ::new_n_max

    real(kind=kindOfReal)  ::indeltan,insumn ! define as real
    real(kind=kindOfReal)  ::outdeltan,outsumn ! define as real

    integer(kind=kindOfInt)::islice !< array index
    character(len=24)      ::subname ="conradPixelReshape"

    ! @todo Implicit save here, init only once?
    !integer(kind=kindOfInt)::work(size(max(conrad%polar%slices(:)%&
    !     &buffer)))

    !if(size(buffer) /= size(flags)) stop 9 ! Sanity check

    do islice=1,conrad%polar%n_of_slices
       ! Intermediate variables for readability and implicit cast to real
       ! Original conrad values
       indeltan = conrad%polar%slices(islice)%pix_obs_max&
            & - conrad%polar%slices(islice)%pix_obs_min
       insumn  = conrad%polar%slices(islice)%pix_obs_max&
            & + conrad%polar%slices(islice)%pix_obs_min
       
       ! New conrad values
       outdeltan = new_n_max - new_n_min
       outsumn   = new_n_max + new_n_min
       
       ! See appendix of conrad-pres.pdf in doc/ folder for derivation
       where((conrad%polar%slices(islice)%buffer /= imiss) &
            & .and. (conrad%polar%slices(islice)%buffer /= 0)) 
          ! @TODO Convert to real before dividing, use nint() etc:
          ! Pixel values should be int, thus nint()
          conrad%polar%slices(islice)%buffer = &
               &nint(.5_kindOfReal*outsumn &
               & +(outdeltan/indeltan)&
               &   *(conrad%polar%slices(islice)%buffer&
               &        -.5_kindOfReal*insumn))
       !elsewhere(conrad%polar%slices(islice)%buffer == 0)
       !   work = 0
       !elsewhere
       !   work = imiss
       endwhere

       if(maxval(conrad%polar%slices(islice)%buffer) > CONRAD_OBS_N_MAX) then
          write(CERR,*) modname,subname, &
               & "Unexpected error. Aborting."
          stop 1
       endif
       if(minval(conrad%polar%slices(islice)%buffer) < CONRAD_DATA_N_MIN) then
          write(CERR,*) modname,subname, &
               & "Unexpected error. Aborting."
          stop 1
       endif

       !!! Truncation: Make sure we are withing valid range:
       !!where(conrad%polar%slices(islice)%buffer < CONRAD_DATA_N_MIN) 
       !!   conrad%polar%slices(islice)%buffer =  imiss
       !!elsewhere(conrad%polar%slices(islice)%buffer > CONRAD_OBS_N_MAX)
       !!   conrad%polar%slices(islice)%buffer = CONRAD_OBS_N_MAX
       !!endwhere
       !!
       !!! Clean pixel values that are out of range/nodata
       !!where(conrad%polar%slices(islice)%flags%is_nodata == CTRUE)
       !!   conrad%polar%slices(islice)%buffer = imiss
       !!endwhere
       
       ! Transfer back new values:
       ! buffer_size is the same
       ! buffer is already updated above
       ! The order matters!:
       conrad%polar%slices(islice)%alpha = &
            & getAlpha(nmin = new_n_min,&
            &          nmax = new_n_max,&
            &          vmin = getObsVal(&
            &             n = conrad%polar%slices(islice)%pix_obs_min,&
            &             alpha = conrad%polar%slices(islice)%alpha,&
            &             beta  = conrad%polar%slices(islice)%beta),&
            &          vmax = getObsVal(&
            &             n = conrad%polar%slices(islice)%pix_obs_max,&
            &             alpha = conrad%polar%slices(islice)%alpha,&
            &             beta  = conrad%polar%slices(islice)%beta))

       conrad%polar%slices(islice)%beta = &
            & getBeta(nmin = new_n_min,&
            &         nmax = new_n_max,&
            &         vmin = getObsVal(&
            &            n = conrad%polar%slices(islice)%pix_obs_min,&
            &            alpha = conrad%polar%slices(islice)%alpha,&
            &            beta  = conrad%polar%slices(islice)%beta),&
            &         vmax = getObsVal(&
            &            n = conrad%polar%slices(islice)%pix_obs_max,&
            &            alpha = conrad%polar%slices(islice)%alpha,&
            &            beta  = conrad%polar%slices(islice)%beta))

       conrad%polar%slices(islice)%pix_obs_min  = new_n_min
       conrad%polar%slices(islice)%pix_obs_max  = new_n_max
    enddo
  end subroutine conradPixelReshape

  !> 
  !! Function to represent conrad flags as integers, used for debugging.
  !! @param flag conrad flag type
  !! @verbatim
  !!           n o s g b n
  !!           o t e r l o 
  !!           d h a o o t 
  !!           a e   u c  
  !!           t r   n k  
  !!           a     d e  
  !!                   d  
  !!                      
  !!  0                  x
  !!  1        0 0 0 0 1  
  !!  2        0 0 0 1 0 
  !!  3        0 0 0 1 1 
  !!  4        0 0 1 0 0 
  !!  5        0 0 1 0 1 
  !!  6        0 0 1 1 0
  !!  7        0 0 1 1 1
  !!  8        0 1 0 0 0 
  !!  9        0 1 0 0 1 
  !! 10        0 1 0 1 0
  !!                      
  !!                      
  !!                      
  !! @endverbatim
  !<
  function conradFlags2int(flag)
    type(conrad_flags),intent(in)::flag(:) !< flagvalue
    integer(kind=kindOfInt)::conradFlags2int(size(flag))

    integer(kind=kindOfInt)::val(size(flag))
    !val(:)=-1
    val(:)=0
    where(flag%is_blocked       ==CTRUE) val=val+1 !val+2**0
    where(flag%is_groundclutter ==CTRUE) val=val+2**1
    where(flag%is_seaclutter    ==CTRUE) val=val+2**2
    where(flag%is_otherclutter  ==CTRUE) val=val+2**3
    where(flag%is_nodata        ==CTRUE) val=val+2**4
    where(flag%is_drizzle       ==CTRUE) val=val+2**5
    where(flag%is_rain          ==CTRUE) val=val+2**6
    where(flag%is_largedrops    ==CTRUE) val=val+2**7
    where(flag%is_rainhail      ==CTRUE) val=val+2**8
    where(flag%is_sleet         ==CTRUE) val=val+2**9
    where(flag%is_hail          ==CTRUE) val=val+2**10
    where(flag%is_drysnow       ==CTRUE) val=val+2**11
    where(flag%is_slush         ==CTRUE) val=val+2**12
    where(flag%is_crystals      ==CTRUE) val=val+2**13

     conradFlags2int=val
  end function conradFlags2int


  !> 
  !! Convert WMO ID to Station Number
  !! Eg. 12345 -> 345
  !! @param[in] fullWMOId Full WMO ID (5 digits)
  !! 
  !! @return WMO Station Number
  !< 
  function getWMOStationNumber(fullWMOId)
    real(KIND=JPRB)                    ::getWMOStationNumber
    integer(kind=kindOfInt),intent(in) ::fullWMOId
    !getWMOStationNumber=nint((real(fullWMOId)/1000.-nint(real(fullWMOId)/1000.))*1000)
    !getWMOStationNumber=int((real(fullWMOId)/1000.-int(real(fullWMOId)/1000.))*1000)

    getWMOStationNumber=fullWMOId-nint(getWMOBlockNumber(fullWMOId))*1000
  end function getWMOStationNumber

  !> 
  !! Convert a full WMO ID to WMO block number
  !! Eg. 12345 -> 12
  !! @param[in] fullWMOId Full WMO ID (5 digits)
  !! 
  !! @return WMO Block number
  !<
  function getWMOBlockNumber(fullWMOId)
    real(KIND=JPRB)                    ::getWMOBlockNumber
    integer(kind=kindOfInt),intent(in) ::fullWMOId

    getWMOBlockNumber=int(real(fullWMOId)/1000.)
    return
  end function getWMOBlockNumber

  !> 
  !! Merge WMO Block and Station number to full WMO ID
  !! @param[in] WMOBlock WMO Block number
  !! @param[in] WMOStation WMO Station number
  !! 
  !! @return floor(WMOBlock)*1000+floor(WMOStation)
  !< 
  integer(kind=kindOfInt) function getWMOFull(WMOBlock,WMOStation)
    real(KIND=JPRB),intent(in)::WMOBlock
    real(KIND=JPRB),intent(in)::WMOStation
    getWMOFull=floor(WMOBlock)*1000+floor(WMOStation)
    return
  end function getWMOFull

  !> 
  !! Return alpha value (gain) based on minimum/maximum pixel value
  !! that represents an observation, and min/max observational value.
  !! Based on the relation v=alpha*n+beta.
  !! (no constraint on symmetry)
  !! @param nmin 
  !! @param nmax 
  !! @param vmin 
  !! @param vmax 
  !! 
  !<
  function getAlpha(nmin,nmax,vmin,vmax)
    integer(kind=kindOfInt)::nmin
    integer(kind=kindOfInt)::nmax
    real(kind=kindOfReal)::vmin
    real(kind=kindOfReal)::vmax
    real(kind=kindOfReal)::getAlpha
    
    real(kind=kindOfReal)::deltav
    real(kind=kindOfReal)::deltan ! define as real

    deltav = vmax - vmin
    deltan = nmax - nmin
    getAlpha  = deltav/deltan
  end function getAlpha
  !> 
  !! Return beta value (offset) based on minimum/maximum pixel value
  !! that represents an observation, and min/max observational value.
  !! Based on the relation v=alpha*n+beta.
  !! (no constraint on symmetry)
  !! @param nmin 
  !! @param nmax 
  !! @param vmin 
  !! @param vmax 
  !! 
  !! @return 
  !<
  function getBeta(nmin,nmax,vmin,vmax)
    integer(kind=kindOfInt)::nmin
    integer(kind=kindOfInt)::nmax
    real(kind=kindOfReal)::vmin
    real(kind=kindOfReal)::vmax
    real(kind=kindOfReal)::getBeta
    
    real(kind=kindOfReal)  ::deltav,sumv
    real(kind=kindOfReal)  ::deltan,sumn ! define as real
    real(kind=kindOfReal)  ::alpha

    deltav = vmax - vmin
    sumv   = vmax + vmin
    deltan = nmax - nmin
    sumn   = nmax + nmin
    alpha  = deltav/deltan

    getBeta=.5_kindOfReal*(sumv-alpha*sumn)
  end function getBeta

  !> 
  !! Return observation value based on:
  !! @param n     pixel value
  !! @param alpha alpha (gain)
  !! @param beta  beta (offset)
  !! 
  !! @return observation value
  !<
  function getObsVal(n,alpha,beta)
    integer(kind=kindOfInt)::n
    real(kind=kindOfReal)  ::alpha
    real(kind=kindOfReal)  ::beta
    real(kind=kindOfReal)::getObsVal

    getObsVal = real(n,kind=kindOfReal) * alpha + beta
  end function getObsVal


  !> 
  !! Get radial wind (m/s) from pixel value and conrad slice meta data
  !! @param pixelvalue   pixel value
  !! @param conradSliceMeta conrad meta data (using alpha, beta)
  !! @see getVrFromPixelValue
  !<
  function getConradVrFromPixelValue(pixelvalue,conradSliceMeta)
    integer(kind=kindOfInt),intent(in)::pixelvalue !< pixel value
    !> conrad meta data
    type(conrad_slice_meta),intent(in)::conradSliceMeta
    real(kind=kindOfReal)  ::getConradVrFromPixelValue
    
    getConradVrFromPixelValue=&
         & getVrFromPixelValue(&
         &   pixelvalue=pixelvalue,&
         &   alpha=conradSliceMeta%alpha,&
         &   beta=conradSliceMeta%beta)
  end function getConradVrFromPixelValue

  !> 
  !! Get radial wind (m/s) from pixel value
  !! @param pixelvalue  pixel value
  !! @param alpha       alpha (gain)
  !! @param beta        beta  (offset)
  !! @see getVrFromPixelValue
  !<
  function doGetVrFromPixelValueAB(pixelvalue,alpha,beta)
    integer(kind=kindOfInt),intent(in)::pixelvalue
    real(kind=kindOfReal)  ,intent(in)::alpha
    real(kind=kindOfReal)  ,intent(in)::beta
    real(kind=kindOfReal)  ::doGetVrFromPixelValueAB
    character(len=24)      ::subname ="doGetVrFromPixelValueAB"
    
    if(alpha==rmiss .or. beta==rmiss .or. pixelvalue < 0) then
       write(CERR,*) modname,subname, &
            & "Missing alpha and/or beta value or pix<0. Aborting."
       stop 9
    endif
    
    doGetVrFromPixelValueAB = &
         & alpha*real(pixelvalue,kind=kindOfReal) + beta
  end function doGetVrFromPixelValueAB

  !> 
  !! Get radial wind speed  (m/s) from pixel value
  !! @param pixelvalue pixel value
  !! @param nmin       min pixel value
  !! @param nmax       max pixel value
  !! @param vmin       min radial wind (m/s)
  !! @param vmax       max radial wind (m/s)
  !! @see getVrFromPixelValue
  !<
  function doGetVrFromPixelValueV(pixelvalue,nmin,nmax,vmin,vmax)
    integer(kind=kindOfInt),intent(in)::pixelvalue
    integer(kind=kindOfInt),intent(in)::nmin
    integer(kind=kindOfInt),intent(in)::nmax
    real(kind=kindOfReal)  ,intent(in)::vmax
    real(kind=kindOfReal)  ,intent(in)::vmin
    real(kind=kindOfReal)  ::doGetVrFromPixelValueV
    
    real(kind=kindOfReal)  ::deltav,sumv
    real(kind=kindOfReal)  ::deltan,sumn ! define as real

    deltav = vmax - vmin
    sumv   = vmax + vmin
    deltan = nmax - nmin
    sumn   = nmax + nmin

    doGetVrFromPixelValueV = (deltav/deltan)&
         & *(real(pixelvalue,kind=kindOfReal)-0.5_kindOfReal*sumn)&
         & + 0.5_kindOfReal*sumv
  end function doGetVrFromPixelValueV

  !> 
  !! Function that returns a string of keywords that are replaced by
  !! replaceKeywords.
  !! (an array is not used due to problems in Fortran with arrays of
  !! strings of unequal lengths)
  !! 
  !! @return replacement keys
  !<
  function getReplacementKeys()
    character(len=*),parameter::s = &
         &"%WMOID,%AREANAME,%DATATYPE,%Y,%m,%d,%H,%M,%S"
    character(len=255)::getReplacementKeys
    getReplacementKeys=trim(s)
    return
  end function getReplacementKeys

  !> 
  !! Quick'n'dirty string replacement based on keywords
  !! Recognized keywords (case sensitive):
  !! @verbatim
  !! %WMOID
  !! %AREANAME
  !! %DATATYPE
  !! %Y
  !! %m
  !! %d
  !! %H
  !! %M
  !! %S
  !! @endverbatim
  !!
  !! @param string string with keywords to be replaced
  !! @param conrad conrad polar product
  !! @sa getReplacementKeys
  !<
  subroutine replaceKeywordsPol(string, conrad)
    character(len=255),intent(inout)  ::string
    type(conrad_polar_meta),intent(in)::conrad

    character(len=22)::subname="replaceKeywordsPol"
    character(len=255)::    temp,s
    integer::i1,i2
    integer::yyyy,mm,dd,h,m,sec
    integer::datetime(6)

    temp=string

    !Consistency check:
    !call getStartEndIdx(temp, "NONE",i1,i2)
    !if(i1 /= 0) temp=temp(:i1-1) // "NONE" // temp(i2+1:)
    !write(*,*) myname,subname,"'",trim(temp),"'"

    call getStartEndIdx(temp, "%WMOID",i1,i2)
    if(i1 /= 0) then
       write(s,'(I5.5)') conrad%radarinfo%wmoid
       temp=temp(:i1-1) // trim(s) // temp(i2+1:)
    endif


    call getStartEndIdx(temp, "%AREANAME",i1,i2)
    if(i1 /= 0) then
       s=conrad%radarinfo%areaname(1:5)
       temp=temp(:i1-1) // trim(s) // temp(i2+1:)
    endif

    ! Get datatype (wind or refl) from first slice:
    call getStartEndIdx(temp, "%DATATYPE",i1,i2)
    if(i1 /= 0) then
       s="NA"
       if(allocated(conrad%polar%slices))then
          s=conrad%polar%slices(1)%datatype
          if(s == cmiss) s = "NA"
       endif
       temp=temp(:i1-1) // trim(s) // temp(i2+1:)
    endif

    ! Get time info
    datetime=epochSecsToDatetime(conrad%product_epoch)

    yyyy=datetime(1)
    write(s,'(I4.4)') yyyy
    call getStartEndIdx(temp, "%Y",i1,i2)
    if(i1 /= 0) temp=temp(:i1-1) // trim(s) // temp(i2+1:)

    mm=datetime(2)
    write(s,'(I2.2)') mm
    call getStartEndIdx(temp, "%m",i1,i2)
    if(i1 /= 0) temp=temp(:i1-1) // trim(s) // temp(i2+1:)

    dd=datetime(3)
    write(s,'(I2.2)') dd
    call getStartEndIdx(temp, "%d",i1,i2)
    if(i1 /= 0) temp=temp(:i1-1) // trim(s) // temp(i2+1:)

    h=datetime(4)
    write(s,'(I2.2)') h
    call getStartEndIdx(temp, "%H",i1,i2)
    if(i1 /= 0) temp=temp(:i1-1) // trim(s) // temp(i2+1:)

    m=datetime(5)
    write(s,'(I2.2)') m
    call getStartEndIdx(temp, "%M",i1,i2)
    if(i1 /= 0) temp=temp(:i1-1) // trim(s) // temp(i2+1:)

    sec=datetime(6)
    write(s,'(I2.2)') sec
    call getStartEndIdx(temp, "%S",i1,i2)
    if(i1 /= 0) temp=temp(:i1-1) // trim(s) // temp(i2+1:)


    !! All elevs in one go now
    !!write(s,'(I2.2)') elevation
    !!call getStartEndIdx(temp, "%EE",i1,i2)
    !!if(i1 /= 0) temp=temp(:i1-1) // trim(s) // temp(i2+1:)

    if(ccverbosity>=DEBUG) write(COUT,*) modname,subname,&
         &"'",trim(temp),"'"
    string=temp
  end subroutine replaceKeywordsPol

  !> 
  !! @sa replaceKeywordsPol
  !<
  subroutine replaceKeywordsCart(string, conrad)
    character(len=255),intent(inout)  ::string
    type(conrad_cartesian_meta),intent(in)::conrad

    character(len=22)::subname="replaceKeywordsCart"
    character(len=255)::    temp,s
    integer::i1,i2
    integer::yyyy,mm,dd,h,m,sec
    integer::datetime(6)

    temp=string

    !Consistency check:
    !call getStartEndIdx(temp, "NONE",i1,i2)
    !if(i1 /= 0) temp=temp(:i1-1) // "NONE" // temp(i2+1:)
    !write(*,*) myname,subname,"'",trim(temp),"'"

    call getStartEndIdx(temp, "%WMOID",i1,i2)
    if(i1 /= 0) then
       write(s,'(I5.5)') conrad%radarinfo%wmoid
       temp=temp(:i1-1) // trim(s) // temp(i2+1:)
    endif


    call getStartEndIdx(temp, "%AREANAME",i1,i2)
    if(i1 /= 0) then
       s=conrad%radarinfo%areaname(1:5)
       temp=temp(:i1-1) // trim(s) // temp(i2+1:)
    endif

    ! Get datatype (wind or refl) from first slice:
    call getStartEndIdx(temp, "%DATATYPE",i1,i2)
    if(i1 /= 0) then
       s="NA"
       if(allocated(conrad%cartesian%slices))then
          s=conrad%cartesian%slices(1)%datatype
          if(s == cmiss) s = "NA"
       endif
       temp=temp(:i1-1) // trim(s) // temp(i2+1:)
    endif

    ! Get time info
    datetime=epochSecsToDatetime(conrad%product_epoch)

    yyyy=datetime(1)
    write(s,'(I4.4)') yyyy
    call getStartEndIdx(temp, "%Y",i1,i2)
    if(i1 /= 0) temp=temp(:i1-1) // trim(s) // temp(i2+1:)

    mm=datetime(2)
    write(s,'(I2.2)') mm
    call getStartEndIdx(temp, "%m",i1,i2)
    if(i1 /= 0) temp=temp(:i1-1) // trim(s) // temp(i2+1:)

    dd=datetime(3)
    write(s,'(I2.2)') dd
    call getStartEndIdx(temp, "%d",i1,i2)
    if(i1 /= 0) temp=temp(:i1-1) // trim(s) // temp(i2+1:)

    h=datetime(4)
    write(s,'(I2.2)') h
    call getStartEndIdx(temp, "%H",i1,i2)
    if(i1 /= 0) temp=temp(:i1-1) // trim(s) // temp(i2+1:)

    m=datetime(5)
    write(s,'(I2.2)') m
    call getStartEndIdx(temp, "%M",i1,i2)
    if(i1 /= 0) temp=temp(:i1-1) // trim(s) // temp(i2+1:)

    sec=datetime(6)
    write(s,'(I2.2)') sec
    call getStartEndIdx(temp, "%S",i1,i2)
    if(i1 /= 0) temp=temp(:i1-1) // trim(s) // temp(i2+1:)


    !! All elevs in one go now
    !!write(s,'(I2.2)') elevation
    !!call getStartEndIdx(temp, "%EE",i1,i2)
    !!if(i1 /= 0) temp=temp(:i1-1) // trim(s) // temp(i2+1:)

    if(ccverbosity>=DEBUG) write(COUT,*) modname,subname,&
         &"'",trim(temp),"'"
    string=temp
  end subroutine replaceKeywordsCart


  !> 
  !! A small hack to get start and end index of substring of string
  !! @param s string
  !! @param sub substring
  !! @param i1 start index of substring 'sub' in string 's'
  !! @param i2 end index index of substring 'sub' in string 's'
  !! 
  !< 
 subroutine getStartEndIdx(s,sub,i1,i2)
    character(len=*),intent(inout) ::s
    character(len=*),intent(in) ::sub
    integer,intent(inout)::i1,i2
    
    i1 = index(s,sub)
    if(i1 == 0) then
       i2=0
       return
    endif

    i2 = i1+len(sub)-1
  end subroutine getStartEndIdx

  !> 
  !! Routine for reshaping the conrad product, so that all rays of
  !! all elevations are of equal length, ie have the same number of
  !! bins.
  !!
  !! This routine does not interpolate if the bin sizes (aka range
  !! step) are not the same for all elevations.
  !!
  !! This routine makes sure that the number of rays are the same for
  !! all elevations (but does not interpolate if they are not).
  !!
  !! Method: Finds the highest number of bins in the data set.
  !! Extends all buffers (pixel values and flagset) if necessary, and
  !! fills data with missing values and "nodata" flag for pixels
  !! outside the original data set. Updates n_of_bins, buffer_size,
  !! and flags_size.
  !!
  !! @note This method is not optimized
  !! 
  !! @param conrad conrad product
  !! @param status status code
  !<
  subroutine makeSameNumberOfRangeBins(conrad,status)
    type(conrad_polar_meta),intent(inout)::conrad
    integer,intent(out)::status

    character(len=32)::subname="makeSameNumberOfRangeBins"
    integer::islice             !< slice number
    integer::imaxrangebins      !< number of rangebins
    integer::imaxangles         !< number of rays/angles
    integer::i,j,k              !< array indices
    integer(kind=kindOfInt),allocatable::work(:,:) !< intermediate work buffer 
    type(conrad_flags),allocatable::flagwork(:,:)
    type(conrad_flags)            ::flag
    save

    status = STATUSOK

    ! work(row,col) = work(i,j) = work(rangebin,angle)

    ! Sanity check
    if(.not.allocated(conrad%polar%slices)) then
       if(ccverbosity>=CRITICAL)write(COUT,*) modname,subname,&
            & "ERROR: Product not allocated!"
       status = ERRNOTALLOCATED
       return
    endif

    ! Find max values
    imaxangles = maxval(conrad%polar%slices(:)%n_of_rays)
    if(ccverbosity>=INFO2)write(COUT,*) modname,subname,&
         & "imaxangles: ", imaxangles

    ! make sure n_of_rays is the same for all elevations:
    if(minval(conrad%polar%slices(:)%n_of_rays) /= &
         & maxval(conrad%polar%slices(:)%n_of_rays))then
       if(ccverbosity>=CRITICAL)write(COUT,*) modname,subname,&
            & "ERROR: n_of_rays not equal for all slices.&
            & Not supported."
       status = ERRLAYOUTINCONSISTENCY
       return
    endif

    ! find what elevation has the highest number of rangebins:
    imaxrangebins = maxval(conrad%polar%slices(:)%n_of_bins)
    if(ccverbosity>=INFO2)write(COUT,*) modname,subname,&
         & "imaxrangebins: ", imaxrangebins 
    
    ! Check if reshaping is really necessary:
    if(minval(conrad%polar%slices(:)%n_of_bins) == &
         & maxval(conrad%polar%slices(:)%n_of_bins))then
       if(ccverbosity>=INFO2)write(COUT,*) modname,subname,&
            & "Number of bins is the same for all elevations.&
            & No reshaping needed."
       !status = STATUSOK
       status = WARNNOCHANGESMADE
       return
    endif

    ! allocate work arrays, initialized per slice
    allocate(work(imaxrangebins,imaxangles))
    allocate(flagwork(imaxrangebins,imaxangles))

    flag%is_nodata = CTRUE ! initially all unset, now is_nodata
    
    ! set all elevations to that number, and set data values outside
    ! the true range to nodata and pixel value 0.
    do islice=1,conrad%polar%n_of_slices

       ! (re-)initialize work arrays to missing values
       work(:,:)     = imiss
       flagwork(:,:) = flag

       do j=1,imaxangles        ! n_of_rays
          do i=1,conrad%polar%slices(islice)%n_of_bins
             ! store:
             if(ccverbosity>=DEBUG)write(COUT,*) modname,subname,&
                  &"islice,i,j=",islice,i,j
             work(i,j) = conrad%polar%slices(islice)%buffer(&
                  & (j-1)*conrad%polar%slices(islice)%n_of_bins + i)
             flagwork(i,j) = conrad%polar%slices(islice)%flags(&
                  & (j-1)*conrad%polar%slices(islice)%n_of_bins + i)
          enddo
       enddo

       ! make sure conrad buffer is big enough:
       if(size(conrad%polar%slices(islice)%buffer) &
            & < imaxrangebins*imaxangles) then
          deallocate(conrad%polar%slices(islice)%buffer)
          allocate(conrad%polar%slices(islice)%buffer(&
               & imaxrangebins*imaxangles))
       endif

       ! make sure conrad flags is big enough:
       if(size(conrad%polar%slices(islice)%flags) &
            & < imaxrangebins*imaxangles) then
          deallocate(conrad%polar%slices(islice)%flags)
          allocate(conrad%polar%slices(islice)%flags(&
               & imaxrangebins*imaxangles))
       endif

       ! update n_of_bins and sizes
       conrad%polar%slices(islice)%n_of_bins = imaxrangebins
       conrad%polar%slices(islice)%buffer_size = &
            & imaxrangebins * imaxangles
       conrad%polar%slices(islice)%flags_size = &
            & imaxrangebins * imaxangles

       ! put back:
       k = 0
       do j=1,imaxangles        ! n_of_rays
          do i=1,imaxrangebins  ! n_of_bins
             k = k + 1
             conrad%polar%slices(islice)%buffer(k) = work(i,j)
             conrad%polar%slices(islice)%flags(k)  = flagwork(i,j)
          enddo
       enddo
    enddo ! islice

    if(ccverbosity>=INFO2)write(COUT,*) modname,subname,&
         &"Reshaping done."

    if(allocated(work))deallocate(work)
    if(allocated(flagwork))deallocate(flagwork)

  end subroutine makeSameNumberOfRangeBins
  
  !> 
  !! Routine for reshaping the conrad product, so that the number of
  !! rays in all elevations are the same
  !!
  !! Method: Find the lowest number of rays in the data set.
  !! Combine/interpolate data if necessary, so that all elevations
  !! have the same number of rays.
  !! Updates n_of_rays, buffer_size, and flags_size.
  !!
  !! Rather than simply collapsing two adjecent rays into one, this
  !! method takes care of the direction of the rays more carefully.
  !! 
  !! @note This method assumes that the center of the first ray
  !! points north.
  !! @note This method combines rays so that in the resulting data set
  !! the center of the first ray also points north.
  !! @note This method is not optimized.
  !! 
  !<
  subroutine makeSameNumberOfRays(conrad,combinefunc,status,&
       &reallocate)
    type(conrad_polar_meta),intent(inout)::conrad !< conrad product
    !> function used for combining rays
    interface
       function combinefunc(l,c,r)
         use conrad_types,only:pixel_flag_tuple,ray
         type(ray)::l
         type(ray)::c
         type(ray)::r
         type(ray)::combinefunc
       end function combinefunc
    end interface
    integer,intent(out)::status !< status code
    !> Optional: re-allocate arrays to be new size. Default: .false.
    logical,intent(in),optional::reallocate

    character(len=32)::subname="makeSameNumberOfRangeBins"
    integer::islice             !< slice number
    integer::iangle             !< angle number
    integer::inewangle          !< new angle number
    integer::innleft            !< angle nearest-neighbor left
    integer::innright           !< angle nearest-neighbor right
    integer::ibin               !< bin index
    integer::imaxrangebins      !< number of rangebins
    integer::iminangles         !< number of rays/angles
    integer::imaxangles         !< number of rays/angles
    integer::i                  !< array index
    integer::k                  !< array index
    !integer::kk                 !< array index

    logical::realloc

    type(polar_slice)::work
    type(polar_slice)::worknew

    type(conrad_flags)            ::flag
    integer(kind=kindOfInt)       ::pix
    type(pixel_flag_tuple)        ::tuple
    save

    status = STATUSOK
    realloc = .false.
    if(present(reallocate))realloc=reallocate

    ! Sanity check
    if(.not.allocated(conrad%polar%slices)) then
       if(ccverbosity>=CRITICAL)write(COUT,*) modname,subname,&
            & "ERROR: Product not allocated!"
       status = ERRNOTALLOCATED
       return
    endif

    ! Find min/max values
    iminangles = minval(conrad%polar%slices(:)%n_of_rays)
    imaxangles = maxval(conrad%polar%slices(:)%n_of_rays)

    if(ccverbosity>=INFO2)write(COUT,*) modname,subname,&
         & "iminangles,imaxangles: ", iminangles,imaxangles

    ! Check if reshaping is really necessary:
    if(minval(conrad%polar%slices(:)%n_of_rays) == &
         & maxval(conrad%polar%slices(:)%n_of_rays))then
       if(ccverbosity>=INFO2)write(COUT,*) modname,subname,&
            & "Number of rays is the same for all elevations.&
            & No reshaping needed."
       !status = STATUSOK
       status = WARNNOCHANGESMADE
       return
    endif

    ! find what elevation has the highest number of rangebins:
    imaxrangebins = maxval(conrad%polar%slices(:)%n_of_bins)
    if(ccverbosity>=INFO2)write(COUT,*) modname,subname,&
         & "imaxrangebins: ", imaxrangebins 
    
    ! allocate work arrays, initialized per slice
    ! maximum size
    allocate(work%rays(imaxangles))
    do i=1,imaxangles
       allocate(work%rays(i)%t(imaxrangebins))
    enddo

    ! minimum size
    allocate(worknew%rays(iminangles))
    do i=1,iminangles
       allocate(worknew%rays(i)%t(imaxrangebins))
    enddo

    flag%is_nodata = CTRUE ! initially all unset, now is_nodata
    pix = imiss
    tuple%pix = pix
    tuple%flag  = flag
    
    ! iterate slices
    do islice=1,conrad%polar%n_of_slices

       ! skip interpolation if n_of_rays already is what we want
       if(conrad%polar%slices(islice)%n_of_rays == iminangles) then
          if(ccverbosity>=DEBUG)write(COUT,*) modname,subname,&
               &" cycling for ",islice,&
               &conrad%polar%slices(islice)%n_of_rays
          cycle
       endif

       ! From here on, we have n_of_rays > iminangles

       ! make sure n_of_rays is divisible by 2:
       if (conrad%polar%slices(islice)%n_of_rays/2 /= iminangles&
            &.or. &
            &mod(conrad%polar%slices(islice)%n_of_rays,iminangles)&
            &    /= 0)then
          if(ccverbosity>=CRITICAL)write(CERR,*) modname,subname,&
               & "Number of rays is not divisble by 2, or does not&
               & have iminangles as a factor. Cannot proceed."
          status = ERRLAYOUTINCONSISTENCY
          return
       endif
       
       ! We now assume n_of_rays = 2*iminangles:

       ! (re-)initialize work arrays to missing values
       work%n_of_rays = conrad%polar%slices(islice)%n_of_rays
       worknew%n_of_rays = conrad%polar%slices(islice)%n_of_rays/2

       !store slice in work array
       do iangle=1,conrad%polar%slices(islice)%n_of_rays
          do ibin=1,conrad%polar%slices(islice)%n_of_bins
             if(ccverbosity>=DEBUG)write(COUT,*) modname,subname,&
                  &"islice,iangle,ibin=",islice,iangle,ibin

             work%rays(iangle)%t(ibin)%pix = conrad%polar%slices(islice)%buffer(&
                  & (iangle-1)*conrad%polar%slices(islice)%n_of_bins + ibin)

             work%rays(iangle)%t(ibin)%flag = conrad%polar%slices(islice)%flags(&
                  & (iangle-1)*conrad%polar%slices(islice)%n_of_bins + ibin)
          enddo
       enddo

       ! combine:
       inewangle = 0
       do iangle=1,conrad%polar%slices(islice)%n_of_rays, 2 ! every second
          inewangle = inewangle + 1
          ! set nearest neighbor indices
          innleft=iangle-1
          innright=iangle+1
          if(iangle==1) innleft = &
               & conrad%polar%slices(islice)%n_of_rays
          if(iangle==conrad%polar%slices(islice)%n_of_rays)&
               & innright = 1
          
          worknew%rays(inewangle) = combinefunc(&
                  & work%rays(innleft),&
                  & work%rays(iangle),&
                  & work%rays(innright))
       enddo!iangle

       ! update n_of_rays and sizes
       conrad%polar%slices(islice)%n_of_rays = iminangles
       conrad%polar%slices(islice)%buffer_size = &
            & conrad%polar%slices(islice)%n_of_bins &
            &* conrad%polar%slices(islice)%n_of_rays
       conrad%polar%slices(islice)%flags_size = &
            conrad%polar%slices(islice)%buffer_size

       ! Reallocate if requested
       if(realloc)then
          deallocate(conrad%polar%slices(islice)%buffer)
          deallocate(conrad%polar%slices(islice)%flags)
          allocate(conrad%polar%slices(islice)%buffer(&
               &conrad%polar%slices(islice)%buffer_size))
          allocate(conrad%polar%slices(islice)%flags(&
               &conrad%polar%slices(islice)%buffer_size))
       endif

       ! put back:
       k = 0
       do iangle=1,iminangles                             ! n_of_rays
          do ibin=1,conrad%polar%slices(islice)%n_of_bins ! n_of_bins
             k = k + 1
             conrad%polar%slices(islice)%buffer(k) = worknew%rays(iangle)%t(ibin)%pix
             conrad%polar%slices(islice)%flags(k) = worknew%rays(iangle)%t(ibin)%flag
          enddo
       enddo
    enddo ! islice

    if(ccverbosity>=INFO2)write(COUT,*) modname,subname,&
         &"Reshaping done."

    do i=1,imaxangles
       if(allocated(work%rays(i)%t))deallocate(work%rays(i)%t)
    enddo
    if(allocated(work%rays))   deallocate(work%rays)

    do i=1,iminangles
       if(allocated(worknew%rays(i)%t))deallocate(worknew%rays(i)%t)
    enddo
    if(allocated(worknew%rays))   deallocate(worknew%rays)

  end subroutine makeSameNumberOfRays

  !> 
  !! Simple function to combine three adjacent rays into one.
  !! This function takes care of both pixel values and flags.
  !! Here, each range bin is iterated, and the ray with the maximum
  !! pixel values is chosen in the resulting ray (with the
  !! corresponding flag)
  !! @param l left ray
  !! @param c center ray
  !! @param r right ray
  !! 
  !! @return 
  !<
  function combineMax(l,c,r)
    use conrad_types,only:pixel_flag_tuple,ray
    type(ray)::l!< left ray
    type(ray)::c!< center ray
    type(ray)::r!< right ray
    type(ray)::combineMax
    type(ray)::rays(3)
    character(len=22)::subname="combineMax"

    integer::loc(size(c%t))   !< location of values
    integer::i

    if(size(l%t) /= size(c%t) .or. size(r%t) /= size(c%t))then
       if(ccverbosity>=CRITICAL)write(COUT,*) modname,subname,&
            &"Inconsistent array shapes:", &
            &size(l%t),size(c%t),size(r%t),&
            &" Aborting."
       stop 1
    endif

    allocate(combineMax%t(size(c%t)))
    rays(1) = l
    rays(2) = c
    rays(3) = r
    !loc  = maxloc(rays(:)%t%pix,2)
    !combineMax%pix = rays(:,loc)%pix
    !combineMax%flag = rays(:,loc)%flag

    loc = maxloc(reshape((/l%t%pix,c%t%pix,r%t%pix/),(/size(c%t),3/)),2)
    do i=1,size(c%t)
       combineMax%t(i)%pix = rays(loc(i))%t(i)%pix
       combineMax%t(i)%flag = rays(loc(i))%t(i)%flag
    enddo

    !loc = maxloc(reshape((/l%t%pix,c%t%pix,r%t%pix/),(/size(l%t),3/)),2)

    !if(size(b) /= size(a) .or. size(c) /= size(a))then
    !   if(ccverbosity>=CRITICAL)write(COUT,*) modname,subname,&
    !        &"Inconsistent array shapes:", size(a),size(b),size(c),&
    !        &" Aborting."
    !   stop 1
    !endif


    ! Choose the max value of the three rays, for each rangebin along
    ! the ray:
    !combineMax = maxval(reshape((/a,b,c/),(/size(a),3/)),2)
  end function combineMax

  !> 
  !! Function to interpolate the three rays, giving double weight to
  !! the middle ray.
  !! @param a 
  !! @param b 
  !! @param c 
  !! 
  !! @return 
  !<
  function combineInterpolate(a,b,c)
    integer(kind=kindOfInt)::a(:) !< left ray
    integer(kind=kindOfInt)::b(:) !< center ray
    integer(kind=kindOfInt)::c(:) !< right ray
    integer(kind=kindOfInt)::combineInterpolate(size(a))
    character(len=22)::subname="combineInterpolate"

    if(size(b) /= size(a) .or. size(c) /= size(a))then
       if(ccverbosity>=CRITICAL)write(COUT,*) modname,subname,&
            &"Inconsistent array shapes:", size(a),size(b),size(c),&
            &" Aborting."
       stop 1
    endif

    combineInterpolate = nint(&
         & .25 * real(a+2*b+c,kind=kindOfReal))

  end function combineInterpolate


  !> 
  !! Simple function to combine three adjacent rays into one.
  !! This function takes care of both pixel values and flags.
  !! Here, the center line is chosen, the adjacent lines are disregarded
  !! @param l left ray
  !! @param c center ray
  !! @param r right ray
  !! 
  !! @return 
  !<
  function combineUseCenterline(l,c,r)
    use conrad_types,only:pixel_flag_tuple,ray
    type(ray)::l!< left ray
    type(ray)::c!< center ray
    type(ray)::r!< right ray
    type(ray)::combineUseCenterline
    character(len=22)::subname="combineUseCenterline"

    if(size(l%t) /= size(c%t) .or. size(r%t) /= size(c%t))then
       if(ccverbosity>=CRITICAL)write(COUT,*) modname,subname,&
            &"Inconsistent array shapes:", &
            &size(l%t),size(c%t),size(r%t),&
            &" Aborting."
       stop 1
    endif

    allocate(combineUseCenterline%t(size(c%t)))
    combineUseCenterline%t(:)%pix = c%t(:)%pix
    combineUseCenterline%t(:)%flag = c%t(:)%flag
  end function 

  !> 
  !! Return true if any of the conrad flags indicates clutter
  !! @param flags flag value
  !! 
  !<
  function isClutter(flags)
    type(conrad_flags),intent(in)::flags(:)
    logical::isClutter(size(flags))
    integer::i
    isClutter(:) =  .false.
    do i=1,size(flags)
       if(any((/&
         &flags(i)%is_seaclutter,&
         &flags(i)%is_groundclutter,&
         &flags(i)%is_otherclutter /) &
         &.eq. (/CTRUE,CTRUE,CTRUE/)))then
          isClutter(i) = .true.
       endif
    enddo
  end function isClutter

end module conrad_conv
