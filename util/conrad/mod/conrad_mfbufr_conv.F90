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
!! @file conrad_mfbufr_conv.F90
!! @author Martin S. Gronsleth <martinsg@met.no>
!! @date Thu Mar  3 20:05:25 2011
!! 
!! @brief Provides functions to convert Meteo-France BUFR values (as
!! provided by iomfbufr.F90) to conrad types and vica versa. 
!<

!> 
!! @brief Provides functions to convert Meteo-France BUFR values (as
!! provided by iomfbufr.F90) to conrad types and vica versa. 
!!
!! @note This code is not meant to be used other than by the conrad
!! library and is subject to radical changes/rewrites/cleanups and
!! other structural changes. 
!! 
!! @verbatim
!! Changelog:
!! 2010-10-13 Fix of array indexing (thanks, Eoin Whelan) (MartinG)
!! 2011-02-21 Bugfix in getWMOBlockNumber and
!!            getWMOStationNumber (thanks, Eoin Whelan) (MartinG)
!! 2011-03-03 Copied from prorad_mfbufr_conv.f90 to
!!            conrad_mfbufr_conv.F90 in new conrad (MartinG)
!! 2011-04-07 Various fixes wrt to bufr layout in read/write (MartinG)
!! 2011-05-21 Fixed coding of the coordinate grid type "Cartesienne
!!            ou polaire" field vs "Type d'image" field, based on
!!            report from Carlos Geijo Guerrero, thanks! (MartinG)
!! 2011-05-31 Added coding of Meteo-France flag 0, based on threshold
!!            (MFFlagdBZThres). Also activated code for setting
!!            missing value for pixels out of range (mapping conrad
!!            flag is_nodata, to Meteo-France pixel value RABSI).
!!            Restructuring. (MartinG)
!! 2011-06-xx Deactivated threshold mapping (MartinG)
!! 2011-06-22 Added support for writing combined dbz and vr polar
!!            data. Reading, and Cartesian not yet supported.
!!            (MartinG)
!! 2011-06-30 Bugfix: Conversion of radial winds (conradVr2MFVrVals)
!!            should now treat pixel values of zero correctly, and
!!            convert from PANT (Positive Away, Negative Towards) to
!!            NAPT (Negative Away Positive Towards) (MartinG)
!! 2011-07-03 Update according to mandatory legacy wind setting, more
!!            proper error status checking (MartinG)
!! 2011-09-21 Converted all elemental functions to vector functions
!!            (MartinG)
!! 2011-10-20 Adjusted cutoff/truncation in conradVr2MFVrVals when
!!            legacy wind encoding is NOT used (MartinG)
!! 2011-10-20 Removed NINT() in the coding of v_min, v_max (radial
!!            wind) in the non-legacy case. Thanks to Martin R.
!!            (MartinG)
!! 2011-10-25 Changed non-legacy wind encoding based on discussion
!!            with Carlos Geijo Guerrero and Martin Ridal, added
!!            sanity check, added getVr* functions. Specifically, non-
!!            legacy wind encoding now allows alpha=rmiss, to let
!!            conrad calculate alpha (MartinG)
!! 2011-10-31 Removed deprecated functions, added
!!            getVrMFBetaFromConradBeta (unused), slight changes to
!!            non-legacy wind encoding which shouldn't affect the
!!            coding (MartinG)
!! 2011-11-04 Fix of array indexing in bufr read code and debugmode
!!            (MartinG)
!! 2011-11-09 Adjusted sanitycheck for non-legacy wind encoding,
!!            thanks to Mats Dahlbom (MartinG)
!! 2011-11-16 For non-legacy radial wind encoding, do as Meteo-France,
!!            and code the maximum pixel value instead of "number of
!!            levels" since the value 255 indicates missing value.
!! 2011-11-25 Cleanup and change in radial wind encoding (MartinG)
!! 2011-11-26 Bugfix of coding of rows/columns in MFBUFR (MartinG)
!! 2012-02-06 Broke off conversion routines not specific to BUFR and
!!            put them in conrad_conv.F90 (MartinG)
!! 2012-02-14 Use CONRAD_DATATYPE_DBZ and CONRAD_DATATYPE_VR instead
!!            of 'dbz' and 'vr' (MartinG)
!! 2012-03-15 Added getCountryCodeFromCenterId. Prepare for reading
!!            both radial wind and reflectivity data from Cartesian
!!            MFBUFR files (optional, not activated yet). (MartinG)
!! @endverbatim
!!
!!  @todo Figure out the coding of alpha and beta values, since they
!!   are not written directly, but rather as 80 values of 
!!   "REFLECTIVITE MINIMALE POUR LA VALEUR DU PIXEL POUR LES IMMAGES
!!   [DBZ]"
!!   Implicitly assumed to be linear? No, it is not:
!!   -100,-40,-9,-8,...,67,68.
!!
!! @todo Verify that time is given right:
!! @verbatim
!!     values(valstride+ioffset2+11)= datetimeArray(5) ! MINUTE (zminu)
!!     values(valstride+ioffset2+12)= datetimeArray(6) ! SECOND (zseco)
!! @endverbatim
!!
!! @todo Code these values
!! @verbatim
!!     103  004025 **  TIME PERIOD OR DISPLACEMENT [MINUTE]
!!     104  004026 **  TIME PERIOD OR DISPLACEMENT [SECOND]
!!      values(valstride+ioffset1+ 7)= ! TIME PERIOD OR DISPLACEMENT
!!      values(valstride+ioffset1+ 8)= ! TIME PERIOD OR DISPLACEMENT
!! @endverbatim
!!
!! @todo Make mfbufrVr2conradVr 
!!
!! @note Note about data layout in the coding:
!!   See conrad_types.F90 for definitions of conrad internal types
!!   For the MF BUFR format, we use the following conventions:
!!   - We have nx number of columns, and ny number of rows.
!!   - We have ny elements in each column, and nx elements in each row.
!!   - The nx pixels represent the horizontal
!!   - The ny pixels represent the vertical 
!!   - nx corresponds to number of bins
!!   - ny correponds to number of rays
!!   - We have nx_or_bins elements in one subset
!!   - We have ny_or_rays subsets
!!
!<

module conrad_mfbufr_conv
  use conrad_constants,only:imiss,rmiss,cmiss,CTRUE,CFALSE,CUNSET,&
       &NULL,CRITICAL,ERROR,WARN,INFO,INFO2,INFO3,&
       &DEBUG,DEBUG2,LOOP1,LOOP2,&
       &CONRAD_OBS_N_MIN,CONRAD_OBS_N_MAX,&
       &CONRAD_DATATYPE_VR,CONRAD_DATATYPE_DBZ
  use conrad_vars,only:COUT,CERR,CWRN
  use conrad_kinds,only:kindOfInt,kindOfReal,kindOfByteInt,charLen
  use conrad_types,only:conrad_radarinfo,conrad_flags,&
       &conrad_cartesian_meta,conrad_polar_meta,&
       &conrad_polar_comb_meta,conrad_cartesian_comb_meta
  use conrad_statuscodes
  use conrad_sanitychecks,only:productSanityCheck,&
       &conradSliceSanityCheck
  use parkind 

  use datetime_conversion,only:datetimeToEpochSecs,epochSecsToDatetime
  use conradfileio,only:array2matrixfile
  use iomfbufr,only:MF_OBS_N_MIN,MF_OBS_N_MAX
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
  logical,public   ::cmcdebugmode = .false. !< debug mode on or off
  !> Use legacy radial wind encoding or not
  logical,public   ::cmc_legacy_wind_encoding = .false.

  public::conrad2MFBUFRvalues
  public::mfbufr2conrad

  ! Public for test programs:
  public::MF2CONRADFlagVal
  public::conrad2MFFlagVal
  public::getCenterIdFromCountryCode
  public::getCountryCodeFromCenterId

  interface mfbufr2conrad
     module procedure mfbufr2conradCart,mfbufr2conradPolar
  end interface

  interface conrad2MFBUFRvalues
     module procedure conradCart2MFBUFRvalues,&
          &conradPolar2MFBUFRvalues,conradPolarComb2MFBUFRvalues
  end interface
  
  ! Shared code for Cartesian and polar subroutines. Interface for
  ! for strict type checking.
  interface fillSubsets
     module procedure doFillSubsets
  end interface

  interface conradVr2MFVrVals
     module procedure conradVr2MFVrValsX!,conradVr2MFVrValsLEGACY
  end interface

  !> Subversion revision number
  character(len=30),parameter,private:: revision = "$Rev: 11219 $"
  !> Module name
  character(LEN=20),private        ::modname='CONRAD_MFBUFR_CONV'
  integer,public::cmcverbosity = INFO !< verbose output (set outside)

  !> 
  !! Local type to hold BUFR specific data
  !! Yeah, some reduntant info here, I know... (MartinG)
  !<
  type BUFR_settings
     integer::sizeOfHeader1 
     integer::nrOfElevationsInHeader
     integer::sizeOfElevationHeader 
     integer::sizeOfHeader2 
     integer::sizeOfReflHeader 
     integer::sizeOfHeader3 
     integer::nrOfAdvVecs 
     integer::ioffset0 
     integer::ioffset1 
     integer::ioffset1b 
     integer::ioffset2  
     integer::ioffset2b 
     integer::ioffset3  
     integer::ioffset4  
     integer::ioffset5  
     integer::ioffset6 
  end type BUFR_settings

  private::BUFR_settings
  private::conrad_slice_meta

  !> dBZ threshold for Meteo-France flag
  real(kind=kindOfReal)       ::MFFlagdBZThres = 3
  character(len=256)          ::dbgfilename !< debug filename
  character(len=256)          ::dbgbasename !< debug filebase

contains
  
  ! ------------------------------------------------------------------
  ! Section 1 Main routines
  ! ------------------------------------------------------------------

  ! ------------------------------------------------------------------
  ! Section 1.1 CONRAD2MFBUFR routines
  ! ------------------------------------------------------------------

  !> 
  !! Routine for converting conrad internal types to Meteo-France
  !! BUFR values array. 
  !! The Meteo-France coding is according to tableVersion=12
  !! This routine converts Cartesian data.
  !! 
  !! @param conrad conrad product
  !! @param ielev elevationi to convert
  !! @param values BUFR values array
  !! @param kel values pr subset ie. subset stride in values
  !! @param nAdvectionVectors (Max) num of adv vecs
  !! @param status return value
  !! 
  !! @sa conradComb2MFBUFRvalues,conradPolar2MFBUFRvalues
  !<
  subroutine conradCart2MFBUFRvalues(conrad,ielev,values,kel,&
       &nAdvectionVectors,status,alphahack)
    implicit none
    type(conrad_cartesian_meta),intent(in)::conrad
    integer,intent(in)          ::ielev
    real(KIND=JPRB),intent(out) ::values(:)
    integer,intent(out)         ::kel
    integer(kind=kindOfInt),intent(in),optional::nAdvectionVectors 
    integer,optional,intent(out)::status 

    !> Dirty hack to be able to code radial wind alpha (gain) value
    !> with higher precision. Decided on Radar working week, Oslo Nov
    !> 2011. Optional.
    real(kind=JPRB),intent(out),optional::alphahack 

    integer::nAdvVecs           !< number of advection vectors
    integer::iret               !< return value
    integer::subsetsize

    type(BUFR_settings)::BUFRsettings
    type(conrad_slice_meta)::conradSliceMeta
    character(len=26)::subname ="conradCart2MFBUFRvalues"


    if(cmcverbosity>=INFO2)write(COUT,*) modname,subname, revision

    if(present(status)) status=STATUSOK

    ! Picture type/product type defined by fortran type of the
    !! "conrad" variable
    !! Picture type 0=PPI assumed. Cartesian (=0) or polar (=1) is
    !! given by this variable.
    !! This is conrad_cartesian_meta, thus set 0=Cartesian
    conradSliceMeta%coordGridType=0

    !CONRAD_DATATYPE_DBZ or CONRAD_DATATYPE_VR (conrad_constants.F90)
    conradSliceMeta%datatype=conrad%cartesian%slices(ielev)%datatype

    conradSliceMeta%radarinfo       =conrad%radarinfo
    conradSliceMeta%alpha           =conrad%cartesian%slices(ielev)%alpha
    conradSliceMeta%beta            =conrad%cartesian%slices(ielev)%beta
    conradSliceMeta%elevation_angle =conrad%cartesian%slices(ielev)%elevation_angle
    conradSliceMeta%nx_or_bins      =conrad%cartesian%slices(ielev)%x_size
    conradSliceMeta%ny_or_rays      =conrad%cartesian%slices(ielev)%y_size
    conradSliceMeta%dx_or_rangestep =conrad%cartesian%slices(ielev)%x_pix_size
    conradSliceMeta%dy_or_anglestep =conrad%cartesian%slices(ielev)%y_pix_size
    conradSliceMeta%pix_obs_min     =conrad%cartesian%slices(ielev)%pix_obs_min
    conradSliceMeta%pix_obs_max     =conrad%cartesian%slices(ielev)%pix_obs_max
    conradSliceMeta%product_epoch   =conrad%product_epoch
    conradSliceMeta%start_epoch     =conrad%cartesian%slices(ielev)%start_epoch
    conradSliceMeta%end_epoch       =conrad%cartesian%slices(ielev)%end_epoch
    conradSliceMeta%beamwidth       =conrad%cartesian%slices(ielev)%beamwidth
    conradSliceMeta%mean_freq       =conrad%cartesian%slices(ielev)%mean_freq
    conradSliceMeta%zr_a            =conrad%cartesian%slices(ielev)%zr_a
    conradSliceMeta%zr_b            =conrad%cartesian%slices(ielev)%zr_b
    conradSliceMeta%is_doppler_mode =conrad%cartesian%slices(ielev)%is_doppler_mode
    conradSliceMeta%radar_constant   =conrad%cartesian%slices(ielev)%radar_constant
    conradSliceMeta%radar_sensibility=conrad%cartesian%slices(ielev)%radar_sensibility

    nAdvVecs = 256
    if(present(nAdvectionVectors)) nAdvVecs=nAdvectionVectors
    !NOTE: requires certain values pre-filled (BUFRsettings%nx_or_bins):
    call doFillCommonSettings(BUFRsettings,conradSliceMeta%nx_or_bins,&
         &nAdvVecs,iret)
    if(iret/=STATUSOK)then
       if(cmcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            &"ERROR: ", trim(getStatusMsg(iret))
       if(present(status)) then
          status=ERRSANITYCHECK
          return
       else
          stop 1
       endif
    endif

    ! Calculate appropriate kel value:
    ! This value is the size of each subset in the values array.
    subsetsize = BUFRsettings%ioffset6+1        !@warning

    if(cmcverbosity>=INFO)write(COUT,*) modname,subname,&
         &"Processing elevation ",&
         &conrad%cartesian%slices(ielev)%elevation_angle

    ! Sanity-check
    call conradSliceSanityCheck(conrad,ielev,iret)
    if(iret/=STATUSOK)then
       if(cmcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            &"ERROR: Sanity check returned:",&
            & trim(getStatusMsg(iret))
       if(cmcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            "Sanity check failed, see previous lines"
       if(present(status)) then
          status=ERRSANITYCHECK
          return
       else
          stop 1
       endif
    endif
    
    call fillSubsets(values=values,&
         &kel=subsetsize,&
         &BUFRsettings=BUFRsettings,&
         &conradSliceMeta=conradSliceMeta,&
         &buffer=conrad%cartesian%slices(ielev)%buffer,&
         &flags=conrad%cartesian%slices(ielev)%flags,&
         &status=iret,alphahack=alphahack)
    if(iret/=STATUSOK)then
       write(CERR,*) modname,subname, trim(getStatusMsg(iret))
       if(present(status)) then
          status=iret
          return
       else
          stop 1
       endif
    endif

    kel = subsetsize ! (intent(out))
    return
  end subroutine conradCart2MFBUFRvalues

  ! ------------------------------------------------------------------
  ! Section 1.1.1 CONRAD2MFBUFR conversion subroutines 
  ! ------------------------------------------------------------------

  ! Conversion of values array

  !> 
  !! Routine for converting conrad internal types to Meteo-France
  !! BUFR values array. 
  !! The Meteo-France coding is according to tableVersion=12
  !! This routine converts polar data.
  !! 
  !! @param conrad conrad product 
  !! @param ielev elevation number
  !! @param values values array
  !! @param kel 
  !! @param nAdvectionVectors number of advection vectors
  !! @param status status (0=ok)
  !! 
  !! @sa conradPolar2MFBUFRvalues, conradCart2MFBUFRvalues
  !<
  subroutine conradPolar2MFBUFRvalues(conrad,ielev,values,kel,&
       &nAdvectionVectors,status,alphahack)
    implicit none
    type(conrad_polar_meta),intent(in)::conrad
    integer,intent(in)          ::ielev     !< elevation to convert
    real(KIND=JPRB),intent(out) ::values(:) !< BUFR values array
    integer,intent(out)         ::kel       !< values pr subset
    !! ie. subset stride in values

    !> (Max) num of adv vecs
    integer(kind=kindOfInt),intent(in),optional::nAdvectionVectors 
    integer,optional,intent(out)::status !< conrad status
    integer::nAdvVecs 
    integer::iret               !< return value
    integer::subsetsize

    type(BUFR_settings)::BUFRsettings
    type(conrad_slice_meta)::conradSliceMeta
    character(len=26)::subname ="conradPolar2MFBUFRvalues"

    !> Dirty hack to be able to code radial wind alpha (gain) value
    !> with higher precision. Decided on Radar working week, Oslo Nov
    !> 2011. Optional.
    real(kind=JPRB),intent(out),optional::alphahack    

    if(cmcverbosity>=INFO2)write(COUT,*) modname,subname, revision

    if(present(status)) status=STATUSOK

    ! Picture type/product type defined by fortran type of the
    !! "conrad" variable
    !! Picture type 0=PPI assumed. Cartesian (=0) or polar (=1) is
    !! given by this variable.
    !! This is conrad_cartesian_meta, thus set 1=polar
    conradSliceMeta%coordGridType=1

    ! CONRAD_DATATYPE_DBZ or CONRAD_DATATYPE_VR (conrad_constants.F90)
    conradSliceMeta%datatype=conrad%polar%slices(ielev)%datatype

    conradSliceMeta%radarinfo        =conrad%radarinfo
    conradSliceMeta%alpha            =conrad%polar%slices(ielev)%alpha
    conradSliceMeta%beta             =conrad%polar%slices(ielev)%beta
    conradSliceMeta%elevation_angle  =conrad%polar%slices(ielev)%elevation_angle
    conradSliceMeta%nx_or_bins       =conrad%polar%slices(ielev)%n_of_bins
    conradSliceMeta%ny_or_rays       =conrad%polar%slices(ielev)%n_of_rays
    conradSliceMeta%dx_or_rangestep  =conrad%polar%slices(ielev)%rangestep
    conradSliceMeta%dy_or_anglestep  =conrad%polar%slices(ielev)%anglestep
    conradSliceMeta%pix_obs_min      =conrad%polar%slices(ielev)%pix_obs_min
    conradSliceMeta%pix_obs_max      =conrad%polar%slices(ielev)%pix_obs_max
    conradSliceMeta%product_epoch    =conrad%product_epoch
    conradSliceMeta%start_epoch      =conrad%polar%slices(ielev)%start_epoch
    conradSliceMeta%end_epoch        =conrad%polar%slices(ielev)%end_epoch
    conradSliceMeta%beamwidth        =conrad%polar%slices(ielev)%beamwidth
    conradSliceMeta%mean_freq        =conrad%polar%slices(ielev)%mean_freq
    conradSliceMeta%zr_a             =conrad%polar%slices(ielev)%zr_a
    conradSliceMeta%zr_b             =conrad%polar%slices(ielev)%zr_b
    conradSliceMeta%is_doppler_mode  =conrad%polar%slices(ielev)%is_doppler_mode
    conradSliceMeta%radar_constant   =conrad%polar%slices(ielev)%radar_constant
    conradSliceMeta%radar_sensibility=conrad%polar%slices(ielev)%radar_sensibility

    nAdvVecs = 256
    if(present(nAdvectionVectors)) nAdvVecs=nAdvectionVectors
    call doFillCommonSettings(BUFRsettings,conradSliceMeta%nx_or_bins,&
         &nAdvVecs,iret)

    if(iret/=STATUSOK)then
       if(cmcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            &"ERROR: ", trim(getStatusMsg(iret))
       if(present(status)) then
          status=iret
          return
       else
          stop 1
       endif
    endif

    ! Calculate appropriate kel value:
    ! This value is the size of each subset in the values array.
    subsetsize = BUFRsettings%ioffset6+1        !@WARNING

    ! Sanity-check
    call conradSliceSanityCheck(conrad,ielev,iret)
    if(iret/=STATUSOK)then
       if(cmcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            &"ERROR: Sanity check returned:",&
            & trim(getStatusMsg(iret))
       if(cmcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            "Sanity check failed, see previous lines"
       if(present(status)) then
          status=ERRSANITYCHECK
          return
       else
          stop 1
       endif
    endif
    
    call fillSubsets(values=values,&
         &kel=subsetsize,&
         &BUFRsettings=BUFRsettings,&
         &conradSliceMeta=conradSliceMeta,&
         &buffer=conrad%polar%slices(ielev)%buffer,&
         &flags=conrad%polar%slices(ielev)%flags,&
         &status=iret,alphahack=alphahack)
    if(iret/=STATUSOK)then
       write(CERR,*) modname,subname, trim(getStatusMsg(iret))
       if(present(status)) then
          status=iret
          return
       else
          stop 1
       endif
    endif

    kel = subsetsize !  (intent(out))
    return
  end subroutine conradPolar2MFBUFRvalues

  !> 
  !! Routine for converting conrad internal types to Meteo-France
  !! BUFR values array. 
  !! The Meteo-France coding is according to tableVersion=12
  !! This routine converts polar combined reflectivity and radial
  !! wind data.
  !! 
  !! @param conrad conrad product 
  !! @param ielev elevation number
  !! @param values values array
  !! @param kel 
  !! @param nAdvectionVectors number of advection vectors
  !! @param status status (0=ok)
  !! 
  !! @sa conradPolar2MFBUFRvalues, conradCart2MFBUFRvalues
  !<
  subroutine conradPolarComb2MFBUFRvalues(conrad,ielev,values,kel,&
       &nAdvectionVectors,status,alphahack)
    implicit none
    type(conrad_polar_comb_meta),intent(in)::conrad
    integer,intent(in)          ::ielev     !< elevation to convert
    real(KIND=JPRB),intent(out) ::values(:) !< BUFR values array
    integer,intent(out)         ::kel       !< values pr subset
    !! ie. subset stride in values

    !> (Max) num of adv vecs
    integer(kind=kindOfInt),intent(in),optional::nAdvectionVectors
    integer,optional,intent(out)::status
    integer::nAdvVecs 
    integer::iret               !< return value
    integer::subsetsize

    type(BUFR_settings)::BUFRsettings
    type(conrad_slice_meta)::conradSliceMeta
    character(len=30)::subname ="conradPolarComb2MFBUFRvalues"

    !> Dirty hack to be able to code radial wind alpha (gain) value
    !> with higher precision. Decided on Radar working week, Oslo Nov
    !> 2011. Optional.
    real(kind=JPRB),intent(out),optional::alphahack    

    if(cmcverbosity>=INFO2)write(COUT,*) modname,subname, revision

    if(present(status)) status=STATUSOK

    ! Sanity-check
    call conradSliceSanityCheck(conrad,ielev,iret)
    if(iret/=STATUSOK)then
       if(cmcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            &"ERROR: Sanity check returned:",&
            & trim(getStatusMsg(iret))
       if(cmcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            "Sanity check failed, see previous lines"
       if(present(status)) then
          status=ERRSANITYCHECK
          return
       else
          stop 1
       endif
    endif


    ! Picture type/product type defined by fortran type of the
    !! "conrad" variable
    !! Picture type 0=PPI assumed. Cartesian (=0) or polar (=1) is
    !! given by this variable.
    !! This is conrad_cartesian_meta, thus set 1=polar
    conradSliceMeta%coordGridType=1
    conradSliceMeta%product_epoch    =conrad%product_epoch

    conradSliceMeta%radarinfo        =conrad%radarinfo

    ! Note: Sanity check above have already checked that these are
    ! the same for the polar_z and polar_vr product:
    conradSliceMeta%elevation_angle  =conrad%polar_z%slices(ielev)%elevation_angle
    conradSliceMeta%nx_or_bins       =conrad%polar_z%slices(ielev)%n_of_bins
    conradSliceMeta%ny_or_rays       =conrad%polar_z%slices(ielev)%n_of_rays
    conradSliceMeta%dx_or_rangestep  =conrad%polar_z%slices(ielev)%rangestep
    conradSliceMeta%dy_or_anglestep  =conrad%polar_z%slices(ielev)%anglestep
    conradSliceMeta%start_epoch      =conrad%polar_z%slices(ielev)%start_epoch
    conradSliceMeta%end_epoch        =conrad%polar_z%slices(ielev)%end_epoch
    conradSliceMeta%beamwidth        =conrad%polar_z%slices(ielev)%beamwidth
    conradSliceMeta%mean_freq        =conrad%polar_z%slices(ielev)%mean_freq
    conradSliceMeta%zr_a             =conrad%polar_z%slices(ielev)%zr_a
    conradSliceMeta%zr_b             =conrad%polar_z%slices(ielev)%zr_b
    conradSliceMeta%is_doppler_mode  =conrad%polar_z%slices(ielev)%is_doppler_mode
    conradSliceMeta%radar_constant   =conrad%polar_z%slices(ielev)%radar_constant
    conradSliceMeta%radar_sensibility=conrad%polar_z%slices(ielev)%radar_sensibility
    ! See also below...

    nAdvVecs = 256
    if(present(nAdvectionVectors)) nAdvVecs=nAdvectionVectors
    call doFillCommonSettings(BUFRsettings,conradSliceMeta%nx_or_bins,&
         &nAdvVecs,iret)
    if(iret/=STATUSOK)then
       if(cmcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            &"ERROR: ", trim(getStatusMsg(iret))
       if(present(status)) then
          status=iret
          return
       else
          stop 1
       endif
    endif


    ! Calculate appropriate kel value:
    ! This value is the size of each subset in the values array.
    subsetsize = BUFRsettings%ioffset6+1        !@WARNING

    
    ! Fill dbz and vr. Use header info and flags from dbz product.
    ! First dbz data
    conradSliceMeta%datatype    = CONRAD_DATATYPE_DBZ
    conradSliceMeta%alpha       = conrad%polar_z%slices(ielev)%alpha
    conradSliceMeta%beta        = conrad%polar_z%slices(ielev)%beta
    conradSliceMeta%pix_obs_min = conrad%polar_z%slices(ielev)%pix_obs_min
    conradSliceMeta%pix_obs_max = conrad%polar_z%slices(ielev)%pix_obs_max

    call fillSubsets(values=values,&
         &kel=subsetsize,&
         &BUFRsettings=BUFRsettings,&
         &conradSliceMeta=conradSliceMeta,&
         &buffer=conrad%polar_z%slices(ielev)%buffer,&
         &flags=conrad%polar_z%slices(ielev)%flags,&
         &status=iret,initialize=.true.)
    if(iret/=STATUSOK)then
       write(CERR,*) modname,subname, trim(getStatusMsg(iret))
       if(present(status)) then
          status=iret
          return
       else
          stop 1
       endif
    endif

    ! Then vr data (flags from dbz)
    conradSliceMeta%datatype    = CONRAD_DATATYPE_VR
    conradSliceMeta%alpha       = conrad%polar_vr%slices(ielev)%alpha
    conradSliceMeta%beta        = conrad%polar_vr%slices(ielev)%beta
    conradSliceMeta%pix_obs_min = conrad%polar_vr%slices(ielev)%pix_obs_min
    conradSliceMeta%pix_obs_max = conrad%polar_vr%slices(ielev)%pix_obs_max

    call fillSubsets(values=values,&
         &kel=subsetsize,&
         &BUFRsettings=BUFRsettings,&
         &conradSliceMeta=conradSliceMeta,&
         &buffer=conrad%polar_vr%slices(ielev)%buffer,&
         &flags=conrad%polar_z%slices(ielev)%flags,&!flags from dbz
         &status=iret,initialize=.false.,alphahack=alphahack)
    if(iret/=STATUSOK)then
       write(CERR,*) modname,subname, trim(getStatusMsg(iret))
       if(present(status)) then
          status=iret
          return
       else
          stop 1
       endif
    endif

    kel = subsetsize !  (intent(out))
    return
  end subroutine conradPolarComb2MFBUFRvalues


  !> 
  !! Fill common settings (same for polar and Cartesian products)
  !! @param BUFRsettings BUFR settings
  !! @param nx_or_bins   nx or bins
  !! @param nAdvVecs     number of advection vectors
  !! @param status       status code
  !! 
  !! @return 
  !<
  subroutine doFillCommonSettings(BUFRsettings,nx_or_bins,nAdvVecs,status)
    type(BUFR_settings),intent(inout)::BUFRsettings
    integer,intent(in)::nx_or_bins
    integer,intent(in)::nAdvVecs
    character(len=26)::subname ="doFillCommonSettings"
    integer,intent(out)::status

    status=STATUSOK

    if(nx_or_bins <=0) then
       if(cmcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            & "Error: BUFRsettings%nx_or_bins <=0, value:",&
            &nx_or_bins
       status=ERRLAYOUTINCONSISTENCY
       return
    endif

    ! Set header sizes
    BUFRsettings%sizeOfHeader1         = 60
    BUFRsettings%nrOfElevationsInHeader= 12
    BUFRsettings%sizeOfElevationHeader = BUFRsettings%nrOfElevationsInHeader*3 ! Used for
    !  elevation info
    ! @note 60/8=7.5, 64/8=8
    BUFRsettings%sizeOfHeader2         = 24
    BUFRsettings%sizeOfReflHeader      = 80
    BUFRsettings%sizeOfHeader3         = 13

    BUFRsettings%nrOfAdvVecs           = nAdvVecs

    BUFRsettings%ioffset0  = BUFRsettings%sizeOfHeader1
    BUFRsettings%ioffset1  = BUFRsettings%ioffset0  + BUFRsettings%sizeOfElevationHeader
    BUFRsettings%ioffset1b = BUFRsettings%ioffset1  + BUFRsettings%sizeOfHeader2
    BUFRsettings%ioffset2  = BUFRsettings%ioffset1b + BUFRsettings%sizeOfReflHeader
    BUFRsettings%ioffset2b = BUFRsettings%ioffset2  + BUFRsettings%sizeOfHeader3
    BUFRsettings%ioffset3  = getNearest8up(BUFRsettings%ioffset2 +&
         & BUFRsettings%sizeOfHeader3) - 1 !@TODO correct?
    if(cmcverbosity>=DEBUG)write(COUT,'(1X,A,A,A,I4,A)')modname,subname,&
         & "Warning: ioffset3 set to ",BUFRsettings%ioffset3,&
         &". Should be verified"

    BUFRsettings%ioffset4  = BUFRsettings%ioffset3 + 2
    BUFRsettings%ioffset5  = BUFRsettings%ioffset4 + nx_or_bins*3 + 1 ! right before adv.
    BUFRsettings%ioffset6  = BUFRsettings%ioffset5 + BUFRsettings%nrOfAdvVecs*2 ! end index
    return
  end subroutine doFillCommonSettings


  !> 
  !! Fill values array of Meteo-France BUFR product
  !! @param values 
  !! @param kel 
  !! @param BUFRsettings 
  !! @param buffer 
  !! @param flags 
  !! @param status 
  !! 
  !! @return 
  !<
  subroutine doFillSubsets(values,&
       &kel,&
       &BUFRsettings,conradSliceMeta,&
       &buffer,&
       &flags,status,initialize,alphahack)
    real(KIND=JPRB),intent(inout)   ::values(:) ! BUFR values array
    integer,intent(in)         ::kel
    type(BUFR_settings),intent(in)::BUFRsettings
    !> conradSliceMeta is intent inout to make it possible to set alpha,
    !> beta in case of non-legacy wind encoding.
    type(conrad_slice_meta),intent(inout)::conradSliceMeta
    integer(kind=kindOfInt),intent(in) ::buffer(:)
    type(conrad_flags),intent(in)      ::flags(:)
    integer,intent(out)                ::status !<conrad return value
    logical,optional,intent(in)        ::initialize !< init values array
    !> Dirty hack to be able to code radial wind alpha (gain) value
    !> with higher precision. Decided on Radar working week, Oslo Nov
    !> 2011. Optional. This value will be set to whatever value is
    !> used in the values array (MF legacy value, calculated or
    !> whatever)
    real(kind=JPRB),intent(out),optional::alphahack 

    integer(kind=kindOfInt)::mfvnmin,mfvnmax! min/max mf pixel value Vr
    real(kind=kindOfReal)  ::mfvvmin,mfvvmax! min/max mf radial wind (m/s)
    real(kind=kindOfReal)  ::mfvalpha       !mf alpha (gain) for Vr
    real(kind=kindOfReal)  ::mfvbeta !mf beta (offset) for Vr

    integer(kind=kindOfInt) ::epoch  !< epoch seconds
    integer                 ::length !< vector length
    integer                 ::nsubsets !< number of subsets
    integer                 ::nvecelem !< number vector elements

    integer                 ::valstride    !< stride value
    integer                 ::is           !< subset counter
    integer                 ::i            !< counters
    integer                 ::flagstartidx !< start index for flag data
    integer                 ::dstartidx = -1 !< data start index (wind/refl)
    real(KIND=JPRB)         ::rangeMax       !< Max Range for current

    integer                 ::datetimeArray(6) !< to hold date and
    character(len=16)       ::subname ="doFillSubsets"

    integer(kind=kindOfInt) ::fullWMOId

    integer::coordGridType, sizeOfHeader1, nrOfElevationsInHeader,&
         & sizeOfElevationHeader, sizeOfHeader2, sizeOfReflHeader,&
         & sizeOfHeader3, nrOfAdvVecs 

    integer::ioffset0, ioffset1, ioffset1b, ioffset2, ioffset2b, ioffset3,&
         & ioffset4, ioffset5, ioffset6 

    logical::init
    real(KIND=JPRB),allocatable   ::dbgworkpix(:)  !< debug work array
    real(KIND=JPRB),allocatable   ::dbgworkflag(:) !< debug work array
    real(KIND=JPRB),allocatable   ::dbgworkflag2(:)!< debug work array
    character(len=255)            ::s              !< debug string

    !integer::idbg !< for debugging
    !real(KIND=JPRB) ::dbgwork(512*512) ! work array

    ! Initiate values array
    init=.true.                 !initialize values array by default
    if(present(initialize))init=initialize
    if(init) values(:) =RABSI

    fullWMOId              =conradSliceMeta%radarinfo%wmoid
    coordGridType          =conradSliceMeta%coordGridType
    sizeOfHeader1          =BUFRsettings%sizeOfHeader1         
    nrOfElevationsInHeader =BUFRsettings%nrOfElevationsInHeader
    sizeOfElevationHeader  =BUFRsettings%sizeOfElevationHeader 
    sizeOfHeader2          =BUFRsettings%sizeOfHeader2         
    sizeOfReflHeader       =BUFRsettings%sizeOfReflHeader      
    sizeOfHeader3          =BUFRsettings%sizeOfHeader3         
    nrOfAdvVecs            =BUFRsettings%nrOfAdvVecs 
    ioffset0               =BUFRsettings%ioffset0 
    ioffset1               =BUFRsettings%ioffset1 
    ioffset1b              =BUFRsettings%ioffset1b 
    ioffset2               =BUFRsettings%ioffset2  
    ioffset2b              =BUFRsettings%ioffset2b 
    ioffset3               =BUFRsettings%ioffset3  
    ioffset4               =BUFRsettings%ioffset4  
    ioffset5               =BUFRsettings%ioffset5  
    ioffset6               =BUFRsettings%ioffset6                 


    ! Data layout:
    ! conrad product contains x_size*y_size pixels.
    ! Code y_size subsets, each containing vectors of length x_size
    ! (for each dBZ, flag, Vr)
    nsubsets=conradSliceMeta%ny_or_rays ! subsets
    nvecelem=conradSliceMeta%nx_or_bins ! vector elements within
    !                                ! each subset (for each
    !                                ! dBZ, flag, Vr)

    ! Sanity checks
    if(size(values)<kel*nsubsets) then
       write(CERR,*) modname,subname,&
            &"size(values)<kel*nsubsets:",&
            &size(values),"<",kel*nsubsets,&
            &" (size(values),kel,nsubsets=",&
            &size(values),kel,nsubsets,")"
       status = ERRARRAYTOOSMALL
       return
    endif

    if(cmcverbosity>=DEBUG)write(COUT,*) modname,subname,&
         & "conradSliceMeta%alpha: ",&
         & conradSliceMeta%alpha
    if(cmcverbosity>=DEBUG)write(COUT,*) modname,subname,&
         & "conradSliceMeta%beta: ",&
         & conradSliceMeta%beta


    if(conradSliceMeta%alpha == rmiss) then
       if(conradSliceMeta%datatype == CONRAD_DATATYPE_VR .and. &
            &.not.cmc_legacy_wind_encoding)then
          if(cmcverbosity>=DEBUG) write(COUT,*) modname,subname,&
               & "Alpha value unset, will be calculated."
       else
          if(cmcverbosity>=CRITICAL) write(CERR,*) modname,subname,&
               & "Mandatory alpha value not present in conrad product."
          status=ERRSANITYCHECK
          return
       endif
    endif
    
    if (conradSliceMeta%beta == rmiss) then
       if(cmcverbosity>=CRITICAL) write(CERR,*) modname,subname,&
            & "Mandatory beta value not present in conrad product."
       status=ERRSANITYCHECK
       return
    elseif(conradSliceMeta%alpha /= rmiss &
         &.and. conradSliceMeta%alpha <= 0)then
       if(cmcverbosity>=CRITICAL) write(CERR,*) modname,subname,&
            & "Alpha value negative, aborting."
       status=ERRSANITYCHECK
       return
    endif

    if(cmcverbosity>=INFO2) write(COUT,*) modname,subname,&
         & "sitename: ", trim(conradSliceMeta%radarinfo%sitename)

    if(cmcverbosity>=DEBUG) write(COUT,*) modname,subname,&
         & "nsubsets: ",nsubsets
    if(cmcverbosity>=DEBUG) write(COUT,*) modname,subname,&
         & "nvecelem: ",nvecelem

    if(nsubsets /= 512 &
         &.and.cmcverbosity>=WARN)write(CWRN,*) modname,subname,&
         &"WARNING: nsubsets=" ,nsubsets,&
         &". Different from standard Meteo-France 512."

    ! @TODO: set correct kel: should involve vector lengths etc
    !        (note: this requires changes in iomfbufr.f90 too)

    if(cmcverbosity>=DEBUG) then
       write(COUT,*) modname,subname,"kel:" ,kel
       write(COUT,'(1X,A,A,A,6I5)') modname,subname, "offsetX:" ,&
            &ioffset1 ,ioffset2,ioffset3 ,ioffset4,ioffset5 ,ioffset6
       write(COUT,*)modname,subname, "ioffset1 =",ioffset1
       write(COUT,*)modname,subname, "ioffset1b=",ioffset1b
       write(COUT,*)modname,subname, "ioffset2 =",ioffset2
       write(COUT,*)modname,subname, "ioffset1b=",ioffset2b
       write(COUT,*)modname,subname, "ioffset3 =",ioffset3
       write(COUT,*)modname,subname, "ioffset4 =",ioffset4
       write(COUT,*)modname,subname, "ioffset5 =",ioffset5
       write(COUT,*)modname,subname, "ioffset6 =",ioffset6
    endif

    if (conradSliceMeta%radarinfo%wmoid <= 0.) then
       write(CERR,*) modname,subname, "Error: WMOID invalid. Cannot proceed."
       status=ERRSANITYCHECK
       return
    endif

    if(cmcverbosity>=DEBUG) write(COUT,'(1X,A,A,A,1X,I5.5)') modname,subname,&
         & "fullWMOId:",conradSliceMeta%radarinfo%wmoid

    ! Set max range for current elevation:
    ! (range for conrad%cartesian%slices(ielev)%ppi_elevation)

    !MFBUFR rangemax is in [km]
    !x_pix_size is in [m]
    rangeMax = floor(conradSliceMeta%nx_or_bins&
         & * conradSliceMeta%dx_or_rangestep)/real(2*1000)
    if(cmcverbosity>=DEBUG) write(COUT,*) modname,subname, "rangeMax=",rangeMax

    select case(conradSliceMeta%datatype)
    case(CONRAD_DATATYPE_DBZ) 
       if(cmcverbosity>=INFO2) write(COUT,*) modname,subname,&
            &"Populating dBZ values..."
    case(CONRAD_DATATYPE_VR)
       if(cmcverbosity>=INFO2) write(COUT,*) modname,subname,&
            &"Populating Vr values..."
    case default
       if(cmcverbosity>=CRITICAL) write(CERR,*) modname,subname,&
            &"Unknown datatype, cannot proceed: ",&
            &trim(conradSliceMeta%datatype)
          status=ERRSANITYCHECK
          return
    endselect
    
    ! ***
    ! Iterate over all subsets. In each subset, populate:
    ! Header info and data values
    ! ***
    if(cmcverbosity>=INFO) write(COUT,*) modname,subname,&
         &"Processing subsets 1 to ",nsubsets," for elevation ",&
         &conradSliceMeta%elevation_angle,"..."
    do is=1,nsubsets
       valstride=(is-1)*kel     ! stride for current subset
       if(cmcverbosity>=INFO3) write(COUT,'(1X,A,A,A,I4,A,F8.3,A)')&
            & modname,subname, &
            &"Processing subset ",is," for elevation ",&
            &conradSliceMeta%elevation_angle,"..."

       ! ***
       ! Populate header info
       ! ***

       ! Set correct values for delayed desc.repl.factors:
       values(valstride+ioffset0)=nrOfElevationsInHeader

       !    values(ioffset1)=sizeOfReflHeader !
       !    values(ioffset1b)=sizeOfHeader2 !

       ! No del.desc.repl.factor in values(ioffset1)
       values(valstride+ioffset1b)= sizeOfReflHeader 

       ! No del.desc.repl.factor in values(ioffset2)

       values(valstride+ioffset2b)=& ! number of "bits de calage"
            &ioffset3 - ioffset2 - sizeOfHeader3

       !& getNearest8up(ioffset2  + sizeOfHeader3)-(ioffset2  +
       ! sizeOfHeader3)

       values(valstride+ioffset3+1)=1 ! #of 105000
       values(valstride+ioffset4)=nvecelem ! #of (dBZ,flag,Vr)
       !!                                    !  103000

       values(valstride+ioffset5)=&
            &nrOfAdvVecs ! nbr of adv. vecs 102000

       if(cmcverbosity>=LOOP1) then
          write(COUT,'(1X,A,A,A,I4,A,ES15.3)') modname,subname,&
               &"values(valstride+ioffset0)  =values(valstride+"&
               &,ioffset0  ,")= " ,values(valstride+ioffset0)

          write(COUT,'(1X,A,A,A,I4,A,ES15.3)') modname,subname,&
               &"values(valstride+ioffset1b) =values(valstride+"&
               &,ioffset1b ,")= " ,values(valstride+ioffset1b)

          write(COUT,'(1X,A,A,A,I4,A,ES15.3)') modname,subname,&
               &"values(valstride+ioffset2b) =values(valstride+"&
               &,ioffset2b ,")= " ,values(valstride+ioffset2b)

          write(COUT,'(1X,A,A,A,I4,A,ES15.3)') modname,subname,&
               &"values(valstride+ioffset3+1)=values(valstride+"&
               &,ioffset3+1,")= " ,values(valstride+ioffset3+1)

          write(COUT,'(1X,A,A,A,I4,A,ES15.3)') modname,subname,&
               &"values(valstride+ioffset4)  =values(valstride+"&
               &,ioffset4  ,")= " ,values(valstride+ioffset4)

          write(COUT,'(1X,A,A,A,I4,A,ES15.3)') modname,subname,&
               &"values(valstride+ioffset5)  =values(valstride+"&
               &,ioffset5  ,")= " ,values(valstride+ioffset5)
       endif

       values(valstride+  1)= 0 ! PICTURE TYPE, 0="PPI instantane"

       ! @TODO: write correct values, or do sanity check:
       values(valstride+  2)= 0 ! COMBINATION WITH OTHER DATA 


       ! CO-ORDINATE GRID TYPE, 0=cartesienne, 1=polaire
       ! CO-ORDINATE GRID TYPE, 0=Cartesian, 1=polar
       values(valstride+  3)= conradSliceMeta%coordGridType

       ! Use product_epoch to set header time info
       ! (start_epoch and end_epoch is used later)
       datetimeArray=epochSecsToDatetime(&
            &int(conradSliceMeta%product_epoch,kind=4))
       
       if(cmcverbosity>=LOOP1) write(COUT,*) modname,subname,&
            &"product_epoch:",conradSliceMeta%product_epoch
       values(valstride+ 4)= real(datetimeArray(1),kind=JPRB) ! YEAR
       values(valstride+ 5)= real(datetimeArray(2),kind=JPRB) ! MONTH
       values(valstride+ 6)= real(datetimeArray(3),kind=JPRB) ! DAY 
       values(valstride+ 7)= real(datetimeArray(4),kind=JPRB) ! HOUR 
       values(valstride+ 8)= real(datetimeArray(5),kind=JPRB) ! MINUTE
       values(valstride+ 9)= real(datetimeArray(6),kind=JPRB) ! SECOND

       if(cmcverbosity>=LOOP1) then
          write(COUT,*) "debug ", modname,subname, "values(valstride+  4)"&
               &,values(valstride+  4)
          write(COUT,*) "debug ", modname,subname, "values(valstride+  5)"&
               &,values(valstride+  5)
          write(COUT,*) "debug ", modname,subname, "values(valstride+  6)"&
               &,values(valstride+  6)
          write(COUT,*) "debug ", modname,subname, "values(valstride+  7)"&
               &,values(valstride+  7)
          write(COUT,*) "debug ", modname,subname, "values(valstride+  8)"&
               &,values(valstride+  8)
          write(COUT,*) "debug ", modname,subname, "values(valstride+  9)"&
               &,values(valstride+  9)
       endif

       values(valstride+10)=&  ! WMO BLOCK NUMBER
            &getWMOBlockNumber(fullWMOId) 
       
       values(valstride+11)=&  ! WMO STATION NUMBER 
            &getWMOStationNumber(fullWMOId) 

       values(valstride+12)=&  ! LATITUDE (HIGH ACCURACY) 
            &conradSliceMeta%radarinfo%radar_lat_sphere 

       values(valstride+13)=&  ! LONGITUDE (HIGH ACCURACY) 
            &conradSliceMeta%radarinfo%radar_lon_sphere 

       !@TODO: Write something useful here:
       values(valstride+14)= RABSI ! TYPE DE RADAR, 0..6
       values(valstride+15)= RABSI ! TYPE DE CALCULATEUR 
       values(valstride+16)=&! NUMERO DE VERSION LOGICIELLE DU
            & RABSI          ! CALCULATEUR 
       values(valstride+17)= RABSI ! TYPE OF ANTENNA 
       values(valstride+18)= &! HEIGHT OR ALTITUDE 
            &conradSliceMeta%radarinfo%base_alt 
       values(valstride+19)= &! ANTENNA HEIGHT ABOVE TOWER BASE 
            &conradSliceMeta%radarinfo%antenna_height 

       values(valstride+20)= RABSI ! RADOME, 1=present 
       values(valstride+21)= 0. !  POLARISATION 002104 !(BATOR)
       ! 0:horizontal, 1:vertical, 4:double polarization
       if(cmcverbosity>=WARN.and.is==1) write(CWRN,*) modname,subname,&
            & "@WARNING: CODING 0 02 104&
            & 'ANTENNA POLARISATION'         to ",&
            & values(valstride+ 21)

       values(valstride+22)= RABSI ! MAXIMUM ANTENNA GAIN 


       ! beamwidth cannot be negative or missing
       if(conradSliceMeta%beamwidth >= 0.) then
          values(valstride+ 23)=& ! 3-DB BEAMWIDTH !(BATOR)
               &conradSliceMeta%beamwidth
       else
          if(cmcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
               & "Error: beamwidth <= 0. &
               &The Harmonie Doppler simulator requires this value. &
               &(Maybe 1.0 deg is an appropriate value)&
               & Value provided: ",&
               & conradSliceMeta%beamwidth
          status=ERRSANITYCHECK
          return
       endif
       values(valstride+ 24)= RABSI ! SIDELOBE SUPPRESSION 
       values(valstride+ 25)= RABSI ! CROSSPOL DISCRIMINATION (ON
       !  AXIS) 
       values(valstride+ 26)= RABSI ! ANTENNA SPEED (AZIMUTH) 
       values(valstride+ 27)= RABSI ! ANTENNA SPEED (ELEVATION) 
       values(valstride+ 28)= RABSI ! AZIMUTH POINTING ACCURACY 
       values(valstride+ 29)= RABSI ! ELEVATION POINTING ACCURACY
       values(valstride+ 30)= RABSI ! SENS DE BALAYAGE EN AZIMUT
       values(valstride+ 31)= RABSI ! ECHO PROCESSING
       values(valstride+ 32)= RABSI ! MEAN FREQUENCY !(BATOR)
       if(conradSliceMeta%mean_freq /= rmiss) &
            & values(valstride+ 32)= conradSliceMeta%mean_freq

       values(valstride+ 33)= RABSI    ! FREQUENCY AGILITY RANGE
       values(valstride+ 34)= RABSI ! PEAK POWER
       values(valstride+ 35)= RABSI ! AVERAGE POWER
       values(valstride+ 36)= RABSI ! PULSE REPETITION FREQUENCY
       values(valstride+ 37)= RABSI ! PULSE WIDTH 
       values(valstride+ 38)= RABSI ! RECEIVER INTERMEDIATE
       !   FREQUENCY                           
       values(valstride+ 39)= RABSI ! INTERMEDIATE FREQUENCY
       !   BANDWIDTH                          
       values(valstride+ 40)= RABSI ! MINIMUM DETECTABLE SIGNAL
       if(conradSliceMeta%radar_sensibility /= rmiss) &! "sensibilite"
            &values(valstride+ 40)= conradSliceMeta%radar_sensibility
       values(valstride+ 41)= RABSI ! DYNAMIC RANGE
       values(valstride+ 42)= RABSI ! SENSITIVITY TIME CONTROL (STC)
       values(valstride+ 43)= RABSI ! RANGE-GATE LENGTH
       values(valstride+ 44)= RABSI ! NUMBER OF GATES AVERAGED
       values(valstride+ 45)= RABSI ! NUMBER OF INTEGRATED PULSES
       values(valstride+ 46)= RABSI ! ECHO INTEGRATION
       values(valstride+ 47)= RABSI ! CALIBRATION METHOD
       values(valstride+ 48)= RABSI ! CLUTTER TREATMENT
       values(valstride+ 49)= RABSI ! GROUND OCCULTATION CORRECTION
       !                            ! (SCREENING)                 
       values(valstride+ 50)= RABSI ! RANGE ATTENUATION CORRECTION
       values(valstride+ 51)= RABSI ! BRIGHT-BAND CORRECTION
       values(valstride+ 52)= RABSI ! RADOME ATTENUATION CORRECTION
       values(valstride+ 53)= RABSI ! CLEAR-AIR ATTENUATION
       !   CORRECTION                          
       values(valstride+ 54)= RABSI ! PRECIPITATION ATTENUATION
       !   CORRECTION                      
       values(valstride+ 55)= RABSI ! RANGE PROCESSED BY RANGE
       !   ATTENUATION CORRECTION           
       values(valstride+ 56)= RABSI ! INDICATEUR D'ARRET OU DE PANNE
       values(valstride+ 57)= RABSI ! CONSTANTE RADAR
       if(conradSliceMeta%radar_constant /= rmiss) &! 
            & values(valstride+ 57)= conradSliceMeta%radar_constant
       values(valstride+ 58)= RABSI ! INDICATEUR DE FONCTIONNEMENT
       !   DE L ELIMINATEUR ECHOS FIXES 
       values(valstride+ 59)= RABSI ! INDICATEUR DE POSITIONNEMENT
       !   EN SITE INHIBE               

       !values(valstride+ 60)=  !  DELAYED DESCRIPTOR REPLICATION
       ! FACTOR                        
       !values(valstride+ioffset0)=sizeOfElevationHeader !set above

       ! Hard to fill in all values here at this time...:
       do i=ioffset0+1,ioffset0+sizeOfElevationHeader,3
          values(valstride+i  )=RABSI! ANTENNA ELEVATION 
          values(valstride+i+1)=RABSI! PORTEE DE DEBUT DE TRAITEMENT D'UN SITE 
          values(valstride+i+2)=RABSI! PORTEE DE FIN DE TRAITEMENT D'UN SITE   
       enddo

       !!if(cmcverbosity >= 3) write(COUT,*) modname,subname,&
       !!     & "rangeMax, values(ioffset0+3)",&
       !!     & values(ioffset0+3)

       !MFBUFR pixel size is in [m]
       !conrad pixel size is in [m]
       values(valstride+ioffset1+ 1)=&
            & conradSliceMeta%dx_or_rangestep ! PIXEL SIZE ON HORIZONTAL - 1 
       
       values(valstride+ioffset1+ 2)=&
            & conradSliceMeta%dy_or_anglestep ! PIXEL SIZE ON HORIZONTAL - 2

       if(cmcverbosity>=DEBUG) then
          write(COUT,*) modname,subname,"nx_or_bins:",conradSliceMeta%nx_or_bins
          write(COUT,*) modname,subname,"ny_or_rays:",conradSliceMeta%ny_or_rays
       endif

       ! nx pixels per row, ny pixels per column
       values(valstride+ioffset1+ 3)=&
            & conradSliceMeta%nx_or_bins ! NUMBER OF PIXELS PER ROW 
       values(valstride+ioffset1+ 4)=&
            & conradSliceMeta%ny_or_rays ! NUMBER OF PIXELS PER COLUMN

       ! DISTANCE OUEST-EST DU COIN NORD-OUEST DE L'IMAGE AU RADAR 
       values(valstride+ioffset1+ 5)= RABSI
       ! DISTANCE NORD-SUD DU COIN NORD-OUEST DE L'IMAGE AU RADAR 
       values(valstride+ioffset1+ 6)= RABSI
       !values(valstride+ioffset1+ 7)= ! TIME PERIOD OR DISPLACEMENT [MINUTE]
       !values(valstride+ioffset1+ 8)= ! TIME PERIOD OR DISPLACEMENT [SECOND]

       values(valstride+ioffset1+ 9)= 0. ! Z TO R CONVERSION
       if(cmcverbosity>=WARN.and.is==1) write(CWRN,*) modname,subname,&
            & "@WARNING: CODING 0 25 006&
            & 'Z TO R CONVERSION TYPE'         to ",&
            & values(valstride+ioffset1+9)

       ! Cannot code negative values:
       if(conradSliceMeta%zr_a > 0.) then
          values(valstride+ioffset1+10)=&
               &conradSliceMeta%zr_a!Z TO R CONVERSION FACTOR
       else
          values(valstride+ioffset1+10)=0.
          values(valstride+ioffset1+10)=0.

          if(cmcverbosity>=WARN.and.is==1)write(CWRN,*)modname,subname,&
               & "@WARNING: CODING 0 25 007&
               & 'Z TO R CONVERSION FACTOR'      to ",&
               & values(valstride+ioffset1+10)
       endif

       ! Cannot code negative values:
       if(conradSliceMeta%zr_b > 0.) then
          values(valstride+ioffset1+11)=&
               &conradSliceMeta%zr_b !Z TO R CONVERSION EXPONENT
       else
          !values(valstride+ioffset1+11)=0.
          values(valstride+ioffset1+11)=1.6
          if(cmcverbosity>=WARN.and.is==1)write(CWRN,*)modname,subname,&
               & "@WARNING: CODING 0 25 008&
               & 'Z TO R CONVERSION EXPONENT'    to ",&
               & values(valstride+ioffset1+11)
       endif

       ! @TODO: Implement these values?
       values(valstride+ioffset1+12)= RABSI ! FACTEUR DE CORRECTION
       !  GLOBAL MENSUEL (PLUIE PLUVIOMETRE)/(PLUIE  
       values(valstride+ioffset1+13)= RABSI ! CQ INTEGRITE DU MESSAGE 
       values(valstride+ioffset1+14)= RABSI ! CODE DE QUALITE ARRET
       ! -PANNE 
       values(valstride+ioffset1+15)= RABSI ! CODE DE QUALITE
       !  ETALONNAGE 
       values(valstride+ioffset1+16)= RABSI ! CODE DE QUALITE
       !  ELIMINATEUR D'ECHOS FIXES 
       values(valstride+ioffset1+17)= RABSI ! CQ CONTROLE TEMPOREL 
       values(valstride+ioffset1+18)= RABSI ! CQ CONTROLE SPATIAL 
       values(valstride+ioffset1+19)= RABSI ! CQ CONTROLE DE
       !  COHERENCE ECHOS FIXES 
       values(valstride+ioffset1+20)= RABSI ! CQ COMPARAISON AVEC LES
       !  DONNEES SATELLITAIRES 

       ! TAUX DE PIXELS IDENTIFIES PROPAGATION ANORMALE !(BATOR)
       ! Google translate of French documentation:
       ! 0 49 200 Indicateur de propagation Indicator of spread anormale. abnormal.
       !  -1 si pas de PE.     -1 If no PE.
       ! +10 si forte PE.   +10 PE so strong.
       ! Nb écho fixe dynamiques - nb échofixes statiques) / nb échos fixes statiques.
       !               Nb clutter dynamic - fixed static echo nb) / nb static clutter.
       !Valeur max : 1600. Max value: 1600
       

       ! Not currently used in Harmonie:
       !values(valstride+ioffset1+21)= -1.0 ! "Si pas de PE"
       values(valstride+ioffset1+21)= RABSI 
       if(cmcverbosity>=WARN.and.is==1)write(CWRN,*)modname,subname,&
            & "@WARNING: CODING 0 49 200&
            & 'TAUX DE PIXELS IDENTIFIES PROPAGATION ANORMALE' to ",&
            & values(valstride+ioffset1+21)

       ! DONNEES AVEC/SANS CORRECTION D ADVECTION 
       values(valstride+ioffset1+22)= RABSI 


       ! INDICATEUR RADAR DOPPLER 049224
       values(valstride+ioffset1+23)=RABSI
       if(conradSliceMeta%is_doppler_mode==CTRUE)  &
            &values(valstride+ioffset1+23)=1.
       if(conradSliceMeta%is_doppler_mode==CFALSE) &
            &values(valstride+ioffset1+23)=0.


       ! values(valstride+ioffset1+24)= ! DELAYED DESCRIPTOR
       !  REPLICATION FACTOR ! (BATOR)
       ! set above
       ! values(valstride+120)= ! DELAYED DESCRIPTOR REPLICATION
       !  FACTOR 

       ! @note This "table" actually defines the corresponding dBZ
       ! value of the by default 80 pixel values. The MF BUFR format
       ! defines this table instead of alpha and beta values (gain
       ! and offset), but the table is not currently used in BATOR.
       do i=ioffset1b+1,ioffset1b+sizeOfReflHeader
          ! values(valstride+121)= ! REFLECTIVITE MINIMALE POUR LA
          !  VALEUR DU PIXEL POUR LES IMMAGES   
          ! values(valstride+122)= ! REFLECTIVITE MINIMALE POUR LA
          !  VALEUR DU PIXEL POUR LES IMMAGES   
          ! |||
          ! values(valstride+199)= ! REFLECTIVITE MINIMALE POUR LA
          !  VALEUR DU PIXEL POUR LES IMMAGES   
          ! values(valstride+200)= ! REFLECTIVITE MINIMALE POUR LA
          !  VALEUR DU PIXEL POUR LES IMMAGES   
          values(valstride+i)=RABSI
          if(cmcverbosity>=DEBUG) write(COUT,'(1X,A,A,A,I4,A,ES15.2)') &
               &modname,subname,&
               & "ReflHeader: Setting values(valstride+",i,")=       &
               &        ",RABSI
       enddo

       !! Code values for radial velocity:

       !! 0 49 228 minimum pixel value
       !! 0 49 229 -Vcritical (or any minimal radial velocity >= -Vc)
       !! 0 49 228 Nb de niveaux. (Number of levels)
       !! 0 49 230 Vcritical (or any maximal radial velocity <= Vc)
       !! 0 49 231 Pas de codage. (resolution/gain/alpha)

       !! Conrad defines alpha (gain) and beta (offset), where 
       !!   Vr=alpha*n+beta (n=integer pixel value)
       !! yielding
       !!   Vr_min = alpha*pix_obs_min + beta
       !!   Vr_max = alpha*pix_obs_max + beta
       !! Remember:
       !!   CONRAD_OBS_N_MIN = 1
       !!   CONRAD_OBS_N_MAX = 255
       !! (conrad pixel value 0 means no observation)
       !! So:
       select case(conradSliceMeta%datatype)
       case(CONRAD_DATATYPE_VR)
          if(.not.cmc_legacy_wind_encoding)then

             ! Sanitycheck:
             if(conradSliceMeta%alpha == rmiss   .or. &
                  & conradSliceMeta%beta == rmiss.or.&
                  &conradSliceMeta%pix_obs_min == imiss.or.&
                  &conradSliceMeta%pix_obs_max == imiss)then
                if(cmcverbosity>=CRITICAL) write(CERR,*) modname,&
                     subname, "Missing values detected in alpha, beta,&
                     & pix_obs_min and/or pix_obs_max.&
                     & Aborting."
                status = ERRLAYOUTINCONSISTENCY
                return
             endif

             if(getConradVrFromPixelValue(&
                  & pixelvalue=conradSliceMeta%pix_obs_min,&
                  & conradSliceMeta=conradSliceMeta) &
                  & >= getConradVrFromPixelValue(&
                  & pixelvalue=conradSliceMeta%pix_obs_max,&
                  & conradSliceMeta=conradSliceMeta)) then
                if(cmcverbosity>=CRITICAL) write(CERR,*) modname,&
                     subname, "vmin >= vmax. Aborting."
                status = ERRLAYOUTINCONSISTENCY
                return
             endif

             ! The MF BUFR format doesn't allow for
             ! wind speed > 60 m/s (or more precisely, speeds
             ! exceeding ±60 m/s must be truncated, and the current
             ! code is maybe not up for the task -> bail out):
             if(getConradVrFromPixelValue(&
                  & pixelvalue=conradSliceMeta%pix_obs_max,&
                  & conradSliceMeta=conradSliceMeta) > 60. .or.&
                  & getConradVrFromPixelValue(&
                  & pixelvalue=conradSliceMeta%pix_obs_min,&
                  & conradSliceMeta=conradSliceMeta) < -60.) then
                if(cmcverbosity>=WARN) write(CWRN,*) modname,&
                     subname, "WARNING: vmin and/or vmax&
                     & exceeds 60 m/s. &
                     & vmax=",getConradVrFromPixelValue(&
                     & pixelvalue=conradSliceMeta%pix_obs_max,&
                     & conradSliceMeta=conradSliceMeta),"vmin=",&
                     &getConradVrFromPixelValue(&
                     & pixelvalue=conradSliceMeta%pix_obs_min,&
                     & conradSliceMeta=conradSliceMeta)

                if(cmcverbosity>=WARN) write(CWRN,*) modname,&
                     & "WARNING: Narrowing down pixel range"
                ! So, narrow pixel value window to be inside valid
                ! range. @warning Redefining min/max in
                ! conradSliceMeta:
                conradSliceMeta%pix_obs_max=&
                     &floor((60.-conradSliceMeta%beta)&
                     &      /conradSliceMeta%alpha)
                conradSliceMeta%pix_obs_min=&
                     &ceiling((-60.-conradSliceMeta%beta)&
                     &      /conradSliceMeta%alpha)

                if(cmcverbosity>=WARN) write(CWRN,*) modname,&
                     & "New nmin,nmax,vmin,vmax: ",&
                     & conradSliceMeta%pix_obs_min,&
                     & conradSliceMeta%pix_obs_max,&
                     & getConradVrFromPixelValue(&
                     &   pixelvalue=conradSliceMeta%pix_obs_min,&
                     &   conradSliceMeta=conradSliceMeta),&
                     & getConradVrFromPixelValue(&
                     &   pixelvalue=conradSliceMeta%pix_obs_max,&
                     &   conradSliceMeta=conradSliceMeta)
             endif

!!$             ! If alpha is set to rmiss, calculate it based on beta:
!!$             if(conradSliceMeta%alpha == rmiss)then
!!$                if(conradSliceMeta%beta /= rmiss) then
!!$                   conradSliceMeta%alpha =&
!!$                        &getVrAlphaFromBeta(conradSliceMeta%beta)
!!$                else
!!$                   if(cmcverbosity>=CRITICAL) write(CERR,*) modname,&
!!$                        &subname, "Cannot calculate alpha value, since&
!!$                        & beta is also unknown. Aborting."
!!$                   status = ERRLAYOUTINCONSISTENCY
!!$                   return
!!$                endif
!!$             endif

!!$             write(COUT,*) modname,subname,"conradSliceMeta%alpha",conradSliceMeta%alpha
!!$             write(COUT,*) modname,subname,"getVrVmaxFromBeta(conradSlice&
!!$                  &Meta%beta)",getVrVmaxFromBeta(conradSliceMeta%beta)
!!$             write(COUT,*) modname,subname,"conradSliceMeta%beta",conradSliceMeta%beta
!!$             write(COUT,*) modname,subname,"getVrAlphaFromBeta(conradSlic&
!!$                  &eMeta%beta)",getVrAlphaFromBeta(conradSliceMeta%beta)
!!$             write(COUT,*) modname,subname,""


             ! Ad hoc sanity check for non-legacy wind encoding:
!!$             if(is==1) then ! only first subset
!!$                if(CONRAD_OBS_N_MAX-CONRAD_OBS_N_MIN&
!!$                     & /= MF_OBS_N_MAX-MF_OBS_N_MIN) then
!!$                   if(cmcverbosity>=CRITICAL) write(CERR,*) modname,&
!!$                        &subname, "ERROR: CONRAD_OBS_N_MAX-CONRAD_OBS_N_MIN&
!!$                     & /= MF_OBS_N_MAX-MF_OBS_N_MIN"
!!$                   status = ERRLAYOUTINCONSISTENCY
!!$                   return
!!$                endif
!!$                !if(getVrAlphaFromBeta(conradSliceMeta%beta) /= conradSliceMeta%alpha)then
!!$                if(abs(getVrAlphaFromBeta(conradSliceMeta%beta)&
!!$                     &  -conradSliceMeta%alpha)&
!!$                     & >= (abs(conradSliceMeta%alpha)*0.0001))then
!!$                   if(cmcverbosity>=CRITICAL) write(CERR,*) modname,&
!!$                        &subname, "ERROR: Basic equaiton for&
!!$                        & alpha, beta, nmax, nmin not fulfulled:&
!!$                        & -2.*conradSliceMeta%beta /= &
!!$                        &conradSliceMeta%alpha&
!!$                        &*real(CONRAD_OBS_N_MIN+CONRAD_OBS_N_MAX).&
!!$                        & alpha1=",conradSliceMeta%alpha,"&
!!$                        & alpha2=",getVrAlphaFromBeta(conradSliceMeta%beta),"&
!!$                        & Tip: Set conrad alpha to RMISS to let conrad&
!!$                        & calculate it. Aborting."
!!$                   if(cmcverbosity>=CRITICAL) write(CERR,*) modname,&
!!$                        &subname,"alpha",conradSliceMeta%alpha
!!$                   if(cmcverbosity>=CRITICAL) write(CERR,*) modname,&
!!$                        &subname,"beta",conradSliceMeta%beta
!!$                   status = ERRLAYOUTINCONSISTENCY
!!$                   return
!!$                endif
!!$             endif!ad hoc sanity check

             ! Determine what max/min pixel values to use in the MF
             ! BUFR product:
             
             ! Does the chosen conrad values span the entire MFBUFR
             ! range? If so, shift and calculate alpha, beta:
             if((conradSliceMeta%pix_obs_max &
                  & - conradSliceMeta%pix_obs_min) &
                  & == (MF_OBS_N_MAX - MF_OBS_N_MIN)) then
                mfvnmin = MF_OBS_N_MIN
                mfvnmax = MF_OBS_N_MAX
                if(cmcverbosity>=INFO2 .and. is == 1) &
                     &write(COUT,*) modname,subname,&
                     &"Full span -> shift."
             elseif(conradSliceMeta%pix_obs_max <= MF_OBS_N_MAX .and. &
                  & conradSliceMeta%pix_obs_min >= MF_OBS_N_MIN) then
                ! Chosen conrad range lies inside valid MFBUFR range
                mfvnmin = conradSliceMeta%pix_obs_min
                mfvnmax = conradSliceMeta%pix_obs_max
                if(cmcverbosity>=INFO2 .and. is == 1) &
                     &write(COUT,*) modname,subname,&
                     &"Pixel range within valid range for both &
                     &products -> keep."
             else
                ! Chosen conrad range is outside valid MFBUFR range
                if(cmcverbosity>=CRITICAL) write(CERR,*) modname,&
                     &subname, "Chosen CONRAD data range is outside&
                     & valid MFBUFR range. Not implemented."
                status = ERRNOTIMPLEMENTED
                return
             endif

             ! When going PANT->NAPT, we have:
             ! v_min_mf = -v_max_conrad
             mfvvmin = - getConradVrFromPixelValue(&
                  & pixelvalue=conradSliceMeta%pix_obs_max,&
                  & conradSliceMeta=conradSliceMeta)
             ! When going PANT->NAPT, we have:
             ! v_max_mf = -v_min_conrad
             mfvvmax = - getConradVrFromPixelValue(&
                  & pixelvalue=conradSliceMeta%pix_obs_min,&
                  & conradSliceMeta=conradSliceMeta)
             mfvalpha=(mfvvmax-mfvvmin)/real(mfvnmax-mfvnmin,&
                  &kind=JPRB)
             
          else ! Legacy coding, ie. fixed values, forcing rescaling
             ! in conradVrVals2mfVrVals
             mfvvmin  = -59.75_JPRB
             mfvvmax  = -mfvvmin
             mfvnmin  = 0
             ! @TODO Verify this number. 
             mfvnmax  = 239 
             mfvalpha = 0.5_JPRB
          endif ! cmc_legacy_wind_encoding

          ! Set the actual values inside the 'vr' case
          ! 0 49 228 CODE VITESSE RADIALE (8 BITS) 
          ! MF min obs pixel value:
          values(valstride+ioffset2+1)=mfvnmin

          ! 0 49 229 VALEUR MINIMALE DE LA VITESSE RADIALE EN M/S 
          values(valstride+ioffset2+2)=mfvvmin

          ! 0 49 228 CODE VITESSE RADIALE (8 BITS) 
          ! Number of levels
          ! n_levs = n_max - n_min +1
          ! @note The value 255 is recognized as missing number
          ! indicator, thus, we cannot code that in the
          ! BUFR file (The range [0..254] gives 255 levels)
          ! Instead, we do as Meteo-France, and code the maximum
          ! pixel value here instead:
          !!values(valstride+ioffset2+3)=MF_OBS_N_MAX-MF_OBS_N_MIN+1
          ! MF max obs pixel value:
          values(valstride+ioffset2+3)=mfvnmax

          ! 0 49 230 VALEUR MAXIMALE DE LA VITESSE RADIALE EN M/S 
          values(valstride+ioffset2+4)=mfvvmax

          ! 0 49 231 ECART ENTRE DEUX CODES CONSéCUTIFS DE LA VITESSE
          !          RADIALE EN M/S  
          ! alpha=(vmax-vmin)/(nmax-nmin)
          values(valstride+ioffset2+5)=mfvalpha

          ! For later use:
          mfvbeta=getBeta(nmin=mfvnmin,nmax=mfvnmax,&
               &vmin=mfvvmin,vmax=mfvvmax)
          if(cmcverbosity>=DEBUG) then
             write(COUT,*) modname,subname, "mfvnmin",mfvnmin
             write(COUT,*) modname,subname, "mfvnmax",mfvnmax
             write(COUT,*) modname,subname, "mfvvmax",mfvvmax
             write(COUT,*) modname,subname, "mfvvmin",mfvvmin
             write(COUT,*) modname,subname, "mfvalpha",mfvalpha
             write(COUT,*) modname,subname, "mfvbeta",mfvbeta
             write(COUT,*) modname,subname,&
                  &"conradSliceMeta%pix_obs_min",&
                  & conradSliceMeta%pix_obs_min
             write(COUT,*) modname,subname,&
                  &"conradSliceMeta%pix_obs_max",&
                  & conradSliceMeta%pix_obs_max
             write(COUT,*) modname,subname, &
                  &"conradSliceMeta%alpha",&
                  & conradSliceMeta%alpha
             write(COUT,*) modname,subname, &
                  &"conradSliceMeta%beta",&
                  & conradSliceMeta%beta
             write(COUT,*) modname,subname,&
                  &"getConradVrFromPixelValue",&
                  & getConradVrFromPixelValue(&
                  &  pixelvalue=conradSliceMeta%pix_obs_max,&
                  &  conradSliceMeta=conradSliceMeta)
          endif

       case(CONRAD_DATATYPE_DBZ) 
          ! For the pure dbz product, we must set some values that
          ! are valid for the BUFR encoding
          ! (already initialized, and don't overwrite in case of
          !  combined product, thus commented out)I
          !values(valstride+ioffset2+1:valstride+ioffset2+5)=RABSI

          ! Sanitycheck:
          if(conradSliceMeta%alpha == rmiss   .or. &
               & conradSliceMeta%beta == rmiss.or.&
               &conradSliceMeta%pix_obs_min == imiss.or.&
               &conradSliceMeta%pix_obs_max == imiss)then
             if(cmcverbosity>=CRITICAL) write(CERR,*) modname,&
                  subname, "Missing values detected in alpha, beta,&
                  & pix_obs_min and/or pix_obs_max.&
                  & Aborting."
             status = ERRLAYOUTINCONSISTENCY
             return
          endif

       endselect

       ! COORDONNEES X DU POINT NW DAPPLICATION DU PREMIER VECTEUR
       !  ADVE 
       !values(valstride+206)=values(valstride+ioffset2+6)
       ! COORDONNEES Y DU POINT NW DAPPLICATION DU PREMIER VECTEUR
       !  ADVE 
       !values(valstride+207)=values(valstride+ioffset2+7)
       ! RESOLUTION EN X DU CHAMP D ADVECTION (NOMBRE DE PIXELS) 
       !values(valstride+208)= values(valstride+ioffset2+8)
       ! RESOLUTION EN Y DU CHAMP D ADVECTION (NOMBRE DE PIXELS) 
       !values(valstride+209)= values(valstride+ioffset2+9)

       values(valstride+ioffset2+10)=& ! ELEVATION (SEE NOTE 2) 
            &conradSliceMeta%elevation_angle

       if(cmcverbosity>=DEBUG) write(COUT,*) modname,subname&
            &, "start_epoch:",conradSliceMeta%start_epoch
       if(cmcverbosity>=DEBUG) write(COUT,*) modname&
            &, "end_epoch:  ",conradSliceMeta%end_epoch

       ! Fill time info. @WARNING: Using mean:
       epoch = conradSliceMeta%start_epoch + (conradSliceMeta%end_epoch - &
            & conradSliceMeta%start_epoch)/2

       if (conradSliceMeta%start_epoch == 0&
            &.and. cmcverbosity>=WARN) write(COUT,*) modname&
            &,subname,"WARNING: start_epoch == 0"

       if(cmcverbosity>=DEBUG) write(COUT,*) modname,subname,&
            &"epoch mean: ", epoch
       datetimeArray=epochSecsToDatetime(int(epoch,kind=4))


       ! Assuming here table version >= 12:
       values(valstride+ioffset2+11)= datetimeArray(5) ! MINUTE
       !  (BATOR: zminu)
       values(valstride+ioffset2+12)= datetimeArray(6) ! SECOND
       !  (BATOR: zseco)

       !  values(valstride+ioffset2+13)=values(valstride+213)= !
       !   DELAYED DESCRIPTOR REPLICATION FACTOR !BATOR
       ! Set above

       ! Fill extra bits with zero:
       if(cmcverbosity>=DEBUG) write(COUT,*) modname,subname,&
            &"Populating 'bits de calage'..."
       do i=ioffset2b+1,ioffset3
          values(valstride+i)= 0. ! BIT DE CALAGE
          !dbg!write(COUT,*) modname,subname, "values",(valstride+i),"="
          !,values(valstride+i)
       enddo

       !cmnt! values(valstride+214)= ! BIT DE CALAGE 
       !cmnt! values(valstride+215)= ! BIT DE CALAGE 

       !cmnt! values(valstride+ioffset3+1)=values(valstride+216)= !
       ! EXTENDED DELAYED DESCRIPTOR REPLICATION FACTOR 
       !cmnt! values(valstride+ioffset4)=values(valstride+217)= !
       ! EXTENDED DELAYED DESCRIPTOR REPLICATION FACTOR 


       ! ***
       ! Done with header info
       ! ***

       ! ***
       ! Fill flag values and pixel values (dBZ *or* Vr)
       ! Note that MF pixel values depends on conrad flag values and
       ! vica versa.

       ! Metacode for the following:
       !   MFflags = conradflags2mfflags(conradflags)
       !   MFflags = (correct MFflags depending on conradbuffer)
       !   if(dbz) MFpixvals = conradReflVals2mfReflVals(conradbuffer)
       !   if(vr)  MFpixvals = conradVrVals2mfVrVals(conradbuffer)
       !   MFpixvals = (correct MFpixvals depending on conradflags)
       ! ***


       ! We have nsubsets subsets. Each set has 3 repeated values (in
       !  order):
       ! dBZ, flag and Vr.
       ! They are repeated 512 times by default.

       !!reflstartidx=ioffset4+1 ! start idx for dBZ data within subset
       !!windstartidx=ioffset4+3 ! start idx for Vr data within subset
       flagstartidx=ioffset4+2 ! start idx for flag data within subset
       length=nvecelem ! data length within subset

       ! ***
       ! First, populate quality flag values 
       ! ("STATUT DE LA DONNEE DANS LES FICHIERS POUR LA
       ! PREVISION NUMERIQ")
       ! ***
       values(valstride + flagstartidx &! pick out every third value
            & : valstride + (flagstartidx -1) + length*3 :3) &
            & = conrad2MFFlagVal(&
            &     buffer=buffer((is-1)*length+1:is*length),&
            &     flag=flags((is-1)*length+1:is*length))

       ! ***
       ! Populate dBZ or Vr values:
       ! ***
       select case(conradSliceMeta%datatype)
       case(CONRAD_DATATYPE_DBZ) 
          dstartidx=ioffset4+1 ! start idx for dBZ data within subset
          values(valstride + dstartidx & ! pick out every third value
               & : valstride + (dstartidx -1 )+ length*3 :3) =&
               & conradRefl2MFReflVals(&
               &     buffer=buffer((is-1)*length+1:is*length),&
               &     flags=flags((is-1)*length+1:is*length),&
               &     conradalpha=real(conradSliceMeta%alpha,kind=JPRB),&
               &     conradbeta=real(conradSliceMeta%beta,kind=JPRB))

       case(CONRAD_DATATYPE_VR)
          dstartidx=ioffset4+3 ! start idx for Vr data within subset
          values(valstride + dstartidx & ! pick out every third value
               & : valstride + (dstartidx -1)+ length*3 :3) &
               & = conradVr2MFVrVals(&
               &    buffer = buffer((is-1)*length+1:is*length),&
               &    flags  = flags((is-1)*length+1:is*length),&
               &    conrad_pix_obs_min=conradSliceMeta%pix_obs_min,&
               &    conrad_pix_obs_max=conradSliceMeta%pix_obs_max,&
               &    mf_pix_obs_min = mfvnmin,&
               &    mf_pix_obs_max = mfvnmax)
       case default
          stop 1               ! should never occur, picked up earlier
       endselect

       if(cmcverbosity>=DEBUG) write(COUT,*) modname,subname,&
            & "alpha", conradSliceMeta%alpha
       if(cmcverbosity>=DEBUG) write(COUT,*) modname,subname,&
            & "beta", conradSliceMeta%beta
       !! values(1754)= ! EXTENDED DELAYED DESCRIPTOR REPLICATION FACTOR

       ! ***
       ! Populate Advection values:
       ! ***
       if(cmcverbosity>=DEBUG.and.is==1) write(COUT,*) modname,subname,&
            & "Empty advection vectors"
    enddo!is=1,nsubsets

    
    if(cmcdebugmode) then
       if(cmcverbosity>=INFO) write(COUT,*) modname,subname,&
            &"debugMode active: Dumping values to file..."

       allocate(dbgworkpix(conradSliceMeta%ny_or_rays*conradSliceMeta%nx_or_bins))
       allocate(dbgworkflag(conradSliceMeta%ny_or_rays*conradSliceMeta%nx_or_bins))
       flagstartidx=ioffset4+2
       do is=1,nsubsets
          valstride=(is-1)*kel     ! stride for current subset
          ! Use dstartidx as defined above, to pick out vr or dbz:
          dbgworkpix((is-1)*nvecelem+1:is*nvecelem) = &
               &values(valstride + dstartidx&
               & : valstride + (dstartidx-1) + nvecelem*3 :3) 
          dbgworkflag((is-1)*nvecelem+1:is*nvecelem) = &
               &values(valstride + flagstartidx&
               & : valstride + (flagstartidx-1) + nvecelem*3 :3) 
       enddo

       ! Set output name of BUFR values dump based on conrad meta
       ! data:
       ! *_{mfbufr[_in,_out],conrad,prorad}_dump.{pix,dbz,vr}
       write(s,'(f5.2)') conradSliceMeta%elevation_angle
       ! make leading zeros (f5.2 -> 5-len_trim...):
       if (conradSliceMeta%elevation_angle>=0)&
            &s=repeat('0',5-len_trim(adjustl(s)))//trim(adjustl(s))
       write(dbgbasename,&
            &'(I4.4,I2.2,I2.2,I2.2,"_",I5.5,"_",A)')&
            & datetimeArray(1:4),fullWMOId,trim(s)

       select case(conradSliceMeta%datatype)
       case(CONRAD_DATATYPE_DBZ)
          ! dump dbz
          dbgfilename=trim(dbgbasename)//"_mfbufr_out_dump.dbz"
          write(COUT,*) modname,subname,"Dump file: ", trim(dbgfilename)
          call array2matrixfile(real(mFReflVals2dBZ(dbgworkpix,dbgworkflag),kind=kindOfReal),&
               &dbgfilename,nvecelem)
          ! dump pix, first map RABSI to -1 (thus do this step last):
          where(dbgworkpix == RABSI) dbgworkpix=-1
          write(dbgfilename,&
               &'(I4.4,I2.2,I2.2,I2.2,"_",I5.5,"_",A,"_mfbufr_out_dump.zpix")')&
               & datetimeArray(1:4),fullWMOId,trim(s)
          write(COUT,*) modname,subname,"Dump file: ", trim(dbgfilename)
          call array2matrixfile(dbgworkpix,dbgfilename,nvecelem)
       case(CONRAD_DATATYPE_VR)
          ! dump vr
          dbgfilename=trim(dbgbasename)//"_mfbufr_out_dump.vr"
          write(COUT,*) modname,subname,"Dump file: ", trim(dbgfilename)
          call array2matrixfile(&
               &real(&
               &  mFVrVals2velocity(&
               &    mfpixval=dbgworkpix,mfflagval=dbgworkflag,&
               &    alpha=mfvalpha,beta=mfvbeta&
               &    ),kind=kindOfReal),&
               &dbgfilename,nvecelem)
          
          ! dump pix, first map RABSI to -1 (thus do this step last):
          where(dbgworkpix == RABSI) dbgworkpix=-1
          write(dbgfilename,&
               &'(I4.4,I2.2,I2.2,I2.2,"_",I5.5,"_",A,"_mfbufr_out_dump.vpix")')&
               & datetimeArray(1:4),fullWMOId,trim(s)
          write(COUT,*) modname,subname,"Dump file: ", trim(dbgfilename)
          call array2matrixfile(dbgworkpix,dbgfilename,nvecelem)
       case default
          write(COUT,*) modname,subname,"Debugmode code fail."
       endselect

       ! dump flags
       ! quality flags
       allocate(dbgworkflag2(size(dbgworkflag)))
       dbgworkflag2(:)=-1
       where(dbgworkflag /= RABSI) dbgworkflag2=ibits(nint(dbgworkflag),0,4) 
       dbgfilename=trim(dbgbasename)//"_mfbufr_out_dump.qflag"
       write(COUT,*) modname,subname,"Dump file: ", trim(dbgfilename)
       call array2matrixfile(int(dbgworkflag2,kind=kindOfInt),dbgfilename,&
            &nvecelem)

       ! attenuation flags
       dbgworkflag2(:)=-1
       where(dbgworkflag /= RABSI) dbgworkflag2=&
            &ibits(nint(dbgworkflag),4,8) 
       dbgfilename=trim(dbgbasename)//"_mfbufr_out_dump.aflag"
       write(COUT,*) modname,subname,"Dump file: ", trim(dbgfilename)
       call array2matrixfile(int(dbgworkflag2,kind=kindOfInt),dbgfilename,&
            &nvecelem)

       ! dump raw flags, map RABSI to -1, thus do this after dbz
       where(dbgworkflag == RABSI) dbgworkflag = -1
       dbgfilename=trim(dbgbasename)//"_mfbufr_out_dump.flag"
       write(COUT,*) modname,subname,"Dump file: ", trim(dbgfilename)
       call array2matrixfile(int(dbgworkflag,kind=kindOfInt),dbgfilename,nvecelem)

       deallocate(dbgworkpix)
       deallocate(dbgworkflag)
       deallocate(dbgworkflag2)
    endif!cmcdebugmode

    if(present(alphahack)) alphahack = values(0+ioffset2+5)

  end subroutine doFillSubsets


  ! ------------------------------------------------------------------
  ! Section 1.2 MFBUFR2CONRAD routines
  ! ------------------------------------------------------------------

  !> 
  !! Transfer data from (Cartesian) BUFR values array to Cartesian
  !! conrad types
  !! @param[in] values array of BUFR values
  !! @param[in] kel elements in each subset
  !! @param[in] tableVersion table version, typically 12
  !! @param[out] conradZ Cartesian dBZ Conrad product
  !! @param[out] conradV Cartesian Vr Conrad product
  !! @sa mfbufr2conradPolar
  !<
  subroutine mfbufr2conradCart(values,kel,tableVersion,&
       & originatingCenter,ielev,conradZ,conradV,status)
    implicit none
    real(KIND=JPRB),intent(in)    ::values(:)
    integer,intent(in)            ::kel !< stride of subsets in values
    integer,intent(in)            ::tableVersion !< table version, typically 12
    integer,intent(in)            ::originatingCenter !<orig. center
    integer,intent(in)            ::ielev !< slice index (elevation)
    !> conrad product (inout:allocated outside)
    type(conrad_cartesian_meta),intent(inout)::conradZ 
    type(conrad_cartesian_meta),optional,intent(inout)::conradV
    integer,intent(out),optional   ::status      !< return value

    integer                     ::nsubsets      !< number of subsets
    real(KIND=JPRB),allocatable ::mfflagwork(:) !< work array
    real(KIND=JPRB),allocatable ::mfpixworkZ(:) !< work array
    real(KIND=JPRB),allocatable ::mfpixworkV(:) !< work array
    integer                 ::ioffset1, ioffset2, ioffset3, ioffset4
    integer                 ::length        !< length
    integer                 ::valstride     !< stride
    integer                 ::dstartidxZ !< start index for dbz data
    integer                 ::dstartidxV !< start index for Vr data
    integer                 ::flagstartidx !< start index for flag data
    integer                 ::iret              !< return value
    integer                 ::buffersize        !< length of array
    !                                          !< holding dBZ values etc
    integer                 ::j         !< counter
    character(len=20)       ::cvalues14 !
    integer(kind=kindOfInt) ::epoch     !< for time calculation
    character(len=20)       ::subname ="mfbufrZ2conradCartZ"
    character(len=255)      ::s       !< debug string
    !integer::dbgiflag,dbgiatt,dbgiquality
    integer(kind=kindOfInt)::mfvnmin,mfvnmax! min/max mf pixel value Vr
    real(kind=kindOfReal)  ::mfvvmin,mfvvmax! min/max mf radial wind (m/s)

    !> CONRAD min pixelvalue representing an observation
    integer(kind=kindOfInt)::conrad_pix_obs_min
    !> CONRAD max pixelvalue representing an observation
    integer(kind=kindOfInt)::conrad_pix_obs_max


    real(KIND=JPRB),allocatable   ::dbgwork(:)  !< debug work array
    real(KIND=JPRB),allocatable   ::dbgqflag(:) !< debug work array
    real(KIND=JPRB),allocatable   ::dbgattflag(:) !< debug work array

    ! @note Header info is taken from the first subset, although it
    !  exists in all subsets.

    dstartidxZ   = -1
    dstartidxV   = -1
    flagstartidx = -1

    if(cmcverbosity>=INFO)write(COUT,*) modname,subname, revision

    if(tableVersion /= 12)then
       if(cmcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            &"Table version not supported: ", tableVersion,&
            &". Aborting"
       if(present(status)) then
          status=ERRNOTIMPLEMENTED
          return
       else
          stop 1
       endif
    endif
    
    if(.not.cmc_legacy_wind_encoding)then
       if(cmcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            & "WARNING: For BUFR read support&
            & only legacy mode is supported." 
    endif

    ! Verify that the input format match the output format
    if(values(1) /= 0._JPRB .and.& ! 030031 Picture type (0:ppi)
         &values(3) /= 0._JPRB &! 029002 Cartesienne (0) ou polaire (1)
         &) then
       if(cmcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            &"Wrong data format: BUFR file does not contain Cartesian &
            &PPI, although conversion to conrad Cartesian is &
            &requested. Picture type is ",values(1),", &
            &Cartesienne ou polaire is ",values(3),". Aborting."
       if(present(status)) then
          status=ERRLAYOUTINCONSISTENCY
          return
       else
          stop 1
       endif
    endif
       
    write(cvalues14, '(F8.5)' )  values(14) ! TYPE DE RADAR 

    ! Request offsets for table version 12:
    call getOffsets(values,int(12),ioffset1,ioffset2,ioffset3,ioffset4)

    !nsubsets=int(values(ioffset3+1))  ! 1
    !nsubsets=int(values(ioffset3+2))  ! veclength 


    ! @note x_size  is NUMBER OF PIXELS PER ROW values(ioffset1+3) 
    ! @note y_size  is NUMBER OF PIXELS PER COLUMN values(ioffset1+4) 
    ! @note This code assumes that y_size == nsubsets,
    !! x_size == nvecelem ( = length)

    ! make sure 'NUMBER OF PIXELS PER ROW' (nx) equals number of
    !! EXTENDED DELAYED DESCRIPTOR REPLICATION FACTOR:
    if(int(values(ioffset3+2)) & ! EXTENDED DEL.DESCR.REPL.FACTOR
         &/= int(values(ioffset1+3))& ! x_size
         & )then
       if(cmcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            &"Inconsistent data layout. Not supported: ",&
            &"NUMBER OF PIXELS PER COLUMN not equal to ",&
            &"EXTENDED DEL.DESCR.REPL.FACTOR:",&
            &int(values(ioffset3+2)),"/=",int(values(ioffset1+3))
       if(present(status)) then
          status=ERRLAYOUTINCONSISTENCY
          return
       else
          stop 1
       endif
    endif

    !!nvecelem=int(values(ioffset4))! (ioff4=ioff3+2) ok
    ! nbr of repl factors, should equal NUMBER OF PIXELS PER ROW
    length  =nint(values(ioffset3+2)) ! number of levels (nblev)

    ! this should be ksup(6) = ksec3(3) = # subsets instead:
    ! @warning Some code might assume n*n layout!
    nsubsets=nint(values(ioffset1+4)) ! NUMBER OF PIXELS PER COLUMN

    buffersize= nint(values(ioffset1+3))& ! NUMBER OF PIXELS PER ROW
         & * nint(values(ioffset1+4)) ! NUMBER OF PIXELS PER COLUMN

    if(cmcverbosity>=INFO2)then
       write(COUT,*) modname,subname,&
            &"NUMBER OF PIXELS PER ROW:",&
            &nint(values(ioffset1+3)) 
       write(COUT,*) modname,subname,&
            &"NUMBER OF PIXELS PER COLUMN:",&
            &nint(values(ioffset1+4))
       write(COUT,*) modname,subname,&
            &"number of levels (nblev):",&
            &nint(values(ioffset3+2)) 
       write(COUT,*) modname,subname,&
            &"buffersize:",buffersize
    endif

    ! ***
    ! Allocate data arrays
    ! ***
    if (.not.allocated(mfflagwork)) then
       allocate(mfflagwork(buffersize),stat=iret)
       if(iret /= 0) then
          if(cmcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
               &"Allocation error (mfflagwork): ",iret
          !irc=iret
          return
       endif
       if(cmcverbosity>=INFO2) write(COUT,*) modname,subname,&
            & "allocated mfflagwork:",buffersize
    elseif (size(mfflagwork) < buffersize) then
       if(cmcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            &"Error: Already allocated with wrong size &
            &(size(mfflagwork) < buffersize)"
       return
    else
       if(cmcverbosity>=INFO) write(COUT,*) modname,subname, &
            &"mfflagwork already allocated:",size(mfflagwork)
    endif

    if (.not.allocated(mfpixworkZ)) then
       allocate(mfpixworkZ(buffersize),stat=iret)
       if(iret /= 0) then
          if(cmcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
               &"Allocation error (mfpixworkZ): ",iret
          !irc=iret
          return
       endif
       if(cmcverbosity>=INFO2) write(COUT,*) modname,subname,&
            & "allocated mfpixworkZ:",buffersize
    elseif (size(mfpixworkZ) < buffersize) then
       if(cmcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            &"Error: Already allocated with wrong size &
            &(size(mfpixworkZ) < buffersize)"
       return
    else
       if(cmcverbosity>=INFO) write(COUT,*) modname,subname, &
            &"mfpixworkZ already allocated:",size(mfpixworkZ)
    endif

    if (.not.allocated(mfpixworkV)) then
       allocate(mfpixworkV(buffersize),stat=iret)
       if(iret /= 0) then
          if(cmcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
               &"Allocation error (mfpixworkV): ",iret
          !irc=iret
          return
       endif
       if(cmcverbosity>=INFO2) write(COUT,*) modname,subname,&
            & "allocated mfpixworkV:",buffersize
    elseif (size(mfpixworkV) < buffersize) then
       if(cmcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            &"Error: Already allocated with wrong size &
            &(size(mfpixworkV) < buffersize)"
       return
    else
       if(cmcverbosity>=INFO) write(COUT,*) modname,subname, &
            &"mfpixworkV already allocated:",size(mfpixworkV)
    endif

    if (.not.allocated(conradZ%cartesian%slices)) then
       if(cmcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            & "conradZ%cartesian%slices not allocated. Aborting."
       stop 1
    endif


    ! @TODO Check types in conrad module vs. KIND in values array.


    ! ***
    ! Populate the conrad product
    ! ***

    conradZ%file_type    = cmiss ! Warning, missing value

    !! @TODO Verify conversion

    !! @TODO should the file epoch be set to this value?, use
    !!  datetime->UTC instead?
    conradZ%file_epoch= datetimeToEpochSecs(&
         &nint(values(4)),&       ! YEAR   
         &nint(values(5)),&       ! MONTH  
         &nint(values(6)),&       ! DAY    
         &nint(values(7)),&       ! HOUR   
         &nint(values(8)),&       ! MINUTE 
         &nint(values(9))& ! SECOND 
         &)

    conradZ%product_epoch = conradZ%file_epoch ! As set above


    ! ***
    ! Populate conrad_radarinfo
    ! ***

    conradZ%radarinfo%areaname = &
         & getCountryCodeFromCenterId(originatingCenter,iret)
    if(iret /= STATUSOK)then
       if(cmcverbosity>=WARN)write(CWRN,*) modname,subname,&
            & "WARNING: Couldn't extract country code from center ID"
    endif
    conradZ%radarinfo%wmoid = floor(values(10))*1000&! WMO BLOCK NUMBER 
         &+floor(values(11))    ! WMO STATION NUMBER
    conradZ%radarinfo%radar_lat_sphere = values(12) ! LATITUDE
    !  (HIGH ACCURACY) 
    conradZ%radarinfo%radar_lon_sphere = values(13) ! LONGITUDE
    !  (HIGH ACCURACY) 
    conradZ%radarinfo%base_alt = values(18) ! HEIGHT OR ALTITUDE 
    conradZ%radarinfo%antenna_height = values(19) ! ANTENNA HEIGHT ABOVE TOWER BASE 

    conradZ%cartesian%slices(ielev)%mean_freq = values(32) ! MEAN FREQUENCY [Hz]
    conradZ%cartesian%slices(ielev)%beamwidth = values(23) ! 3-DB BEAMWIDTH

    ! Set datatype dBZ:
    conradZ%cartesian%slices(ielev)%datatype = CONRAD_DATATYPE_DBZ

    ! ***
    ! Populate conrad_cartesian_Z (dBZ values):
    ! ***

    ! Prepare values and flags array

    ! By default we have 512 subsets. 
    ! Each set has 3 vectors (in order):
    ! dBZ, flag and Vr.
    ! Each vector contains (by default) 512 values.

    ! Iteratate over the subsets, pick out dBZ vectors, collect them:
    if(cmcverbosity>=INFO2)then
       write(COUT,*) modname,subname,"kel:",kel
       write(COUT,*) modname,subname,"nsubsets:",nsubsets
       write(COUT,*) modname,subname,"length:",length
    endif

    dstartidxZ   =ioffset4+1 ! start idx for dbz data within subset
    flagstartidx =ioffset4+2 ! start idx for flag values within subset
    dstartidxV   =ioffset4+3 ! start idx for vr data within subset
    do j=1,nsubsets
       valstride=(j-1)*kel      ! stride for current subset
       mfpixworkZ((j-1)*length+1:j*length) = values(valstride + dstartidxZ&
            & : valstride + (dstartidxZ-1) + length*3 :3) ! every 3. val
       mfpixworkV((j-1)*length+1:j*length) = values(valstride + dstartidxV&
            & : valstride + (dstartidxV-1) + length*3 :3) ! every 3. val
       mfflagwork((j-1)*length+1:j*length) = values(valstride + flagstartidx&
            & : valstride + (flagstartidx-1) + length*3 :3) ! every 3. val
    enddo

    ! @note The conrad pixel values are dynamical: For any set of
    ! data x in the range [1..255], the corresponding dBZ values are
    ! given by u=alpha*x+b. Note that 0 is reserved for
    ! "missing value", or "no echo".
    ! The Meteo-France pixel values are static (at least in the
    ! current code in BATOR): There is a one-to
    ! -one correspondence between a pixel value and the dBZ value.

    ! @warning Hardconding some values here...
    conradZ%cartesian%slices(ielev)%pix_obs_min=1
    conradZ%cartesian%slices(ielev)%pix_obs_max=79+1
    if(cmcverbosity>=WARN) write(COUT,*) modname,subname,&
         &"WARNING: Hardcoded&
         & conradZ%cartesian%slices(ielev)%pix_obs_{min,max}"
    !conradZ%cartesian%slices(ielev)%alpha =   1.
    !conradZ%cartesian%slices(ielev)%beta  = -10.5 
    conradZ%cartesian%slices(ielev)%alpha = &
         & getAlpha(nmin=conradZ%cartesian%slices(ielev)%pix_obs_min,&
         &          nmax=conradZ%cartesian%slices(ielev)%pix_obs_max,&
         &          vmin=real(1.*0.-10.5,kind=kindOfReal),&
         &          vmax=real(1.*79.-10.5,kind=kindOfReal))

    conradZ%cartesian%slices(ielev)%beta = &
         & getBeta(nmin=conradZ%cartesian%slices(ielev)%pix_obs_min,&
         &          nmax=conradZ%cartesian%slices(ielev)%pix_obs_max,&
         &          vmin=real(1.*0.-10.5,kind=kindOfReal),&
         &          vmax=real(1.*79.-10.5,kind=kindOfReal))
    if(cmcverbosity>=WARN) write(COUT,*) modname,subname,&
         &"Calculated CONRAD alpha, beta &
         &based on hardcoded nmin/nmax:",&
         & conradZ%cartesian%slices(ielev)%alpha,&
         & conradZ%cartesian%slices(ielev)%beta
    
    ! MINIMUM DETECTABLE SIGNAL ("sensibilite")
    conradZ%cartesian%slices(ielev)%radar_sensibility = rmiss
    if(values(40) /= RABSI) &
       & conradZ%cartesian%slices(ielev)%radar_sensibility = values(40)

    ! Radar constant ("CONSTANTE RADAR")
    conradZ%cartesian%slices(ielev)%radar_constant = rmiss
    if(values(57) /= RABSI) &
       & conradZ%cartesian%slices(ielev)%radar_constant = values(57)

    ! INDICATEUR RADAR DOPPLER 049224
    select case (nint(values(ioffset1+23)))
    case(1)
       conradZ%cartesian%slices(ielev)%is_doppler_mode = CTRUE
    case(0)
       conradZ%cartesian%slices(ielev)%is_doppler_mode = CFALSE
    case default
       if(cmcverbosity>=WARN) write(COUT,*) modname,subname,&
            &"Unknown radar type&
            & ('INDICATEUR RADAR DOPPLER 049224'):",&
            &values(ioffset1+23)
       conradZ%cartesian%slices(ielev)%is_doppler_mode = CUNSET
    endselect




    ! row elements translates to x on the horizontal
    ! column elements translates to y on the vertical
    ! to give the correct image representation (MartinG)
    ! @note x_size is NUMBER OF PIXELS PER ROW (aka num of cols)
    ! @note y_size is NUMBER OF PIXELS PER COLUMN (aka num of rows)

    ! NUMBER OF PIXELS PER ROW 
    conradZ%cartesian%slices(ielev)%x_size = nint(values(ioffset1+3))

    ! NUMBER OF PIXELS PER COLUMN
    conradZ%cartesian%slices(ielev)%y_size = nint(values(ioffset1+4))

    ! PIXEL SIZE ON HORIZONTAL - 1
    conradZ%cartesian%slices(ielev)%x_pix_size = values(ioffset1+1) 

    !PIXEL SIZE ON HORIZONTAL - 2
    conradZ%cartesian%slices(ielev)%y_pix_size = values(ioffset1+2)

    ! conradZ%cartesian_Z%nodes          = values( ) !
    ! conradZ%cartesian_Z%cappi_level    = values( ) !
    conradZ%cartesian%slices(ielev)%elevation_angle = values(ioffset2+10) !
    !  ELEVATION (SEE NOTE 2) 

    ! Assuming Z=aR^b
    conradZ%cartesian%slices(ielev)%zr_a           = values(ioffset1+10) ! Z TO R
    !  CONVERSION FACTOR 
    conradZ%cartesian%slices(ielev)%zr_b           = values(ioffset1+11) ! Z TO R
    !  CONVERSION EXPONENT 

    ! Epoch from elevation MINUTE and SECOND combined with header
    ! date info:
    epoch =datetimeToEpochSecs(nint(values( 4))& !  YEAR 
         &,nint(values( 5))&                      !  MONTH 
         &,nint(values( 6))&                      !  DAY 
         &,nint(values( 7))&                      !  HOUR 
                                !!&,nint(values( 8))&                    !  MINUTE (header)
                                !!&,real(values( 9),kind=8)&             !  SECOND (header)
         &,nint(values(ioffset2+11))&             !  MINUTE (subset)
         &,nint(values(ioffset2+12))&      !  SECOND (subset)
         &)

    ! @WARNING: Setting start and end to same time:
    ! @TODO: Use duration info?
    conradZ%cartesian%slices(ielev)%start_epoch    = epoch
    conradZ%cartesian%slices(ielev)%end_epoch      = epoch

    !values(valstride+  2)= 0 ! COMBINATION WITH OTHER DATA 
    !values(valstride+  3)= 0 ! CO-ORDINATE GRID TYPE, 0=cartesienne

    ! @WARNING Nuking some missing values
    conradZ%radarinfo%sitename = cmiss


    ! Now transfer cartesian dbz product:

    ! Note, buffer array can be longer than buffersize, thus
    ! explicitly set limits to avoid segfault on certain compilers
    conradZ%cartesian%slices(ielev)%buffer(:buffersize) =&
         & MF2CONRADReflVals(&
         &   MFpix=mfpixworkZ,&
         &   MFflag=mfflagwork,&
         &   conradalpha=conradZ%cartesian%slices(ielev)%alpha,&
         &   conradbeta=conradZ%cartesian%slices(ielev)%beta)

    conradZ%cartesian%slices(ielev)%buffer_size    = buffersize

    ! ***
    !  Populate flag values:
    ! ***

    ! Note, flags array can be longer than buffersize, thus
    ! explicitly set limits to avoid segfault on certain compilers
    conradZ%cartesian%slices(ielev)%flags(:buffersize) =&
         & MF2CONRADFlagVal(MFpix=mfpixworkZ,MFflag=mfflagwork)
    conradZ%cartesian%slices(ielev)%flags_size     = buffersize

    ! Radial winds are also extracted, transfer if requested:
    if(present(conradV))then
       ! Transfer ALL values from dbz product:
       conradV=conradZ
       ! Update buffer with radial wind data:
       ! Set datatype dBZ:
       conradV%cartesian%slices(ielev)%datatype = CONRAD_DATATYPE_VR

       ! 0 49 228 CODE VITESSE RADIALE (8 BITS) 
       ! MF min obs pixel value:
       mfvnmin = values(valstride+ioffset2+1)

       ! 0 49 229 VALEUR MINIMALE DE LA VITESSE RADIALE EN M/S 
       mfvvmin = values(valstride+ioffset2+2)
       
       ! 0 49 228 CODE VITESSE RADIALE (8 BITS) 
       ! Number of levels
       ! n_levs = n_max - n_min +1
       ! @note The value 255 is recognized as missing number
       ! indicator, thus it cannot be coded in the 
       ! BUFR file (The range [0..254] gives 255 levels)
       ! Instead, assume the maximum pixel value here:
       ! MF max obs pixel value:
       mfvnmax = values(valstride+ioffset2+3)

       ! 0 49 230 VALEUR MAXIMALE DE LA VITESSE RADIALE EN M/S 
       mfvvmax = values(valstride+ioffset2+4)

       ! Does the given MFBUFR values span the entire conrad
       ! range? If so, shift and calculate alpha, beta:
       if((mfvnmax-mfvnmin)==(CONRAD_OBS_N_MAX-CONRAD_OBS_N_MIN))then
          conrad_pix_obs_min = CONRAD_OBS_N_MIN
          conrad_pix_obs_max = CONRAD_OBS_N_MAX
          if(cmcverbosity>=INFO2) write(COUT,*) modname,subname,&
               &"Full span -> shift."
       elseif(mfvnmax <= CONRAD_OBS_N_MAX .and. &
            & mfvnmin >= CONRAD_OBS_N_MIN) then
          ! MFBUFR range lies inside valid conrad range
          conrad_pix_obs_min = mfvnmin
          conrad_pix_obs_max = mfvnmax
          if(cmcverbosity>=INFO2) write(COUT,*) modname,subname,&
               &"Pixel range within valid range for both &
               &products -> keep."
       else
          ! Chosen conrad range is outside valid MFBUFR range
          if(cmcverbosity>=CRITICAL) write(CERR,*) modname,&
               &subname, "Given MFBUFR range range is outside&
               & valid CONRAD range. Not implemented."
          if(present(status)) then
             status=ERRNOTIMPLEMENTED
             return
          else
             stop 1
          endif
       endif

       ! 0 49 228 CODE VITESSE RADIALE (8 BITS) 
       conradV%cartesian%slices(ielev)%pix_obs_min= &
            & conrad_pix_obs_min
       ! 0 49 228 CODE VITESSE RADIALE (8 BITS) 
       conradV%cartesian%slices(ielev)%pix_obs_max= &
            & conrad_pix_obs_max


       conradV%cartesian%slices(ielev)%alpha = &
            & getAlpha(nmin=conradZ%cartesian%slices(ielev)%pix_obs_min,&
            &          nmax=conradZ%cartesian%slices(ielev)%pix_obs_max,&
            &          vmin=real(mfvvmin,kind=kindOfReal),&
            &          vmax=real(mfvvmax,kind=kindOfReal))
       
       conradV%cartesian%slices(ielev)%beta = &
            & getBeta(nmin=conradZ%cartesian%slices(ielev)%pix_obs_min,&
            &          nmax=conradZ%cartesian%slices(ielev)%pix_obs_max,&
            &          vmin=real(mfvvmin,kind=kindOfReal),&
            &          vmax=real(mfvvmax,kind=kindOfReal))
       
       conradV%cartesian%slices(ielev)%buffer(:buffersize) =&
            & MF2CONRADVrVals(&
            &   MFpix=mfpixworkV,&
            &   MFflag=mfflagwork,&
            &   conrad_pix_obs_min = conrad_pix_obs_min,&
            &   conrad_pix_obs_max = conrad_pix_obs_max,&
            &   mf_pix_obs_min = mfvnmin,&
            &   mf_pix_obs_max = mfvnmax)
       
       
       conradV%cartesian%slices(ielev)%buffer_size    = buffersize
       
    endif!conradV
    
    if(cmcdebugmode) then
      allocate(dbgwork(size(mfpixworkZ)))
       if(cmcverbosity>=INFO) write(COUT,*) modname,subname,&
            &"debugMode active: Dumping values to file..."
       ! Set output name of BUFR values dump based on conrad meta
       ! data:
       ! *_{mfbufr[_in,_out],conrad,prorad}_dump.{pix,dbz,vr}
       write(s,'(f5.2)') values(ioffset2+10) ! ELEVATION (SEE NOTE 2) 
       ! make leading zeros (f5.2 -> 5-len_trim...):
       if (values(ioffset2+10)>=0)&
            &s=repeat('0',5-len_trim(adjustl(s)))//trim(adjustl(s))

       ! dump dbz values
       write(dbgbasename,&
            &'(I4.4,I2.2,I2.2,I2.2,"_",I5.5,"_",A)')&
            & nint(values( 4))& !  YEAR 
            &,nint(values( 5))& !  MONTH 
            &,nint(values( 6))& !  DAY 
            &,nint(values( 7))& !  HOUR 
            &,floor(values(10))*1000&! WMO BLOCK NUMBER 
            &+floor(values(11))&     ! WMO STATION NUMBER
            &,trim(s)

       dbgfilename=trim(dbgbasename)//"_mfbufr_in_dump.dbz"
       write(COUT,*) modname,subname,"Dump file: ", trim(dbgfilename)
       call array2matrixfile(real(&
            &mFReflVals2dBZ(mfpixval=mfpixworkZ,mfflagval=mfflagwork)&
            &,kind=kindOfReal),&
            &dbgfilename,&
            &nint(values(ioffset1+4))) ! NUMBER OF PIXELS PER COLUMN

       dbgfilename=trim(dbgbasename)//"_mfbufr_in_dump.vr"
       write(COUT,*) modname,subname,"Dump file: ", trim(dbgfilename)
       if(cmc_legacy_wind_encoding)then
          dbgwork(:)=mFVrVals2velocity(mfpixval=mfpixworkV,&
               &mfflagval= mfflagwork,alpha=0.5_JPRB,beta=-59.75_JPRB)
       else
          dbgwork(:)=mFVrVals2velocity(mfpixval=mfpixworkV,&
               &mfflagval=mfflagwork,&
               &alpha=conradZ%cartesian%slices(ielev)%alpha,&
               &beta=conradZ%cartesian%slices(ielev)%beta)
       endif
       call array2matrixfile(&
            &dbgwork,&
            &dbgfilename,&
            &nint(values(ioffset1+4))) ! NUMBER OF PIXELS PER COLUMN
       ! dump Z pixel values, first map RABSI to -1 
       dbgwork(:)=mfpixworkZ(:)
       where(dbgwork == RABSI) dbgwork=-1
       dbgfilename=trim(dbgbasename)//"_mfbufr_in_dump.zpix"
       write(COUT,*) modname,subname,"Dump file: ", trim(dbgfilename)
       call array2matrixfile(dbgwork,dbgfilename,&
            &nint(values(ioffset1+4))) ! NUMBER OF PIXELS PER COLUMN

       ! dump Vr pixel values, first map RABSI to -1 
       dbgwork(:)=mfpixworkV(:)
       where(dbgwork == RABSI) dbgwork=-1
       dbgfilename=trim(dbgbasename)//"_mfbufr_in_dump.vpix"
       write(COUT,*) modname,subname,"Dump file: ", trim(dbgfilename)
       call array2matrixfile(dbgwork,dbgfilename,&
            &nint(values(ioffset1+4))) ! NUMBER OF PIXELS PER COLUMN


       ! dump flag values, split quality and attenuation flags:
       dbgwork(:)=mfflagwork

       ! quality flags
       allocate(dbgqflag(size(dbgwork)))
       dbgqflag(:)=-1
       where(dbgwork /= RABSI) dbgqflag=ibits(nint(dbgwork),0,4) 
       dbgfilename=trim(dbgbasename)//"_mfbufr_in_dump.qflag"
       write(COUT,*) modname,subname,"Dump file: ", trim(dbgfilename)
       call array2matrixfile(int(dbgqflag,kind=kindOfInt),dbgfilename,&
            &nint(values(ioffset1+4))) ! NUMBER OF PIXELS PER COLUMN

       ! attenuation flags
       allocate(dbgattflag(size(dbgwork)))
       dbgattflag(:)=-1
       where(dbgwork /= RABSI) dbgattflag=ibits(nint(dbgwork),4,8) 
       dbgfilename=trim(dbgbasename)//"_mfbufr_in_dump.aflag"
       write(COUT,*) modname,subname,"Dump file: ", trim(dbgfilename)
       call array2matrixfile(int(dbgattflag,kind=kindOfInt),dbgfilename,&
            &nint(values(ioffset1+4))) ! NUMBER OF PIXELS PER COLUMN

       ! dump raw flag values, values in mfwork, map RABSI to -1
       where(dbgwork == RABSI) dbgwork=-1
       dbgfilename=trim(dbgbasename)//"_mfbufr_in_dump.flag"
       write(COUT,*) modname,subname,"Dump file: ", trim(dbgfilename)
       call array2matrixfile(int(dbgwork,kind=kindOfInt),dbgfilename,&
            &nint(values(ioffset1+4))) ! NUMBER OF PIXELS PER COLUMN

       deallocate(dbgwork)      !allocated above
       deallocate(dbgqflag)     !allocated above
       deallocate(dbgattflag)   !allocated above
    endif!debugmode


    if(allocated(mfflagwork)) deallocate(mfflagwork)
    if(allocated(mfpixworkZ)) deallocate(mfpixworkZ)
    if(allocated(mfpixworkV)) deallocate(mfpixworkV)

    if(present(status)) status=STATUSOK
    if(cmcverbosity>=DEBUG)write(COUT,*) modname, subname, "end subroutine"
  end subroutine mfbufr2conradCart


  !> 
  !! Transfer data from polar BUFR values array to polar conrad types.
  !! Only take dBZ values.
  !! @param[in] values array of BUFR values
  !! @param[in] kel elements in each subset
  !! @param[in] tableVersion table version, typically 12
  !! @param[out] conrad Conrad product
  !! @sa mfbufrZ2conradCartZ
  !<
  subroutine mfbufr2conradPolar(values,kel,tableVersion,&
       & originatingCenter,ielev,conradZ,status)
    implicit none
    real(KIND=JPRB),intent(in)    ::values(:)
    !integer,intent(in)            ::nsubsets !< nbr of subsets (ksec3(3)=ksup(6))
    integer,intent(in)            ::kel !< stride of subsets in values
    integer,intent(in)            ::tableVersion !< table version, typically 12
    integer,intent(in)            ::originatingCenter !<orig. center
    integer,intent(in)            ::ielev !< slice index (elevation)
    !> inout: allocated outside
    type(conrad_polar_meta),intent(inout)::conradZ
    integer,intent(out),optional   ::status      !< return value
    character(len=20)::subname ="mfbufrZ2conradPolarZ"

    if(cmcverbosity>=DEBUG)write(COUT,*) modname,subname,&
         &"kel,tableVersion,ielev,conradZ%polar%n_of_slices:",&
         & kel,tableVersion,ielev,conradZ%polar%n_of_slices

    if(tableVersion /= 12)then
       if(cmcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            &"Table version not supported: ", tableVersion,&
            &". Aborting"
       if(present(status)) then
          status=ERRNOTIMPLEMENTED
          return
       else
          stop 1
       endif
    endif

    ! Verify that the input format match the output format
    if(values(1) /= 0._JPRB .and.&! Picture type (0:ppi)
         &values(3) /= 1._JPRB &! 029002 Cartesienne (0) ou polaire (1)
         &) then
       if(cmcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            &"Wrong data format: BUFR file does not contain polar &
            &PPI, although conversion to conrad polar is &
            &requested. Picture type is ",values(1),", &
            &Cartesienne ou polaire is ",values(3),". Aborting."
       if(present(status)) then
          status=ERRLAYOUTINCONSISTENCY
          return
       else
          stop 1
       endif
    endif



    if(present(status)) then
       status=ERRNOTIMPLEMENTED
       return
    else
       if(cmcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            & trim(getStatusMsg(ERRNOTIMPLEMENTED))
       stop 1
    endif
    return
  end subroutine mfbufr2conradPolar

  !> 
  !! Convert conrad dBZ values (0..255) to Meteo-France values (0..80)
  !! (conrad value of 0 means missing data)
  !!
  !! @todo Instead of RABSI, use missing value 80?
  !! @todo What about conrad missing number value?
  !!
  !! @verbatim
  !! u_t=alpha_t*x_t+beta_t [dBZ] for t=MF(mfbufr),CR(conrad)
  !! =>
  !! x_CR = (alpha_MF*x_MF + beta_MF - beta_CR)/alpha_CR
  !! x_MF = (alpha_CR*x_CR + beta_CR - beta_MF)/alpha_MF
  !! @endverbatim
  !!
  !! @NOTE The conrad product supports any dBZ value. It is not
  !! necessarily supported by the Meteo-France format (in BATOR).
  !! Thus, too low or too high values must be checked and truncated.
  !!
  !! The lowest dBZ value supported by the MF format is -10.5 dBZ (x=0)
  !! The highest dBZ value supported by the MF format is 69.5 dBZ (x=80)
  !!
  !! Conversion formula for pixel value to dBZ value:
  !! U=alpha*x+beta [dBZ]  (where the pixel value is x)
  !!
  !! These are hardcodedly assumed in eg. BATOR:
  !! @NOTE These values are not documented in the format
  !! but can be deduced from the explicit conversion table included
  !! in some BUFR files. Currently, this table is not used in BATOR,
  !! and not supported by CONRAD. Thus, the values are hardcoded
  !! here as well...
  !!
  !! @todo Does Meteo-France pixel value of 80 mean 'missing value'?
  !!
  !! @param[in]  buffer conrad array of integer values [0..255]
  !! @param[in]  flags  conrad array of flags
  !! @param[in]  conradalpha Conrad alpha value for pixel to dBZ
  !!  conversion (u=alpha*x+beta [dBZ])
  !! @param[in]  conradbeta Conrad beta value for pixel to dBZ
  !!  conversion (u=alpha*x+beta [dBZ])
  !! @return  real values [0..80]
  !!  
  !<  
  function conradRefl2MFReflVals(buffer,flags,conradalpha,conradbeta)
    implicit none
    integer,intent(in)           ::buffer(:) !< input array
    type(conrad_flags),intent(in)::flags(:)  !< flag values
    !> Conrad alpha value for pixel to dBZ conversion (u=alpha*x+beta
    !! [dBZ])
    real(KIND=JPRB),intent(in)::conradAlpha
    !> Conrad beta value for pixel to dBZ conversion (u=alpha*x+beta
    !! [dBZ])
    real(KIND=JPRB),intent(in)::conradBeta

    real(KIND=JPRB)::conradRefl2MFReflVals(size(buffer))
    !> Pixel threshold for MF flag
    !real(kind=kindOfReal)       ::pixThreshold 

    real(KIND=JPRB),parameter::mfalpha=1.0
    real(KIND=JPRB),parameter::mfbeta=-10.5 

    if(size(buffer) /= size(flags)) stop 9 ! Sanity check

    where(buffer /= imiss)
       conradRefl2MFReflVals = (conradalpha*real(buffer,kind=JPRB)&
            & + conradbeta - mfbeta)/mfalpha
    elsewhere
       conradRefl2MFReflVals = RABSI 
    endwhere

    ! Truncation: Make sure we are withing valid range:
    where(conradRefl2MFReflVals <  0) 
       conradRefl2MFReflVals =  0
    elsewhere(conradRefl2MFReflVals > 80 &
         &.and. conradRefl2MFReflVals /= RABSI) 
       conradRefl2MFReflVals = 80
    endwhere

    ! Clean flags that are out of range:
    where(flags%is_nodata == CTRUE)
       conradRefl2MFReflVals = RABSI 
    endwhere
    return
  end function conradRefl2MFReflVals

  !> 
  !! Convert conrad Vr (radial wind) values (0..255) to Meteo-France
  !! values 
  !! @verbatim
  !! v_t=alpha_t*x_t+beta_t [m/s] for t=MF(mfbufr),CR(conrad)
  !! =>
  !! x_CR = (alpha_MF*x_MF + beta_MF - beta_CR)/alpha_CR
  !! x_MF = (alpha_CR*x_CR + beta_CR - beta_MF)/alpha_MF
  !! @endverbatim
  !!
  !! @NOTE The conrad product supports any Vr value. It is not
  !! necessarily supported by the Meteo-France format (or in BATOR).
  !! Thus, too low or too high values must be checked and truncated.
  !!
  !! Conversion formula for pixel value to Vr value:
  !! V=alpha*x+beta [m/s]  (where the pixel value is x)
  !!
  !! These are hardcodedly assumed in eg. BATOR:
  !! @NOTE These values are not explicitly documented in the format
  !! but can be deduced, however, not unambiguously.
  !! The current "legacy mode" implementation is taken from BATOR in
  !! Harmonie 36h1.3, where the alpha and beta values can be found
  !! hardcoded in bator_decodbufr_mod.F90 line 3059:
  !! @verbatim
  !!    ztwag(iw,4) = vt * 0.5 - 59.75   ! 512 subsets
  !! @endverbatim
  !! 
  !! @NOTE CONRAD uses the  PANT standard (Positive Away, Negative
  !! Towards), while Meteo-France uses NAPT (Negative Away Positive
  !! Towards). The conversion is taken care of in this routine.
  !!
  !! @return  real values >0
  !<  
  function conradVr2MFVrValsX(buffer,flags,&
       & conrad_pix_obs_min,conrad_pix_obs_max,&
       & mf_pix_obs_min,mf_pix_obs_max)
    implicit none
    !> conrad array of integer values 
    integer,intent(in)           ::buffer(:)
    !> conrad array of flags
    type(conrad_flags),intent(in)::flags(:) 

    !> CONRAD min pixelvalue representing an observation
    integer(kind=kindOfInt),intent(in)::conrad_pix_obs_min
    !> CONRAD max pixelvalue representing an observation
    integer(kind=kindOfInt),intent(in)::conrad_pix_obs_max
    !> MF min pixelvalue representing an observation
    integer(kind=kindOfInt),intent(in)::mf_pix_obs_min
    !> MF max pixelvalue representing an observation
    integer(kind=kindOfInt),intent(in)::mf_pix_obs_max

    real(KIND=JPRB)::conradVr2MFVrValsX(size(buffer))

    !> Sign for PANT to NAPT conversion:
    !> sigma=-1 :converting conrad PANT to mf NAPT
    !> sigma=+1 :converting conrad PANT to PANT
    !integer(kind=kindOfInt)::sigma = -1
    real(kind=kindOfReal)  ::sigma = -1.

    real(kind=kindOfReal)  ::cdeltan,csumn ! define as real
    real(kind=kindOfReal)  ::mfdeltan,mfsumn ! define as real

    if(size(buffer) /= size(flags)) stop 9 ! Sanity check

    !! Must convert from conrad PANT (Positive Away, Negative
    !! Towards) to Meteo-France NAPT (Negative Away Positive Towards)
    !! Ie., v_MF = -v_CONRAD     

    !! Conrad:
    !!  - pixval of 0 means no valid wind measurement
    !!  - Range representing observation: [1..255] 
    !! Meteo-France:
    !!  - pixel value of 255 means no valid wind measurement
    !!  - Range representing observation:
    !!     - Legacy wind encoding: [0..239] or [0..240]?
    !!     - New encoding, using conrad alpha,beta: [0..254] 

    !! From the Meteo-France documentation (Google translate):
    !! 0 49 228
    !!  Pixel value for the 240 coded speed levels.
    !!  0 to 240 and 255.
    !!  0 : < -60 m/s
    !!  240 : > 60 m/s
    !! 0 to 240 in steps 0.5 m/s.
    !! 255: missing or Z <3 + noise dB. dB.
    !! The matrix contains only 255 if the radar is not Doppler or if
    !! the texture medium speed 27m/s/km or exceeds the speed Nyquist
    !! after unfolding does not exceed 30 m/s
    !!     


    ! Intermediate variables for readability and implicit cast to real
    ! Conrad values
    cdeltan = conrad_pix_obs_max - conrad_pix_obs_min
    csumn   = conrad_pix_obs_max + conrad_pix_obs_min

    ! Meteo-France values
    mfdeltan = mf_pix_obs_max - mf_pix_obs_min
    mfsumn   = mf_pix_obs_max + mf_pix_obs_min

    ! See appendix of conrad-pres.pdf in doc/ folder for derivation
    where((buffer /= imiss) .and. (buffer /= 0)) 
       ! @TODO Convert to real before dividing, use nint() etc:
       ! Pixel values should be int, thus nint()
       conradVr2MFVrValsX = nint(.5_kindOfReal*mfsumn &
            & +sigma*(mfdeltan/cdeltan)*(buffer-.5_kindOfReal*csumn))
    elsewhere
       conradVr2MFVrValsX = RABSI 
    endwhere

    ! The MF BUFR format doesn't allow for
    ! wind speed > 60 m/s (or more precisely, speeds
    ! exceeding ±60 m/s must be truncated)
    ! This limitation is set by the bufr table
    
    ! Truncation: Make sure we are withing valid range:
    where(conradVr2MFVrValsX < mf_pix_obs_min) 
       conradVr2MFVrValsX =  mf_pix_obs_min
    elsewhere(conradVr2MFVrValsX > mf_pix_obs_max &
         &.and. conradVr2MFVrValsX /= RABSI) 
       conradVr2MFVrValsX = mf_pix_obs_max
    endwhere

    ! Clean pixel values that are out of range/nodata
    where(flags%is_nodata == CTRUE)
       conradVr2MFVrValsX = RABSI 
    endwhere
  end function conradVr2MFVrValsX

!!function conradVr2MFVrValsLEGACY(buffer, flags,&
!!     &conrad_alpha,conrad_beta)
!!  implicit none
!!  !> conrad array of integer values 
!!  integer,intent(in)           ::buffer(:)
!!  !> conrad array of flags
!!  type(conrad_flags),intent(in)::flags(:) 
!!  !> Conrad alpha value for pixel to m/s
!!  !! conversion (u=alpha*x+beta [m/s])
!!  real(KIND=JPRB),intent(in)::conrad_alpha
!!  !> Conrad beta value for pixel to m/s conversion
!!  !! (u=alpha*x+beta [m/s])
!!  real(KIND=JPRB),intent(in)::conrad_beta
!!
!!  real(KIND=JPRB)::conradVr2MFVrValsLEGACY(size(buffer))
!!
!!  !> MF alpha value for pixel to m/s conversion
!!  !! (u=alpha*x+beta [m/s])
!!  real(KIND=JPRB)::mfalpha
!!  !> MF beta value for pixel to m/s conversion
!!  !! (u=alpha*x+beta [m/s])
!!  real(KIND=JPRB)::mfbeta
!!
!!  if(size(buffer) /= size(flags)) stop 9 ! Sanity check
!!
!!  mfalpha = 0.5
!!  mfbeta  = -59.75
!!  where((buffer /= imiss) .and. (buffer /= 0)) 
!!     conradVr2MFVrValsLEGACY = (-conrad_alpha*real(buffer,kind=JPRB)&
!!          & - conrad_beta - mfbeta)/mfalpha
!!  elsewhere
!!     conradVr2MFVrValsLEGACY = RABSI 
!!  endwhere
!!  ! Truncation: Make sure we are withing valid range:
!!  ! @todo Not sure what is the valid range for radial winds in the
!!  ! Meteo-France format, guessing -59.75..59.75 m/s, giving a cutoff
!!  ! value for the pixelvalue at 239
!!  where(conradVr2MFVrValsLEGACY <  0) 
!!     conradVr2MFVrValsLEGACY =  0
!!  elsewhere(conradVr2MFVrValsLEGACY > 239 &
!!       &.and. conradVr2MFVrValsLEGACY /= RABSI) 
!!     conradVr2MFVrValsLEGACY = 239
!!  endwhere
!!
!!  ! Clean pixel values that are out of range/nodata
!!  where(flags%is_nodata == CTRUE)
!!     conradVr2MFVrValsLEGACY = RABSI 
!!  endwhere
!!
!!end function conradVr2MFVrValsLEGACY
!!


  !> 
  !! Convert Conrad pixel and flag values to
  !!  Meteo-France flag values
  !!  
  !! Google translate of French  documentation on the matter:
  !!  The descriptor type 0 49 227 has the following values:
  !!
  !! @verbatim
  !!  0 Niveau < bruit + 3 dB.
  !!    Level <+ 3 dB noise.
  !!  1 Z < echo fixe de la carte statique + 5 dB.
  !!    Z <clutter of static map + 5 dB.
  !!  2 Z > echo fixe de la carte statique + 5 dB et faible sigma
  !!    Z> clutter of static map + 5 dB and low sigma
  !!  3 Code Qualite 1 ou 2 a moins de 1km.
  !!    Quality code 1 or 2 to less than 1km.
  !!  4 echo de ciel clair
  !!    echo clear sky
  !!  5 Coucher ou lever de soleil. Signaux a faibles rohv : leurres militaires, echos de mer. Pixels isoles.
  !!    Sunset or sunrise. Rohv low signals: military lures, sea echoes isolated pixels.
  !!  6 echo de mer detecte par gradient vertical et par texture de Z.
  !!    sea echo detected by the vertical gradient and texture Z.
  !!  7 Bruine  (non utilise en 2009)
  !!    Drizzle (Not used in 2009)
  !!  8 Pluie Rain
  !!  9 grosses gouttes (non utilise en 2009)
  !!    large drops (not used in 2009)
  !! 10 pluie/grele (non utilise en 2009)
  !!    rain / hail (not used in 2009)
  !! 11 Gresil (non utilise en 2009)
  !!    Sleet (not used in 2008)
  !! 12 Grele (non utilise en 2009)
  !!    Hail (not used in 2009)
  !! 13 neige seche (non utilise en 2009)
  !!    dry snow (not used in 2009)
  !! 14 neige mouillee (non utilise en 2009)
  !!    slush (not used in 2009)
  !! 15 Cristaux (non utilise en 2009)
  !!    Crystals (not used in 2009)
  !! @endverbatim
  !!
  !!
  !! @param   buffer Conrad buffer value(s)
  !! @param   flag  Conrad flag value(s)
  !! @return   Meteo-France flag bit value(s)
  !<
  function conrad2MFFlagVal(buffer,flag)
    implicit none
    integer(kind=kindOfInt),intent(in)::buffer(:)
    type(conrad_flags),intent(in)     ::flag(:)

    integer::iflag(size(flag)) !< full 8 bit flag
    integer::iQualityFlag(size(flag)) !< quality flag (4 first bits)
    integer::iAttFlag(size(flag)) !< attenuation flag (4 last bits)

    real(KIND=JPRB)::conrad2MFFlagVal(size(flag))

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
    ! cmnt: conradpix2mfflag, see also mfflag2conradpix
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
    !! See also MF2CONRADFlagVal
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
       conrad2MFFlagVal= iflag! implicit cast
    elsewhere
       conrad2MFFlagVal= RABSI
    endwhere

    ! Clean out flag values outside range:
    where(flag%is_nodata == CTRUE) conrad2MFFlagVal= RABSI

    return
  end function conrad2MFFlagVal

  !> 
  !! @brief Convert Meteo-France dBZ values [0..80] and MF flag values
  !! to conrad values [0..255]
  !!
  !! @verbatim
  !! u_t=alpha_t*x_t+beta_t [dBZ] for t=MF(mfbufr),CR(conrad)
  !! u_MF = u_CR
  !! =>
  !! x_CR = (alpha_MF*x_MF + beta_MF - beta_CR)/alpha_CR
  !! x_MF = (alpha_CR*x_CR + beta_CR - beta_MF)/alpha_MF
  !! @endverbatim
  !!
  !! @param MFpix  array of real values [0..80]
  !! @param MFflag Meteo-France 8 bit flag 
  !! @param conradalpha alpha value
  !! @param conradbeta beta value
  !! @param out array  of integer values [0..255]
  !! 
  !<  
  function MF2CONRADReflVals(&
       &MFpix,MFflag,conradalpha,conradbeta)
    implicit none
    real(kind=JPRB),intent(in)::MFpix(:) !< Meteo-France pixel value
    real(kind=JPRB),intent(in)::MFflag(:) !<  Meteo-France flag value
    !> Conrad alpha value for pixel to dBZ conversion (u=alpha*x+beta
    !! [dBZ])
    real(KIND=JPRB),intent(in)::conradAlpha
    !> Conrad beta value for pixel to dBZ conversion (u=alpha*x+beta
    !! [dBZ])
    real(KIND=JPRB),intent(in)::conradBeta

    integer(kind=kindOfInt)::MF2CONRADReflVals(size(MFpix))

    !integer,parameter::mfmax=80  !< max val for meteo-fr, min=0
    !integer,parameter::conradmax=255 !< max val for conrad, min=1

    !> Conversion formula for pixel value to dBZ value:
    !> U=alpha*x+beta [dBZ]  (where the pixel value is x)
    !> These are hardcodedly assumed in eg. BATOR:
    !> @NOTE These values are not documented in the format
    !> but can be deduced from the explicit conversion table included
    !> in some BUFR files.
    real(KIND=JPRB),parameter::mfalpha=1.0
    real(KIND=JPRB),parameter::mfbeta=-10.5 

    if(size(MFpix) /= size(MFflag)) stop 9 ! Sanity check

    where(MFpix /= RABSI)       ! MF missing number indicator
       MF2CONRADReflVals = nint((mfalpha*MFpix&
            & + mfbeta - conradbeta)/conradalpha)
    elsewhere
       MF2CONRADReflVals=imiss ! conrad missing nbr indictr
    endwhere

    ! Clean out conrad pixel values based on Meteo-France flag values:
    ! cmnt: mfflag2conradpix, see also conradpix2mfflag
    ! @warning This conversion is probably not exact, ie. MF flag 0
    ! doesn't unambiguously correspond to conrad pixel value 0.
    where( (getMFQualityFlag(MFflag) == 0) .and. &
         & (MF2CONRADReflVals /=imiss) ) 
       MF2CONRADReflVals= 0
    endwhere

    return
  end function MF2CONRADReflVals

  !> 
  !! @brief Convert Meteo-France Vr values [0..254] 
  !! to conrad values [0..255]
  !!
  !! @verbatim
  !! u_t=alpha_t*x_t+beta_t [m/s] for t=MF(mfbufr),CR(conrad)
  !! u_MF = -u_CR
  !! @endverbatim
  !!
  !! @param MFpix  array of real values [0..254]
  !! @param MFflag Meteo-France 8 bit flag 
  !! @param conradalpha alpha value
  !! @param conradbeta beta value
  !! @param out array  of integer values [0..255]
  !! 
  !<  
  function MF2CONRADVrVals(&
       & MFpix,MFflag,&
       & conrad_pix_obs_min,conrad_pix_obs_max,&
       & mf_pix_obs_min,mf_pix_obs_max)
    implicit none
    real(kind=JPRB),intent(in)::MFpix(:)  !< Meteo-France pixel value
    real(kind=JPRB),intent(in)::MFflag(:) !< Meteo-France flag value
    !> CONRAD min pixelvalue representing an observation
    integer(kind=kindOfInt),intent(in)::conrad_pix_obs_min
    !> CONRAD max pixelvalue representing an observation
    integer(kind=kindOfInt),intent(in)::conrad_pix_obs_max
    !> MF min pixelvalue representing an observation
    integer(kind=kindOfInt),intent(in)::mf_pix_obs_min
    !> MF max pixelvalue representing an observation
    integer(kind=kindOfInt),intent(in)::mf_pix_obs_max

    integer(kind=kindOfInt)::MF2CONRADVrVals(size(MFpix))

    !> Sign for PANT to NAPT conversion:
    !> sigma=-1 :converting conrad PANT to mf NAPT
    !> sigma=+1 :converting conrad PANT to PANT
    !integer(kind=kindOfInt)::sigma = -1
    real(kind=kindOfReal)  ::sigma = -1.

    real(kind=kindOfReal)  ::cdeltan,csumn ! define as real
    real(kind=kindOfReal)  ::mfdeltan,mfsumn ! define as real


    if(size(MFpix) /= size(MFflag)) stop 9 ! Sanity check

    !! Must convert from conrad PANT (Positive Away, Negative
    !! Towards) to Meteo-France NAPT (Negative Away Positive Towards)
    !! Ie., v_MF = -v_CONRAD     

    !! Conrad:
    !!  - pixval of 0 means no valid wind measurement
    !!  - Range representing observation: [1..255] 
    !! Meteo-France:
    !!  - pixel value of 255 means no valid wind measurement
    !!  - Range representing observation:
    !!     - Legacy wind encoding: [0..239] or [0..240]?
    !!     - New encoding, using conrad alpha,beta: [0..254] 

    !! From the Meteo-France documentation (Google translate):
    !! 0 49 228
    !!  Pixel value for the 240 coded speed levels.
    !!  0 to 240 and 255.
    !!  0 : < -60 m/s
    !!  240 : > 60 m/s
    !! 0 to 240 in steps 0.5 m/s.
    !! 255: missing or Z <3 + noise dB. dB.
    !! The matrix contains only 255 if the radar is not Doppler or if
    !! the texture medium speed 27m/s/km or exceeds the speed Nyquist
    !! after unfolding does not exceed 30 m/s
    !!     


    ! Intermediate variables for readability and implicit cast to real
    ! Conrad values
    cdeltan = conrad_pix_obs_max - conrad_pix_obs_min
    csumn   = conrad_pix_obs_max + conrad_pix_obs_min

    ! Meteo-France values
    mfdeltan = mf_pix_obs_max - mf_pix_obs_min
    mfsumn   = mf_pix_obs_max + mf_pix_obs_min

    ! See appendix of conrad-pres.pdf in doc/ folder for derivation
    where(MFpix /= RABSI)       ! MF missing number indicator
       MF2CONRADVrVals = nint(.5_kindOfReal*csumn &
            & +sigma*(cdeltan/mfdeltan)*(MFpix-.5_kindOfReal*mfsumn))
    elsewhere
       MF2CONRADVrVals = imiss ! conrad missing nbr indictr
    endwhere

    ! Clean out conrad pixel values based on Meteo-France flag values:
    ! cmnt: mfflag2conradpix, see also conradpix2mfflag
    ! @warning This conversion is probably not exact, ie. MF flag 0
    ! doesn't unambiguously correspond to conrad pixel value 0.
    where( (getMFQualityFlag(MFflag) == 0) .and. &
         & (MF2CONRADVrVals /=imiss) ) 
       MF2CONRADVrVals= 0
    endwhere

    return
  end function MF2CONRADVrVals




  !> 
  !! Convert Meteo-France flag values to conrad flag values
  !! @return   conrad flag struct: type(conrad_flags) 
  !<
  function MF2CONRADFlagVal(MFpix,MFflag)
    implicit none
    real(KIND=JPRB),intent(in) ::MFpix(:)!< Meteo-France pixel value
    real(KIND=JPRB),intent(in) ::MFflag(:)!< Meteo-France flag value

    type(conrad_flags)::MF2CONRADFlagVal(size(MFpix))

    integer::iflag(size(MFpix)) !< full 8 bit flag
    integer::iQualityFlag(size(MFpix)) !< quality flag (4 first bits)
    integer::iAttFlag(size(MFpix)) !< attenuation flag (4 last bits)

    if(size(MFpix) /= size(MFflag)) stop 9 ! Sanity check

    ! Catch cases where flag is unset or invalid:
    !! 8 bits gives 2^8-1=255
    where(MFflag > 255 .or. MFflag < 0) 
       ! What to do? 
       !MF2CONRADFlagVal = CUNSET
       ! Nothing
    elsewhere
       iflag        = nint(MFflag)
       iQualityFlag = ibits(iflag,0,4)
       iAttFlag     = ibits(iflag,4,8)

       !@todo Write correct conversion formula

       where(iQualityFlag == 0)
          ! iQualityFlag=0 should be coded as conrad pixel value 0
          !MF2CONRADFlagVal%is_noecho = CTRUE
       elsewhere(iQualityFlag == 1) 
          !@warning Wrong flag used for groundclutter:
          MF2CONRADFlagVal%is_otherclutter = CTRUE
       elsewhere(iQualityFlag == 2) 
          !@warning Wrong flag used for groundclutter:
          MF2CONRADFlagVal%is_otherclutter = CTRUE
       elsewhere(iQualityFlag == 3) 
          !@warning Wrong flag used for groundclutter:
          MF2CONRADFlagVal%is_otherclutter = CTRUE
       elsewhere(iQualityFlag == 4) 
          !@warning Wrong flag used for clear sky:
          MF2CONRADFlagVal%is_otherclutter = CTRUE
       elsewhere(iQualityFlag == 5) 
          MF2CONRADFlagVal%is_otherclutter = CTRUE
       elsewhere(iQualityFlag == 6) 
          MF2CONRADFlagVal%is_seaclutter   = CTRUE
       elsewhere(iQualityFlag == 7) 
          MF2CONRADFlagVal%is_drizzle      = CTRUE
       elsewhere(iQualityFlag == 8) 
          MF2CONRADFlagVal%is_rain         = CTRUE
       elsewhere(iQualityFlag == 9) 
          MF2CONRADFlagVal%is_largedrops   = CTRUE
       elsewhere(iQualityFlag == 10) 
          MF2CONRADFlagVal%is_rainhail     = CTRUE
       elsewhere(iQualityFlag == 11) 
          MF2CONRADFlagVal%is_sleet        = CTRUE
       elsewhere(iQualityFlag == 12) 
          MF2CONRADFlagVal%is_hail         = CTRUE
       elsewhere(iQualityFlag == 13) 
          MF2CONRADFlagVal%is_drysnow      = CTRUE
       elsewhere(iQualityFlag == 14) 
          MF2CONRADFlagVal%is_slush        = CTRUE
       elsewhere(iQualityFlag == 15) 
          MF2CONRADFlagVal%is_crystals     = CTRUE
       elsewhere
          ! Should NEVER occur
          MF2CONRADFlagVal%is_crystals     = CUNSET
       endwhere

       
       ! Clean other flags/explicitly set to false
       where(iQualityFlag >= 7 .and. iQualityFlag <= 15) 
          ! Classification set above
          MF2CONRADFlagVal%is_nodata = CFALSE
          MF2CONRADFlagVal%is_seaclutter = CFALSE
       endwhere


       ! Attenuation flag:
       ! Meteo-France blockage is given in dB from a lookup table,
       ! excerpt:
       ! iAttFlag = 0    => zero blockage
       ! iAttFlag = 1    => attenuated 0-1 dB
       ! iAttFlag = 2    => attenuated 1-2 dB
       ! ...
       ! iAttFlag = 7    => attenuated 7-9 dB
       ! ...
       ! iAttFlag =14    => attenuated 24-27 dB
       ! iAttFlag =15    => attenuated > 27 dB

       !! This code is commented out, since is_blocked doesn't translate
       !! to MF attenuation flag. Beam blockage is not the same as
       !! attenuation in the atmosphere. (discussed on meeting in Oslo
       !! in November 2011, MartinG)
       !! See also conrad2MFFlagVal
       !!where(iAttFlag > 0) 
       !!   MF2CONRADFlagVal%is_blocked      = CTRUE
       !!   !@warning wrong conversion
       !!   MF2CONRADFlagVal%block_percent = &
       !!        &int((real(iAttFlag)/15.)*100.,kind=kindOfInt)
       !!elsewhere
       !!   MF2CONRADFlagVal%is_blocked      = CFALSE
       !!endwhere
       
    endwhere ! MFflag in valid range
    
    ! Finally, set conrad flag based on Meteo-France pixel value
    ! @todo conversion of MF pixelval to conrad flag is maybe not
    ! stringent enough - could we have a missing pixel value and
    ! still have "clear sky echo"? If so, this conversion fails
    ! (MartinG)
    where(MFpix == RABSI) MF2CONRADFlagVal%is_nodata= CTRUE
    
    return
  end function MF2CONRADFlagVal




  ! ------------------------------------------------------------------
  ! Section 2 Helper functions
  ! ------------------------------------------------------------------


  ! ------------------------------------------------------------------
  ! Section 2.1 Conversion to physical values 
  ! ------------------------------------------------------------------


  !> 
  !! Convert MFbufr Z pixel values (0..80) to dBZ values
  !! Note: Assumes fixed values for gain and offset:
  !! alpha=1.0, beta=-10.5
  !! @return  real dBZ values
  !<  
  function mFReflVals2dBZ(mfpixval,mfflagval)
    implicit none
    real(kind=JPRB),intent(in)::mfpixval(:) !< Meteo-France BUFR data values [0..80]
    real(kind=JPRB),intent(in)::mfflagval(:) !< Meteo-France flag values
    real(KIND=kindOfReal)::mFReflVals2dBZ(size(mfpixval))
    !> Conversion formula for pixel value to dBZ value:
    !> U=alpha*x+beta [dBZ]  (where the pixel value is x)
    !> These are hardcodedly assumed in eg. BATOR:
    !> @NOTE These values are not documented in the format
    !> but can be deduced from the explicit conversion table included
    !> in some BUFR files.
    real(KIND=JPRB),parameter::mfalpha=1.0
    real(KIND=JPRB),parameter::mfbeta=-10.5 

    if(size(mfpixval) /= size(mfflagval)) stop 9 ! Sanity check

    where(mfpixval /= RABSI)    ! MF missing number indicator
       mFReflVals2dBZ = mfpixval*mfalpha + mfbeta
    elsewhere
       mFReflVals2dBZ = 200.    ! @TODO Better value here
    endwhere

    ! Check flag, and possibly reset value:
    ! @TODO Do something sane here
    !if (mfflagval == 0)mFReflVals2dBZ=!keep current value
    where(getMFQualityFlag(mfflagval) == 1.)mFReflVals2dBZ=-101.
    where(getMFQualityFlag(mfflagval) == 2.)mFReflVals2dBZ=-102.
    where(getMFQualityFlag(mfflagval) == 3.)mFReflVals2dBZ=-103.
    !where(getMFQualityFlag(mfflagval == 4.)mFReflVals2dBZ=!keep current value
    where(getMFQualityFlag(mfflagval) == 5.)mFReflVals2dBZ=-105.
    where(getMFQualityFlag(mfflagval) == 6.)mFReflVals2dBZ=-106.
    return
  end function mFReflVals2dBZ

  ! ------------------------------------------------------------------
  ! Section 1.2.1 MFBUFR2CONRAD conversion subroutines 
  ! ------------------------------------------------------------------

  !> 
  !! Convert MFbufr Vr pixel values to m/s values
  !! @return  real Vr values [m/s]
  !<  
  function mFVrVals2velocity(mfpixval,&
       &mfflagval,alpha,beta)
    implicit none
    real(kind=JPRB),intent(in)::mfpixval(:) !< Meteo-France BUFR data values
    real(kind=JPRB),intent(in)::mfflagval(:) !< Meteo-France flag values
    real(kind=JPRB),intent(in)::alpha        !< alpha value (gain)
    real(kind=JPRB),intent(in)::beta         !< beta value (offset)

    real(KIND=kindOfReal)::mFVrVals2velocity(size(mfpixval))

    if(size(mfpixval) /= size(mfflagval)) stop 9 ! Sanity check

    where(mfpixval /= RABSI)    ! MF missing number indicator
       mFVrVals2velocity = mfpixval*alpha + beta
    elsewhere
       mFVrVals2velocity = 100. ! @TODO Better value here
    endwhere

    ! Check flag, and possibly reset value:
    ! @TODO Do something sane here
    !where(mfflagval == 0)mFVrVals2velocity=!keep current value
    where(getMFQualityFlag(mfflagval) == 1.)mFVrVals2velocity=-101.
    where(getMFQualityFlag(mfflagval) == 2.)mFVrVals2velocity=-102.
    where(getMFQualityFlag(mfflagval) == 3.)mFVrVals2velocity=-103.
    !where(getMFQualityFlag(mfflagval == 4.)mFVrVals2velocity=!keep current value
    where(getMFQualityFlag(mfflagval) == 5.)mFVrVals2velocity=-105.
    where(getMFQualityFlag(mfflagval) == 6.)mFVrVals2velocity=-106.
    return
  end function mFVrVals2velocity

  
  ! ------------------------------------------------------------------
  ! Section 2.2 get/set functions
  ! ------------------------------------------------------------------

  !> 
  !! Routine for setting the quality part of the combined
  !! Meteo-France 8 bit flag.
  !! 
  !! @warning Untested. Should also have an interface to give scalar
  !! flag value for the whole array.
  !! 
  !! @param MFFlagVal 8 bit MF flag value
  !! @param flag Flag value, int [0..15]
  !! 
  !! @return 
  !<
  function setMFQualityFlag(MFFlagVal,flag)
    real(KIND=JPRB),intent(in) ::MFFlagVal(:)
    integer,intent(in)         ::flag(:)

    real(KIND=JPRB)::setMFQualityFlag(size(MFFlagVal))

    integer::iflag(size(flag)) !< full 8 bit flag
    integer::iQualityFlag(size(flag)) !< quality flag (4 first bits)
    integer::iAttFlag(size(flag)) !< attenuation flag (4 last bits)

    if(size(MFFlagVal) /= size(flag)) stop 9 ! Sanity check

    ! Catch cases where flag is unset or invalid:
    !! 8 bits gives 2^8-1=255
    where(MFFlagVal > 255 .or. MFFlagVal < 0)     
       ! nothing
    elsewhere
       ! Get flag in integer form
       iflag        = nint(mFFlagVal)
       ! Split flag
       iQualityFlag = ibits(iflag,0,4)
       iAttFlag     = ibits(iflag,4,8)
       ! Set flag
       iQualityFlag = flag
       ! Combine flag
       iflag=(ishft(iAttFlag,4)+ishft(iQualityFlag,0))
       
       setMFQualityFlag=real(iflag,kind=JPRB)
    endwhere
    return
  end function setMFQualityFlag

  !> 
  !! Routine for setting the attenuation part of the combined
  !! Meteo-France 8 bit flag.
  !! 
  !! @warning Untested. Should also have an interface to give scalar
  !! flag value for the whole array.
  !! 
  !! @param MFFlagVal 8 bit MF flag value
  !! @param flag Flag value, int [0..15]
  !! 
  !! @return 
  !<
  function setMFAttenuationFlag(MFFlagVal,flag)
    real(KIND=JPRB),intent(in) ::MFFlagVal(:)
    integer,intent(in)         ::flag(:)

    real(KIND=JPRB)::setMFAttenuationFlag(size(MFFlagVal))

    integer::iflag(size(flag)) !< full 8 bit flag
    integer::iQualityFlag(size(flag)) !< quality flag (4 first bits)
    integer::iAttFlag(size(flag)) !< attenuation flag (4 last bits)

    if(size(MFFlagVal) /= size(flag)) stop 9 ! Sanity check

    ! Catch cases where flag is unset or invalid:
    !! 8 bits gives 2^8-1=255
    where(MFFlagVal > 255 .or. MFFlagVal < 0)     
       ! nothing
    elsewhere
       ! Get flag in integer form
       iflag        = nint(mFFlagVal)
       ! Split flag
       iQualityFlag = ibits(iflag,0,4)
       iAttFlag     = ibits(iflag,4,8)
       ! Set flag
       iAttFlag = flag
       ! Combine flag
       iflag=(ishft(iAttFlag,4)+ishft(iQualityFlag,0))
       
       setMFAttenuationFlag= real(iflag,kind=JPRB)
    endwhere
    return 
  end function setMFAttenuationFlag

  !> 
  !! Return quality flag part of Meteo-France status flag
  !! @param mFFlagVal Meteo-France flag values
  !! @return   
  !<
  function getMFQualityFlag(mFFlagVal)
    implicit none
    real(KIND=JPRB),intent(in) ::MFFlagVal(:)

    real(KIND=JPRB)::getMFQualityFlag(size(MFFlagVal))

    integer::iflag(size(MFFlagVal)) !< full 8 bit flag
    integer::iQualityFlag(size(MFFlagVal)) !< quality flag (4 first bits)
    integer::iAttFlag(size(MFFlagVal)) !< attenuation flag (4 last bits)

    ! Catch cases where flag is unset or invalid:
    !! 8 bits gives 2^8-1=255
    where(mFFlagVal > 255 .or. mFFlagVal < 0) 
       getMFQualityFlag=RABSI
    elsewhere
       iflag        = nint(mFFlagVal)
       iQualityFlag = ibits(iflag,0,4)
       iAttFlag     = ibits(iflag,4,8)
       getMFQualityFlag=iQualityFlag
    endwhere
    return
  end function getMFQualityFlag

  !> 
  !! Return quality flag part of Meteo-France status flag
  !! @param mFFlagVal Meteo-France flag values
  !! @return   
  !<
  function getMFAttenuationFlag(mFFlagVal)
    implicit none
    real(KIND=JPRB),intent(in) ::MFFlagVal(:)
    real(KIND=JPRB)::  getMFAttenuationFlag(size(MFFlagVal))

    integer::iflag(size(MFFlagVal)) !< full 8 bit flag
    integer::iQualityFlag(size(MFFlagVal)) !< quality flag (4 first bits)
    integer::iAttFlag(size(MFFlagVal)) !< attenuation flag (4 last bits)

    ! Catch cases where flag is unset or invalid:
    !! 8 bits gives 2^8-1=255
    where(mFFlagVal > 255 .or. mFFlagVal < 0) 
       getMFAttenuationFlag=RABSI
    elsewhere
       iflag        = nint(mFFlagVal)
       iQualityFlag = ibits(iflag,0,4)
       iAttFlag     = ibits(iflag,4,8)
       getMFAttenuationFlag=iAttFlag
    endwhere
    return
  end function getMFAttenuationFlag


  !> 
  !! Return nearest integer equal or greater than n, that is
  !! divisible by 8.
  !! Eg.: [1..8] -> 8, [9..16] -> 16, etc
  !! 
  !! @param[in] n input integer number
  !! 
  !! @return n or if (mod(n,8) > 0) then n-mod(n,8)+8
  !<
  integer function getNearest8up(n)
    integer,intent(in)::n
    getNearest8up=n
    if (mod(n,8) > 0) getNearest8up=n-mod(n,8)+8
    return
  end function getNearest8up

  !> 
  !! Get data offsets in values array
  !! In accordance with modset for bator_decodbufr_mod.F90 in Harmonie
  !! (not Harmonie 35h1)
  !! @verbatim
  !!
  !!         |---59--|60
  !! Values: |header1|delayedReplFactors1|data:1 2 3, 1 2 3, ...|
  !! 
  !!         |---23--|
  !!         |header2|delayedReplFactors2|reflHeader|
  !! 
  !!         |delayedReplFactors3|..|extendedDelayedReplFactors1|
  !! 
  !!         |extendedDelayedReplFactors2|data:1 2 3, 1 2 3, ...|
  !! 
  !! @endverbatim
  !! 
  !! 
  !! Delayed description replication factor is in values(60), ie
  !! the number of subsets.
  !! The following subsets have 3 values:
  !! @verbatim
  !!   1 ANTENNA ELEVATION
  !!   2 PORTEE DE DEBUT DE TRAITEMENT D'UN SITE 
  !!   3 PORTEE DE FIN DE TRAITEMENT D'UN SITE 
  !! @endverbatim
  !! 
  !! The extended delayed replication subsets (?) also have 3 values:
  !! @verbatim
  !!   1 PIXEL VALUE (8 BITS) 
  !!   2 STATUT DE LA DONNEE DANS LES FICHIERS POUR LA PREVISION NUMERIQ 
  !!   3 CODE VITESSE RADIALE (8 BITS) 
  !! @endverbatim
  !! 
  !! @verbatim
  !! delayedReplFactors1 is at 60
  !! delayedReplFactors2 is at ioffset1+24 if tableVersion=12
  !! delayedReplFactors3 is at ioffset2+13 if tableVersion=12
  !! extendedDelayedReplFactors1 is at ioffset3+1
  !! extendedDelayedReplFactors2 is at ioffset3+2
  !! @endverbatim
  !!
  !! dBZ,flag and radial wind data starts at ioffset4+1 
  !! These are 512 chunks of 3.
  !!
  !! Advection data starts at ioffset5+1
  !! These are 256 chunks of 2.
  !!
  !! Last data is at ioffset6
  !! 
  !! @param[in]  values values array from BUFR
  !! @param[in]  tableVersion Version of local BUFR table
  !! @param[out] ioffset1 offset to end of header2. header2(1)=values(ioffset1+1)
  !! @param[out] ioffset2 offset to end of reflHeader
  !! @param[out] ioffset3 delayed desc.repl.factor at ioffset3+1 and
  !!  ioffset3+2
  !! @param[out] ioffset4 delayed desc.repl.factor at ioffset4
  !! =ioffset3+2
  !!
  !! ioffset5 delayed desc.repl.factor at ioffset5
  !! ioffset6 end index of values array
  !!
  !<
  subroutine getOffsets(values, tableVersion, ioffset1, ioffset2, ioffset3&
       &,ioffset4,ioff5,ioff6)
    implicit none
    real(KIND=JPRB),intent(in)   ::values(:)
    !integer,intent(in)          ::ksec1(:)
    integer,intent(in)           ::tableVersion
    integer,intent(out)          ::ioffset1,ioffset2,ioffset3
    integer,intent(out)          ::ioffset4
    integer,optional,intent(out) ::ioff5,ioff6

    integer                      ::ioffset0,ioffset1b,ioffset5,ioffset6
    integer                      ::ioffset2b

    character(len=12)::subname ="getOffsets"

    ioffset0=60                 !First delayed desc.repl.factor

    ! In accordance with modset of bator_decodbufr_mod.F90:
    ioffset1 = 60 + nint(values(60)) * 3
    ioffset1b=ioffset1+24       !Second delayed desc.repl.factor

    if (tableVersion >= 12) then
       ioffset2 = ioffset1 + 24 + nint(values(ioffset1+24)) * 1
       ioffset3 = ioffset2 + 13 + nint(values(ioffset2+13)) * 1
    else
       ioffset2 = ioffset1 + 26 + nint(values(ioffset1+26)) * 1
       ioffset3 = ioffset2 + 10 + nint(values(ioffset2+10)) * 3
    endif

    !ioffset2b = ioffset2  + sizeOfHeader3
    ioffset2b = ioffset2  + 13

    !ioff=ioffset3+2
    ioffset4=ioffset3+2         !right before dBZ,flag,Vr


    !ioffset5=ioffset4+512*3
    ioffset5=ioffset4+nint(values(ioffset4))*3+1 ! right before adv.

    !ioffset6=ioffset5+256*2
    ioffset6=ioffset5+nint(values(ioffset5))*2 !end index

    if(present(ioff5)) ioff5 = ioffset5
    if(present(ioff6)) ioff6 = ioffset6

    if(cmcverbosity>=DEBUG) then
       write(COUT,'(1X,A,A,A,6I5)') modname,subname,"getOffsets:",ioffset1,ioffset2,&
            &ioffset3,ioffset4,ioffset5,ioffset6
       write(COUT,*)modname,subname,"ioffset1b=",ioffset1b
       write(COUT,*)modname,subname,"ioffset2b=",ioffset2b
    endif

    !@todo find out what to do with elevation and doppler in this case:
    if (tableVersion < 12) then
       write(CERR,*)modname,subname,&
            & "tableVersion < 12, dunno what to do."
       stop 1
    endif
  end subroutine getOffsets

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
       if(cmcverbosity>=WARN)write(CWRN,*) modname,subname,&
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
       if(cmcverbosity>=WARN)write(CWRN,*) modname,subname,&
            &"Country code for for center id ",centerId, &
            &" not known,&
            & please implement it in&
            & conrad_proradxml_workarounds.F90"
       status = WARNGENERAL
       return
    end select
  end function getCountryCodeFromCenterId

!!$  !> 
!!$  !! Returns alpha value based on beta (implicitly given
!!$  !! CONRAD_OBS_N_MAX, CONRAD_OBS_N_MIN) for the radial wind
!!$  !! product (Vr). It is assumed that Vmin = - Vmax.
!!$  !! Derivation in doc/conrad-pres.pdf
!!$  !! @param beta beta value (offset)
!!$  !! 
!!$  !! @return alpha
!!$  !! @see CONRAD_OBS_N_MAX, CONRAD_OBS_N_MIN
!!$  !<
!!$  function getVrAlphaFromBeta(beta)
!!$    real(kind=kindOfReal)::beta
!!$    real(kind=kindOfReal)::getVrAlphaFromBeta
!!$    getVrAlphaFromBeta = -2.*beta/real(CONRAD_OBS_N_MAX+CONRAD_OBS_N_MIN)
!!$  end function getVrAlphaFromBeta

!!$  !> 
!!$  !! Returns alpha value based on Vmax (implicitly given
!!$  !! CONRAD_OBS_N_MAX, CONRAD_OBS_N_MIN) for the radial wind
!!$  !! product (Vr). It is assumed that Vmin = - Vmax.
!!$  !! Derivation in doc/conrad-pres.pdf
!!$  !! @param vmax maximum value that can be coded
!!$  !! @return alpha
!!$  !! @see CONRAD_OBS_N_MAX, CONRAD_OBS_N_MIN
!!$  !! 
!!$  !<
!!$  function getVrAlphaFromVmax(vmax)
!!$    real(kind=kindOfReal)::vmax
!!$    real(kind=kindOfReal)::getVrAlphaFromVmax
!!$    if(vmax <= 0) then
!!$       write(CERR,*) "getVrAlphaFromVmax: vmax <= 0"  
!!$       stop 1
!!$    endif
!!$    getVrAlphaFromVmax = 2.*vmax/real(CONRAD_OBS_N_MAX-CONRAD_OBS_N_MIN)
!!$    return
!!$  end function getVrAlphaFromVmax

!!$  !> 
!!$  !! Returns beta value based on Vmax (implicitly given
!!$  !! CONRAD_OBS_N_MAX, CONRAD_OBS_N_MIN) for the radial wind
!!$  !! product (Vr). It is assumed that Vmin = - Vmax.
!!$  !! Derivation in doc/conrad-pres.pdf
!!$  !! @param vmax maximum value that can be coded
!!$  !! @return beta
!!$  !! @see CONRAD_OBS_N_MAX, CONRAD_OBS_N_MIN
!!$  !! 
!!$  !<
!!$  function getVrVmaxFromBeta(beta)
!!$    real(kind=kindOfReal)::beta
!!$    real(kind=kindOfReal)::getVrVmaxFromBeta
!!$
!!$    getVrVmaxFromBeta = -(real(CONRAD_OBS_N_MAX-CONRAD_OBS_N_MIN)/&
!!$         &real(CONRAD_OBS_N_MAX+CONRAD_OBS_N_MIN))*beta
!!$    if(getVrVmaxFromBeta <= 0) then
!!$       write(CERR,*) "getVrVmaxFromBeta: getVrVmaxFromBeta <= 0"
!!$       stop 1
!!$    endif
!!$  end function getVrVmaxFromBeta

!!$  !> 
!!$  !! Returns alpha value based on Vmax (implicitly given
!!$  !! CONRAD_OBS_N_MAX, CONRAD_OBS_N_MIN) for the radial wind
!!$  !! product (Vr). It is assumed that Vmin = - Vmax.
!!$  !! Derivation in doc/conrad-pres.pdf
!!$  !! @param vmax maximum value that can be coded
!!$  !! @return alpha
!!$  !! @see CONRAD_OBS_N_MAX, CONRAD_OBS_N_MIN
!!$  !! 
!!$  !<
!!$  function getVrBetaFromVmax(vmax)
!!$    real(kind=kindOfReal)::vmax
!!$    real(kind=kindOfReal)::getVrBetaFromVmax
!!$    if(vmax <= 0) then
!!$       write(CERR,*) "getVrBetaFromVmax: vmax <= 0"
!!$       stop 1
!!$    endif
!!$    getVrBetaFromVmax = -(real(CONRAD_OBS_N_MAX+CONRAD_OBS_N_MIN)/&
!!$         &real(CONRAD_OBS_N_MAX-CONRAD_OBS_N_MIN))*vmax
!!$  end function getVrBetaFromVmax

!!$  !> 
!!$  !! Returns Meteo-France beta value based on conrad beta value
!!$  !! for the radial wind product (Vr).
!!$  !! It is assumed that Vmin = - Vmax.
!!$  !! It is assumed that the whole data range is used.
!!$  !! Relying on predefined constants CONRAD_OBS_N_MAX,
!!$  !! CONRAD_OBS_N_MIN,MF_OBS_N_MIN,MF_OBS_N_MAX
!!$  !! Derivation in doc/conrad-pres.pdf
!!$  !! @param conradBeta conrad beta value
!!$  !! @return alpha
!!$  !! @see CONRAD_OBS_N_MAX, CONRAD_OBS_N_MIN, MF_OBS_N_MIN,
!!$  !! MF_OBS_N_MAX
!!$  !! 
!!$  !<
!!$  function getVrMFBetaFromConradBeta(conradBeta)
!!$    real(kind=kindOfReal)::conradBeta
!!$    real(kind=kindOfReal)::getVrMFBetaFromConradBeta
!!$    getVrMFBetaFromConradBeta = &
!!$         &conradBeta*(&
!!$         &real(MF_OBS_N_MIN+MF_OBS_N_MAX)&
!!$         &/real(CONRAD_OBS_N_MIN+CONRAD_OBS_N_MAX))
!!$  end function getVrMFBetaFromConradBeta


end module conrad_mfbufr_conv
 
