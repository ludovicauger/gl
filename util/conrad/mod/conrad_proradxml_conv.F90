!>
!! @file conrad_proradxml_conv.F90
!! @author Martin S. Gronsleth <martinsg@met.no>
!! @date Tue Mar 29 15:20:31 2011
!! @brief Routines for converting between PRORAD XML types and conrad
!! types
!<

!>
!! @brief Routines for converting between PRORAD XML types and conrad
!! types
!! 
!! 
!! @verbatim
!! Changelog
!! 2011-03-29 Initial (MartinG)
!! 2012-02-06 Renamed this module from proradxml2conrad.F90 to
!!            conrad_proradxml_conv.F90 (MartinG)
!! 2012-03-05 Use COUT,CERR, use proper missing values for prorad,
!!            workaround for areaname, added azimuth speed, improved
!!            QC transfer, re-shuffle and cleanup (MartinG)
!! 2012-03-08 Added areaname (MartinG)
!! 2012-06-15 Added minus sign (-abs()) in conversion of radar
!!            constant in proradPolar2conradPolar, and abs() in
!!            conradPolar2proradPolar (MartinG)
!! @endverbatim
!<
module conrad_proradxml_conv
#ifdef PRORAD

  ! conrad stuff
  use conrad_types,only:conrad_cartesian_meta,conrad_polar_meta,&
       &conrad_flags
  use conrad_kinds,only:kindOfInt,kindOfReal,charLen,kindOfByteInt
  use conrad_constants,only:cmiss,rmiss,imiss,&
       &CTRUE,CFALSE,CUNSET,&
       &NULL,CRITICAL,ERROR,WARN,INFO,INFO2,&
       &DEBUG,DEBUG2,LOOP1,LOOP2,&
       &SPEED_OF_LIGHT,&
       &CONRAD_DATATYPE_VR,CONRAD_DATATYPE_DBZ
  use conrad_vars,only:COUT,CERR
  use conrad_statuscodes        ! utilize same status codes as conrad

  ! prorad stuff
  ! @warning prorad_types_mod also defines kindOfInt,kindOfReal,
  ! kindOfByteInt,charLen. Leads to ambiguous definitions?
  use prorad_types_mod,only:prorad_radarprod_meta_st,&
       & prorad_flags_st,&
       &rPRmiss,iPRmiss,cPRmiss 

  use conrad_proradxml_workarounds,only:ensureWMOID,ensureAreaName

  implicit none
  save
  private

  public::prorad2conrad,conrad2prorad
  public::proradFlags2int ! for debugging

  character(len=22),parameter::modname='CONRAD_PRORADXML_CONV'
  integer,public::cpcverbosity = INFO

  !> Minimum pixel value that correspond to minimum observable value
  integer(kind=kindOfInt),parameter::PRORAD_OBS_N_MIN  =   1
  !> Maximum pixel value that correspond to maximum observable value
  integer(kind=kindOfInt),parameter::PRORAD_OBS_N_MAX  = 255
  !> Minimum pixel value allowed to be coded
  integer(kind=kindOfInt),parameter::PRORAD_DATA_N_MIN =   0
  !> Maximum pixel value allowed to be coded
  integer(kind=kindOfInt),parameter::PRORAD_DATA_N_MAX = 255

  ! workaround for missing towerheight values. [m]
  ! Note: Radar RST is 17 m above sea level total
  real(kind=kindOfReal),parameter::TOWERHEIGHT = 12.5

  interface prorad2conrad
     module procedure proradCart2conradCart
     module procedure proradPolar2conradPolar
  end interface

  interface conrad2prorad
     !module procedure conradCart2proradCart
     module procedure conradPolar2proradPolar
  end interface
  
contains


  !> 
  !! Routine for converting prorad cartesian type to conrad cartesian
  !! type. Converts all slices in product.
  !! @param prorad array of prorad cartesian product
  !! @param conrad conrad product (slices within typedef)
  !! @param iret return value, 0: OK
  !<
  subroutine proradCart2conradCart(prorad,conrad,status)
    type(prorad_radarprod_meta_st),intent(in) ::prorad(:)
    type(conrad_cartesian_meta),intent(out) ::conrad
    integer,intent(out)::status !< return value

    integer::iret             !< allocation return value
    integer::nproradslices    !< number of prorad slices
    integer::islice           !< slice iterator
    character(len=24),parameter::subname = "proradCart2conradCart"

    integer(kind=KindOfByteInt)::dopplermode !< doppler mode indicator

    ! Find number of slices:
    ! @warning assuming all slices are filled
    ! n_of_slices is not available in Cartesian prorad product  
    nproradslices = size(prorad) 

    if (nproradslices < 1) then
       if(cpcverbosity>=CRITICAL) write(CERR,*) modname,subname,&
            &"PRORAD product contains no slices."
       status = ERRARRAYTOOSMALL
       return
    endif

    !! @note @warning Metadata is taken from first array element.
    !! Must check for consistency througout.

    !! prorad_radarprod_meta_st -> conrad_cartesian_meta
    conrad%file_type     = prorad(1)%file_type 
    conrad%file_epoch    = prorad(1)%file_epoch 
    conrad%product_epoch = prorad(1)%product_epoch

    !! prorad_radarinfo_st -> conrad_radarinfo
    !! @warning Hardcoding tower height to TOWERHEIGHT
    !! @warning Using first elevation of prorad product for radarinfo
    conrad%radarinfo%sitename         = prorad(1)%radarinfo_st%sitename
    conrad%radarinfo%areaname         = prorad(1)%area
    conrad%radarinfo%wmoid            = prorad(1)%radarinfo_st%wmoid
    conrad%radarinfo%base_alt         = prorad(1)%radarinfo_st%radar_alt - TOWERHEIGHT
    conrad%radarinfo%antenna_height   = TOWERHEIGHT
    conrad%radarinfo%radar_lat_sphere = prorad(1)%radarinfo_st%radar_lat_sphere
    conrad%radarinfo%radar_lon_sphere = prorad(1)%radarinfo_st%radar_lon_sphere
    conrad%radarinfo%radar_lat_wgs84  = prorad(1)%radarinfo_st%radar_lat
    conrad%radarinfo%radar_lon_wgs84  = prorad(1)%radarinfo_st%radar_lon

    conrad%radarinfo%radar_system     = prorad(1)%radarinfo_st%radar_system
    conrad%radarinfo%radar_software   = prorad(1)%radarinfo_st%software

    ! prorad_cartesian_st -> conrad_cartesian
    conrad%cartesian%scan_start_epoch = prorad(1)%cartesian_st%start_epoch
    conrad%cartesian%scan_end_epoch   = prorad(1)%cartesian_st%end_epoch
    conrad%cartesian%n_of_slices      = nproradslices

    ! Allocate conrad slices array:
    if(.not.allocated(conrad%cartesian%slices)) then
       allocate(conrad%cartesian%slices(nproradslices),stat=iret)
       if(iret /= 0) then
          if(cpcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
               & "Allocation error (conrad%cartesian%slices): ",iret
          status = ERRALLOCATIONERROR
          return
       else
          if(cpcverbosity>=INFO2) write(COUT,*) modname,subname,&
               &"Allocated slices array: ",&
               & nproradslices
       endif
    endif

    ! prorad_cartesian_st -> conrad_cartesianslice
    dopplermode=CTRUE         ! @warning
    if(cpcverbosity>=WARN) write(COUT,*) modname,subname,&
         &"Warning: Hardcoding doppler mode to ",dopplermode

    do islice=1,conrad%cartesian%n_of_slices
       if(cpcverbosity>=LOOP1) write(COUT,*) modname,subname,&
            &"islice:",islice

       select case(prorad(islice)%cartesian_st%datatype)
       case('v')
          conrad%cartesian%slices(islice)%datatype = CONRAD_DATATYPE_VR
       case('vrad') ! accept PRORAD XML files originating from ODIM H5
          conrad%cartesian%slices(islice)%datatype = CONRAD_DATATYPE_VR
       case('dbz')
          conrad%cartesian%slices(islice)%datatype = CONRAD_DATATYPE_DBZ
       case default
          if(cpcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
               & "Unknown datatype: &
               &prorad(islice)%cartesian_st%datatype: ",&
               &trim(prorad(islice)%cartesian_st%datatype)
          status = ERRUNKNOWNDATATYPE
          return
       endselect
       conrad%cartesian%slices(islice)%elevation_angle   = &
            &prorad(islice)%cartesian_st%ppi_elevation
       conrad%cartesian%slices(islice)%start_epoch       = &
            &prorad(islice)%cartesian_st%start_epoch
       conrad%cartesian%slices(islice)%end_epoch         = &
            &prorad(islice)%cartesian_st%end_epoch
       conrad%cartesian%slices(islice)%alpha             = &
            &prorad(islice)%cartesian_st%alfa
       conrad%cartesian%slices(islice)%beta              = &
            &prorad(islice)%cartesian_st%beta

       ! These are not available in the Cartesian prorad struct (only
       ! polar):
       conrad%cartesian%slices(islice)%radar_sensibility = rmiss
       conrad%cartesian%slices(islice)%radar_constant    = rmiss
       
       conrad%cartesian%slices(islice)%azimuth_speed     = rmiss
       conrad%cartesian%slices(islice)%is_doppler_mode   = dopplermode ! @warning
       
       conrad%cartesian%slices(islice)%mean_freq  = rmiss
       if(prorad(islice)%radarinfo_st%wavelength > 0.)then
          conrad%cartesian%slices(islice)%mean_freq  = &
               & SPEED_OF_LIGHT/prorad(islice)%radarinfo_st%wavelength
       endif

       ! @note Beamwidth is set to rmiss here, but changed in
       ! ensureEssentials (if called). This value is required by the
       ! doppler simulator in Harmonie
       conrad%cartesian%slices(islice)%beamwidth  = rmiss
       if(prorad(islice)%radarinfo_st%beamwidth > 0.)then
          conrad%cartesian%slices(islice)%beamwidth  = &
               & prorad(islice)%radarinfo_st%beamwidth
       endif

       conrad%cartesian%slices(islice)%zr_a       = prorad(islice)%cartesian_st%zr_a
       conrad%cartesian%slices(islice)%zr_b       = prorad(islice)%cartesian_st%zr_b
       ! @TODO If zr_a or zr_b is zero, set it to zr_a=200 and zr_b=1.6

       conrad%cartesian%slices(islice)%x_size     = prorad(islice)%cartesian_st%x_size
       conrad%cartesian%slices(islice)%y_size     = prorad(islice)%cartesian_st%y_size 

       conrad%cartesian%slices(islice)%pix_obs_min = PRORAD_OBS_N_MIN
       conrad%cartesian%slices(islice)%pix_obs_max = PRORAD_OBS_N_MAX

       ! prorad x_pix_size is now in [m], conrad x_pix_size is in [m]
       conrad%cartesian%slices(islice)%x_pix_size = &
            &prorad(islice)%cartesian_st%x_pix_size
       conrad%cartesian%slices(islice)%y_pix_size = &
            &prorad(islice)%cartesian_st%y_pix_size

       ! Allocate conrad buffer array:
       conrad%cartesian%slices(islice)%buffer_size=&
            &conrad%cartesian%slices(islice)%x_size&
            &*conrad%cartesian%slices(islice)%y_size
       if(.not.&
            &allocated(conrad%cartesian%slices(islice)%buffer))then
          allocate(conrad%cartesian%slices(islice)%buffer(&
               &conrad%cartesian%slices(islice)%buffer_size),stat=iret)
          if(iret /= 0) then
             if(cpcverbosity>=WARN)write(COUT,*) modname,subname,&
                  & "Allocation error &
                  &(conrad%cartesian%slices(islice)%buffer): ",iret
             status = ERRALLOCATIONERROR
             return
          else
             if(cpcverbosity>=INFO2) write(COUT,*) modname,subname,&
                  &"Allocated buffer array: ",&
                  &conrad%cartesian%slices(islice)%buffer_size
          endif
       else
          if(cpcverbosity>=CRITICAL) write(CERR,*) modname,subname,&
               &"Array already allocated. Unexpected.&
               & @TODO Check suitability"
          stop 8
       endif

       ! Transfer to conrad buffer array. Easy, no conversion
       ! needed, as both use values 0..255:
       if(size(conrad%cartesian%slices(islice)%buffer) /= &
            &size(prorad(islice)%cartesian_st%buffer)) then
          if(cpcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
               & "Differing buffer arrays sizes detected. Aborting"
          status = ERRALLOCATIONERROR
          return
       endif

       ! Transfer:
       conrad%cartesian%slices(islice)%buffer(:) = &
            &prorad(islice)%cartesian_st%buffer(:)

       ! Allocate conrad flags array:
       conrad%cartesian%slices(islice)%flags_size=&
            &conrad%cartesian%slices(islice)%x_size&
            &*conrad%cartesian%slices(islice)%y_size
       if(.not.&
            &allocated(conrad%cartesian%slices(islice)%flags))then
          allocate(conrad%cartesian%slices(islice)%flags(&
               &conrad%cartesian%slices(islice)%flags_size),stat=iret)
          if(iret /= 0) then
             if(cpcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
                  & "Allocation error (conrad%cartesian%slices(islice)%flags): ",iret
             status = ERRALLOCATIONERROR
             return
          else
             if(cpcverbosity>=INFO2) write(COUT,*) modname,subname,&
                  &"Allocated flags array: ",&
                  &conrad%cartesian%slices(islice)%flags_size
          endif
       else
          if(cpcverbosity>=CRITICAL) write(CERR,*) modname,subname,&
               &"Array already allocated. Unexpected. @TODO Check su&
               &itability"
          stop 8
       endif

       if(size(conrad%cartesian%slices(islice)%flags) /= &
            &size(prorad(islice)%cartesian_st%flags)) then
          if(cpcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
               & "Differing flags arrays sizes detected. Aborting"
          status = ERRALLOCATIONERROR
          return
       endif

       ! Transfer to conrad flags array. 
       conrad%cartesian%slices(islice)%flags(:) = &
            & proradFlags2conradFlags(&
            &   prorad(islice)%cartesian_st%flags(:),&
            &   prorad(islice)%cartesian_st%buffer(:))
    enddo ! islice
    return
  end subroutine proradCart2conradCart

  !> 
  !! Routine for converting prorad polar type to conrad polar
  !! type. Converts all slices in product.
  !! @param prorad array of prorad polar product
  !! @param conrad conrad polar product (slices within typedef)
  !! @param iret return value, 0: OK
  !<
  subroutine proradPolar2conradPolar(prorad,conrad,status,workarounds)
    type(prorad_radarprod_meta_st),intent(inout) ::prorad ! out: workarounds
    type(conrad_polar_meta),intent(out) ::conrad
    integer,intent(out)::status !< return value
    logical,optional,intent(in)::workarounds

    integer::iret             !< allocation return value
    integer::nslices          !< number of prorad slices
    integer::islice           !< slice iterator
    character(len=24),parameter::subname = "proradPolar2conradPolar"

    integer(kind=KindOfByteInt)::dopplermode !< doppler mode indicator

    !prorad_radarprod_meta_st
    !prorad%...
    !prorad%radarinfo_st%...
    !
    !prorad%polar_st%scanstart_epoch
    !prorad%polar_st%n_of_slices
    !prorad%polar_st%slices
    !
    !prorad%polar_st%slices%flags(:)
    !prorad%polar_st%slices%...
    !
    !prorad%cartesian_st%


    ! Find number of slices:
    ! @warning assuming all slices are filled
    !nslices = size(prorad) 
    nslices = prorad%polar_st%n_of_slices

    if(cpcverbosity>=INFO2) write(COUT,*) modname,subname,&
         & "nslices=",nslices,"prorad%polar_st%n_of_slices=",&
         &prorad%polar_st%n_of_slices

    ! Make sure n_of_slices is correct and <= size(prorad) use
    ! that
    if(size(prorad%polar_st%slices) /= prorad%polar_st%n_of_slices) then
       status = ERRLAYOUTINCONSISTENCY
       return
    endif

    if (nslices < 1) then
       if(cpcverbosity>=CRITICAL) write(CERR,*) modname,subname,&
            &"PRORAD product contains no slices."
       status = ERRARRAYTOOSMALL
       return
    endif

    ! Workarounds...
    if(present(workarounds) .and. (workarounds)) then
       call ensureWMOID(prorad,status)
       if(status /= STATUSOK .and.&
            &cpcverbosity>=CRITICAL)write(COUT,*)modname,subname,&
            &trim(getStatusMsg(status))
       if(status > STATUSOK) return !accept warning (negative)
       call ensureAreaName(prorad,status)
       if(status /= STATUSOK .and. &
            &cpcverbosity>=CRITICAL)write(COUT,*)modname,subname,&
            &trim(getStatusMsg(status))
       if(status > STATUSOK) return !accept warning (negative)
    endif

    !! @note @warning Metadata is taken from first array element.
    !! Must check for consistency througout.

    !! prorad_radarprod_meta_st -> conrad_polar_meta

    conrad%file_type     = prorad%file_type 
    conrad%file_epoch    = prorad%file_epoch 
    conrad%product_epoch = prorad%product_epoch
    ! prorad%ss_or_mos ! single site or mosaik

    !! prorad_radarinfo_st -> conrad_radarinfo
    !! @warning Hardcoding tower height to TOWERHEIGHT
    conrad%radarinfo%sitename         = prorad%radarinfo_st%sitename
    conrad%radarinfo%areaname         = prorad%area
    conrad%radarinfo%wmoid            = prorad%radarinfo_st%wmoid
    conrad%radarinfo%base_alt         = prorad%radarinfo_st%radar_alt - TOWERHEIGHT
    conrad%radarinfo%antenna_height   = TOWERHEIGHT
    conrad%radarinfo%radar_lat_sphere = prorad%radarinfo_st%radar_lat_sphere
    conrad%radarinfo%radar_lon_sphere = prorad%radarinfo_st%radar_lon_sphere
    conrad%radarinfo%radar_lat_wgs84  = prorad%radarinfo_st%radar_lat
    conrad%radarinfo%radar_lon_wgs84  = prorad%radarinfo_st%radar_lon

    conrad%radarinfo%radar_system     = prorad%radarinfo_st%radar_system
    conrad%radarinfo%radar_software   = prorad%radarinfo_st%software

    ! Note: in conrad, beamwidth and mean_freq (wavelength) is coded
    ! per slice, in prorad they are common for all slices
    !prorad%radarinfo_st%wavelength
    !prorad%radarinfo_st%beamwidth


    ! prorad_polar_st -> conrad_polar
    conrad%polar%scan_start_epoch = prorad%polar_st%scanstart_epoch
    conrad%polar%scan_end_epoch   = imiss
    conrad%polar%n_of_slices      = nslices

    ! Allocate conrad slices array:
    if(.not.allocated(conrad%polar%slices)) then
       allocate(conrad%polar%slices(nslices),stat=iret)
       if(iret /= 0) then
          if(cpcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
               & "Allocation error (conrad%polar%slices): ",iret
          status = ERRALLOCATIONERROR
          return
       else
          if(cpcverbosity>=INFO2) write(COUT,*) modname,subname,&
               &"Allocated slices array: ",&
               & nslices
       endif
    endif

    ! prorad_polar_st -> conrad_polarslice
    dopplermode=CTRUE         ! @warning
    if(cpcverbosity>=WARN) write(COUT,*) modname,subname,&
         &"Warning: Hardcoding doppler mode to ",dopplermode

    do islice=1,conrad%polar%n_of_slices
       if(cpcverbosity>=LOOP1) write(COUT,*) modname,subname,&
            &"islice:",islice

       select case(prorad%polar_st%slices(islice)%datatype)
       case('v')
          conrad%polar%slices(islice)%datatype = CONRAD_DATATYPE_VR
       case('vrad') ! accept PRORAD XML files originating from ODIM H5
          conrad%polar%slices(islice)%datatype = CONRAD_DATATYPE_VR
       case('dbz')
          conrad%polar%slices(islice)%datatype = CONRAD_DATATYPE_DBZ
       case default
          if(cpcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
               & "Unknown datatype: &
               &prorad%polar_st%slices(islice)%datatype: ",&
               &trim(prorad%polar_st%slices(islice)%datatype)
          status = ERRUNKNOWNDATATYPE
          return
       endselect
       conrad%polar%slices(islice)%elevation_angle   = &
            &prorad%polar_st%slices(islice)%elevation_angle
       conrad%polar%slices(islice)%start_epoch       = &
            &prorad%polar_st%slices(islice)%start_epoch
       conrad%polar%slices(islice)%end_epoch         = &
            &prorad%polar_st%slices(islice)%end_epoch
       conrad%polar%slices(islice)%alpha             = &
            &prorad%polar_st%slices(islice)%alfa
       conrad%polar%slices(islice)%beta              = &
            &prorad%polar_st%slices(islice)%beta

       ! For missing values, prorad codes noise_power_dbz and
       ! radar_constant as zero (0). Explicitly check for this:
       conrad%polar%slices(islice)%radar_sensibility = rmiss
       if(prorad%polar_st%slices(islice)%noise_power_dbz /= 0.)then
          conrad%polar%slices(islice)%radar_sensibility = &
               & prorad%polar_st%slices(islice)%noise_power_dbz
       endif

       conrad%polar%slices(islice)%radar_constant    = rmiss
       if(prorad%polar_st%slices(islice)%radar_constant /= 0.)then
          ! @todo Check sign of radar constant:
          ! MartinG: Minus sign added 2012-06-15
          conrad%polar%slices(islice)%radar_constant    = &
               & -abs(prorad%polar_st%slices(islice)%radar_constant)
       endif

       conrad%polar%slices(islice)%azimuth_speed     = &
            & prorad%polar_st%slices(islice)%azispeed 

       conrad%polar%slices(islice)%is_doppler_mode   = &
            & dopplermode ! @warning
       
       conrad%polar%slices(islice)%mean_freq  = rmiss
       if(prorad%radarinfo_st%wavelength > 0.)then
          conrad%polar%slices(islice)%mean_freq  = &
               & SPEED_OF_LIGHT/prorad%radarinfo_st%wavelength
       endif

       ! @note Beamwidth is set here, but possibly changed in
       ! ensureEssentials (if called, and if value is rmiss).
       ! This value is required by the
       ! doppler simulator in Harmonie
       conrad%polar%slices(islice)%beamwidth  = rmiss
       if(prorad%radarinfo_st%beamwidth > 0.)then
          conrad%polar%slices(islice)%beamwidth  = &
               & prorad%radarinfo_st%beamwidth
       endif

       ! @note: No ZR values available in prorad polar product
       conrad%polar%slices(islice)%zr_a       = rmiss
       conrad%polar%slices(islice)%zr_b       = rmiss
       ! @TODO If zr_a or zr_b is zero, set it to zr_a=200 and zr_b=1.6?

       conrad%polar%slices(islice)%stoprange  = &
            &prorad%polar_st%slices(islice)%stoprange

       conrad%polar%slices(islice)%n_of_rays     = &
            & prorad%polar_st%slices(islice)%n_of_rays
       conrad%polar%slices(islice)%n_of_bins     = &
            & prorad%polar_st%slices(islice)%n_of_bins

       ! @note: Assuming 8 bit in prorad and conrad, with special
       ! meaning for value zero:
       conrad%polar%slices(islice)%pix_obs_min = PRORAD_OBS_N_MIN
       conrad%polar%slices(islice)%pix_obs_max = PRORAD_OBS_N_MAX

       ! prorad range_step is in [km], conrad rangestep is in [m]
       conrad%polar%slices(islice)%rangestep = &
            &prorad%polar_st%slices(islice)%rangestep * 1000.
       ! prorad anglestep is in [deg], conrad anglestep is in [deg/1000]
       conrad%polar%slices(islice)%anglestep = &
            &prorad%polar_st%slices(islice)%anglestep * 1000.

       ! Allocate conrad buffer array:
       conrad%polar%slices(islice)%buffer_size=&
            &conrad%polar%slices(islice)%n_of_bins&
            &*conrad%polar%slices(islice)%n_of_rays
       if(.not.&
            &allocated(conrad%polar%slices(islice)%buffer))then
          allocate(conrad%polar%slices(islice)%buffer(&
               &conrad%polar%slices(islice)%buffer_size),stat=iret)
          if(iret /= 0) then
             if(cpcverbosity>=WARN)write(COUT,*) modname,subname,&
                  & "Allocation error &
                  &(conrad%polar%slices(islice)%buffer): ",iret
             status = ERRALLOCATIONERROR
             return
          else
             if(cpcverbosity>=INFO2) write(COUT,*) modname,subname,&
                  &"Allocated buffer array: ",&
                  &conrad%polar%slices(islice)%buffer_size
          endif
       else
          if(cpcverbosity>=CRITICAL) write(CERR,*) modname,subname,&
               &"Array already allocated. Unexpected.&
               & @TODO Check suitability"
          stop 8
       endif

       ! Transfer to conrad buffer array. Easy, no conversion
       ! needed, as both use values 0..255:
       if(size(conrad%polar%slices(islice)%buffer) /= &
            &size(prorad%polar_st%slices(islice)%buffer)) then
          if(cpcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
               & "Differing buffer arrays sizes detected. Aborting"
          status = ERRALLOCATIONERROR
          return
       endif

       ! Transfer:
       conrad%polar%slices(islice)%buffer(:) = &
            &prorad%polar_st%slices(islice)%buffer(:)

       ! Allocate conrad flags array:
       conrad%polar%slices(islice)%flags_size=&
            &conrad%polar%slices(islice)%n_of_bins&
            &*conrad%polar%slices(islice)%n_of_rays
       if(.not.&
            &allocated(conrad%polar%slices(islice)%flags))then
          allocate(conrad%polar%slices(islice)%flags(&
               &conrad%polar%slices(islice)%flags_size),stat=iret)
          if(iret /= 0) then
             if(cpcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
                  & "Allocation error (conrad%polar%slices(islice)%flags): ",iret
             status = ERRALLOCATIONERROR
             return
          else
             if(cpcverbosity>=INFO2) write(COUT,*) modname,subname,&
                  &"Allocated flags array: ",&
                  &conrad%polar%slices(islice)%flags_size
          endif
       else
          if(cpcverbosity>=CRITICAL) write(CERR,*) modname,subname,&
               &"Array already allocated. Unexpected. @TODO Check su&
               &itability"
          stop 8
       endif

       if(size(conrad%polar%slices(islice)%flags) /= &
            &size(prorad%polar_st%slices(islice)%flags)) then
          if(cpcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
               & "Differing flags arrays sizes detected. Aborting"
          status = ERRALLOCATIONERROR
          return
       endif

       ! Transfer to conrad flags array. 
       conrad%polar%slices(islice)%flags(:) = &
            & proradFlags2conradFlags(&
            &   prorad%polar_st%slices(islice)%flags(:),&
            &   prorad%polar_st%slices(islice)%buffer(:))

       !write(*,*) modname,subname,"dbg:",islice,"angles:",prorad%polar_st%slices(islice)%startangles
    enddo ! islice
    
  end subroutine proradPolar2conradPolar


  ! ***
  ! prorad -> conrad
  ! ***

  !> 
  !! Converts prorad flags to conrad flags. 
  !! @param proradFlags prorad flags
  !! @param proradbuffer prorad buffer
  !! 
  !<
  function proradFlags2conradFlags(proradFlags,proradbuffer)
    type(prorad_flags_st),intent(in)  ::proradFlags(:)
    integer(kind=kindOfInt),intent(in)::proradbuffer(:)

    type(conrad_flags)::proradFlags2conradFlags(size(proradFlags))

    if(size(proradFlags) /= size(proradBuffer)) stop 9 ! Sanity check

    ! Initialize
    proradFlags2conradFlags%is_nodata           = CFALSE
    proradFlags2conradFlags%is_blocked          = CFALSE
    proradFlags2conradFlags%is_seaclutter       = CFALSE
    proradFlags2conradFlags%is_groundclutter    = CFALSE
    proradFlags2conradFlags%is_otherclutter     = CFALSE
    proradFlags2conradFlags%clutter_probability = 0
    proradFlags2conradFlags%block_percent       = 0

    ! Let nodata have the highest priority:
    ! @todo Consider elsewhere -> where to allow more flags set at
    ! once
    where(proradFlags%is_nodata             .eqv. .true.)
       proradFlags2conradFlags%is_nodata        = CTRUE
    endwhere
    where(proradFlags%is_seaclutter     .eqv. .true.)
       proradFlags2conradFlags%is_seaclutter    = CTRUE
       proradFlags2conradFlags%clutter_probability =&
            & proradFlags%clutter_probability
    endwhere
    where(proradFlags%is_groundclutter  .eqv. .true.)
       proradFlags2conradFlags%is_groundclutter = CTRUE
       proradFlags2conradFlags%clutter_probability =&
            & proradFlags%clutter_probability
    endwhere
    where(proradFlags%is_otherclutter   .eqv. .true.)
       proradFlags2conradFlags%is_otherclutter  = CTRUE
       proradFlags2conradFlags%clutter_probability =&
            & proradFlags%clutter_probability
    endwhere
    where(proradFlags%is_blocked        .eqv. .true.) 
       proradFlags2conradFlags%is_blocked       = CTRUE
       proradFlags2conradFlags%block_percent =&
            & proradFlags%block_percent
    endwhere

    !Truncate probabilities if necessary:
    where(proradFlags2conradFlags%clutter_probability > 100)
       proradFlags2conradFlags%clutter_probability = 100
    endwhere
    where(proradFlags2conradFlags%block_percent > 100)
       proradFlags2conradFlags%block_percent = 100
    endwhere
    ! @todo Take care of classification
    ! @warning Default classification is "rain"
    ! classification:
    ! Don't do this if clutter/nodata flags are set 
    ! (test on CTRUE to catch both CUNSET and CFALSE)
    where(proradbuffer /= 0) !classify only active obs
       ! only classify non-clutter:
       where( (proradFlags%is_seaclutter .eqv. .false.)&
            & .and. (proradFlags%is_groundclutter .eqv. .false.)&
            & .and. (proradFlags%is_otherclutter .eqv. .false.)&
            & .and. (proradFlags%is_nodata .eqv. .false.))
          
          ! transfer classification flag
          where(proradFlags%classification == -999)
             proradFlags2conradFlags%is_drizzle =CTRUE
          elsewhere
             proradFlags2conradFlags%is_rain =CTRUE
          endwhere
       endwhere
    endwhere
  end function proradFlags2conradFlags

  !> 
  !! Routine for converting conrad type to prorad type. Converts all
  !! slices in the product.
  !! @param prorad 
  !! 
  !! @return 
  !<
  subroutine conradPolar2proradPolar(conrad,prorad,status,workarounds)
    type(conrad_polar_meta),intent(in)        ::conrad
    type(prorad_radarprod_meta_st),intent(out)::prorad
    integer,intent(out)::status !< return value
    logical,optional,intent(in)::workarounds


    integer::iret             !< allocation return value
    integer::i                !< internal loop dummy
    integer::nslices          !< number of slices
    integer::islice           !< slice iterator
    real(kind=kindOfReal)::wavelength !< wave length
    character(len=24),parameter::subname = "conradPolar2proradPolar"

    ! Find the number of slices:
    ! (Note: n_of_slices can be less than
    ! size(conrad%cartesian%slices))

    status=STATUSOK

    nslices = conrad%polar%n_of_slices
    if (nslices < 1) then
       if(cpcverbosity>=CRITICAL) write(CERR,*) modname,subname,&
            &"CONRAD product contains no slices."
       status = ERRARRAYTOOSMALL
       return
    endif

    ! Allocate prorad slices array:
    if(.not.allocated(prorad%polar_st%slices)) then
       allocate(prorad%polar_st%slices(nslices),stat=iret)
       if(iret /= 0) then
          if(cpcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
               & "Allocation error (prorad): ",iret
          status = ERRALLOCATIONERROR
          return
       else
          if(cpcverbosity>=INFO2) write(COUT,*) modname,subname,&
               &"Allocated prorad array: ",&
               & nslices
       endif
    else ! already allocated
       if(size(prorad%polar_st%slices) < nslices)then
          if(cpcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
               & "Error: prorad array already allocated, but too small."&
               &" size(prorad%polar_st%slices):",size(prorad%polar_st%slices),", nslices:",nslices,&
               &" iret:",iret
          status = ERRLAYOUTINCONSISTENCY
          return
       endif
    endif


    ! Allocate prorad buffer and flags array for each slice:
    do islice=1,nslices
       allocate(prorad%polar_st%slices(islice)%buffer(&
            &size(conrad%polar%slices(islice)%buffer)),stat=iret)
       if(iret /= 0) then
          if(cpcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
               & "Allocation error (prorad buffer): ",iret
          status = ERRALLOCATIONERROR
          return
       else
          if(cpcverbosity>=INFO2) write(COUT,*) modname,subname,&
               &"Allocated prorad buffer array: ",&
               & size(conrad%polar%slices(islice)%buffer)
       endif

       allocate(prorad%polar_st%slices(islice)%flags(&
            &size(conrad%polar%slices(islice)%flags)),stat=iret)
       if(iret /= 0) then
          if(cpcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
               & "Allocation error (prorad flags): ",iret
          status = ERRALLOCATIONERROR
          return
       else
          if(cpcverbosity>=INFO2) write(COUT,*) modname,subname,&
               &"Allocated prorad flags array: ",&
               & size(conrad%polar%slices(islice)%flags)
       endif

       allocate(prorad%polar_st%slices(islice)%startangles(&
            &conrad%polar%slices(islice)%n_of_rays),&
            &stat=iret)
       if(iret /= 0) then
          if(cpcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
               & "Allocation error (prorad startangles): ",iret
          status = ERRALLOCATIONERROR
          return
       else
          if(cpcverbosity>=INFO2) write(COUT,*) modname,subname,&
               &"Allocated prorad startangles array: ",&
               & conrad%polar%slices(islice)%n_of_rays 
       endif
    enddo

    !! conrad_polar_meta -> prorad_radarprod_meta_st 
    prorad%file_type     = conrad%file_type     
    prorad%file_epoch    = conrad%file_epoch    
    prorad%area          = conrad%radarinfo%areaname
    prorad%product_epoch = conrad%product_epoch 
    prorad%product_type  = "vol" !Must be set
    prorad%ss_or_mos     = "ss" !Always ss: single site

    !! conrad_polar_meta -> prorad_radarprod_meta_st%radarinfo_st
    prorad%radarinfo_st%sitename = conrad%radarinfo%sitename 
    prorad%radarinfo_st%wmoid    = conrad%radarinfo%wmoid 
    prorad%radarinfo_st%radar_alt= conrad%radarinfo%base_alt &
         & + conrad%radarinfo%antenna_height 

    prorad%radarinfo_st%radar_lat =&
         & conrad%radarinfo%radar_lat_wgs84
    prorad%radarinfo_st%radar_lon =&
         & conrad%radarinfo%radar_lon_wgs84
    prorad%radarinfo_st%radar_lat_sphere = &
         & conrad%radarinfo%radar_lat_sphere
    prorad%radarinfo_st%radar_lon_sphere = &
         & conrad%radarinfo%radar_lon_sphere 
    prorad%radarinfo_st%radar_system = &
         & conrad%radarinfo%radar_system
    prorad%radarinfo_st%software = &
         & conrad%radarinfo%radar_software   
    ! Set to missing here, updated below
    prorad%radarinfo_st%wavelength = rPRmiss
    ! Set to missing here, updated below
    prorad%radarinfo_st%beamwidth = rPRmiss

    ! conrad_polar -> prorad_polar_st
    prorad%polar_st%scanstart_epoch = conrad%polar%scan_start_epoch 
    prorad%polar_st%n_of_slices = nslices

    do islice=1,nslices
       if(cpcverbosity>=LOOP1) write(COUT,*) modname,subname,&
            &"islice:",islice

       ! more radarinfo here
       if(conrad%polar%slices(islice)%mean_freq > 0.) then
          wavelength=&
               &SPEED_OF_LIGHT/conrad%polar%slices(islice)%mean_freq
          ! Make sure value is the same for all elevs
          if(prorad%radarinfo_st%wavelength /= rPRmiss &
               & .and. &
               & prorad%radarinfo_st%wavelength /= wavelength) then
             if(cpcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
                  &"Inconsistency detected in mean_freq/wavelength. &
                  & Differing values at different elevations in conrad&
                  & product - cannot code into prorad product. Cannot &
                  &proceed."
             status = ERRSANITYCHECK
             return
          else
             prorad%radarinfo_st%wavelength = wavelength
          endif
       endif
       if(conrad%polar%slices(islice)%beamwidth > 0.) then
          ! Make sure value is the same for all elevs
          if(prorad%radarinfo_st%beamwidth /= rPRmiss &
               & .and. prorad%radarinfo_st%beamwidth&
               &        /= conrad%polar%slices(islice)%beamwidth) then
             if(cpcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
                  &"Inconsistency detected in beamwidth. &
                  & Differing values at different elevations in conrad&
                  & product - cannot code into prorad product. Cannot &
                  &proceed."
             status = ERRSANITYCHECK
             return
          else
             prorad%radarinfo_st%beamwidth = &
                  &conrad%polar%slices(islice)%beamwidth
          endif
       endif
       ! conrad_polar -> prorad_polarslice_st 
       ! @todo Is this correct? (Unsorted?)
       prorad%polar_st%slices(islice)%sliceno = islice
       prorad%polar_st%slices(islice)%elevation_angle = &
            & conrad%polar%slices(islice)%elevation_angle   
       prorad%polar_st%slices(islice)%azispeed      = &
            & conrad%polar%slices(islice)%azimuth_speed 
       prorad%polar_st%slices(islice)%stoprange     = &
            & conrad%polar%slices(islice)%stoprange 

       !Default value in prorad for noise_power_dbz and
       !radar_constant is zero (0):
       prorad%polar_st%slices(islice)%noise_power_dbz = 0.
       if(conrad%polar%slices(islice)%radar_sensibility /= rmiss)then
          prorad%polar_st%slices(islice)%noise_power_dbz = &
               & conrad%polar%slices(islice)%radar_sensibility
       endif
       prorad%polar_st%slices(islice)%radar_constant = 0.
       if(conrad%polar%slices(islice)%radar_constant /= rmiss)then
          ! MartinG: abs() added 2012-06-15
          prorad%polar_st%slices(islice)%radar_constant = &
               & abs(conrad%polar%slices(islice)%radar_constant)
       endif

       prorad%polar_st%slices(islice)%start_epoch    = &
            & conrad%polar%slices(islice)%start_epoch 
       prorad%polar_st%slices(islice)%end_epoch     = &
            & conrad%polar%slices(islice)%end_epoch 

       ! prorad anglestep is in [deg], conrad anglestep is in [deg/1000]
       prorad%polar_st%slices(islice)%anglestep = &
            & conrad%polar%slices(islice)%anglestep/1000.

       prorad%polar_st%slices(islice)%n_of_rays = &
            & conrad%polar%slices(islice)%n_of_rays 
       prorad%polar_st%slices(islice)%n_of_bins = &
            & conrad%polar%slices(islice)%n_of_bins 


       ! This is per definition 0 for the conrad internal product
       prorad%polar_st%slices(islice)%startangle = 0.

       ! Fill in startangles array, assumes perfect alignment
       ! Array allocated above
       do i=1,prorad%polar_st%slices(islice)%n_of_rays
          prorad%polar_st%slices(islice)%startangles(i) = &
               & real(i-1,kind=kindOfReal) &
               & * prorad%polar_st%slices(islice)%anglestep
       enddo
       prorad%polar_st%slices(islice)%startangles_size = &
            &prorad%polar_st%slices(islice)%n_of_rays

       ! prorad range_step is in [km], conrad rangestep is in [m]
       prorad%polar_st%slices(islice)%rangestep = &
            & conrad%polar%slices(islice)%rangestep/1000.

       ! This can be done almost directly like this, since conrad and
       ! prorad have very similar data structures:
       prorad%polar_st%slices(islice)%buffer  = &
            & conrad2proradBuffer(&
            & buffer = conrad%polar%slices(islice)%buffer,&
            & flags = conrad%polar%slices(islice)%flags,&
            & conrad_pix_obs_min = &
            &   conrad%polar%slices(islice)%pix_obs_min,&
            & conrad_pix_obs_max = &
            &   conrad%polar%slices(islice)%pix_obs_max)

       prorad%polar_st%slices(islice)%buffer_size = &
            & size(prorad%polar_st%slices(islice)%buffer)

       prorad%polar_st%slices(islice)%flags  = &
            & conrad2proradFlags(&
            & buffer = conrad%polar%slices(islice)%buffer,&
            & flags  = conrad%polar%slices(islice)%flags)
       !prorad%polar_st%slices(islice)%flags_size = dont set

       
       prorad%polar_st%slices(islice)%alfa          = &
            & conrad%polar%slices(islice)%alpha
       prorad%polar_st%slices(islice)%beta          = &
            & conrad%polar%slices(islice)%beta 

       select case(conrad%polar%slices(islice)%datatype)
       case(CONRAD_DATATYPE_VR)
          prorad%polar_st%slices(islice)%datatype      = 'v'
          prorad%polar_st%slices(islice)%data_min = getVrDataMin(&
               & prorad%polar_st%slices(islice)%alfa,  &
               &prorad%polar_st%slices(islice)%beta)
          prorad%polar_st%slices(islice)%data_max = getVrDataMax(&
               & prorad%polar_st%slices(islice)%alfa,  &
               &prorad%polar_st%slices(islice)%beta)
       case(CONRAD_DATATYPE_DBZ)
          prorad%polar_st%slices(islice)%datatype      = 'dbz'
          prorad%polar_st%slices(islice)%data_min = &
               & getReflDataMin(&
               & prorad%polar_st%slices(islice)%alfa,  &
               &prorad%polar_st%slices(islice)%beta)
          prorad%polar_st%slices(islice)%data_max = &
               & getReflDataMax(&
               & prorad%polar_st%slices(islice)%alfa,  &
               &prorad%polar_st%slices(islice)%beta)
       case default
          if(cpcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
               & "Unknown datatype: &
               &conrad%polar%slices(islice)%datatype: ",&
               &trim(conrad%polar%slices(islice)%datatype)
          status = ERRUNKNOWNDATATYPE
          return
       endselect
    enddo

    ! Workarounds...
    if(present(workarounds) .and. (workarounds)) then
       call ensureWMOID(prorad,status)
       if(status /= STATUSOK) return
       call ensureAreaName(prorad,status)
       if(status /= STATUSOK) return
    endif
  end subroutine conradPolar2proradPolar

  function conrad2proradBuffer(buffer,flags,&
       &conrad_pix_obs_min,conrad_pix_obs_max)
    !> conrad array of integer values 
    integer,intent(in)           ::buffer(:)
    !> conrad array of flags
    type(conrad_flags),intent(in)::flags(:) 

    !> CONRAD min pixelvalue representing an observation
    integer(kind=kindOfInt),intent(in)::conrad_pix_obs_min
    !> CONRAD max pixelvalue representing an observation
    integer(kind=kindOfInt),intent(in)::conrad_pix_obs_max

    integer(kind=kindOfInt)::conrad2proradBuffer(size(buffer))

    character(len=24),parameter::subname = "conrad2proradBuffer"

    if(size(buffer) /= size(flags)) stop 9 ! Sanity check
    !!if( (conrad_pix_obs_min /= PRORAD_OBS_N_MIN) .or. &
    !!     & (conrad_pix_obs_max /= PRORAD_OBS_N_MAX) ) then
    !!   if(cpcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
    !!        & "conrad_pix_obs_min /= PRORAD_OBS_N_MIN .or. &
    !!     &conrad_pix_obs_max /= PRORAD_OBS_N_MAX. Conversion not implemented.&
    !!     & Aborting."
    !!   stop 12
    !!endif

    if( (conrad_pix_obs_min < PRORAD_OBS_N_MIN) .or. &
         & (conrad_pix_obs_max > PRORAD_OBS_N_MAX) ) then
       if(cpcverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            & "conrad_pix_obs_min < PRORAD_OBS_N_MIN .or. &
         &conrad_pix_obs_max > PRORAD_OBS_N_MAX. Conversion not implemented.&
         & Aborting."
       stop 12
    endif


    ! Here, we map zero to zero (clear sky indicator in conrad and
    ! prorad)
    where(buffer /= imiss)
       conrad2proradBuffer = buffer
    elsewhere
       conrad2proradBuffer = rPRmiss! valid for encoding?
    endwhere
  end function conrad2proradBuffer
  
  function conrad2proradFlags(buffer,flags)
    integer(kind=kindOfInt),intent(in)::buffer(:)
    type(conrad_flags),intent(in)     ::flags(:)

    type(prorad_flags_st)::conrad2proradFlags(size(flags))

    if(size(flags) /= size(buffer)) stop 9 ! Sanity check

    ! Initialize 
    conrad2proradFlags%is_nodata           = .false.
    conrad2proradFlags%is_blocked          = .false.
    conrad2proradFlags%is_seaclutter       = .false.
    conrad2proradFlags%is_groundclutter    = .false.
    conrad2proradFlags%is_otherclutter     = .false.
    conrad2proradFlags%clutter_probability = 0
    conrad2proradFlags%block_percent       = 0

    ! Only update clutter_probability for clutter pixels, liewise for
    ! block_percent
    ! @todo Consider elsewhere -> where to allow more flags set at
    ! once
    where(flags%is_nodata == CTRUE)
       conrad2proradFlags%is_nodata = .true.
       conrad2proradFlags%clutter_probability = &
            & flags%clutter_probability
    endwhere
    where(flags%is_seaclutter == CTRUE)
       conrad2proradFlags%is_seaclutter = .true.
       conrad2proradFlags%clutter_probability = &
            & flags%clutter_probability
    endwhere
    where(flags%is_groundclutter == CTRUE)
       conrad2proradFlags%is_groundclutter = .true.
       conrad2proradFlags%clutter_probability = &
            & flags%clutter_probability
    endwhere
    where(flags%is_otherclutter == CTRUE)
       conrad2proradFlags%is_otherclutter = .true.
       conrad2proradFlags%clutter_probability = &
            & flags%clutter_probability
    endwhere
    where(flags%is_blocked == CTRUE)
       conrad2proradFlags%is_blocked = .true.
       conrad2proradFlags%block_percent = flags%block_percent 
    endwhere

    !Truncate probabilities if necessary:
    where(conrad2proradFlags%clutter_probability > 100)
       conrad2proradFlags%clutter_probability = 100
    endwhere
    where(conrad2proradFlags%block_percent > 100)
       conrad2proradFlags%block_percent = 100
    endwhere


    ! @todo Take care of classification
    ! @warning Default classification is "rain"
    ! classification:
    ! Don't do this if clutter/nodata flags are set 
    ! (test on CTRUE to catch both CUNSET and CFALSE)
    where(buffer /= 0) !classify only active obs
       ! only classify non-clutter:
       where( flags%is_seaclutter /= CTRUE .and. &
            & flags%is_groundclutter /= CTRUE .and. &
            & flags%is_otherclutter /= CTRUE .and. &
            & flags%is_nodata /= CTRUE)
          where(flags%is_drizzle == CTRUE) 
             conrad2proradFlags%classification = rPRmiss
          elsewhere(flags%is_rain == CTRUE) 
             conrad2proradFlags%classification = rPRmiss
             ! @todo: more
          elsewhere
             conrad2proradFlags%classification = rPRmiss
          endwhere
       endwhere
    endwhere
  end function conrad2proradFlags

  !> 
  !! Function to calculate the minimum physical value that is
  !! represented in a given pixel array (buffer). Reflectivity.
  !! @param alpha alpha/gain value
  !! @param beta beta/offset value
  !! 
  !! @return minimum value
  !<
  function getReflDataMin(alpha,beta)
    real(kind=kindOfReal),intent(in)::alpha
    real(kind=kindOfReal),intent(in)::beta
    real(kind=kindOfReal)::getReflDataMin

    ! PRORAD_OBS_N_MIN is the correct thing here:
    getReflDataMin=real(PRORAD_OBS_N_MIN,kind=kindOfReal)*alpha+beta
  end function getReflDataMin

  !> 
  !! Function to calculate the maximum physical value that is
  !! represented in a given pixel array (buffer). Reflectivity.
  !! @param alpha alpha/gain value
  !! @param beta beta/offset value
  !! 
  !! @return maximum value
  !<
  function getReflDataMax(alpha,beta)
    real(kind=kindOfReal),intent(in)::alpha
    real(kind=kindOfReal),intent(in)::beta
    real(kind=kindOfReal)::getReflDataMax

    ! PRORAD_OBS_N_MAX is the correct thing here:
    getReflDataMax=real(PRORAD_OBS_N_MAX,kind=kindOfReal)*alpha+beta
  end function getReflDataMax

  !> 
  !! Function to calculate the minimum physical value that is
  !! represented in a given pixel array (buffer). Radial wind.
  !! @param alpha alpha/gain value
  !! @param beta beta/offset value
  !! 
  !! @return minimum value
  !<
  function getVrDataMin(alpha,beta)
    real(kind=kindOfReal),intent(in)::alpha
    real(kind=kindOfReal),intent(in)::beta
    real(kind=kindOfReal)::getVrDataMin

    ! Also for wind we use PRORAD_OBS_N_MIN
    getVrDataMin=real(PRORAD_OBS_N_MIN,kind=kindOfReal)*alpha+beta
  end function getVrDataMin

  !> 
  !! Function to calculate the maximum physical value that is
  !! represented in a given pixel array (buffer). Radial wind.
  !! @param alpha alpha/gain value
  !! @param beta beta/offset value
  !! 
  !! @return maximum value
  !<
  function getVrDataMax(alpha,beta)
    real(kind=kindOfReal),intent(in)::alpha
    real(kind=kindOfReal),intent(in)::beta
    real(kind=kindOfReal)::getVrDataMax

    getVrDataMax=real(PRORAD_OBS_N_MAX,kind=kindOfReal)*alpha+beta
  end function getVrDataMax

  !> 
  !! Function to represent prorad flags as integers, used for debugging.
  !! @param flag prorad flag type
  !! 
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
  !!                      
  !!                      
  !!                      
  !!  8        0 1 0 0 0  
  !!  9        0 1 0 0 1  
  !!                      
  !!                      
  !!                      
  !! @endverbatim
  !<
  function proradFlags2int(flag)
    implicit none
    type(prorad_flags_st),intent(in)::flag(:) !< flagvalue
    integer(kind=kindOfInt)::proradFlags2int(size(flag))

    integer(kind=kindOfInt)::val(size(flag))
    val(:)=0
    where(flag%is_blocked       .eqv. .true.) val=val+1 !val+2**0
    where(flag%is_groundclutter .eqv. .true.) val=val+2**1
    where(flag%is_seaclutter    .eqv. .true.) val=val+2**2
    where(flag%is_otherclutter  .eqv. .true.) val=val+2**3
    where(flag%is_nodata        .eqv. .true.) val=val+2**4
    proradFlags2int=val
  end function proradFlags2int

#endif
end module conrad_proradxml_conv
