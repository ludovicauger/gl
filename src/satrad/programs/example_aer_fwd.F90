PROGRAM example_aer_fwd
  !
  ! Copyright:
  !    This software was developed within the context of
  !    the EUMETSAT Satellite Application Facility on
  !    Numerical Weather Prediction (NWP SAF), under the
  !    Cooperation Agreement dated 25 November 1998, between
  !    EUMETSAT and the Met Office, UK, by one or more partners
  !    within the NWP SAF. The partners in the NWP SAF are
  !    the Met Office, ECMWF, KNMI and MeteoFrance.
  !
  !    Copyright 2010, EUMETSAT, All Rights Reserved.
  !
  !     *************************************************************
  !
  !     TEST PROGRAM FOR RTTOV FORWARD MODEL WITH AEROSOLS
  !          RTTOV VERSION 11
  !
  ! Demonstrating how to supply user-defined aerosol optical
  ! parameters to RTTOV.
  !
  ! To run this program you must have the following files
  ! either resident in the same directory or set up as a
  ! symbolic link:
  !   prof.dat (input profile)
  !   the aerosol optical parameter file specified by name in the input dialogue
  !   the RTTOV coefficient file specified by name in the input dialogue
  !
  ! The script run_example_aer_fwd.sh may be used to run this program.
  ! The output is generated in a file called example_aer_fwd_output.dat.
  !
  !
  ! To adapt the code to their own applications users should
  ! edit the code highlighted like this:
  !     !================================
  !     !======Read =====start===========
  !          code to be modified
  !     !======Read ===== end ===========
  !     !================================
  !
  ! Current Code Owner: SAF NWP
  !
  ! Code Description:
  !   Language:          Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !

  ! rttov_const contains useful RTTOV constants
  USE rttov_const, ONLY :     &
       & errorstatus_success, &
       & platform_name,       &
       & inst_name

  ! rttov_types contains definitions of all RTTOV data types
  USE rttov_types, ONLY :     &
       & rttov_options,       &
       & rttov_coefs,         &
       & profile_type,        &
       & transmission_type,   &
       & radiance_type,       &
       & rttov_chanprof,      &
       & rttov_emissivity,    &
       & rttov_reflectance,   &
       & rttov_opt_param

  ! jpim, jprb and jplm are the RTTOV integer, real and logical KINDs
  USE parkind1, ONLY : jpim, jprb, jplm

  IMPLICIT NONE

#include "rttov_direct.intfb.h"
#include "rttov_read_coefs.intfb.h"
#include "rttov_copy_prof.intfb.h"
#include "rttov_dealloc_coefs.intfb.h"
#include "rttov_alloc_rad.intfb.h"
#include "rttov_alloc_transmission.intfb.h"
#include "rttov_alloc_prof.intfb.h"
#include "rttov_alloc_opt_param.intfb.h"
#include "rttov_init_opt_param.intfb.h"
#include "rttov_bpr_init.intfb.h"
#include "rttov_bpr_calc.intfb.h"
#include "rttov_bpr_dealloc.intfb.h"
#include "rttov_user_options_checkinput.intfb.h"
#include "rttov_print_opts.intfb.h"
#include "rttov_print_profile.intfb.h"

! Optionally use emissivity atlas
! #include "rttov_setup_emis_atlas.interface"
! #include "rttov_get_emis.interface"
! #include "rttov_deallocate_emis_atlas.interface"

! Optionally use BRDF atlas
! #include "rttov_setup_brdf_atlas.interface"
! #include "rttov_get_brdf.interface"
! #include "rttov_deallocate_brdf_atlas.interface"

  !--------------------------
  !
  INTEGER(KIND=jpim), PARAMETER :: iup   = 20   ! unit for input profile file
  INTEGER(KIND=jpim), PARAMETER :: ioout = 21   ! unit for output
  INTEGER(KIND=jpim), PARAMETER :: mxchn = 9000 ! max number of channels

  ! One profile per call for this simple example
  INTEGER(KIND=jpim)            :: nprof = 1    ! Number of profiles per call

  ! RTTOV variables/structures
  !====================
  TYPE(rttov_options)                  :: opts           ! Options structure
  TYPE(rttov_coefs)                    :: coefs          ! Coefficients structure
  TYPE(rttov_chanprof),    ALLOCATABLE :: chanprof(:)    ! Input channel/profile list
  TYPE(profile_type),      ALLOCATABLE :: profiles(:)    ! Input profiles
  TYPE(rttov_opt_param)                :: aer_opt_param  ! Input aerosol optical parameters
  LOGICAL(KIND=jplm),      ALLOCATABLE :: calcemis(:)    ! Flag to indicate calculation of emissivity within RTTOV
  TYPE(rttov_emissivity),  ALLOCATABLE :: emissivity(:)  ! Input/output surface emissivity
  LOGICAL(KIND=jplm),      ALLOCATABLE :: calcrefl(:)    ! Flag to indicate calculation of BRDF within RTTOV
  TYPE(rttov_reflectance), ALLOCATABLE :: reflectance(:) ! Input/output surface BRDF
  TYPE(transmission_type)              :: transmission   ! Output transmittances
  TYPE(radiance_type)                  :: radiance       ! Output radiances

  INTEGER(KIND=jpim)                   :: errorstatus    ! Return error status of RTTOV subroutine calls


  INTEGER(KIND=jpim) :: alloc_status(10)
  CHARACTER(LEN=15)  :: NameOfRoutine = 'example_aer_fwd'

  ! variables for input
  !====================
  INTEGER(KIND=jpim) :: input_chan(mxchn)
  REAL(KIND=jprb)    :: input_ems(mxchn), input_brdf(mxchn)
  CHARACTER(LEN=256) :: coef_filename
  CHARACTER(LEN=256) :: file_aer_opt_param
  INTEGER(KIND=jpim) :: isurf
  INTEGER(KIND=jpim) :: iwater
  REAL(KIND=jprb)    :: zenith
  INTEGER(KIND=jpim) :: dosolar
  REAL(KIND=jprb)    :: azimut
  REAL(KIND=jprb)    :: elevation
  REAL(KIND=jprb)    :: latitude
  REAL(KIND=jprb)    :: longitude
  INTEGER(KIND=jpim) :: imonth
  REAL(KIND=jprb)    :: sunzang
  REAL(KIND=jprb)    :: sunazang
  INTEGER(KIND=jpim) :: nlevels
  INTEGER(KIND=jpim) :: nchannels
  INTEGER(KIND=jpim) :: nchanprof
  INTEGER(KIND=jpim) :: nphangle
  INTEGER(KIND=jpim) :: ivch, ich
  REAL(KIND=jprb)    :: ems_val, brdf_val
  INTEGER(KIND=jpim) :: asw
  REAL(KIND=jprb), ALLOCATABLE :: emis(:), brdf(:)
  INTEGER(KIND=jpim), ALLOCATABLE :: nchan(:)
  ! loop variables
  INTEGER(KIND=jpim) :: i, j, jch
  INTEGER(KIND=jpim) :: nch
  INTEGER(KIND=jpim) :: iprof, joff
  INTEGER            :: ios

  !- End of header --------------------------------------------------------

  ! The usual steps to take when running RTTOV are as follows:
  !   1. Specify required RTTOV options
  !   2. Read coefficients
  !   3. Set up the chanprof array with the channels/profiles to simulate
  !   4. Allocate RTTOV profile, radiance and transmittance structures
  !   5. Read input profile(s)
  !   6. Set up surface emissivity and/or reflectance
  !   7. Call rttov_direct and store results
  !   8. Deallocate all structures and arrays

  ! In this example we supply a profile of the optical parameters for each
  ! channel. Therefore an aerosol coefficient file is not required.

  ! The optical parameters required in the input file are:
  !   - absorption coefficients for all channels for each layer
  !   - scattering coefficients for all channels for each layer
  !   - the list of angles for which the phase function is defined
  !   - the phase function over all angles for each channel for each layer

  ! The phase functions are used to calculate the "b parameters" which are
  ! required by the RTTOV scattering parameterisation. This calculation is
  ! relatively slow so you may want to consider calculating the b parameters
  ! off-line and storing them in a file if possible.

  ! The additional steps required when running with optical parameters are:
  !   1. Allocate the optical parameter structure
  !   2. Read the optical parameters from the input file
  !   3. Calculate the b parameters from the phase functions
  !   4. Call rttov_init_opt_params to pre-calculate some phase angle data
  !      (for solar calculations only)

  errorstatus     = 0_jpim
  alloc_status(:) = 0_jpim

  !=====================================================
  !========== Interactive inputs == start ==============
  WRITE(0,*) 'enter name of coefficient file (in current directory)'
  READ(*,*) coef_filename
  WRITE(0,*) 'enter name of aerosol optical parameter file (in current directory)'
  READ(*,*) file_aer_opt_param
  WRITE(0,*) 'enter surface type (0=land, 1=sea, 2=ice/snow)'
  READ(*,*) isurf
  WRITE(0,*) 'enter water type (0=fresh water, 1=ocean water)'
  READ(*,*) iwater
  WRITE(0,*) 'enter number of profile levels'
  READ(*,*) nlevels
  WRITE(0,*) 'enter zenith angle in degrees'
  READ(*,*) zenith
  WRITE(0,*) 'turn on solar simulations? (0=no, 1=yes)'
  READ(*,*) dosolar
  WRITE(0,*) 'enter number of angles for which phase function is defined'
  READ(*,*) nphangle

  ! Prescribe other inputs
  azimut = 0._jprb     ! Satellite azimuth angle
  sunzang = 45._jprb   ! Solar zenith angle
  sunazang = 30._jprb  ! Solar azimuth angle
  elevation = 0._jprb  ! Elevation of surface
  latitude = 0._jprb   ! Profile latitude
  longitude = 30._jprb ! Profile longitude - only used by emissivity/BRDF atlases
  imonth = 8_jpim      ! Month index - only used by emissivity/BRDF atlases

  ! Read channel list including input surface emissivities and reflectances
  nchannels = 0_jpim
  READ(*,*,iostat=ios) ich, ivch, ems_val, brdf_val ! channel number, validity, emissivity, reflectance
  DO WHILE (ios == 0 )
    IF (ivch /= 0) THEN
      nchannels = nchannels + 1_jpim
      input_chan(nchannels) = ich
      input_ems(nchannels)  = ems_val
      input_brdf(nchannels) = brdf_val
    ENDIF
    READ(*,*,iostat=ios) ich, ivch, ems_val, brdf_val
  ENDDO


  ! --------------------------------------------------------------------------
  ! 1. Initialise RTTOV options structure
  ! --------------------------------------------------------------------------
  IF (dosolar == 1) THEN
    opts % rt_ir % addsolar = .TRUE.          ! Include solar radiation
  ELSE
    opts % rt_ir % addsolar = .FALSE.         ! Do not include solar radiation
  ENDIF
  opts % interpolation % addinterp  = .TRUE.  ! Allow interpolation of input profile
  opts % rt_all % addrefrac         = .TRUE.  ! Include refraction in path calc
  opts % rt_ir % addclouds          = .FALSE. ! Don't include cloud effects
  opts % rt_ir % ozone_data         = .TRUE.  ! We have an ozone profile
  opts % rt_ir % co2_data           = .FALSE. ! We do not have profiles
  opts % rt_ir % n2o_data           = .FALSE. !   for any other constituents
  opts % rt_ir % ch4_data           = .FALSE. !
  opts % rt_ir % co_data            = .FALSE. !
  opts % rt_mw % clw_data           = .FALSE. !

  opts % rt_ir % addaerosl          = .TRUE.  ! Include aerosol effects
  opts % rt_ir % user_aer_opt_param = .TRUE.  ! Supply optical parameters explictly

  !========== Interactive inputs == end ==============
  !===================================================


  ! --------------------------------------------------------------------------
  ! 2. Read coefficients
  ! --------------------------------------------------------------------------
  CALL rttov_read_coefs(errorstatus, coefs, opts, form_coef='formatted', file_coef=coef_filename)
  IF (errorstatus /= errorstatus_success) THEN
    WRITE(*,*) 'fatal error reading coefficients'
    STOP
  ENDIF

  ! Ensure input number of channels is not higher than number stored in coefficient file
  IF (nchannels > coefs % coef % fmv_chn) THEN
    nchannels = coefs % coef % fmv_chn
  ENDIF

  ! Ensure the options and coefficients are consistent
  CALL rttov_user_options_checkinput(errorstatus, opts, coefs)
  IF (errorstatus /= errorstatus_success) THEN
    WRITE(*,*) 'error in rttov options'
    STOP
  ENDIF


  ! --------------------------------------------------------------------------
  ! 3. Build the list of profile/channel indices in chanprof
  ! --------------------------------------------------------------------------

  ! In general the number of channels simulated per profile can vary, but for
  ! this example we simulate all specified channels for each profile.

  ALLOCATE(nchan(nprof))     ! Number of channels per profile
  nchan(:) = nchannels
  nchanprof = SUM(nchan(:))  ! Size of chanprof array is total number of channels over all profiles

  ! Pack channels and input emissivity arrays
  ALLOCATE(chanprof(nchanprof))
  ALLOCATE(emis(nchanprof))
  ALLOCATE(brdf(nchanprof))

  nch = 0_jpim
  DO j = 1, nprof
    DO jch = 1, nchan(j)
      nch = nch + 1_jpim
      chanprof(nch)%prof = j
      chanprof(nch)%chan = input_chan(jch)
      emis(nch)          = input_ems(jch)
      brdf(nch)          = input_brdf(jch)
    ENDDO
  ENDDO


  ! --------------------------------------------------------------------------
  ! 4. Allocate profiles, radiance and transmittance structures
  ! --------------------------------------------------------------------------

  asw = 1 ! Switch for allocation passed into RTTOV subroutines

  ! Allocate input profile arrays
  ALLOCATE(profiles(nprof), stat=alloc_status(1))
  IF (ANY(alloc_status /= 0)) THEN
    WRITE(*,*) 'mem allocation error for profile array'
    STOP
  ENDIF
  CALL rttov_alloc_prof(         &
      & errorstatus,             &
      & nprof,                   &
      & profiles,                &
      & nlevels,                 &
      & opts,                    &
      & asw,                     &
      & coefs=coefs,             &
      & init=.TRUE._jplm         )
  IF (errorstatus /= errorstatus_success) THEN
    WRITE(*,*) 'allocation error for profile arrays'
    STOP
  ENDIF

  ! Allocate aerosol optical parameter arrays
  CALL rttov_alloc_opt_param( &
      & errorstatus,          &
      & aer_opt_param,        &
      & nchanprof,            &
      & nlevels-1_jpim,       &
      & nphangle,             &
      & asw)
  IF (errorstatus /= errorstatus_success) THEN
    WRITE(*,*) 'allocation error for aer_opt_param arrays'
    STOP
  ENDIF

  ! Allocate output radiance arrays
  CALL rttov_alloc_rad( &
      & errorstatus,    &
      & nchanprof,      &
      & radiance,       &
      & nlevels-1_jpim, &
      & asw)
  IF (errorstatus /= errorstatus_success) THEN
    WRITE(*,*) 'allocation error for radiance arrays'
    STOP
  ENDIF

  ! Allocate transmittance structure
  CALL rttov_alloc_transmission( &
      & errorstatus,             &
      & transmission,            &
      & nlevels-1_jpim,          &
      & nchanprof,               &
      & asw,                     &
      & init=.TRUE._jplm)
  IF (errorstatus /= errorstatus_success) THEN
    WRITE(*,*) 'allocation error for transmission arrays'
    STOP
  ENDIF

  ! Allocate arrays for surface emissivity
  ALLOCATE(calcemis(nchanprof), stat=alloc_status(1))
  ALLOCATE(emissivity(nchanprof), stat=alloc_status(2))
  IF (ANY(alloc_status /= 0)) THEN
    WRITE(*,*) 'mem allocation error for emissivity arrays'
    STOP
  ENDIF

  ! Allocate arrays for surface reflectance
  ALLOCATE(calcrefl(nchanprof), stat=alloc_status(1))
  ALLOCATE(reflectance(nchanprof), stat=alloc_status(2))
  IF (ANY(alloc_status /= 0)) THEN
    WRITE(*,*) 'memallocation error for reflectance arrays'
    STOP
  ENDIF

  ! Optionally initialise the RTTOV emissivity atlas
!   CALL rttov_setup_emis_atlas(   &
!               errorstatus,       &
!               imonth,            &
!               coefs,             &
!               path='../../emis_data')  ! The default path to atlas data
!   IF (errorstatus /= errorstatus_success) THEN
!     WRITE(*,*) 'error initialising emissivity atlas'
!     STOP
!   ENDIF

  ! Optionally initialise the RTTOV BRDF atlas
!   CALL rttov_setup_brdf_atlas(   &
!               errorstatus,       &
!               imonth,            &
!               coefs,             &
!               path='../../brdf_data')  ! The default path to atlas data
!   IF (errorstatus /= errorstatus_success) THEN
!     WRITE(*,*) 'error initialising BRDF atlas'
!     STOP
!   ENDIF


  ! --------------------------------------------------------------------------
  ! 5. Read profile data
  ! --------------------------------------------------------------------------

  !===============================================
  !========== READ profile == start ==============
  OPEN(iup, file='prof.dat', status='old', iostat=ios)
  IF (ios /= 0) THEN
    WRITE(*,*) 'error opening profile file ios= ', ios
    STOP
  ENDIF

  ! READ pressure (hPa), temp (K), WV (ppmv), O3 (ppmv)
  READ(iup,*) profiles(1) % p(:)
  READ(iup,*) profiles(1) % t(:)
  READ(iup,*) profiles(1) % q(:)
  READ(iup,*) profiles(1) % o3(:)

  ! 2 meter air variables
  READ(iup,*) profiles(1) % s2m % t, &
            & profiles(1) % s2m % q, &
            & profiles(1) % s2m % p, &
            & profiles(1) % s2m % u, &
            & profiles(1) % s2m % v, &
            & profiles(1) % s2m % wfetc

  ! Skin variables
  READ(iup,*) profiles(1) % skin % t, &
            & profiles(1) % skin % fastem   ! FASTEM only applies to MW instruments

  ! Cloud variables for simple cloud scheme (set cfraction to 0. to turn this off)
  READ(iup,*) profiles(1) % ctp,&
            & profiles(1) % cfraction
  CLOSE(iup)

  ! Other variables from interactive inputs
  profiles(1) % zenangle    = zenith
  profiles(1) % azangle     = azimut
  profiles(1) % latitude    = latitude
  profiles(1) % longitude   = longitude     ! Only required by emissivity atlases
  profiles(1) % elevation   = elevation
  profiles(1) % sunzenangle = sunzang
  profiles(1) % sunazangle  = sunazang
  ! Surface type
  profiles(1) % skin % surftype  = isurf
  profiles(1) % skin % watertype = iwater


  ! --------------------------------------------------------------------------
  ! Read the aerosol optical parameter data for a single atmospheric profile
  ! --------------------------------------------------------------------------

  ! The parameters are supplied per channel so this file is specific to the instrument
  OPEN(iup, file=file_aer_opt_param, status='old', iostat=ios)
  IF (ios /= 0) THEN
    WRITE(*,*) 'error opening profile file ios= ', ios
    STOP
  ENDIF

  ! Read absorption and scattering coefficients for each channel for each layer
  DO i = 1, nlevels-1_jpim
    READ(iup,*) aer_opt_param % abs(1:nchannels,i)
  ENDDO
  DO i = 1, nlevels-1_jpim
    READ(iup,*) aer_opt_param % sca(1:nchannels,i)
  ENDDO

  ! Read in the angles over which the phase function is defined
  READ(iup,*) aer_opt_param % phangle(:)

  ! Read in phase function: each full phase function read for each channel for each layer
  DO i = 1, nlevels-1_jpim
    DO j = 1, nchannels
      READ(iup,*) aer_opt_param % pha(j,i,:)
    ENDDO
  ENDDO

  CLOSE(iup)


  ! The "b parameters" must be calculated from the phase functions (this could be done
  ! off-line and the b parameters could be stored to avoid repeating this calculation
  ! for the same phase functions). NB if the phase function is the same for multiple
  ! layers it does not need re-calculating for every layer.

  WRITE(*,*) 'calculating b parameters...'

  ! Initialise the data for the bpr calculation
  CALL rttov_bpr_init(aer_opt_param % phangle(:), errorstatus)
  IF (errorstatus /= errorstatus_success) THEN
    WRITE(*,*) 'error calling rttov_bpr_init'
    STOP
  ENDIF

  ! Calculate the b parameter for each channel for each layer
  DO i = 1, nlevels-1_jpim
    DO j = 1, nchannels

      ! Only do calculation for layers containing aerosols
      IF (ANY(aer_opt_param % pha(j,i,:) > 0._jprb)) THEN

        CALL rttov_bpr_calc(aer_opt_param % pha(j,i,:), &! input phase function
                          & aer_opt_param % phangle(:), &! input phase angles
                          & aer_opt_param % bpr(j,i),   &! output b parameter
                          & errorstatus)
        IF (errorstatus /= errorstatus_success) THEN
          WRITE(*,*) 'error calculating b parameters'
          STOP
        ENDIF

      ELSE
        aer_opt_param % bpr(j,i) = 0._jprb
      ENDIF

    ENDDO
  ENDDO

  ! Deallocate the data for the bpr calculation
  CALL rttov_bpr_dealloc(errorstatus)
  IF (errorstatus /= errorstatus_success) THEN
    WRITE(*,*) 'error calling rttov_bpr_dealloc'
  ENDIF

  WRITE(*,*) 'done calculating b parameters'

  ! If doing solar calculations pre-calculate some phase angle data for scattering calculations
  ! This needs to be re-run if the phase *angles* change (but not phase *functions*)
  IF (opts % rt_ir % addsolar) THEN
    CALL rttov_init_opt_param(errorstatus, opts, aer_opt_param)
    IF (errorstatus /= errorstatus_success) THEN
      WRITE(*,*) 'error initialising aer_opt_param'
      STOP
    ENDIF
  ENDIF

  !========== READ profile == end ==============
  !=============================================

  ! This is just an example for the case of multiple profiles per call
  ! If nprof > 1 then copy profile 1 to 2..nprof and modify the skin temperature
  IF (nprof > 1_jpim) THEN
    DO iprof = 2, nprof
      CALL rttov_copy_prof(            &
            & profiles(iprof:iprof),   &
            & profiles(1_jpim:1_jpim), &
            & larray=.TRUE._jplm,      &
            & lscalar=.TRUE._jplm)
      ! Introduce some variability
      profiles(iprof) % skin % t = profiles(1) % skin % t + (iprof-1)

      joff = (iprof - 1_jpim) * nchannels
      aer_opt_param % abs(1+joff:nchannels+joff,:) = aer_opt_param % abs(1:nchannels,:)
      aer_opt_param % sca(1+joff:nchannels+joff,:) = aer_opt_param % sca(1:nchannels,:)
      aer_opt_param % bpr(1+joff:nchannels+joff,:) = aer_opt_param % bpr(1:nchannels,:)
      aer_opt_param % pha(1+joff:nchannels+joff,:,:) = aer_opt_param % pha(1:nchannels,:,:)

    ENDDO
  ENDIF


  ! --------------------------------------------------------------------------
  ! 6. Specify surface emissivity and reflectance
  ! --------------------------------------------------------------------------
  ! Optionally use emissivity atlas instead of input emissivities
!   CALL rttov_get_emis(              &
!             errorstatus,            &
!             chanprof,               &
!             profiles,               &
!             coefs,                  &
!             emissivity=emis(:))
!   IF (errorstatus /= errorstatus_success) THEN
!     WRITE(*,*) 'error reading emissivity atlas'
!     STOP
!   ENDIF

  ! Copy emissivities into RTTOV input emissivity array
  emissivity(:) % emis_in = emis(:)

  ! Calculate emissivity within RTTOV where the input emissivity value is
  ! less than 0.01
  calcemis(:) = emis(:) < 0.01_jprb

  ! Optionally use BRDF atlas instead of input BRDFs
!   CALL rttov_get_brdf(              &
!             errorstatus,            &
!             chanprof,               &
!             profiles,               &
!             coefs,                  &
!             brdf=brdf(:))
!   IF (errorstatus /= errorstatus_success) THEN
!     WRITE(*,*) 'error reading BRDF atlas'
!     STOP
!   ENDIF

  ! Copy BRDFs into RTTOV input reflectance array
  reflectance(:) % refl_in = brdf(:)

  ! Calculate BRDF within RTTOV where the input BRDF value is zero or less
  calcrefl(:) = brdf(:) <= 0._jprb


  ! --------------------------------------------------------------------------
  ! 7. Call RTTOV forward model
  ! --------------------------------------------------------------------------
  CALL rttov_direct(                   &
        & errorstatus,                 &! out   error flag
        & chanprof,                    &! in    channel and profile index structure
        & opts,                        &! in    options structure
        & profiles,                    &! in    profile array
        & coefs,                       &! in    coefficients strucutre
        & transmission,                &! inout computed transmittances
        & radiance,                    &! inout computed radiances
        & calcemis    = calcemis,      &! in    flag for internal emissivity calcs
        & emissivity  = emissivity,    &! inout input/output emissivities per channel
        & calcrefl    = calcrefl,      &! in    flag for internal BRDF calcs
        & reflectance = reflectance,   &! inout input/output BRDFs per channel
        & aer_opt_param = aer_opt_param)! in    aerosol optical parameters

  IF (errorstatus /= errorstatus_success) THEN
    WRITE (*,*) 'rttov_direct error'
    STOP
  ENDIF


  ! --- Output the results --------------------------------------------------

  ! Open output file where results are written
  OPEN(ioout, file='output_'//NameOfRoutine//'.dat', status='unknown', form='formatted', iostat=ios)
  IF (ios /= 0) THEN
    WRITE(*,*) 'error opening the output file ios= ', ios
    STOP
  ENDIF

  WRITE(ioout,*)' -----------------'
  WRITE(ioout,*)' Instrument ', inst_name(coefs % coef % id_inst)
  WRITE(ioout,*)' -----------------'
  WRITE(ioout,*)' '
  CALL rttov_print_opts(opts, lu=ioout)

  DO iprof = 1, nprof

    joff = (iprof-1_jpim) * nchannels

    !
    !     OUTPUT RESULTS
    !
    WRITE(ioout,*)' '
    WRITE(ioout,*)' Profile ', iprof

    CALL rttov_print_profile(profiles(iprof), lu=ioout)
    WRITE(ioout,777) platform_name(coefs % coef % id_platform), coefs % coef % id_sat

    WRITE(ioout,*)'CHANNELS PROCESSED:'
    WRITE(ioout,111) (chanprof(j) % chan, j = 1+joff, nchannels+joff)
    WRITE(ioout,*)' '
    WRITE(ioout,222) (radiance % bt(j), j = 1+joff, nchannels+joff)
    IF (opts % rt_ir % addsolar) THEN
      WRITE(ioout,*)' '
      WRITE(ioout,*)'CALCULATED REFLECTANCES (BRF): SAT =', coefs % coef % id_sat
      WRITE(ioout,444) (radiance % refl(j), j = 1+joff, nchannels+joff)
    ENDIF
    WRITE(ioout,*)' '
    WRITE(ioout,*)'CALCULATED RADIANCES: SAT =', coefs % coef % id_sat
    WRITE(ioout,222) (radiance % total(j), j = 1+joff, nchannels+joff)
    WRITE(ioout,*)'CALCULATED SURFACE EMISSIVITIES: SAT =', coefs % coef % id_sat
    WRITE(ioout,444) (emissivity(j) % emis_out, j = 1+joff, nchannels+joff)
    IF (opts % rt_ir % addsolar) THEN
      WRITE(ioout,*)' '
      WRITE(ioout,*)'CALCULATED SURFACE BRDF: SAT =', coefs % coef % id_sat
      WRITE(ioout,444) (reflectance(j) % refl_out, j = 1+joff, nchannels+joff)
    ENDIF
  ENDDO

  ! Close output file
  CLOSE(ioout, iostat=ios)
  IF (ios /= 0) THEN
    WRITE(*,*) 'error closing the output file ios= ', ios
    STOP
  ENDIF

  ! --- End of output section -----------------------------------------------


  ! --------------------------------------------------------------------------
  ! 8. Deallocate all RTTOV arrays and structures
  ! --------------------------------------------------------------------------
  DEALLOCATE (emis,        stat=alloc_status(1))
  DEALLOCATE (brdf,        stat=alloc_status(2))
  DEALLOCATE (nchan,       stat=alloc_status(3))
  DEALLOCATE (chanprof,    stat=alloc_status(4))
  DEALLOCATE (emissivity,  stat=alloc_status(5))
  DEALLOCATE (calcemis,    stat=alloc_status(6))
  DEALLOCATE (reflectance, stat=alloc_status(7))
  DEALLOCATE (calcrefl,    stat=alloc_status(8))

  IF (ANY(alloc_status /= 0)) THEN
    WRITE(*,*) 'mem dellocation error'
  ENDIF

  ! Deallocate emissivity atlas
!   CALL rttov_deallocate_emis_atlas(coefs)

  ! Deallocate BRDF atlas
!   CALL rttov_deallocate_brdf_atlas(coefs)

  asw = 0 ! Switch for deallocation passed into RTTOV subroutines

  ! Deallocate radiance arrays
  CALL rttov_alloc_rad(errorstatus, nchannels, radiance, nlevels-1_jpim, asw)
  IF(errorstatus /= errorstatus_success) THEN
    WRITE(*,*) 'radiance deallocation error'
  ENDIF

  ! Deallocate transmission arrays
  CALL rttov_alloc_transmission(errorstatus, transmission, nlevels-1_jpim, nchannels, asw)
  IF (errorstatus /= errorstatus_success) THEN
    WRITE(*,*) 'transmission deallocation error'
  ENDIF

  ! Deallocate aerosol optical parameter arrays
  CALL rttov_alloc_opt_param(errorstatus, aer_opt_param, nchanprof, nlevels-1_jpim, nphangle, asw)
  IF (errorstatus /= errorstatus_success) THEN
    WRITE(*,*) 'aer_opt_param deallocation error'
  ENDIF

  ! Deallocate profile arrays
  CALL rttov_alloc_prof(errorstatus, nprof, profiles, nlevels, opts, asw)
  IF (errorstatus /= errorstatus_success .or. alloc_status(1) /= 0) THEN
    WRITE(*,*) 'profile deallocation error'
  ENDIF
  DEALLOCATE(profiles, stat=alloc_status(1))
  IF (alloc_status(1) /= 0) THEN
    WRITE(*,*) 'mem deallocation error for profile array'
  ENDIF

  CALL rttov_dealloc_coefs(errorstatus, coefs)
  IF (errorstatus /= errorstatus_success) THEN
    WRITE(*,*) 'coefs deallocation error'
  ENDIF


! Format definitions for output
111  FORMAT(1X,10I8)
222  FORMAT(1X,10F8.2)
444  FORMAT(1X,10F8.3)
777  FORMAT(/,'CALCULATED BRIGHTNESS TEMPERATURES: SAT = ',A8,I3)

END PROGRAM example_aer_fwd
