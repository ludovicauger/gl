PROGRAM example_pc_fwd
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
  !     TEST PROGRAM FOR PC-RTTOV FORWARD MODEL
  !          RTTOV VERSION 11
  !
  ! To run this program you must have the following files
  ! either resident in the same directory or set up as a
  ! symbolic link:
  !   the file containing input profiles (e.g. prof.dat)
  !   the file containing the list of channels for which
  !      to reconstruct radiances (e.g. radrec.dat) - optional
  !   the RTTOV "rtcoef" and "pccoef" coefficient files
  !
  ! The script run_example_pc_fwd.sh may be used to run this program.
  ! The output is generated in a file called example_pc_fwd_output.dat.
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
       & errorstatus_fatal,   &
       & inst_name,           &
       & surftype_sea

  ! rttov_types contains definitions of all RTTOV data types
  USE rttov_types, ONLY :     &
       & rttov_options,       &
       & rttov_coefs,         &
       & profile_type,        &
       & transmission_type,   &
       & radiance_type,       &
       & rttov_chanprof,      &
       & rttov_emissivity,    &
       & rttov_pccomp

  ! jpim, jprb and jplm are the RTTOV integer, real and logical KINDs
  USE parkind1, ONLY : jpim, jprb, jplm

  USE rttov_unix_env, ONLY : rttov_exit

  IMPLICIT NONE

#ifdef NECSX
use rttov_options_default_mod
#endif

#include "rttov_direct.intfb.h"
#include "rttov_read_coefs.intfb.h"
#include "rttov_dealloc_coefs.intfb.h"
#include "rttov_alloc_rad.intfb.h"
#include "rttov_alloc_transmission.intfb.h"
#include "rttov_alloc_pccomp.intfb.h"
#include "rttov_alloc_prof.intfb.h"
#include "rttov_user_options_checkinput.intfb.h"
#include "rttov_get_pc_predictindex.intfb.h"
#include "rttov_print_opts.intfb.h"
#include "rttov_print_profile.intfb.h"
#include "rttov_skipcommentline.intfb.h"

  !--------------------------
  !
  INTEGER(KIND=jpim), PARAMETER :: iup   = 20   ! unit for input profile file
  INTEGER(KIND=jpim), PARAMETER :: ioout = 21   ! unit for output

  ! RTTOV variables/structures
  !====================
  TYPE(rttov_options)                  :: opts           ! Options structure
  TYPE(rttov_coefs)                    :: coefs          ! Coefficients structure
  TYPE(rttov_chanprof),    ALLOCATABLE :: chanprof(:)    ! Input channel/profile list
  TYPE(profile_type),      ALLOCATABLE :: profiles(:)    ! Input profiles
  LOGICAL(KIND=jplm),      ALLOCATABLE :: calcemis(:)    ! Flag to indicate calculation of emissivity within RTTOV
  TYPE(rttov_emissivity),  ALLOCATABLE :: emissivity(:)  ! Input/output surface emissivity
  TYPE(transmission_type)              :: transmission   ! Output transmittances
  TYPE(radiance_type)                  :: radiance       ! Output radiances
  TYPE(rttov_pccomp)                   :: pccomp         ! Output PC structure
  INTEGER(KIND=jpim),      ALLOCATABLE :: channelsrec(:) ! Reconstructed radiance channel list

  INTEGER(KIND=jpim)                   :: errorstatus    ! Return error status of RTTOV subroutine calls

  INTEGER(KIND=jpim) :: alloc_status(10)
  CHARACTER(LEN=14)  :: NameOfRoutine = 'example_pc_fwd'

  ! variables for input
  !====================
  CHARACTER(LEN=256) :: coef_filename, pccoef_filename
  CHARACTER(LEN=256) :: prof_filename, radrec_filename
  INTEGER(KIND=jpim) :: nlevels
  INTEGER(KIND=jpim) :: nprof
  INTEGER(KIND=jpim) :: ipcbnd, ipcreg, npcscores
  INTEGER(KIND=jpim), POINTER :: predictindex(:)
  INTEGER(KIND=jpim) :: nchannels
  INTEGER(KIND=jpim) :: nchannelsrec
  INTEGER(KIND=jpim) :: nchanprof
  INTEGER(KIND=jpim) :: asw
  LOGICAL(KIND=jplm) :: exists
  ! loop variables
  INTEGER(KIND=jpim) :: j, lo, hi
  INTEGER(KIND=jpim) :: iprof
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

  ! In addition the following considerations apply to PC-RTTOV:
  !   - can only run for profiles over sea
  !   - surface emissivity must be calculated within RTTOV (calcemis TRUE)
  !   - clear atmosphere or cloudy with maritime and ice clouds only (not
  !     Baran scheme)
  !   - channels for PC predictors are stored in chanprof and are fixed
  !     according to the instrument and number of predictors
  !   - number of predictors is a function of the regression set (ipcbnd, ipcreg)
  !   - RTTOV optical depth coefficient file should be compatible with PCs
  !     (requires v9 predictors)
  !   - of the variable trace gases only water vapour and ozone input profiles
  !     are used by PC-RTTOV
  !   - the allowable set of channels for reconstructed radiances depends on
  !     the ipcbnd selected for IASI
  ! See user guide for more details on these points.

  errorstatus     = 0_jpim
  alloc_status(:) = 0_jpim

  !=====================================================
  !========== Interactive inputs == start ==============
  WRITE(0,*) 'enter name of rtcoef coefficient file (in current directory)'
  READ(*,*) coef_filename
  WRITE(0,*) 'enter name of PC coefficient file (in current directory)'
  READ(*,*) pccoef_filename
  WRITE(0,*) 'enter name of file containing profile data (in current directory)'
  READ(*,*) prof_filename
  WRITE(0,*) 'enter name of file containing reconstructed channel list (in current directory)'
  READ(*,*) radrec_filename
  WRITE(0,*) 'enter number of profiles'
  READ(*,*) nprof
  WRITE(0,*) 'enter number of profile levels'
  READ(*,*) nlevels
  WRITE(0,*) 'enter ipcbnd (AIRS: 1, IASI: 1-3)'
  READ(*,*) ipcbnd
  WRITE(0,*) 'enter ipcreg (1-4)'
  READ(*,*) ipcreg
  WRITE(0,*) 'enter number of pcscores (1-400)'
  READ(*,*) npcscores


  ! --------------------------------------------------------------------------
  ! 1. Initialise RTTOV options structure
  ! --------------------------------------------------------------------------

! Compiler workaround. REK (11-Apr-2012)
#ifdef NECSX
  call rttov_options_default(opts)
#endif
  opts % rt_ir % pc % addpc         = .TRUE.  ! Use PC-RTTOV
  opts % rt_ir % pc % ipcbnd        = ipcbnd
  opts % rt_ir % pc % ipcreg        = ipcreg

  ! In this example we reconstruct radiances if there is an input file
  ! containing a channel list
  INQUIRE(file=radrec_filename, exist=exists)
  IF (exists) THEN
    opts % rt_ir % pc % addradrec     = .TRUE.
  ELSE
    opts % rt_ir % pc % addradrec     = .FALSE.
  ENDIF

  opts % interpolation % addinterp  = .TRUE.  ! Allow interpolation of input profile
  opts % rt_all % addrefrac         = .TRUE.  ! Include refraction in path calc (always for PC)
  opts % rt_ir % addclouds          = .FALSE. ! Don't include cloud effects
  opts % rt_ir % addaerosl          = .FALSE. ! Don't include aerosol effects
  opts % rt_ir % ozone_data         = .TRUE.  ! We have an ozone profile
  opts % rt_ir % co2_data           = .FALSE. ! We do not have profiles
  opts % rt_ir % n2o_data           = .FALSE. !   for any other constituents
  opts % rt_ir % ch4_data           = .FALSE. !
  opts % rt_ir % co_data            = .FALSE. !
  opts % rt_mw % clw_data           = .FALSE. !
  opts % rt_ir % addsolar           = .FALSE. ! Do not include solar radiation

  !========== Interactive inputs == end ==============
  !===================================================


  ! --------------------------------------------------------------------------
  ! 2. Read coefficients
  ! --------------------------------------------------------------------------
  CALL rttov_read_coefs(errorstatus, coefs, opts, form_coef='formatted', &
                        file_coef=coef_filename, file_pccoef=pccoef_filename)
  IF (errorstatus /= errorstatus_success) THEN
    WRITE(*,*) 'fatal error reading coefficients'
    CALL rttov_exit(errorstatus)
  ENDIF

  ! Ensure the options and coefficients are consistent
  CALL rttov_user_options_checkinput(errorstatus, opts, coefs)
  IF (errorstatus /= errorstatus_success) THEN
    WRITE(*,*) 'error in rttov options'
    CALL rttov_exit(errorstatus)
  ENDIF


  ! --------------------------------------------------------------------------
  ! 3. Build the list of profile/channel indices in chanprof
  ! --------------------------------------------------------------------------

  ! The channel list in chanprof is the set of predictor channels for the PC scheme.
  ! This is determined by ipcbnd and ipcreg and is the same for all simulated profiles.
  ! The channel list may be obtained using the rttov_get_pc_predictindex subroutine:

  NULLIFY(predictindex)
  CALL rttov_get_pc_predictindex(errorstatus, opts, predictindex, file_pccoef=pccoef_filename)
  IF (errorstatus /= errorstatus_success) THEN
    WRITE(*,*) 'rttov_get_pc_predictindex fatal error'
    CALL rttov_exit(errorstatus)
  ENDIF
  nchannels = SIZE(predictindex)
  nchanprof = nchannels * nprof  ! Size of chanprof array is total number of channels over all profiles

  ! Pack channels
  ALLOCATE(chanprof(nchanprof))
  DO j = 1, nprof
    lo = (j - 1) * nchannels + 1
    hi = lo + nchannels - 1
    chanprof(lo:hi)%prof = j
    chanprof(lo:hi)%chan = predictindex(:)
  ENDDO

  ! Read list of channels for which to reconstruct radiances
  IF (opts % rt_ir % pc % addradrec) THEN
    OPEN(iup, file=TRIM(radrec_filename), status='old', iostat=ios)
    IF (ios /= 0) THEN
      WRITE(*,*) 'error opening radrec file ios= ', ios
      CALL rttov_exit(errorstatus_fatal)
    ENDIF
    CALL rttov_skipcommentline(iup, errorstatus)

    READ(iup,*) nchannelsrec
    CALL rttov_skipcommentline(iup, errorstatus)


    IF (nchannelsrec < 0) THEN
      ! If the number of channels is negative, don't reconstruct radiances at all

      opts % rt_ir % pc % addradrec = .FALSE.

    ELSE IF (nchannelsrec == 0) THEN
      ! If the number of channels is set to 0 then reconstruct all instrument channels

      nchannelsrec = coefs % coef % fmv_chn
      ALLOCATE(channelsrec(nchannelsrec))
      channelsrec(:) = (/ (j, j = 1, nchannelsrec) /)

    ELSE
      ! Otherwise read the channel list from the file

      ALLOCATE(channelsrec(nchannelsrec))
      READ(iup,*) channelsrec(:)

    ENDIF

    CLOSE(iup)
  ENDIF


  ! --------------------------------------------------------------------------
  ! 4. Allocate profiles, radiance and transmittance structures
  ! --------------------------------------------------------------------------

  asw = 1 ! Switch for allocation passed into RTTOV subroutines

  ! Allocate input profile arrays
  ALLOCATE(profiles(nprof), stat=alloc_status(1))
  IF (ANY(alloc_status /= 0)) THEN
    WRITE(*,*) 'mem allocation error for profile array'
    CALL rttov_exit(errorstatus_fatal)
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
    CALL rttov_exit(errorstatus)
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
    CALL rttov_exit(errorstatus)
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
    CALL rttov_exit(errorstatus)
  ENDIF

  ! Allocate pccomp structure for output PC scores and reconstructed radiances
  IF (opts % rt_ir % pc % addradrec) THEN
    CALL rttov_alloc_pccomp(  &
        & errorstatus,        &
        & pccomp,             &
        & npcscores * nprof,  &
        & asw,                &
        & init = .TRUE._jplm, &
        & nchannels_rec = nchannelsrec * nprof)
  ELSE
    CALL rttov_alloc_pccomp( &
        & errorstatus,       &
        & pccomp,            &
        & npcscores * nprof, &
        & asw,               &
        & init = .TRUE._jplm)
  ENDIF
  IF (errorstatus /= errorstatus_success) THEN
    WRITE(*,*) 'allocation error for pccomp arrays'
    CALL rttov_exit(errorstatus)
  ENDIF

  ! Allocate arrays for surface emissivity
  ALLOCATE(calcemis(nchanprof), stat=alloc_status(1))
  ALLOCATE(emissivity(nchanprof), stat=alloc_status(2))
  IF (ANY(alloc_status /= 0)) THEN
    WRITE(*,*) 'mem allocation error for emissivity arrays'
    CALL rttov_exit(errorstatus_fatal)
  ENDIF


  ! --------------------------------------------------------------------------
  ! 5. Read profile data
  ! --------------------------------------------------------------------------

  !===============================================
  !========== READ profiles == start =============
  OPEN(iup, file=TRIM(prof_filename), status='old', iostat=ios)
  IF (ios /= 0) THEN
    WRITE(*,*) 'error opening profile file ios= ', ios
    CALL rttov_exit(errorstatus_fatal)
  ENDIF
  CALL rttov_skipcommentline(iup, errorstatus)

  ! Loop over all profiles and read data for each one
  DO iprof = 1, nprof

    ! READ pressure (hPa), temp (K), WV (ppmv), O3 (ppmv)
    READ(iup,*) profiles(iprof) % p(:)
    CALL rttov_skipcommentline(iup, errorstatus)
    READ(iup,*) profiles(iprof) % t(:)
    CALL rttov_skipcommentline(iup, errorstatus)
    READ(iup,*) profiles(iprof) % q(:)
    CALL rttov_skipcommentline(iup, errorstatus)
    READ(iup,*) profiles(iprof) % o3(:)
    CALL rttov_skipcommentline(iup, errorstatus)

    ! 2 meter air variables
    READ(iup,*) profiles(iprof) % s2m % t, &
              & profiles(iprof) % s2m % q, &
              & profiles(iprof) % s2m % p, &
              & profiles(iprof) % s2m % u, &
              & profiles(iprof) % s2m % v, &
              & profiles(iprof) % s2m % wfetc
    CALL rttov_skipcommentline(iup, errorstatus)

    ! Skin temperature
    READ(iup,*) profiles(iprof) % skin % t
    CALL rttov_skipcommentline(iup, errorstatus)

    ! Elevation and latitude
    READ(iup,*) profiles(iprof) % elevation, &
              & profiles(iprof) % latitude
    CALL rttov_skipcommentline(iup, errorstatus)

    ! Satellite zenith angle
    READ(iup,*) profiles(iprof) % zenangle
    CALL rttov_skipcommentline(iup, errorstatus)

    ! Surface type must be sea
    profiles(iprof) % skin % surftype = surftype_sea

  ENDDO
  CLOSE(iup)

  !========== READ profiles == end =============
  !=============================================


  ! --------------------------------------------------------------------------
  ! 6. Specify surface emissivity
  ! --------------------------------------------------------------------------

  ! For PC-RTTOV calcemis must be true
  emissivity(:) % emis_in = 0._jprb
  calcemis(:) = .TRUE.


  ! --------------------------------------------------------------------------
  ! 7. Call RTTOV forward model
  ! --------------------------------------------------------------------------
  IF (opts % rt_ir % pc % addradrec) THEN
    CALL rttov_direct(                 &
          & errorstatus,               &! out   error flag
          & chanprof,                  &! in    channel and profile index structure
          & opts,                      &! in    options structure
          & profiles,                  &! in    profile array
          & coefs,                     &! in    coefficients strucutre
          & transmission,              &! inout computed transmittances for predictors
          & radiance,                  &! inout computed radiances for predictors
          & calcemis     = calcemis,   &! in    flag for internal emissivity calcs
          & emissivity   = emissivity, &! inout input/output emissivities per channel
          & pccomp       = pccomp,     &! inout computed PC scores
          & channels_rec = channelsrec) ! in    reconstructed channel list

  ELSE
    CALL rttov_direct(                &
          & errorstatus,              &! out   error flag
          & chanprof,                 &! in    channel and profile index structure
          & opts,                     &! in    options structure
          & profiles,                 &! in    profile array
          & coefs,                    &! in    coefficients strucutre
          & transmission,             &! inout computed transmittances for predictors
          & radiance,                 &! inout computed radiances for predictors
          & calcemis    = calcemis,   &! in    flag for internal emissivity calcs
          & emissivity  = emissivity, &! inout input/output emissivities per channel
          & pccomp      = pccomp)      ! inout computed PC scores
  ENDIF

  IF (errorstatus /= errorstatus_success) THEN
    WRITE (*,*) 'rttov_direct error'
    CALL rttov_exit(errorstatus)
  ENDIF


  ! --- Output the results --------------------------------------------------

  ! Open output file where results are written
  OPEN(ioout, file='output_'//NameOfRoutine//'.dat', status='unknown', form='formatted', iostat=ios)
  IF (ios /= 0) THEN
    WRITE(*,*) 'error opening the output file ios= ', ios
    CALL rttov_exit(errorstatus_fatal)
  ENDIF

  WRITE(ioout,*)' -----------------'
  WRITE(ioout,*)' Instrument ', inst_name(coefs % coef % id_inst)
  WRITE(ioout,*)' -----------------'
  WRITE(ioout,*)' '
  CALL rttov_print_opts(opts, lu=ioout)

  DO iprof = 1, nprof

    !
    !     OUTPUT RESULTS
    !
    WRITE(ioout,*)' '
    WRITE(ioout,*)' Profile ', iprof

    CALL rttov_print_profile(profiles(iprof), lu=ioout)

    WRITE(ioout,*)' '
    WRITE(ioout,*)' PC Scores '
    lo = 1 + (iprof-1) * npcscores
    hi = iprof * npcscores

    WRITE(ioout, '(A," = (")' ) 'PCCOMP%PCSCORES'
    WRITE(ioout, '(10(G15.6E3))') pccomp%pcscores(lo:hi)
    WRITE(ioout,*) ')'

    IF ( opts % rt_ir % pc % addradrec ) THEN
      lo = 1 + (iprof-1) * nchannelsrec
      hi = iprof * nchannelsrec
      WRITE(ioout,*)
      WRITE(ioout,*) 'Radiances reconstructed using principal components'
      WRITE(ioout, '(A," = (")' ) 'PCCOMP%TOTAL_PCCOMP'
      WRITE(ioout, '(10(G15.6E3))') pccomp % total_pccomp (lo:hi)
      WRITE(ioout,*) ')'

     WRITE(ioout,*)' '
      WRITE(ioout,*) 'Brightness temp equivalent to radiances reconstructed using PCs'
      WRITE(ioout, '(A," = (")' ) 'PCCOMP%BT_PCCOMP'
      WRITE(ioout, '(10(G15.6E3))') pccomp % bt_pccomp (lo:hi)
      WRITE(ioout,*) ')'
      WRITE(ioout,*)
    ENDIF

  ENDDO

  ! Close output file
  CLOSE(ioout, iostat=ios)
  IF (ios /= 0) THEN
    WRITE(*,*) 'error closing the output file ios= ', ios
    CALL rttov_exit(errorstatus_fatal)
  ENDIF

  ! --- End of output section -----------------------------------------------


  ! --------------------------------------------------------------------------
  ! 8. Deallocate all RTTOV arrays and structures
  ! --------------------------------------------------------------------------
  DEALLOCATE (chanprof,    stat=alloc_status(1))
  DEALLOCATE (emissivity,  stat=alloc_status(2))
  DEALLOCATE (calcemis,    stat=alloc_status(3))
  IF (ALLOCATED(channelsrec))   DEALLOCATE (channelsrec, stat=alloc_status(4))
  IF (ASSOCIATED(predictindex)) DEALLOCATE (predictindex, stat=alloc_status(5))
  IF (ANY(alloc_status /= 0)) THEN
    WRITE(*,*) 'mem dellocation error'
  ENDIF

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

  ! Deallocate pccomp arrays
  CALL rttov_alloc_pccomp(errorstatus, pccomp, npcscores * nprof, asw)
  IF(errorstatus /= errorstatus_success) THEN
    WRITE(*,*) 'pccomp deallocation error'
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

END PROGRAM example_pc_fwd
