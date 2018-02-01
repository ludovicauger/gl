PROGRAM example_htfrtc_fwd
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
  !    Copyright 2016, EUMETSAT, All Rights Reserved.
  !
  !     *************************************************************
  !
  !     TEST PROGRAM FOR HT-FRTC FORWARD MODEL
  !          RTTOV VERSION 12
  !
  ! This program requires the following files:
  !   the file containing input profiles (e.g. prof.dat)
  !   the file containing the list of channels for which
  !      to reconstruct radiances (e.g. radrec.dat) - optional
  !   the HT-FRTC training data for the instrument being simulated
  !
  ! The script run_example_htfrtc_fwd.sh may be used to run this program.
  ! The output is generated in a file called example_htfrtc_fwd_output.dat.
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

  ! rttov_const contains useful RTTOV constants
  USE rttov_const, ONLY :     &
         errorstatus_success, &
         errorstatus_fatal

  ! rttov_types contains definitions of all RTTOV data types
  USE rttov_types, ONLY :     &
         rttov_options,       &
         rttov_coefs,         &
         rttov_profile,       &
         rttov_transmission,  &
         rttov_radiance,      &
         rttov_chanprof,      &
         rttov_emissivity,    &
         rttov_pccomp

  ! jpim, jprb and jplm are the RTTOV integer, real and logical KINDs
  USE parkind1, ONLY : jpim, jplm

  USE rttov_unix_env, ONLY : rttov_exit, rttov_upper_case

  IMPLICIT NONE

#include "rttov_direct.intfb.h"
#include "rttov_alloc_prof.intfb.h"
#include "rttov_alloc_pccomp.intfb.h"
#include "rttov_print_opts.intfb.h"
#include "rttov_print_profile.intfb.h"
#include "rttov_skipcommentline.intfb.h"

  !--------------------------
  !
  INTEGER(KIND=jpim), PARAMETER :: iup   = 20   ! unit for input profile file
  INTEGER(KIND=jpim), PARAMETER :: ioout = 21   ! unit for output

  ! RTTOV variables/structures
  !====================
  TYPE(rttov_options)             :: opts                     ! Options structure
  TYPE(rttov_coefs)               :: coefs                    ! Required argument, unused by HT-FRTC
  TYPE(rttov_chanprof),   POINTER :: chanprof(:)    => NULL() ! Required argument, unused by HT-FRTC
  LOGICAL(KIND=jplm),     POINTER :: calcemis(:)    => NULL() ! Currently unused by HT-FRTC
  TYPE(rttov_emissivity), POINTER :: emissivity(:)  => NULL() ! Currently unused by HT-FRTC
  TYPE(rttov_profile),    POINTER :: profiles(:)    => NULL() ! Input profiles
  TYPE(rttov_transmission)        :: transmission             ! Required argument, unused by HT-FRTC
  TYPE(rttov_radiance)            :: radiance                 ! Required argument, unused by HT-FRTC
  TYPE(rttov_pccomp)              :: pccomp                   ! Output PC structure
  INTEGER(KIND=jpim),     POINTER :: channelsrec(:) => NULL() ! Reconstructed radiance channel list

  INTEGER(KIND=jpim)              :: errorstatus              ! Return error status of RTTOV subroutine calls

  INTEGER(KIND=jpim) :: alloc_status
  CHARACTER(LEN=18)  :: NameOfRoutine = 'example_htfrtc_fwd'

  ! variables for input
  !====================
  CHARACTER(LEN=256) :: htfrtc_traindir, prof_filename, radrec_filename
  CHARACTER(LEN=256) :: instrument_name, inst_name_uc
  INTEGER(KIND=jpim) :: nlevels
  INTEGER(KIND=jpim) :: nprof
  INTEGER(KIND=jpim) :: npcscores
  INTEGER(KIND=jpim) :: nchannelsrec
  LOGICAL(KIND=jplm) :: exists
  ! loop variables
  INTEGER(KIND=jpim) :: j, lo, hi
  INTEGER(KIND=jpim) :: iprof
  INTEGER            :: ios

  !- End of header --------------------------------------------------------

  ! The usual steps to take when running RTTOV are as follows:
  !   1. Specify required RTTOV options
  !   2. Read coefficients
  !   3. Allocate RTTOV input and output structures
  !   4. Set up the chanprof array with the channels/profiles to simulate
  !   5. Read input profile(s)
  !   6. Set up surface emissivity and/or reflectance
  !   7. Call rttov_direct and store results
  !   8. Deallocate all structures and arrays

  ! However, when running HT-FRTC it is necessary to skip steps 2 and 4 and
  ! simplify step 3, as HT-FRTC has its own training data and does not require
  ! predictors channels (and as such has no need for RTTOV to allocate memory for
  ! them). Consequently, it is only necessary to allocate the profile structure
  ! and pccomp, where the output will be stored. Note that step 6 is redundant
  ! also as the interface calculates emissivities using the PC-RTTOV emissivity
  ! algorithm (for sea surfaces); land and sea-ice emissivities are set to
  ! 0.98 or 0.99 respectively.

  ! The first version of the interface exposes the most very basic functionality
  ! of HT-FRTC which has many more options than that provided by the interface.
  ! Future versions of the interface may address this.

  errorstatus     = 0_jpim
  alloc_status    = 0_jpim
  !=====================================================
  !========== Interactive inputs == start ==============

  WRITE(0,*) 'enter name of directory containing HT-FRTC training data'
  READ(*,*) htfrtc_traindir
  WRITE(0,*) 'enter name of instrument to simulate (iasi/airs)'
  READ(*,*) instrument_name
  WRITE(0,*) 'enter path of file containing profile data'
  READ(*,*) prof_filename
  WRITE(0,*) 'enter path of file containing reconstructed channel list'
  READ(*,*) radrec_filename
  WRITE(0,*) 'enter number of profiles'
  READ(*,*) nprof
  WRITE(0,*) 'enter number of profile levels'
  READ(*,*) nlevels
  WRITE(0,*) 'enter number of pcscores (1-400)'
  READ(*,*) npcscores

  ! --------------------------------------------------------------------------
  ! 1. Initialise HT-FRTC specific RTTOV options
  ! --------------------------------------------------------------------------

  opts % htfrtc_opts % htfrtc = .TRUE.
  opts % htfrtc_opts % fdatadir_in = TRIM(htfrtc_traindir)
  opts % htfrtc_opts % emissivity_coef_file = "htfrtc_emis_pc_emis.asc"
  opts % htfrtc_opts % sensor_name = TRIM(instrument_name)
  opts % htfrtc_opts % n_pc_in = npcscores
  opts % htfrtc_opts % calc_bt = .TRUE.
  opts % htfrtc_opts % pressure_weighted = .FALSE.

! RTTOV specific option required to allocate memory for ozone profile
  opts % rt_ir % ozone_data = .TRUE.

  ! In this example we reconstruct radiances if there is an input file
  ! containing a channel list
  INQUIRE(file=radrec_filename, exist=exists)
  IF (exists) THEN
    opts % htfrtc_opts % reconstruct = .TRUE.
  ELSE
    opts % htfrtc_opts % reconstruct = .FALSE.
  ENDIF

  !========== Interactive inputs == end ==============
  !===================================================

  ! --------------------------------------------------------------------------
  ! 3. Allocate RTTOV input and output structures
  ! --------------------------------------------------------------------------

  ! Determine the number of reconstructed radiances per profile (nchannels_rec)
  nchannelsrec = 0
  IF (opts % htfrtc_opts % reconstruct) THEN

    ! Read list of channels for which to reconstruct radiances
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

      opts % htfrtc_opts % reconstruct = .FALSE.

    ELSE IF (nchannelsrec == 0) THEN
      ! If the number of channels is set to 0 then reconstruct all instrument channels
      IF (TRIM(instrument_name) == 'iasi') THEN
        nchannelsrec = 8461
      ELSEIF (TRIM(instrument_name) == 'airs') THEN
        nchannelsrec = 2378
      ELSE
        WRITE(*,*) 'instrument not supported (iasi only) [CASE SENSITIVE!]'
        CALL rttov_exit(errorstatus)
      ENDIF

      ALLOCATE(channelsrec(nchannelsrec))
      channelsrec(:) = (/ (j, j = 1, nchannelsrec) /)

    ELSE
      ! Otherwise read the channel list from the file

      ALLOCATE(channelsrec(nchannelsrec))
      READ(iup,*) channelsrec(:)

    ENDIF

    CLOSE(iup)
  ENDIF

  ! Ensure we don't have unassociated pointers below when addradrec is FALSE
  IF (nchannelsrec <= 0) ALLOCATE(channelsrec(0))

  ALLOCATE(profiles(nprof))
  ALLOCATE(chanprof(0))

  CALL rttov_alloc_prof(errorstatus, nprof, profiles, nlevels, opts, asw=1, init=.TRUE.)
  CALL rttov_alloc_pccomp(errorstatus, pccomp=pccomp, npcscores=npcscores * nprof, asw=1, &
                          init=.TRUE., nchannels_rec = nchannelsrec * nprof)

  IF (errorstatus /= errorstatus_success) THEN
    WRITE(*,*) 'allocation error for rttov_direct structures'
    CALL rttov_exit(errorstatus)
  ENDIF

  ! --------------------------------------------------------------------------
  ! 5. Read profile data
  ! --------------------------------------------------------------------------

  !===============================================
  !========== Read profiles == start =============

  OPEN(iup, file=TRIM(prof_filename), status='old', iostat=ios)
  IF (ios /= 0) THEN
    WRITE(*,*) 'error opening profile file ios= ', ios
    CALL rttov_exit(errorstatus_fatal)
  ENDIF
  CALL rttov_skipcommentline(iup, errorstatus)

  ! Loop over all profiles and read data for each one
  DO iprof = 1, nprof

    ! Read pressure (hPa), temp (K), WV, O3 (gas units ppmv over dry air)
    READ(iup,*) profiles(iprof) % p(:)
    CALL rttov_skipcommentline(iup, errorstatus)
    READ(iup,*) profiles(iprof) % t(:)
    CALL rttov_skipcommentline(iup, errorstatus)
    READ(iup,*) profiles(iprof) % q(:)
    CALL rttov_skipcommentline(iup, errorstatus)
    READ(iup,*) profiles(iprof) % o3(:)
    CALL rttov_skipcommentline(iup, errorstatus)

    ! Near surface variables
    READ(iup,*) profiles(iprof) % s2m % u, &
                profiles(iprof) % s2m % v
    CALL rttov_skipcommentline(iup, errorstatus)

    ! Skin temperature
    READ(iup,*) profiles(iprof) % skin % t
    CALL rttov_skipcommentline(iup, errorstatus)

    ! Surface type
    READ(iup,*) profiles(iprof) % skin % surftype
    CALL rttov_skipcommentline(iup, errorstatus)

    ! Elevation and latitude
    READ(iup,*) profiles(iprof) % elevation, &
                profiles(iprof) % latitude
    CALL rttov_skipcommentline(iup, errorstatus)

    ! Satellite zenith angle
    READ(iup,*) profiles(iprof) % zenangle
    CALL rttov_skipcommentline(iup, errorstatus)

  ENDDO
  CLOSE(iup)

  !========== READ profiles == end =============
  !=============================================

  ! --------------------------------------------------------------------------
  ! 7. Call RTTOV forward model
  ! --------------------------------------------------------------------------
  CALL rttov_direct(                &
         errorstatus,               &! out   error flag
         chanprof,                  &! in    not used by HT-FRTC
         opts,                      &! in    options structure
         profiles,                  &! in    profile array
         coefs,                     &! in    not used by HT-FRTC
         transmission,              &! inout not used by HT-FRTC
         radiance,                  &! inout not used by HT-FRTC
         calcemis     = calcemis,   &! in    not used by HT-FRTC
         emissivity   = emissivity, &! inout not used by HT-FRTC
         pccomp       = pccomp,     &! inout computed PC scores
         channels_rec = channelsrec) ! in    reconstructed channel list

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

  CALL rttov_upper_case(inst_name_uc, TRIM(instrument_name))
  WRITE(ioout,*)' -----------------'
  WRITE(ioout,*)' Instrument ', TRIM(inst_name_uc)
  WRITE(ioout,*)' -----------------'
  WRITE(ioout,*)' '
  CALL rttov_print_opts(opts, lu=ioout)

  DO iprof = 1, nprof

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

    IF ( opts % htfrtc_opts % reconstruct ) THEN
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
  IF (ASSOCIATED(channelsrec)) DEALLOCATE (channelsrec, stat=alloc_status)
  IF (alloc_status /= 0) THEN
    WRITE(*,*) 'mem dellocation error'
  ENDIF

  CALL rttov_alloc_prof(errorstatus, nprof, profiles, nlevels, opts, asw=0)
  CALL rttov_alloc_pccomp(errorstatus, pccomp=pccomp, npcscores=npcscores * nprof , asw=0, nchannels_rec = nchannelsrec * nprof)

  IF (errorstatus /= errorstatus_success) THEN
    WRITE(*,*) 'deallocation error for rttov_direct structures'
    CALL rttov_exit(errorstatus)
  ENDIF

END PROGRAM example_htfrtc_fwd
