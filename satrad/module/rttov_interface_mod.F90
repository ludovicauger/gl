! Description:
!> @file
!!   Subroutines for interface to HT-FRTC
!
!> @brief
!!   Subroutines for interface to HT-FRTC
!!
!! @details
!!   This module contains subroutines to prepare internal RTTOV data
!!   (atmospheric profiles, etc.) for use externally. At the moment it is
!!   hard-coded to point to HTFRTC (that was the point) but it doesn't have to be.
!!   Subroutines contained within are:
!!   rttov_interface_out    : copy internal data structures to generic arrays and
!!                            call receiveing interface subroutines
!!   fill_profiles_k        : take HTFRTC data and copy to profiles_k structure
!!   get_rttov_emissivity   : read emissivity data at 1 wavenumber accuracy - can
!!                            use PC-RTTOV or RTTOV emissivity functions over sea
!!
!!   copy_rttov_opts        : copy RTTOV options to an array to pass to HT-FRTC
!!   copy_rttov_prof        : copy/interpolate RTTOV profile structure to an array for use with HT-FRTC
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
MODULE rttov_interface_mod
  USE parkind1, ONLY : jpim, jprb, jplm

  USE rttov_types, ONLY : &
    rttov_options     , &
    rttov_coef        , &
    rttov_coef_pccomp , &
    rttov_profile     , &
    rttov_pccomp      , &
    rttov_radiance    , &
    rttov_chanprof

  IMPLICIT NONE

CONTAINS

  SUBROUTINE rttov_interface_out(err, opts, profiles_in, pccomp, &
                                 profiles_k_pc, profiles_k_rec, channels_rec)

#include "throw.h"

!#ifdef _RTTOV_HTFRTC
!    USE htfrtc_interface_mod, ONLY : rttov_htfrtc_interface
!#endif

    USE parkind1, ONLY : jpim, jprb, jplm

    IMPLICIT NONE

! parameters
    INTEGER(jpim), PARAMETER :: maxwv      = 2116
    INTEGER(jpim), PARAMETER :: minlev     = 25

! input/output   
    INTEGER(jpim)       , INTENT(out)             :: err 
    TYPE(rttov_options) , INTENT(in)              :: opts
    TYPE(rttov_profile) , INTENT(in)              :: profiles_in(:)
    TYPE(rttov_pccomp)  , INTENT(inout)           :: pccomp
    TYPE(rttov_profile) , INTENT(inout), OPTIONAL :: profiles_k_pc(:)
    TYPE(rttov_profile) , INTENT(inout), OPTIONAL :: profiles_k_rec(:)
    INTEGER(jpim)       , INTENT(in),    OPTIONAL :: channels_rec(:)
    
! This is the outgoing array for profile variables - size is 
! [nlevels+1 x 5 x nprofiles]. The 5 holds P,T,Q,O3 and MISC.
! the extra 'level' is to hold surface parameters
    REAL(jprb) :: profiles_out_array(SIZE(profiles_in(1)%p) + 1, 5, SIZE(profiles_in))

! These are output arrays for the jacobian code
    REAL(jprb), ALLOCATABLE :: output_fwd_pc(:,:)
    REAL(jprb), ALLOCATABLE :: output_fwd_ch(:,:,:)
    REAL(jprb), ALLOCATABLE :: profiles_out_pc(:,:,:,:)
    REAL(jprb), ALLOCATABLE :: profiles_out_ch(:,:,:,:)

! variables to be passed to HT-FRTC
    REAL(jprb)    :: emissivity(2760 - 645 + 1, SIZE(profiles_in)) ! spectrally resolved emissivity for each profile
    LOGICAL(jplm) :: opts_out(28) ! RTTOV options 'flattened' into array for HTFRTC
    CHARACTER(1000) :: instrument_name  ! instrument name
    CHARACTER(1000) :: train_datadir    ! HTFRTC datadir, for read AND write
 
    ! array sizes
    INTEGER(jpim) :: nprofiles, nlevels_full, nchannels_rec, npc, ngas, maxchannels_inst
    
    ! counter variables
    INTEGER(jpim) :: iprof, ilev

    ! internal do jacobian logical
    LOGICAL(jplm) :: do_k
TRY

 !Check that RTTOV is linked with HT-FRTC support
#ifndef _RTTOV_HTFRTC
    err = ERRORSTATUS_FATAL
    THROWM(err /= 0, "RTTOV not compiled with HT-FRTC")
#endif
    
    err = 0_jpim

! carry out some checks on the inputs
    IF (SIZE(profiles_in(1)%p) < minlev) THEN
      err = errorstatus_fatal
      THROWM(err.NE.0, "Input profile has too few levels")
    ENDIF
    IF (.NOT. opts%rt_ir%ozone_data) THEN
      err = errorstatus_fatal
      THROWM(err.NE.0, "Ozone profile is mandatory for HT-FRTC")
    ENDIF

! prepare HTFRTC auxilliary options
    train_datadir = TRIM(opts%htfrtc_opts%fdatadir_in) // '/'
    instrument_name = TRIM(opts%htfrtc_opts%sensor_name)

    SELECT CASE (instrument_name)
    CASE ('iasi')
      maxchannels_inst = 8461
    CASE ('airs')
      maxchannels_inst = 2378
    CASE default
      err = ERRORSTATUS_FATAL
      ! rttov error
      THROWM(err /= 0, "Only IASI and AIRS currently supported")
    END SELECT

!if channel reconstruction list not present then assume all channels required
    IF(PRESENT(channels_rec)) THEN
      nchannels_rec = SIZE(channels_rec)
    ELSE
      nchannels_rec = maxchannels_inst
    ENDIF

    nprofiles = SIZE(profiles_in)
    IF(opts%htfrtc_opts%n_pc_in > 0) THEN
      npc = opts%htfrtc_opts%n_pc_in
    ELSE
      npc = maxchannels_inst / 237 ! 100 for AIRS, more for IASI 
    ENDIF

    nlevels_full = SIZE(profiles_in(1)%p)

!Number of supported 'gases' fixed at 3 for now, WV + O3 + RTTOV7 supergas
    ngas = 3

! Allocate FWD output arrays
    ALLOCATE(output_fwd_pc(npc, nprofiles), stat=err)
    THROWM(err.NE.0,'Error allocating output arrays')

    IF(opts%htfrtc_opts%reconstruct) THEN
      IF(opts%htfrtc_opts%calc_bt) THEN
        ALLOCATE(output_fwd_ch(nchannels_rec, 2, nprofiles), stat=err) !1 = rads, 2 = bts
      ELSE
        ALLOCATE(output_fwd_ch(nchannels_rec, 1, nprofiles), stat=err) !1 = rads
      ENDIF
      THROWM(err.NE.0,'Error allocating reconstructed radiance output arrays')   
    ENDIF

! Allocate K output arrays
    do_k = .FALSE._jplm
    IF(PRESENT(profiles_k_pc)) THEN
      do_k = .TRUE.
      
      ! note for dimension 3 - ngas + 1 - 1 is because we are not interested in
      ! mxg jacobians but atm_t is stored as first 'gas'
      ALLOCATE(profiles_out_pc(npc, nlevels_full+1, ngas+1-1, nprofiles), stat=err)
      THROWM(err.NE.0,'Error allocating profiles_out_pc output array')
      profiles_out_pc = 0.
    ENDIF
    
    IF(PRESENT(profiles_k_rec)) THEN
      do_k = .TRUE.
      ALLOCATE(profiles_out_ch(nchannels_rec, nlevels_full+1, ngas+1-1, nprofiles), stat=err)
      THROWM(err.NE.0,'Error allocating output arrays')
      profiles_out_ch = 0.
    ENDIF

!transfer rttov options structure to array of logicals to transfer to HT-FRTC
    CALL copy_rttov_opts(opts, opts_out)

! HT-FRTC requires emissivities as a function of frequency which it then interpolates
! c.f. RTTOV which requires channel specific emissivities to be input/calculated
! here we use RTTOV default emissivities but future interfaces could pass user supplied emissivities through
    DO iprof = 1, nprofiles
      CALL get_rttov_emissivity(err, profiles_in(iprof), emissivity(:,iprof)) 
      THROWM(err.NE.0,'Error opening RTTOV emissivity file')
    ENDDO

!copy input profiles to array to transfer to HT-FRTC
    DO iprof = 1, nprofiles
      CALL copy_rttov_prof(err,  profiles_in(iprof), opts, profiles_out_array(:,:,iprof))
      THROWM(err.NE.0,'Error copying RTTOV profiles')
    ENDDO

!======================================================================!
!                     Perform HTFRTC calculations                      !
!======================================================================!

#ifdef _RTTOV_HTFRTC
    IF (PRESENT(channels_rec)) THEN
      CALL rttov_htfrtc_interface(err, profiles_out_array, opts_out, TRIM(train_datadir), TRIM(instrument_name), &
                                  emissivity, &
                                  output_fwd_pc, output_fwd_ch, &
                                  profiles_out_pc, profiles_out_ch, channels_rec = channels_rec)
    ELSE
      CALL rttov_htfrtc_interface(err, profiles_out_array, opts_out, TRIM(train_datadir), TRIM(instrument_name), &
                                  emissivity, &
                                  output_fwd_pc, output_fwd_ch, &
                                  profiles_out_pc, profiles_out_ch)
    ENDIF
    THROWM(err.NE.0,'Error in HT-FRTC') 
#endif

!======================================================================!
!                   Pack HTFRTC output for RTTOV use                   !
!======================================================================!

!Raw PCs
    DO iprof = 1, nprofiles
      pccomp%pcscores((iprof-1) * npc + 1 : iprof * npc) = &
        output_fwd_pc(1:npc, iprof)
    ENDDO
 
! Reconstructed radiances    
    IF(opts%htfrtc_opts%reconstruct) THEN
      DO iprof = 1, nprofiles
        pccomp%total_pccomp((iprof-1) * nchannels_rec + 1 : iprof * nchannels_rec) = &
          output_fwd_ch(1:nchannels_rec, 1, iprof)
      ENDDO
   
      IF(opts%htfrtc_opts%calc_bt) THEN
        DO iprof = 1, nprofiles
          pccomp%bt_pccomp((iprof-1) * nchannels_rec + 1 : iprof * nchannels_rec) = &
            output_fwd_ch(1:nchannels_rec, 2, iprof)
        ENDDO
      ENDIF
    ENDIF
 
 ! Jacobians if required
    IF (PRESENT(profiles_k_rec)) THEN
      CALL fill_profiles_k(profiles_k_rec, profiles_out_ch)
    ENDIF

    IF(PRESENT(profiles_k_pc)) THEN
      CALL fill_profiles_k(profiles_k_pc, profiles_out_pc)
    ENDIF

    CATCH

! CLEANUP - Deallocate allocables
    IF(ALLOCATED(output_fwd_pc)) DEALLOCATE(output_fwd_pc)
    IF(ALLOCATED(output_fwd_ch)) DEALLOCATE(output_fwd_ch)
    IF(ALLOCATED(profiles_out_pc)) DEALLOCATE(profiles_out_pc)
    IF(ALLOCATED(profiles_out_ch)) DEALLOCATE(profiles_out_ch)
    
CONTAINS

  SUBROUTINE fill_profiles_k(rttov_prof_k, prof_array)
! n.b. Currently near-surface profile variables (T,q,O3) not supported
    
    TYPE(rttov_profile) , INTENT(INOUT) :: rttov_prof_k(:)
    REAL(jprb)          , INTENT(IN)    :: prof_array(:,:,:,:)

    INTEGER(jpim) :: nchan, nlevels, nprofs
    INTEGER(jpim) :: iprof, ich

    nchan   = SIZE(prof_array, dim = 1)
    nlevels = SIZE(prof_array, dim = 2) - 1 ! extra element for skin temp
    nprofs  = SIZE(prof_array, dim = 4)

    DO iprof = 1, nprofs
      DO ich = 1, nchan     
! Temperature
        rttov_prof_k((iprof-1) * nchan + ich)%t(1:nlevels) = &
          prof_array(ich, 1:nlevels, 1, iprof)

! Skin Temp
        rttov_prof_k((iprof-1) * nchan + ich)%skin%t = &
          prof_array(ich, nlevels + 1, 1, iprof)

! Humidity
        rttov_prof_k((iprof-1) * nchan + ich)%q(1:nlevels) = &
          prof_array(ich, 1:nlevels, 2, iprof)

! Ozone
        IF (opts%rt_ir%ozone_data) THEN
          rttov_prof_k((iprof-1) * nchan + ich)%o3(1:nlevels) = &
            prof_array(ich, 1:nlevels, 3, iprof)
        ENDIF
      ENDDO
    ENDDO
    
  END SUBROUTINE fill_profiles_k

  SUBROUTINE get_rttov_emissivity(err, profile, emissivity)

    IMPLICIT NONE

    INTEGER(jpim), PARAMETER :: maxfloat = 9
    INTEGER(jpim), PARAMETER :: maxint   = 2

    INTEGER(jpim)      , INTENT(OUT) :: err
    TYPE(rttov_profile), INTENT(IN)  :: profile
    REAL(jprb)         , INTENT(OUT) :: emissivity(:)

    INTEGER(jpim)       :: dummy, i, j
    REAL(jprb)          :: normzen
    REAL(jprb)          :: windsp, windsp2
    REAL(jprb)          :: aems(maxwv) , bems(maxwv), cems(maxwv), fac(maxwv)
    REAL(jprb)   , SAVE :: c(maxwv, maxfloat)
    INTEGER(jpim), SAVE :: n(maxwv, maxint)

    CHARACTER(10)       :: emis_method
    LOGICAL(jplm), SAVE :: read_coefs = .TRUE.
    LOGICAL(jplm), SAVE :: ssirem = .FALSE.

    CHARACTER(256)      :: filename

    err = 0

    IF(profile%skin%surftype == 1) THEN
      IF (read_coefs) THEN

        filename = TRIM(opts%htfrtc_opts%fdatadir_in) // '/' // TRIM(opts%htfrtc_opts%emissivity_coef_file)
        OPEN(unit = 4713, file = TRIM(filename), iostat = err)
        IF(err.NE.0) THEN
          RETURN
        ENDIF

        READ(4713,*) emis_method
        IF(emis_method == 'PC_EMIS') THEN !read PC-RTTOV emissivity COEFFICIENTS
          DO i = 1, maxwv
            READ(4713,*) dummy, (c(i,j), j=1,9)
          ENDDO
        ELSE !SSIREM
          DO i = 1, maxwv
            READ(4713,*) dummy, c(i,1), c(i,2), c(i,3), n(i,1), n(i,2)
          ENDDO
        ENDIF
        CLOSE(4713)
        read_coefs = .FALSE.
      ENDIF

      IF (ssirem) THEN
        normzen = profile%zenangle / 60._jprb
        emissivity(1:maxwv) = &
          c(:,1) - &
          c(:,2) * normzen ** n(:,1) - &
          c(:,3) * normzen ** n(:,2)

      ELSE ! not SSIREM, probably PC-RTTOV emissivity
        windsp2 = profile%s2m%u ** 2 + profile%s2m%v ** 2
        windsp  = SQRT(windsp2)
        
        aems(:) = c(:,1) + c(:,2) * windsp + c(:,3) * windsp2
        bems(:) = c(:,4) + c(:,5) * windsp + c(:,6) * windsp2
        cems(:) = c(:,7) + c(:,8) * windsp

        fac(:) = EXP( &
          ((c(:,9) - 60.) ** 2 - (profile%zenangle - c(:,9)) ** 2) / &
          cems(:))

        emissivity(1:maxwv) = bems * fac + aems * (1._jprb - fac)
      ENDIF
    ELSEIF(profile%skin%surftype == 0) THEN
      emissivity(1:maxwv) = 0.98
    ELSEIF(profile%skin%surftype == 2) THEN
      emissivity(1:maxwv) = 0.99
    ENDIF
  END SUBROUTINE get_rttov_emissivity

  SUBROUTINE copy_rttov_prof(err, prof_in, opts_in, prof_out)

    INTEGER(jpim)       , INTENT(OUT) :: err
    TYPE(rttov_profile) , INTENT(IN)  :: prof_in
    TYPE(rttov_options) , INTENT(IN)  :: opts_in
    REAL(jprb)          , INTENT(OUT) :: prof_out(:,:)

    INTEGER(jpim) :: nlevels_htfrtc
    REAL(jprb)    :: X1, X2

    err = 0_jpim

    nlevels_htfrtc = SIZE(prof_in%p)

! pressure on levels for HT-FRTC
    prof_out(1:nlevels_htfrtc,1) = prof_in%p(1:nlevels_htfrtc)

!simple interpolation of all other atmospheric variables on to layers

!index
! 1, 2, 3,  4
! p, T, q, o3

    DO ilev = 2, nlevels_htfrtc
      IF(opts_in%htfrtc_opts%pressure_weighted) THEN
        x1 = prof_in%p(ilev-1)
        x2 = prof_in%p(ilev)
      ELSE
        x1 = 0.5_jprb
        x2 = 0.5_jprb
      ENDIF

      prof_out(ilev, 2) =   &
        (x1 * prof_in%t(ilev-1) + &
         x2 * prof_in%t(ilev)   ) / (x1 + x2)

      prof_out(ilev, 3) =   &
        (x1 * prof_in%q(ilev-1) + &
         x2 * prof_in%q(ilev)   ) / (x1 + x2)

      IF (opts%rt_ir%ozone_data) THEN
        prof_out(ilev, 4) =   &
          (x1 * prof_in%o3(ilev-1) + &
           x2 * prof_in%o3(ilev)   ) / (x1 + x2)
      ENDIF
    ENDDO

!copy level 2 in to level 1 (ToA)
    prof_out(1,2:4) = prof_out(2,2:4)

! other scalar variables
    prof_out(1, 5)  = prof_in%zenangle
    prof_out(2, 5)  = prof_in%azangle
    prof_out(3, 5)  = prof_in%sunzenangle
    prof_out(4, 5)  = prof_in%sunazangle
    prof_out(5, 5)  = prof_in%elevation * 1000.   ! km -> m
    prof_out(6, 5)  = prof_in%latitude
    prof_out(7, 5)  = prof_in%longitude
    prof_out(8, 5)  = prof_in%ctp
    prof_out(9, 5)  = prof_in%cfraction
    prof_out(10, 5) = prof_in%Be
    prof_out(11, 5) = prof_in%cosbk
    prof_out(12, 5) = prof_in%s2m%p
    prof_out(13, 5) = prof_in%s2m%t
    prof_out(14, 5) = prof_in%s2m%q
    prof_out(15, 5) = prof_in%s2m%o
    prof_out(16, 5) = prof_in%s2m%u
    prof_out(17, 5) = prof_in%s2m%v
    prof_out(18, 5) = prof_in%s2m%wfetc
    prof_out(19, 5) = prof_in%skin%t
  END SUBROUTINE copy_rttov_prof

  SUBROUTINE copy_rttov_opts(opts_in, opts_array)
    
    USE rttov_types, ONLY : rttov_options

    TYPE(rttov_options) , INTENT(in)  :: opts_in
    LOGICAL(jplm)       , INTENT(out) :: opts_array(28)

    opts_array(1) = opts_in%config%apply_reg_limits
    opts_array(2) = opts_in%config%verbose
    opts_array(3) = opts_in%config%do_checkinput
    opts_array(4) = opts_in%rt_all%addrefrac
    opts_array(5) = opts_in%rt_all%switchrad
    opts_array(6) = opts_in%rt_all%use_q2m
    opts_array(7) = opts_in%rt_all%do_lambertian
    opts_array(8) = opts_in%rt_all%plane_parallel
    opts_array(9) = opts_in%rt_ir%addsolar
    opts_array(10) = opts_in%rt_ir%addaerosl
    opts_array(11) = opts_in%rt_ir%addclouds
    opts_array(12) = opts_in%rt_ir%user_aer_opt_param
    opts_array(13) = opts_in%rt_ir%user_cld_opt_param
    opts_array(14) = opts_in%rt_ir%ozone_data
    opts_array(15) = opts_in%rt_ir%co2_data
    opts_array(16) = opts_in%rt_ir%n2o_data
    opts_array(17) = opts_in%rt_ir%co_data
    opts_array(18) = opts_in%rt_ir%ch4_data
    opts_array(19) = opts_in%rt_ir%so2_data
    opts_array(20) = opts_in%rt_mw%clw_data
    opts_array(21) = opts_in%interpolation%addinterp
    opts_array(22) = opts_in%interpolation%lgradp
    opts_array(23) = opts_in%htfrtc_opts%pressure_weighted
    opts_array(24) = do_k
    opts_array(25) = opts_in%htfrtc_opts%reconstruct
    opts_array(26) = opts_in%htfrtc_opts%calc_bt
  END SUBROUTINE copy_rttov_opts
  
END SUBROUTINE rttov_interface_out
  
END MODULE rttov_interface_mod
  
