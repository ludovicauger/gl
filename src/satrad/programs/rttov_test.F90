PROGRAM rttov_test

  !
  !
  ! Copyright:
  !
  !    This software was developed within the context of
  !    the EUMETSAT Satellite Application Facility on
  !    Numerical Weather Prediction (NWP SAF), under the
  !    Cooperation Agreement dated 25 November 1998, between
  !    EUMETSAT and the Met Office, UK, by one or more partners
  !    within the NWP SAF. The partners in the NWP SAF are
  !    the Met Office, ECMWF, KNMI and MeteoFrance.
  !
  !    Copyright 2007, EUMETSAT, All Rights Reserved.
  !
  !     *************************************************************
  !
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !          06/2008    Creation P. Marguinaud & P. Brunel
  !
  ! 2010/03 Code cleaning Pascal Brunel, Philippe Marguinaud
  !

  USE rttov_const, ONLY :      &
         errorstatus_success,  &
         errorstatus_fatal,    &
         sensor_id_mw,         &
         sensor_id_po,         &
         sensor_id_ir,         &
         sensor_id_hi,         &
         surftype_sea,         &
         pi_r,                 &
         gas_id_watervapour,   &
         gas_id_ozone,         &
         gas_id_co2,           &
         gas_id_n2o,           &
         gas_id_co,            &
         gas_id_ch4,           &
         gas_id_so2,           &
         mair,                 &
         gas_mass,             &
         gas_unit_specconc,    &
         gas_unit_ppmv,        &
         gas_unit_ppmvdry

  USE rttov_types, ONLY :     &
         rttov_coefs,         &
         rttov_options,       &
         rttov_pccomp,        &
         rttov_profile,       &
         rttov_transmission,  &
         rttov_radiance,      &
         rttov_radiance2,     &
         rttov_chanprof,      &
         rttov_emissivity,    &
         rttov_reflectance,   &
         rttov_opt_param,     &
         rttov_skin,          &
         rttov_s2m,           &
         rttov_traj

#include "throw.h"

  USE parkind1, ONLY : jpim, jprb, jplm

  USE rttov_getoptions, ONLY : getoption
  USE yomhook, ONLY : lhook, dr_hook
  USE rttov_lun
  USE rttov_unix_env, ONLY: rttov_exit

#ifdef _RTTOV_HDF
  USE hdf5
  USE rttov_hdf_mod
#endif

  IMPLICIT NONE

#include "rttov_direct.intfb.h"
#include "rttov_tl.intfb.h"
#include "rttov_ad.intfb.h"
#include "rttov_k.intfb.h"
#include "rttov_k_tl.intfb.h"
#include "rttov_k_ad.intfb.h"
#include "rttov_k_bf.intfb.h"

#include "rttov_parallel_direct.intfb.h"
#include "rttov_parallel_tl.intfb.h"
#include "rttov_parallel_ad.intfb.h"
#include "rttov_parallel_k.intfb.h"

#include "rttov_make_profile_inc.intfb.h"
#include "rttov_scale_profile_inc.intfb.h"
#include "rttov_make_radiance_inc.intfb.h"
#include "rttov_scale_radiance_inc.intfb.h"
#include "rttov_make_pccomp_inc.intfb.h"
#include "rttov_scale_pccomp_inc.intfb.h"

#include "rttov_read_coefs.intfb.h"
#include "rttov_dealloc_coefs.intfb.h"
#include "rttov_alloc_rad.intfb.h"
#include "rttov_alloc_transmission.intfb.h"
#include "rttov_alloc_prof.intfb.h"
#include "rttov_alloc_pccomp.intfb.h"
#include "rttov_init_rad.intfb.h"
#include "rttov_init_prof.intfb.h"
#include "rttov_add_prof.intfb.h"
#include "rttov_copy_prof.intfb.h"
#include "rttov_copy_rad.intfb.h"
#include "rttov_copy_pccomp.intfb.h"
#include "rttov_alloc_traj.intfb.h"
#include "rttov_alloc_opt_param.intfb.h"
#include "rttov_init_opt_param.intfb.h"

#include "rttov_user_options_checkinput.intfb.h"
#include "rttov_user_profile_checkinput.intfb.h"

#include "rttov_errorreport.intfb.h"

#ifdef _RTTOV_HDF
#include "rttov_hdf_save.intfb.h"
#endif

  CHARACTER(LEN=*), PARAMETER :: Gformat = 'G15.6E3'

! Test definition; we have here all dimensions, flags, etc...
  TYPE rttov_test_defn
! dimensions
    INTEGER(jpim) :: nlevels = -1_jpim, nchannels = -1_jpim, nprofiles = -1_jpim, mult = 1_jpim
    INTEGER(jpim) :: nchannels_rec = -1_jpim, npcscores = -1_jpim, prof_ndigits = -1_jpim

! coefficients files
    CHARACTER(LEN=256) :: f_coef = "", f_scat = "", f_optp = "", f_pccomp = ""
    CHARACTER(LEN=256) :: coef_prefix

! flags
    TYPE(rttov_options) :: opts

! input files
    CHARACTER(LEN=256) :: f_p = "", f_t = "", f_q = "", f_o3 = "", f_co2 = "", f_co = "",  &
                          f_n2o = "", f_ch4  = "", f_so2  = "", f_clw = "", &
                          f_aerosl = "", f_cloud = "", f_cfrac = "", &
                          f_skin = "", f_s2m = "", f_angles = "", f_ice_scheme = "", f_simple_cloud = "", f_flags = "",  &
                          f_icede = "", f_be = "", f_datetime = "", f_gas_units = "", &
                          f_mmr_cldaer = "", f_prof_id = "", f_htfrtc_opts = ""
    CHARACTER(LEN=256) :: f_channels = "", f_pmc = "", f_emissivity = "", f_calcemis = "", &
                          f_reflectance = "", f_calcrefl = "", f_reflectance_cloud_top = "", &
                          f_lprofiles = "", f_pcscores = "", f_channels_rec = ""
    CHARACTER(LEN=256) :: f_aer_opt_param = "", f_cld_opt_param = ""

! what we will do
   LOGICAL(jplm) :: do_direct = .FALSE., do_tl   = .FALSE., do_ad   = .FALSE., do_k = .FALSE., &
                    do_k_bf   = .FALSE., do_k_tl = .FALSE., do_k_ad = .FALSE.,                 &
                    do_taylor = .FALSE., taylor_by_chan = .FALSE.
   LOGICAL(jplm) :: do_print  = .FALSE., calc_rad2 = .FALSE., ltemp = .FALSE., lallchans = .FALSE.
   LOGICAL(jplm) :: savehdf5 = .FALSE.
   INTEGER(jpim) :: ntimes = 1, nthreads = 0
   LOGICAL(jplm) :: prof_by_prof = .FALSE. ! run RTTOV profile by profile
   LOGICAL(jplm) :: chan_by_chan = .FALSE. ! run RTTOV channel by channel
   LOGICAL(jplm) :: user_check_opts = .FALSE., user_check_prof = .FALSE.
   INTEGER(jpim) :: input_gas_units = -1           ! Gas units in input file
   INTEGER(jpim) :: run_gas_units = gas_unit_ppmv  ! Gas units RTTOV is run with
   REAL(jprb)    :: scale_inc = 1._jprb
   REAL(jprb)    :: scale_out = 1._jprb
   REAL(jprb)    :: fixedemis = -1._jprb
   REAL(jprb)    :: fixedrefl = -1._jprb
   REAL(jprb)    :: fixedzenang = -1._jprb
   REAL(jprb)    :: fixedsunzenang = -1._jprb
   INTEGER(jpim) :: fixedsurftype = -1
   LOGICAL(jplm) :: fixed2m = .FALSE.
  END TYPE

! The basic data structures passed to rttov_direct/rttov_tl/rttov_ad/rttov_k
  TYPE rttov_input_data
   TYPE(rttov_profile),     POINTER :: profiles(:)         => NULL()
   TYPE(rttov_profile),     POINTER :: profiles_pert(:)    => NULL()
   TYPE(rttov_emissivity),  POINTER :: emissivity(:)       => NULL()
   TYPE(rttov_emissivity),  POINTER :: emissivity_pert(:)  => NULL()
   TYPE(rttov_reflectance), POINTER :: reflectance(:)      => NULL()
   TYPE(rttov_reflectance), POINTER :: reflectance_pert(:) => NULL()
   TYPE(rttov_transmission)         :: transmission
   TYPE(rttov_radiance)             :: radiance
   TYPE(rttov_radiance)             :: radiance_saved
   TYPE(rttov_radiance2)            :: radiance2
   TYPE(rttov_pccomp)               :: pccomp
   TYPE(rttov_pccomp)               :: pccomp_saved
  END TYPE

  TYPE rttov_k_input_data
   TYPE(rttov_profile),  POINTER :: profiles_k_pc(:) => NULL()
   TYPE(rttov_profile),  POINTER :: profiles_k_rec(:) => NULL()
  END TYPE

! Test data. All dynamically allocated data goes here.
  TYPE rttov_test_data
   TYPE(rttov_coefs)             :: coefs
   TYPE(rttov_chanprof), POINTER :: chanprof(:)          => NULL()
   TYPE(rttov_opt_param)         :: aer_opt_param
   TYPE(rttov_opt_param)         :: cld_opt_param
   INTEGER(jpim)                 :: rttov_errorstatus
   TYPE(rttov_input_data)        :: direct, tl, ad, k, k_bf, k_tl, k_ad
   TYPE(rttov_k_input_data)      :: data_k, data_k_bf, data_k_tl, data_k_ad
   LOGICAL(jplm),        POINTER :: calcemis(:)          => NULL()
   LOGICAL(jplm),        POINTER :: calcrefl(:)          => NULL()
   TYPE(rttov_traj)              :: traj, traj_tl, traj_ad, traj_k
   INTEGER(jpim),        POINTER :: channels_rec(:)      => NULL()
  END TYPE

  TYPE rttov_test_struct
    INTEGER(jpim)         :: rank
    CHARACTER(LEN=256)    :: path
    TYPE(rttov_test_defn) :: defn
    TYPE(rttov_test_data) :: data
    INTEGER(jpim)         :: err = 0_jpim
  END TYPE

  TYPE(rttov_test_struct), POINTER :: ts(:)     => NULL()
  CHARACTER(LEN=256),      POINTER :: paths(:)  => NULL()
  INTEGER(jpim) :: ip, np
  REAL(jprb)    :: zhook_handle
  INTEGER(jpim) :: err, rttov_run_err

  TRY

  IF (lhook) CALL dr_hook('rttov_test',0_jpim,zhook_handle)

#ifdef _RTTOV_HDF
  CALL OPEN_HDF(.FALSE., err) ! 32 bits
  THROW(err.NE.0)
#endif

  CALL getoption("--test-path-list", paths)

  IF (.NOT. ASSOCIATED(paths)) THEN
    ALLOCATE(paths(1), stat = err)
    THROWM(err.NE.0,"Allocation of paths failed")
    paths(1) = "."
  ENDIF

  np = SIZE(paths)

  ALLOCATE(ts(np), stat = err)
  THROWM(err.NE.0,"Allocation of ts failed")
  DO ip = 1, np
    ts%rank = ip
  ENDDO

  DO ip = 1, np
    CALL setup(ts(ip), paths(ip), err)
    THROW(err.NE.0)
  ENDDO
  DEALLOCATE(paths, stat = err)
  THROWM(err.NE.0,"DeAllocation of paths failed")

  rttov_run_err = errorstatus_success

  DO ip = 1, np

    IF (err.NE.0) CYCLE

    IF (ts(ip)%defn%ltemp) THEN
      CALL run(                                   &
        ts(ip),                                   &
        ts(ip)%err,                               &
        ts(ip)%data%traj,    ts(ip)%data%traj_tl, &
        ts(ip)%data%traj_ad, ts(ip)%data%traj_k)
    ELSE
      CALL run(ts(ip), ts(ip)%err)
    ENDIF
    THROW_L(ts(ip)%err.NE.0,800)
    CYCLE
    CATCH_L(800)

    IF (ts(ip)%err .NE. 0) THEN
!$OMP FLUSH(err)
      rttov_run_err = errorstatus_fatal
    ENDIF

  ENDDO

  DO ip = 1, np
    CALL cleanup(ts(ip), err)
    THROW(err.NE.0)
  ENDDO

  DEALLOCATE(ts, stat = err)
  THROWM(err.NE.0,"Deallocation of ts")

  THROW(rttov_run_err.NE.0)

#ifdef _RTTOV_HDF
  CALL CLOSE_HDF(err)
  THROW(err.NE.0)
#endif

  IF (lhook) CALL dr_hook('rttov_test',1_jpim,zhook_handle)
  PCATCH
  IF (lhook) CALL dr_hook('rttov_test',1_jpim,zhook_handle)
  CALL rttov_exit(1_jpim)

  CONTAINS

  SUBROUTINE run(ts, err, traj, traj_tl, traj_ad, traj_k)
!
  TYPE(rttov_test_struct),    TARGET, INTENT(INOUT) :: ts
  INTEGER(jpim),                 INTENT(OUT)   :: err
  TYPE(rttov_traj), OPTIONAL, TARGET, INTENT(INOUT) :: traj, traj_tl, traj_ad, traj_k
!
  INTEGER(jpim), PARAMETER :: niter = 8
  INTEGER(jpim)            :: itime, iter, i, j, chan
  INTEGER(jpim)            :: nchanrec, npcscores
  INTEGER(jpim)            :: file_id
  REAL(jprb)               :: ratio
  CHARACTER(Len=256)            :: taylor_filename
  REAL(jprb), Allocatable  :: taylor_direct(:,:), taylor_tl(:,:)

!
  TRY

  ! If we do the user checks here and throw any resulting errors then the cleanup routine
  ! will ensure all memory is deallocated
  IF (ts%defn%user_check_opts) THEN
    CALL rttov_user_options_checkinput(err, ts%defn%opts, ts%data%coefs)
    THROW(err.NE.0)
  ENDIF
  IF (ts%defn%user_check_prof) THEN
    DO i = 1, ts%defn%nprofiles
      CALL rttov_user_profile_checkinput(err, ts%defn%opts, ts%data%coefs, &
            ts%data%direct%profiles(i), ts%data%aer_opt_param, ts%data%cld_opt_param)
      THROW(err.NE.0)
    ENDDO
  ENDIF

  DO itime = 1, ts%defn%ntimes

!    verbose = ts%verbose

    IF (ts%defn%do_direct) THEN

      IF (ts%defn%calc_rad2) THEN

        IF ((ts%defn%nthreads <= 0) .AND. ts%defn%prof_by_prof) THEN

          CALL rttov_parallel_direct(                                         &
              ts%data%rttov_errorstatus,       ts%data%chanprof,              &
              ts%defn%opts,                    ts%data%direct%profiles,       &
              ts%data%coefs,                   ts%data%direct%transmission,   &
              ts%data%direct%radiance,         ts%data%direct%radiance2,      &
              ts%data%calcemis,                ts%data%direct%emissivity,     &
              ts%data%calcrefl,                ts%data%direct%reflectance,    &
              ts%data%aer_opt_param,           ts%data%cld_opt_param,         &
              nthreads = 1_jpim,               strategy = 1_jpim)

        ELSEIF ((ts%defn%nthreads <= 0) .AND. ts%defn%chan_by_chan) THEN

          CALL rttov_parallel_direct(                                         &
              ts%data%rttov_errorstatus,       ts%data%chanprof,              &
              ts%defn%opts,                    ts%data%direct%profiles,       &
              ts%data%coefs,                   ts%data%direct%transmission,   &
              ts%data%direct%radiance,         ts%data%direct%radiance2,      &
              ts%data%calcemis,                ts%data%direct%emissivity,     &
              ts%data%calcrefl,                ts%data%direct%reflectance,    &
              ts%data%aer_opt_param,           ts%data%cld_opt_param,         &
              nthreads = 1_jpim,               strategy = 2_jpim)

        ELSEIF (ts%defn%nthreads <= 0) THEN

          CALL rttov_direct(                       &
              ts%data%rttov_errorstatus,           &
              ts%data%chanprof,                    &
              ts%defn%opts,                        &
              ts%data%direct%profiles,             &
              ts%data%coefs,                       &
              ts%data%direct%transmission,         &
              ts%data%direct%radiance,             &
              ts%data%direct%radiance2,            &
              ts%data%calcemis,                    &
              ts%data%direct%emissivity,           &
              ts%data%calcrefl,                    &
              ts%data%direct%reflectance,          &
              ts%data%aer_opt_param,               &
              ts%data%cld_opt_param,               &
              pccomp       = ts%data%direct%pccomp,&
              channels_rec = ts%data%channels_rec, &
              traj         = traj)

        ELSE

          CALL rttov_parallel_direct(                                         &
              ts%data%rttov_errorstatus,       ts%data%chanprof,              &
              ts%defn%opts,                    ts%data%direct%profiles,       &
              ts%data%coefs,                   ts%data%direct%transmission,   &
              ts%data%direct%radiance,         ts%data%direct%radiance2,      &
              ts%data%calcemis,                ts%data%direct%emissivity,     &
              ts%data%calcrefl,                ts%data%direct%reflectance,    &
              ts%data%aer_opt_param,           ts%data%cld_opt_param,         &
              pccomp       = ts%data%direct%pccomp,                           &
              channels_rec = ts%data%channels_rec,                            &
              nthreads     = ts%defn%nthreads)

        ENDIF

      ELSE

        IF ((ts%defn%nthreads <= 0) .AND. ts%defn%prof_by_prof) THEN

          CALL rttov_parallel_direct(                                         &
              ts%data%rttov_errorstatus,       ts%data%chanprof,              &
              ts%defn%opts,                    ts%data%direct%profiles,       &
              ts%data%coefs,                   ts%data%direct%transmission,   &
              ts%data%direct%radiance,                                        &
              calcemis      = ts%data%calcemis,                               &
              emissivity    = ts%data%direct%emissivity,                      &
              calcrefl      = ts%data%calcrefl,                               &
              reflectance   = ts%data%direct%reflectance,                     &
              aer_opt_param = ts%data%aer_opt_param,                          &
              cld_opt_param = ts%data%cld_opt_param,                          &
              nthreads = 1_jpim,               strategy = 1_jpim)

        ELSEIF ((ts%defn%nthreads <= 0) .AND. ts%defn%chan_by_chan) THEN

          CALL rttov_parallel_direct(                                         &
              ts%data%rttov_errorstatus,       ts%data%chanprof,              &
              ts%defn%opts,                    ts%data%direct%profiles,       &
              ts%data%coefs,                   ts%data%direct%transmission,   &
              ts%data%direct%radiance,                                        &
              calcemis      = ts%data%calcemis,                               &
              emissivity    = ts%data%direct%emissivity,                      &
              calcrefl      = ts%data%calcrefl,                               &
              reflectance   = ts%data%direct%reflectance,                     &
              aer_opt_param = ts%data%aer_opt_param,                          &
              cld_opt_param = ts%data%cld_opt_param,                          &
              nthreads = 1_jpim,               strategy = 2_jpim)

        ELSEIF (ts%defn%nthreads <= 0) THEN

          CALL rttov_direct(                                                  &
              ts%data%rttov_errorstatus,                                      &
              ts%data%chanprof,                                               &
              ts%defn%opts,                                                   &
              ts%data%direct%profiles,                                        &
              ts%data%coefs,                                                  &
              ts%data%direct%transmission,                                    &
              ts%data%direct%radiance,                                        &
              calcemis      = ts%data%calcemis,                               &
              emissivity    = ts%data%direct%emissivity,                      &
              calcrefl      = ts%data%calcrefl,                               &
              reflectance   = ts%data%direct%reflectance,                     &
              aer_opt_param = ts%data%aer_opt_param,                          &
              cld_opt_param = ts%data%cld_opt_param,                          &
              pccomp       = ts%data%direct%pccomp,                           &
              channels_rec = ts%data%channels_rec,                            &
              traj         = traj)

        ELSE

          CALL rttov_parallel_direct(                                         &
              ts%data%rttov_errorstatus,       ts%data%chanprof,              &
              ts%defn%opts,                    ts%data%direct%profiles,       &
              ts%data%coefs,                   ts%data%direct%transmission,   &
              ts%data%direct%radiance,                                        &
              calcemis      = ts%data%calcemis,                               &
              emissivity    = ts%data%direct%emissivity,                      &
              calcrefl      = ts%data%calcrefl,                               &
              reflectance   = ts%data%direct%reflectance,                     &
              aer_opt_param = ts%data%aer_opt_param,                          &
              cld_opt_param = ts%data%cld_opt_param,                          &
              pccomp        = ts%data%direct%pccomp,                          &
              channels_rec  = ts%data%channels_rec,                           &
              nthreads      = ts%defn%nthreads)

        ENDIF

      ENDIF

      IF (ts%data%rttov_errorstatus /= 0) THEN
        err = errorstatus_fatal
        THROW(err.NE.0)
      ENDIF

      IF (ts%defn%do_taylor) THEN
        IF (ts%defn%opts%rt_ir%pc%addpc) THEN
          CALL rttov_copy_pccomp(ts%data%direct%pccomp_saved, ts%data%direct%pccomp)
        ELSE
          CALL rttov_copy_rad(ts%data%direct%radiance_saved, ts%data%direct%radiance)
        ENDIF
      ENDIF

      IF (ts%defn%do_print) THEN
        IF (ts%defn%calc_rad2) THEN
          CALL printradiance (err, ts%data%direct%radiance, "RADIANCE", TRIM(ts%path)//"/direct/radiance.txt", &
                              ts%data%direct%radiance2)
        ELSE
          CALL printradiance (err, ts%data%direct%radiance, "RADIANCE", TRIM(ts%path)//"/direct/radiance.txt")
        ENDIF
        THROW(err.NE.0)
        CALL printtransmission (err, ts%data%direct%transmission, "TRANSMISSION", &
            TRIM(ts%path)//"/direct/transmission.txt")
        THROW(err.NE.0)
        CALL PrintEmissivity (err, ts%data%direct%emissivity%emis_out, "EMISSIVITY_OUT", &
            TRIM(ts%path)//"/direct/emissivity_out.txt")
        THROW(err.NE.0)
        IF (ts%defn%opts%rt_ir%addsolar) THEN
          CALL printreflectance (err, ts%data%direct%reflectance%refl_out, "REFLECTANCE_OUT", &
              TRIM(ts%path)//"/direct/reflectance_out.txt")
          THROW(err.NE.0)
        ENDIF
        IF (ts%defn%opts%rt_ir%pc%addpc) THEN
          CALL printpcscores (err, ts%data%direct%pccomp, "PCSCORES", TRIM(ts%path)//"/direct/pcscores.txt")
          THROW(err.NE.0)
        ENDIF
      ENDIF

#ifdef _RTTOV_HDF
      IF (ts%defn%savehdf5) THEN
       CALL RTTOV_HDF_SAVE(err, TRIM(ts%path)//"/direct/options.H5",      '/OPTIONS', CREATE=.TRUE., &
          OPTIONS = ts%defn%opts)
                 THROW(err.NE.0)

       CALL RTTOV_HDF_SAVE(err, TRIM(ts%path)//"/direct/chanprof.H5",      '/CHANPROF', CREATE=.TRUE., &
          CHANPROF = ts%data%chanprof)
                 THROW(err.NE.0)

       CALL RTTOV_HDF_SAVE(err, TRIM(ts%path)//"/direct/radiance.H5",      '/RADIANCE', CREATE=.TRUE., &
          RADIANCE = ts%data%direct%radiance)
                 THROW(err.NE.0)

       IF (ts%defn%calc_rad2) THEN
         CALL RTTOV_HDF_SAVE(err, TRIM(ts%path)//"/direct/radiance2.H5",     '/RADIANCE2', CREATE=.TRUE., &
            RADIANCE2 = ts%data%direct%radiance2)
                   THROW(err.NE.0)
       ENDIF

       CALL RTTOV_HDF_SAVE(err, TRIM(ts%path)//"/direct/transmission.H5",  '/TRANSMISSION', CREATE=.TRUE., &
          TRANSMISSION = ts%data%direct%transmission)
                 THROW(err.NE.0)

       CALL RTTOV_HDF_SAVE(err, TRIM(ts%path)//"/direct/emissivity.H5",     '/EMISSIVITY', CREATE=.TRUE., &
          EMISSIVITY = ts%data%direct%emissivity)
                 THROW(err.NE.0)
       CALL RTTOV_HDF_SAVE(err, TRIM(ts%path)//"/direct/emissivity.H5",     '/EMISSIVITY', CREATE=.FALSE., &
          l1 = ts%data%calcemis, SNAME='CALCEMIS')
       THROW(err.NE.0)

       IF (ts%defn%opts%rt_ir%addsolar) THEN
         CALL RTTOV_HDF_SAVE(err, TRIM(ts%path)//"/direct/reflectance.H5",  '/REFLECTANCE', CREATE=.TRUE., &
            REFLECTANCE = ts%data%direct%reflectance)
                   THROW(err.NE.0)
         CALL RTTOV_HDF_SAVE(err, TRIM(ts%path)//"/direct/reflectance.H5",     '/REFLECTANCE', CREATE=.FALSE., &
            l1 = ts%data%calcrefl, SNAME='CALCREFL')
         THROW(err.NE.0)
       ENDIF
      ENDIF
#endif

      ts%defn%opts%config%verbose = .FALSE.

    ENDIF

    IF (ts%defn%do_tl) THEN

      IF ((ts%defn%nthreads <= 0) .AND. ts%defn%prof_by_prof) THEN

        CALL rttov_parallel_tl(                                             &
            ts%data%rttov_errorstatus,      ts%data%chanprof,               &
            ts%defn%opts,                   ts%data%direct%profiles,        &
            ts%data%tl%profiles,            ts%data%coefs,                  &
            ts%data%direct%transmission,    ts%data%tl%transmission,        &
            ts%data%direct%radiance,        ts%data%tl%radiance,            &
            ts%data%calcemis,               ts%data%direct%emissivity,      &
            ts%data%tl%emissivity,          ts%data%calcrefl,               &
            ts%data%direct%reflectance,     ts%data%tl%reflectance,         &
            ts%data%aer_opt_param,          ts%data%cld_opt_param,          &
            nthreads = 1_jpim,              strategy = 1_jpim)

      ELSEIF ((ts%defn%nthreads <= 0) .AND. ts%defn%chan_by_chan) THEN

        CALL rttov_parallel_tl(                                             &
            ts%data%rttov_errorstatus,      ts%data%chanprof,               &
            ts%defn%opts,                   ts%data%direct%profiles,        &
            ts%data%tl%profiles,            ts%data%coefs,                  &
            ts%data%direct%transmission,    ts%data%tl%transmission,        &
            ts%data%direct%radiance,        ts%data%tl%radiance,            &
            ts%data%calcemis,               ts%data%direct%emissivity,      &
            ts%data%tl%emissivity,          ts%data%calcrefl,               &
            ts%data%direct%reflectance,     ts%data%tl%reflectance,         &
            ts%data%aer_opt_param,          ts%data%cld_opt_param,          &
            nthreads = 1_jpim,              strategy = 2_jpim)

      ELSEIF (ts%defn%nthreads <= 0) THEN

        CALL rttov_tl(                             &
            ts%data%rttov_errorstatus,             &
            ts%data%chanprof,                      &
            ts%defn%opts,                          &
            ts%data%direct%profiles,               &
            ts%data%tl%profiles,                   &
            ts%data%coefs,                         &
            ts%data%direct%transmission,           &
            ts%data%tl%transmission,               &
            ts%data%direct%radiance,               &
            ts%data%tl%radiance,                   &
            ts%data%calcemis,                      &
            ts%data%direct%emissivity,             &
            ts%data%tl%emissivity,                 &
            ts%data%calcrefl,                      &
            ts%data%direct%reflectance,            &
            ts%data%tl%reflectance,                &
            ts%data%aer_opt_param,                 &
            ts%data%cld_opt_param,                 &
            channels_rec = ts%data%channels_rec,   &
            pccomp       = ts%data%direct%pccomp,  &
            pccomp_tl    = ts%data%tl%pccomp,      &
            traj         = traj,                   &
            traj_tl      = traj_tl)

      ELSE

        CALL rttov_parallel_tl(                                             &
            ts%data%rttov_errorstatus,      ts%data%chanprof,               &
            ts%defn%opts,                   ts%data%direct%profiles,        &
            ts%data%tl%profiles,            ts%data%coefs,                  &
            ts%data%direct%transmission,    ts%data%tl%transmission,        &
            ts%data%direct%radiance,        ts%data%tl%radiance,            &
            ts%data%calcemis,               ts%data%direct%emissivity,      &
            ts%data%tl%emissivity,          ts%data%calcrefl,               &
            ts%data%direct%reflectance,     ts%data%tl%reflectance,         &
            ts%data%aer_opt_param,          ts%data%cld_opt_param,          &
            channels_rec = ts%data%channels_rec,                            &
            pccomp       = ts%data%direct%pccomp,                           &
            pccomp_tl    = ts%data%tl%pccomp,                               &
            nthreads     = ts%defn%nthreads)

      ENDIF

      IF (ts%data%rttov_errorstatus /= 0) THEN
        err = errorstatus_fatal
        THROW(err.NE.0)
      ENDIF

      IF (ts%defn%do_print) THEN
        IF (ts%defn%scale_out /= 1.0_jprb) THEN
          ts%data%tl%radiance%total = ts%data%tl%radiance%total * ts%defn%scale_out
          ts%data%tl%radiance%bt    = ts%data%tl%radiance%bt * ts%defn%scale_out
          ts%data%tl%radiance%refl  = ts%data%tl%radiance%refl * ts%defn%scale_out
          ts%data%tl%radiance%clear      = ts%data%tl%radiance%clear * ts%defn%scale_out
          ts%data%tl%radiance%bt_clear   = ts%data%tl%radiance%bt_clear * ts%defn%scale_out
          ts%data%tl%radiance%refl_clear = ts%data%tl%radiance%refl_clear * ts%defn%scale_out
          ts%data%tl%radiance%overcast = ts%data%tl%radiance%overcast * ts%defn%scale_out
          ts%data%tl%radiance%cloudy = ts%data%tl%radiance%cloudy * ts%defn%scale_out

          ts%data%tl%transmission%tau_total = ts%data%tl%transmission%tau_total * ts%defn%scale_out
          ts%data%tl%transmission%tau_levels = ts%data%tl%transmission%tau_levels * ts%defn%scale_out
          ts%data%tl%transmission%tausun_total_path1 = ts%data%tl%transmission%tausun_total_path1 * ts%defn%scale_out
          ts%data%tl%transmission%tausun_levels_path1 = ts%data%tl%transmission%tausun_levels_path1 * ts%defn%scale_out
          ts%data%tl%transmission%tausun_total_path2 = ts%data%tl%transmission%tausun_total_path2 * ts%defn%scale_out
          ts%data%tl%transmission%tausun_levels_path2 = ts%data%tl%transmission%tausun_levels_path2 * ts%defn%scale_out

          ts%data%tl%emissivity%emis_out = ts%data%tl%emissivity%emis_out * ts%defn%scale_out
          ts%data%tl%reflectance%refl_out = ts%data%tl%reflectance%refl_out * ts%defn%scale_out

          IF (ts%defn%opts%rt_ir%pc%addpc) THEN
            IF (ASSOCIATED(ts%data%tl%pccomp%pcscores)) &
               ts%data%tl%pccomp%pcscores = ts%data%tl%pccomp%pcscores * ts%defn%scale_out
            IF (ASSOCIATED(ts%data%tl%pccomp%total_pccomp)) &
               ts%data%tl%pccomp%total_pccomp = ts%data%tl%pccomp%total_pccomp * ts%defn%scale_out
            IF (ASSOCIATED(ts%data%tl%pccomp%bt_pccomp)) &
               ts%data%tl%pccomp%bt_pccomp = ts%data%tl%pccomp%bt_pccomp * ts%defn%scale_out
          ENDIF
        ENDIF

        CALL printradiance (err, ts%data%direct%radiance, "RADIANCE", TRIM(ts%path)//"/tl/radiance.txt")
        THROW(err.NE.0)
        CALL printtransmission (err, ts%data%direct%transmission, "TRANSMISSION", TRIM(ts%path)//"/tl/transmission.txt")
        THROW(err.NE.0)
        CALL PrintEmissivity (err, ts%data%direct%emissivity%emis_out, "EMISSIVITY_OUT", TRIM(ts%path)//"/tl/emissivity_out.txt")
        THROW(err.NE.0)
        IF (ts%defn%opts%rt_ir%addsolar) THEN
          CALL printreflectance (err, ts%data%direct%reflectance%refl_out, "REFLECTANCE_OUT", &
              TRIM(ts%path)//"/tl/reflectance_out.txt")
          THROW(err.NE.0)
        ENDIF
        CALL printradiance (err, ts%data%tl%radiance, "RADIANCE_TL", TRIM(ts%path)//"/tl/radiance_tl.txt")
        THROW(err.NE.0)
        CALL printtransmission (err, ts%data%tl%transmission, "TRANSMISSION_TL", TRIM(ts%path)//"/tl/transmission_tl.txt")
        THROW(err.NE.0)
        CALL PrintEmissivity (err, ts%data%tl%emissivity%emis_out, "EMISSIVITY_OUT_TL", TRIM(ts%path)//"/tl/emissivity_out_tl.txt")
        THROW(err.NE.0)
        IF (ts%defn%opts%rt_ir%addsolar) THEN
          CALL printreflectance (err, ts%data%tl%reflectance%refl_out, "REFLECTANCE_OUT_TL", &
              TRIM(ts%path)//"/tl/reflectance_out_tl.txt")
          THROW(err.NE.0)
        ENDIF
        IF (ts%defn%opts%rt_ir%pc%addpc) THEN
          CALL printpcscores (err, ts%data%direct%pccomp, "PCSCORES", TRIM(ts%path)//"/tl/pcscores.txt")
          THROW(err.NE.0)
          CALL printpcscores (err, ts%data%tl%pccomp, "PCSCORES_TL", TRIM(ts%path)//"/tl/pcscores_tl.txt")
          THROW(err.NE.0)
        ENDIF
      ENDIF

      ts%defn%opts%config%verbose = .FALSE.

    ENDIF

    IF (ts%defn%do_ad) THEN

      ! Initialise the adjoint variables
      CALL rttov_init_prof(ts%data%ad%profiles)
      ts%data%ad%emissivity(:)%emis_in = 0._jprb
      ts%data%ad%emissivity(:)%emis_out = 0._jprb
      ts%data%ad%reflectance(:)%refl_in = 0._jprb
      ts%data%ad%reflectance(:)%refl_out = 0._jprb
      IF (ts%defn%opts%rt_ir%pc%addpc) THEN
        CALL rttov_copy_pccomp(ts%data%ad%pccomp, ts%data%ad%pccomp_saved)
        CALL rttov_init_rad(ts%data%ad%radiance)
      ELSE
        ts%data%ad%radiance%total(:) = ts%data%ad%radiance_saved%total(:)
        ts%data%ad%radiance%bt(:)    = ts%data%ad%radiance_saved%bt(:)
      ENDIF

      IF ((ts%defn%nthreads <= 0) .AND. ts%defn%prof_by_prof) THEN

        CALL rttov_parallel_ad(                                               &
            ts%data%rttov_errorstatus,       ts%data%chanprof,                &
            ts%defn%opts,                    ts%data%direct%profiles,         &
            ts%data%ad%profiles,             ts%data%coefs,                   &
            ts%data%direct%transmission,     ts%data%ad%transmission,         &
            ts%data%direct%radiance,         ts%data%ad%radiance,             &
            ts%data%calcemis,                ts%data%direct%emissivity,       &
            ts%data%ad%emissivity,           ts%data%calcrefl,                &
            ts%data%direct%reflectance,      ts%data%ad%reflectance,          &
            ts%data%aer_opt_param,           ts%data%cld_opt_param,           &
            nthreads = 1_jpim,               strategy = 1_jpim)

      ELSEIF ((ts%defn%nthreads <= 0) .AND. ts%defn%chan_by_chan) THEN

        CALL rttov_parallel_ad(                                               &
            ts%data%rttov_errorstatus,       ts%data%chanprof,                &
            ts%defn%opts,                    ts%data%direct%profiles,         &
            ts%data%ad%profiles,             ts%data%coefs,                   &
            ts%data%direct%transmission,     ts%data%ad%transmission,         &
            ts%data%direct%radiance,         ts%data%ad%radiance,             &
            ts%data%calcemis,                ts%data%direct%emissivity,       &
            ts%data%ad%emissivity,           ts%data%calcrefl,                &
            ts%data%direct%reflectance,      ts%data%ad%reflectance,          &
            ts%data%aer_opt_param,           ts%data%cld_opt_param,           &
            nthreads = 1_jpim,               strategy = 2_jpim)

      ELSEIF (ts%defn%nthreads <= 0) THEN

        CALL rttov_ad(                             &
            ts%data%rttov_errorstatus,             &
            ts%data%chanprof,                      &
            ts%defn%opts,                          &
            ts%data%direct%profiles,               &
            ts%data%ad%profiles,                   &
            ts%data%coefs,                         &
            ts%data%direct%transmission,           &
            ts%data%ad%transmission,               &
            ts%data%direct%radiance,               &
            ts%data%ad%radiance,                   &
            ts%data%calcemis,                      &
            ts%data%direct%emissivity,             &
            ts%data%ad%emissivity,                 &
            ts%data%calcrefl,                      &
            ts%data%direct%reflectance,            &
            ts%data%ad%reflectance,                &
            ts%data%aer_opt_param,                 &
            ts%data%cld_opt_param,                 &
            channels_rec = ts%data%channels_rec,   &
            pccomp       = ts%data%direct%pccomp,  &
            pccomp_ad    = ts%data%ad%pccomp,      &
            traj         = traj,                   &
            traj_ad      = traj_ad)

      ELSE

        CALL rttov_parallel_ad(                                               &
            ts%data%rttov_errorstatus,       ts%data%chanprof,                &
            ts%defn%opts,                    ts%data%direct%profiles,         &
            ts%data%ad%profiles,             ts%data%coefs,                   &
            ts%data%direct%transmission,     ts%data%ad%transmission,         &
            ts%data%direct%radiance,         ts%data%ad%radiance,             &
            ts%data%calcemis,                ts%data%direct%emissivity,       &
            ts%data%ad%emissivity,           ts%data%calcrefl,                &
            ts%data%direct%reflectance,      ts%data%ad%reflectance,          &
            ts%data%aer_opt_param,           ts%data%cld_opt_param,           &
            channels_rec = ts%data%channels_rec,                              &
            pccomp       = ts%data%direct%pccomp,                             &
            pccomp_ad    = ts%data%ad%pccomp,                                 &
            nthreads     = ts%defn%nthreads)

      ENDIF

      IF (ts%data%rttov_errorstatus /= 0) THEN
        err = errorstatus_fatal
        THROW(err.NE.0)
      ENDIF

      IF (ts%defn%do_print) THEN

        IF (ts%defn%scale_out /= 1.0_jprb) THEN
          CALL rttov_scale_profile_inc(ts%data%ad%profiles, ts%defn%scale_out)
        ENDIF

        CALL printradiance (err, ts%data%direct%radiance, "RADIANCE", TRIM(ts%path)//"/ad/radiance.txt")
        THROW(err.NE.0)
        CALL printtransmission (err, ts%data%direct%transmission, "TRANSMISSION", TRIM(ts%path)//"/ad/transmission.txt")
        THROW(err.NE.0)
        CALL PrintEmissivity (err, ts%data%direct%emissivity%emis_out, "EMISSIVITY_OUT", TRIM(ts%path)//"/ad/emissivity_out.txt")
        THROW(err.NE.0)
        IF (ts%defn%opts%rt_ir%addsolar) THEN
          CALL printreflectance (err, ts%data%direct%reflectance%refl_out, "REFLECTANCE_OUT", &
              TRIM(ts%path)//"/ad/reflectance_out.txt")
          THROW(err.NE.0)
        ENDIF
        CALL printprofiles (err, ts%data%ad%profiles, "PROFILES_AD", TRIM(ts%path)//"/ad/profiles_ad.txt")
        THROW(err.NE.0)
        CALL PrintEmissivity (err, ts%data%ad%emissivity%emis_in * ts%defn%scale_out, "EMISSIVITY_AD", &
          TRIM(ts%path)//"/ad/emissivity_ad.txt")
        THROW(err.NE.0)
        IF (ts%defn%opts%rt_ir%addsolar) THEN
          CALL printreflectance (err, ts%data%ad%reflectance%refl_in * ts%defn%scale_out, "REFLECTANCE_AD", &
              TRIM(ts%path)//"/ad/reflectance_ad.txt")
          THROW(err.NE.0)
        ENDIF
        IF (ts%defn%opts%rt_ir%pc%addpc) THEN
          CALL printpcscores (err, ts%data%direct%pccomp, "PCSCORES", TRIM(ts%path)//"/ad/pcscores.txt")
          THROW(err.NE.0)
          CALL printpcscores (err, ts%data%ad%pccomp, "PCSCORES_AD", TRIM(ts%path)//"/ad/pcscores_ad.txt")
          THROW(err.NE.0)
        ENDIF
      ENDIF

      ts%defn%opts%config%verbose = .FALSE.

    ENDIF

    IF (ts%defn%do_k) THEN

      CALL rttov_init_prof(ts%data%k%profiles)
      ts%data%k%emissivity(:)%emis_in = 0._jprb
      ts%data%k%emissivity(:)%emis_out = 0._jprb
      ts%data%k%reflectance(:)%refl_in = 0._jprb
      ts%data%k%reflectance(:)%refl_out = 0._jprb
      IF (ts%defn%opts%rt_ir%pc%addpc) THEN
        IF (ts%defn%opts%rt_ir%pc%addradrec) THEN
          IF (ts%defn%opts%rt_all%switchrad) THEN
            ts%data%k%pccomp%bt_pccomp = 1._jprb
          ELSE
            ts%data%k%pccomp%total_pccomp = 1._jprb
          ENDIF
        ELSE
          ts%data%k%pccomp%pcscores = 1._jprb
        ENDIF
      ELSE
        ts%data%k%radiance%total = 1._jprb ! For any pure-solar channels, increment is always in radiance
        IF (ts%defn%opts%rt_all%switchrad) ts%data%k%radiance%bt = 1._jprb
      ENDIF

      IF ((ts%defn%nthreads <= 0) .AND. ts%defn%prof_by_prof) THEN

        CALL rttov_parallel_k(                                           &
            ts%data%rttov_errorstatus,     ts%data%chanprof,             &
            ts%defn%opts,                  ts%data%direct%profiles,      &
            ts%data%k%profiles,            ts%data%coefs,                &
            ts%data%direct%transmission,   ts%data%k%transmission,       &
            ts%data%direct%radiance,       ts%data%k%radiance,           &
            ts%data%calcemis,              ts%data%direct%emissivity,    &
            ts%data%k%emissivity,          ts%data%calcrefl,             &
            ts%data%direct%reflectance,    ts%data%k%reflectance,        &
            ts%data%aer_opt_param,         ts%data%cld_opt_param,        &
            nthreads = 1_jpim,             strategy = 1_jpim)


      ELSEIF ((ts%defn%nthreads <= 0) .AND. ts%defn%chan_by_chan) THEN

        CALL rttov_parallel_k(                                           &
            ts%data%rttov_errorstatus,     ts%data%chanprof,             &
            ts%defn%opts,                  ts%data%direct%profiles,      &
            ts%data%k%profiles,            ts%data%coefs,                &
            ts%data%direct%transmission,   ts%data%k%transmission,       &
            ts%data%direct%radiance,       ts%data%k%radiance,           &
            ts%data%calcemis,              ts%data%direct%emissivity,    &
            ts%data%k%emissivity,          ts%data%calcrefl,             &
            ts%data%direct%reflectance,    ts%data%k%reflectance,        &
            ts%data%aer_opt_param,         ts%data%cld_opt_param,        &
            nthreads = 1_jpim,             strategy = 2_jpim)

      ELSEIF (ts%defn%nthreads <= 0) THEN

        CALL rttov_k(                                       &
            ts%data%rttov_errorstatus,                      &
            ts%data%chanprof,                               &
            ts%defn%opts,                                   &
            ts%data%direct%profiles,                        &
            ts%data%k%profiles,                             &
            ts%data%coefs,                                  &
            ts%data%direct%transmission,                    &
            ts%data%k%transmission,                         &
            ts%data%direct%radiance,                        &
            ts%data%k%radiance,                             &
            ts%data%calcemis,                               &
            ts%data%direct%emissivity,                      &
            ts%data%k%emissivity,                           &
            ts%data%calcrefl,                               &
            ts%data%direct%reflectance,                     &
            ts%data%k%reflectance,                          &
            ts%data%aer_opt_param,                          &
            ts%data%cld_opt_param,                          &
            traj           = traj,                          &
            traj_k         = traj_k,                        &
            pccomp         = ts%data%direct%pccomp,         &
            pccomp_k       = ts%data%k%pccomp,              &
            profiles_k_rec = ts%data%data_k%profiles_k_rec, &
            profiles_k_pc  = ts%data%data_k%profiles_k_pc,  &
            channels_rec   = ts%data%channels_rec)

      ELSE

        CALL rttov_parallel_k(                                           &
            ts%data%rttov_errorstatus,     ts%data%chanprof,             &
            ts%defn%opts,                  ts%data%direct%profiles,      &
            ts%data%k%profiles,            ts%data%coefs,                &
            ts%data%direct%transmission,   ts%data%k%transmission,       &
            ts%data%direct%radiance,       ts%data%k%radiance,           &
            ts%data%calcemis,              ts%data%direct%emissivity,    &
            ts%data%k%emissivity,          ts%data%calcrefl,             &
            ts%data%direct%reflectance,    ts%data%k%reflectance,        &
            ts%data%aer_opt_param,         ts%data%cld_opt_param,        &
            pccomp         = ts%data%direct%pccomp,                      &
            pccomp_k       = ts%data%k%pccomp,                           &
            profiles_k_rec = ts%data%data_k%profiles_k_rec,              &
            profiles_k_pc  = ts%data%data_k%profiles_k_pc,               &
            channels_rec   = ts%data%channels_rec,                       &
            nthreads       = ts%defn%nthreads)

      ENDIF

      IF (ts%data%rttov_errorstatus /= 0) THEN
        err = errorstatus_fatal
        THROW(err.NE.0)
      ENDIF

      IF (ts%defn%do_print) THEN
        CALL printradiance (err, ts%data%direct%radiance, "RADIANCE",  TRIM(ts%path)//"/k/radiance.txt")
        THROW(err.NE.0)
        CALL printtransmission (err, ts%data%direct%transmission, "TRANSMISSION",  TRIM(ts%path)//"/k/transmission.txt")
        THROW(err.NE.0)
        CALL PrintEmissivity (err, ts%data%direct%emissivity%emis_out, "EMISSIVITY_OUT", TRIM(ts%path)//"/k/emissivity_out.txt")
        THROW(err.NE.0)
        IF (ts%defn%opts%rt_ir%addsolar) THEN
          CALL printreflectance (err, ts%data%direct%reflectance%refl_out, "REFLECTANCE_OUT", &
              TRIM(ts%path)//"/k/reflectance_out.txt")
          THROW(err.NE.0)
        ENDIF
        CALL printprofiles (err, ts%data%k%profiles, "PROFILES_K",  TRIM(ts%path)//"/k/profiles_k.txt")
        THROW(err.NE.0)
        CALL PrintEmissivity (err, ts%data%k%emissivity%emis_in, "EMISSIVITY_K",  TRIM(ts%path)//"/k/emissivity_k.txt")
        THROW(err.NE.0)
        IF (ts%defn%opts%rt_ir%addsolar) THEN
          CALL printreflectance (err, ts%data%k%reflectance%refl_in, "REFLECTANCE_K", &
              TRIM(ts%path)//"/k/reflectance_k.txt")
          THROW(err.NE.0)
        ENDIF
        IF (ts%defn%opts%rt_ir%pc%addpc) THEN
          CALL printpcscores (err, ts%data%direct%pccomp, "PCSCORES", TRIM(ts%path)//"/k/pcscores.txt")
          THROW(err.NE.0)
          CALL printpcscores (err, ts%data%k%pccomp, "PCSCORES_K", TRIM(ts%path)//"/k/pcscores_k.txt")
          THROW(err.NE.0)
          IF (ts%defn%opts%rt_ir%pc%addradrec) THEN
            CALL printprofiles (err, ts%data%data_k%profiles_k_rec, "PROFILES_K_REC",  TRIM(ts%path)//"/k/profiles_k_rec.txt")
            THROW(err.NE.0)
          ELSE
            CALL printprofiles (err, ts%data%data_k%profiles_k_pc, "PROFILES_K_PC",  TRIM(ts%path)//"/k/profiles_k_pc.txt")
            THROW(err.NE.0)
          ENDIF
        ENDIF
      ENDIF

#ifdef _RTTOV_HDF
      IF (ts%defn%savehdf5) THEN
       INFO("save kmatrix")
       CALL RTTOV_HDF_SAVE(err, TRIM(ts%path)//"/k/kmatrix.H5",     '/KMATRIX', CREATE=.TRUE., &
          KMATRIX = ts%data%k%profiles, OPTS= ts%defn%opts)
       THROW(err.NE.0)

       CALL RTTOV_HDF_SAVE(err, TRIM(ts%path)//"/k/kmatrix.H5",     '/MISC', CREATE=.FALSE., &
          R1 = ts%data%coefs%coef%ff_cwn(ts%data%chanprof(:)%chan), SNAME='WAVENUMBERS', UNITS='cm-1')
       THROW(err.NE.0)

       CALL RTTOV_HDF_SAVE(err, TRIM(ts%path)//"/k/kmatrix.H5",     '/MISC', CREATE=.FALSE., &
          c0 = ts%data%coefs%coef%ID_COMMON_NAME, SNAME='ID_COMMON_NAME')
       THROW(err.NE.0)

       CALL RTTOV_HDF_SAVE(err, TRIM(ts%path)//"/k/kmatrix.H5",     '/MISC', CREATE=.FALSE., &
          c0 = ts%defn%f_coef, SNAME='COEF_FILENAME')
       THROW(err.NE.0)

       CALL RTTOV_HDF_SAVE(err, TRIM(ts%path)//"/k/kmatrix.H5",     '/PROFILES', CREATE=.FALSE., &
          PROFILES = ts%data%direct%profiles)
       THROW(err.NE.0)

       CALL RTTOV_HDF_SAVE(err, TRIM(ts%path)//"/k/kmatrix.H5",     '/CHANPROF', CREATE=.FALSE., &
          CHANPROF = ts%data%chanprof)
       THROW(err.NE.0)

       CALL RTTOV_HDF_SAVE(err, TRIM(ts%path)//"/k/kmatrix.H5",     '/EMISSIVITY_K', CREATE=.FALSE., &
          EMISSIVITY = ts%data%k%emissivity)
       THROW(err.NE.0)
       CALL RTTOV_HDF_SAVE(err, TRIM(ts%path)//"/k/kmatrix.H5",     '/EMISSIVITY_K', CREATE=.FALSE., &
          l1 = ts%data%calcemis, SNAME='CALCEMIS')
       THROW(err.NE.0)

       CALL RTTOV_HDF_SAVE(err, TRIM(ts%path)//"/k/kmatrix.H5",     '/OPTIONS', CREATE=.FALSE., &
          OPTIONS = ts%defn%opts)
       THROW(err.NE.0)

       IF (ts%defn%opts%rt_ir%addsolar) THEN
         CALL RTTOV_HDF_SAVE(err, TRIM(ts%path)//"/k/kmatrix.H5",     '/REFLECTANCE_K', CREATE=.FALSE., &
            REFLECTANCE = ts%data%k%reflectance)
         THROW(err.NE.0)
         CALL RTTOV_HDF_SAVE(err, TRIM(ts%path)//"/k/kmatrix.H5",     '/REFLECTANCE_K', CREATE=.FALSE., &
          l1 = ts%data%calcrefl, SNAME='CALCREFL')
       THROW(err.NE.0)
       ENDIF
       INFO("fin save")
      ENDIF
#endif

      ts%defn%opts%config%verbose = .FALSE.

    ENDIF

  ENDDO

  IF (ts%defn%do_k_bf) THEN

    CALL rttov_k_bf(                                       &
        ts%data%rttov_errorstatus,                         &
        ts%data%chanprof,                                  &
        ts%defn%opts,                                      &
        ts%data%direct%profiles,                           &
        ts%data%k_bf%profiles,                             &
        ts%data%coefs,                                     &
        ts%data%direct%transmission,                       &
        ts%data%direct%radiance,                           &
        ts%data%calcemis,                                  &
        ts%data%direct%emissivity,                         &
        ts%data%k_bf%emissivity,                           &
        ts%data%calcrefl,                                  &
        ts%data%direct%reflectance,                        &
        ts%data%k_bf%reflectance,                          &
        ts%data%aer_opt_param,                             &
        ts%data%cld_opt_param,                             &
        pccomp         = ts%data%direct%pccomp,            &
        profiles_k_rec = ts%data%data_k_bf%profiles_k_rec, &
        profiles_k_pc  = ts%data%data_k_bf%profiles_k_pc,  &
        channels_rec   = ts%data%channels_rec,             &
        nthreads       = ts%defn%nthreads)

    IF (ts%data%rttov_errorstatus /= 0) THEN
      err = errorstatus_fatal
      THROW(err.NE.0)
    ENDIF

    IF (ts%defn%do_print) THEN
      CALL printradiance (err, ts%data%direct%radiance, "RADIANCE",  TRIM(ts%path)//"/k_bf/radiance.txt")
      THROW(err.NE.0)
      CALL printtransmission (err, ts%data%direct%transmission, "TRANSMISSION",  TRIM(ts%path)//"/k_bf/transmission.txt")
      THROW(err.NE.0)
      CALL PrintEmissivity (err, ts%data%direct%emissivity%emis_out, "EMISSIVITY_OUT", TRIM(ts%path)//"/k_bf/emissivity_out.txt")
      THROW(err.NE.0)
      IF (ts%defn%opts%rt_ir%addsolar) THEN
        CALL printreflectance (err, ts%data%direct%reflectance%refl_out, "REFLECTANCE_OUT", &
            TRIM(ts%path)//"/k_bf/reflectance_out.txt")
        THROW(err.NE.0)
      ENDIF
      CALL printprofiles (err, ts%data%k_bf%profiles, "PROFILES_K",  TRIM(ts%path)//"/k_bf/profiles_k.txt")
      THROW(err.NE.0)
      CALL PrintEmissivity (err, ts%data%k_bf%emissivity%emis_in, "EMISSIVITY_K",  TRIM(ts%path)//"/k_bf/emissivity_k.txt")
      THROW(err.NE.0)
      IF (ts%defn%opts%rt_ir%addsolar) THEN
        CALL printreflectance (err, ts%data%k_bf%reflectance%refl_in, "REFLECTANCE_K", &
            TRIM(ts%path)//"/k_bf/reflectance_k.txt")
        THROW(err.NE.0)
      ENDIF
      IF (ts%defn%opts%rt_ir%pc%addpc) THEN
        CALL printpcscores (err, ts%data%direct%pccomp, "PCSCORES", TRIM(ts%path)//"/k_bf/pcscores.txt")
        THROW(err.NE.0)
        CALL printpcscores (err, ts%data%k_bf%pccomp, "PCSCORES_K", TRIM(ts%path)//"/k_bf/pcscores_k.txt")
        THROW(err.NE.0)
        IF (ts%defn%opts%rt_ir%pc%addradrec) THEN
          CALL printprofiles (err, ts%data%data_k_bf%profiles_k_rec, "PROFILES_K_REC",  TRIM(ts%path)//"/k_bf/profiles_k_rec.txt")
          THROW(err.NE.0)
        ELSE
          CALL printprofiles (err, ts%data%data_k_bf%profiles_k_pc, "PROFILES_K_PC",  TRIM(ts%path)//"/k_bf/profiles_k_pc.txt")
          THROW(err.NE.0)
        ENDIF
      ENDIF
    ENDIF

    ts%defn%opts%config%verbose = .FALSE.

  ENDIF

  IF (ts%defn%do_k_tl) THEN

    CALL rttov_k_tl(                                       &
        ts%data%rttov_errorstatus,                         &
        ts%data%chanprof,                                  &
        ts%defn%opts,                                      &
        ts%data%direct%profiles,                           &
        ts%data%k_tl%profiles,                             &
        ts%data%coefs,                                     &
        ts%data%direct%transmission,                       &
        ts%data%direct%radiance,                           &
        ts%data%calcemis,                                  &
        ts%data%direct%emissivity,                         &
        ts%data%k_tl%emissivity,                           &
        ts%data%calcrefl,                                  &
        ts%data%direct%reflectance,                        &
        ts%data%k_tl%reflectance,                          &
        ts%data%aer_opt_param,                             &
        ts%data%cld_opt_param,                             &
        pccomp         = ts%data%direct%pccomp,            &
        profiles_k_rec = ts%data%data_k_tl%profiles_k_rec, &
        profiles_k_pc  = ts%data%data_k_tl%profiles_k_pc,  &
        channels_rec   = ts%data%channels_rec,             &
        nthreads       = ts%defn%nthreads)

    IF (ts%data%rttov_errorstatus /= 0) THEN
      err = errorstatus_fatal
      THROW(err.NE.0)
    ENDIF

    IF (ts%defn%do_print) THEN
      CALL printradiance (err, ts%data%direct%radiance, "RADIANCE",  TRIM(ts%path)//"/k_tl/radiance.txt")
      THROW(err.NE.0)
      CALL printtransmission (err, ts%data%direct%transmission, "TRANSMISSION",  TRIM(ts%path)//"/k_tl/transmission.txt")
      THROW(err.NE.0)
      CALL PrintEmissivity (err, ts%data%direct%emissivity%emis_out, "EMISSIVITY_OUT", TRIM(ts%path)//"/k_tl/emissivity_out.txt")
      THROW(err.NE.0)
      IF (ts%defn%opts%rt_ir%addsolar) THEN
        CALL printreflectance (err, ts%data%direct%reflectance%refl_out, "REFLECTANCE_OUT", &
            TRIM(ts%path)//"/k_tl/reflectance_out.txt")
        THROW(err.NE.0)
      ENDIF
      CALL printprofiles (err, ts%data%k_tl%profiles, "PROFILES_K",  TRIM(ts%path)//"/k_tl/profiles_k.txt")
      THROW(err.NE.0)
      CALL PrintEmissivity (err, ts%data%k_tl%emissivity%emis_in, "EMISSIVITY_K",  TRIM(ts%path)//"/k_tl/emissivity_k.txt")
      THROW(err.NE.0)
      IF (ts%defn%opts%rt_ir%addsolar) THEN
        CALL printreflectance (err, ts%data%k_tl%reflectance%refl_in, "REFLECTANCE_K", &
            TRIM(ts%path)//"/k_tl/reflectance_k.txt")
        THROW(err.NE.0)
      ENDIF
      IF (ts%defn%opts%rt_ir%pc%addpc) THEN
        CALL printpcscores (err, ts%data%direct%pccomp, "PCSCORES", TRIM(ts%path)//"/k_tl/pcscores.txt")
        THROW(err.NE.0)
        CALL printpcscores (err, ts%data%k_tl%pccomp, "PCSCORES_K", TRIM(ts%path)//"/k_tl/pcscores_k.txt")
        THROW(err.NE.0)
        IF (ts%defn%opts%rt_ir%pc%addradrec) THEN
          CALL printprofiles (err, ts%data%data_k_tl%profiles_k_rec, "PROFILES_K_REC",  TRIM(ts%path)//"/k_tl/profiles_k_rec.txt")
          THROW(err.NE.0)
        ELSE
          CALL printprofiles (err, ts%data%data_k_tl%profiles_k_pc, "PROFILES_K_PC",  TRIM(ts%path)//"/k_tl/profiles_k_pc.txt")
          THROW(err.NE.0)
        ENDIF
      ENDIF
    ENDIF

    ts%defn%opts%config%verbose = .FALSE.

  ENDIF

  IF (ts%defn%do_k_ad) THEN

    CALL rttov_k_ad(                                       &
        ts%data%rttov_errorstatus,                         &
        ts%data%chanprof,                                  &
        ts%defn%opts,                                      &
        ts%data%direct%profiles,                           &
        ts%data%k_ad%profiles,                             &
        ts%data%coefs,                                     &
        ts%data%direct%transmission,                       &
        ts%data%direct%radiance,                           &
        ts%data%calcemis,                                  &
        ts%data%direct%emissivity,                         &
        ts%data%k_ad%emissivity,                           &
        ts%data%calcrefl,                                  &
        ts%data%direct%reflectance,                        &
        ts%data%k_ad%reflectance,                          &
        ts%data%aer_opt_param,                             &
        ts%data%cld_opt_param,                             &
        pccomp         = ts%data%direct%pccomp,            &
        profiles_k_rec = ts%data%data_k_ad%profiles_k_rec, &
        profiles_k_pc  = ts%data%data_k_ad%profiles_k_pc,  &
        channels_rec   = ts%data%channels_rec,             &
        nthreads       = ts%defn%nthreads)

    IF (ts%data%rttov_errorstatus /= 0) THEN
      err = errorstatus_fatal
      THROW(err.NE.0)
    ENDIF

    IF (ts%defn%do_print) THEN
      CALL printradiance (err, ts%data%direct%radiance, "RADIANCE",  TRIM(ts%path)//"/k_ad/radiance.txt")
      THROW(err.NE.0)
      CALL printtransmission (err, ts%data%direct%transmission, "TRANSMISSION", TRIM(ts%path)//"/k_ad/transmission.txt")
      THROW(err.NE.0)
      CALL PrintEmissivity (err, ts%data%direct%emissivity%emis_out, "EMISSIVITY_OUT", TRIM(ts%path)//"/k_ad/emissivity_out.txt")
      THROW(err.NE.0)
      IF (ts%defn%opts%rt_ir%addsolar) THEN
        CALL printreflectance (err, ts%data%direct%reflectance%refl_out, "REFLECTANCE_OUT", &
            TRIM(ts%path)//"/k_ad/reflectance_out.txt")
        THROW(err.NE.0)
      ENDIF
      CALL printprofiles (err, ts%data%k_ad%profiles, "PROFILES_K",  TRIM(ts%path)//"/k_ad/profiles_k.txt")
      THROW(err.NE.0)
      CALL PrintEmissivity (err, ts%data%k_ad%emissivity%emis_in, "EMISSIVITY_K",  TRIM(ts%path)//"/k_ad/emissivity_k.txt")
      THROW(err.NE.0)
      IF (ts%defn%opts%rt_ir%addsolar) THEN
        CALL printreflectance (err, ts%data%k_ad%reflectance%refl_in, "REFLECTANCE_K", &
            TRIM(ts%path)//"/k_ad/reflectance_k.txt")
        THROW(err.NE.0)
      ENDIF
      IF (ts%defn%opts%rt_ir%pc%addpc) THEN
        CALL printpcscores (err, ts%data%direct%pccomp, "PCSCORES", TRIM(ts%path)//"/k_ad/pcscores.txt")
        THROW(err.NE.0)
        CALL printpcscores (err, ts%data%k_ad%pccomp, "PCSCORES_K", TRIM(ts%path)//"/k_ad/pcscores_k.txt")
        THROW(err.NE.0)
        IF (ts%defn%opts%rt_ir%pc%addradrec) THEN
          CALL printprofiles (err, ts%data%data_k_ad%profiles_k_rec, "PROFILES_K_REC",  TRIM(ts%path)//"/k_ad/profiles_k_rec.txt")
          THROW(err.NE.0)
        ELSE
          CALL printprofiles (err, ts%data%data_k_ad%profiles_k_pc, "PROFILES_K_PC",  TRIM(ts%path)//"/k_ad/profiles_k_pc.txt")
          THROW(err.NE.0)
        ENDIF
      ENDIF
    ENDIF

    ts%defn%opts%config%verbose = .FALSE.

  ENDIF

  IF (ts%defn%do_taylor) THEN

    ! For IR sensors the calculated emissivity is independent of the
    ! input profile unless the surface type is sea and calcemis is true
    ! (for ISEM the emissivity is not dependent on "active" variables, only
    !  zenith angle; in this case no emissivity perturbation is applied at all -
    !  this enables the Taylor test to pass with ISEM plus the do_lambertian option)

    ! If the calculated emissivity is independent of the profile then it will not reflect
    ! the perturbed profile and so the emissivity is manually perturbed in this case.

    ! For IR sensors, rttov_calcsurfrefl_tl only calculates the TL for sea surfaces
    ! when calcrefl is true, so need to manually perturb reflectance otherwise
    ! (over sea, the refl TL comes from the perturbed profile wind variables).
    ! However, over land and sea-ice, for thermal+solar channels, if there is a valid
    ! emissivity, this will be used to calculate a reflectance (and reflectance_tl)
    ! when calcrefl is true.

    IF (ts%data%coefs%coef%id_sensor == sensor_id_ir .OR. &
        ts%data%coefs%coef%id_sensor == sensor_id_hi) THEN
      DO i = 1, ts%defn%nchannels
        j = ts%data%chanprof(i)%prof
        chan = ts%data%chanprof(i)%chan
        IF (.NOT. (ts%data%direct%profiles(j)%skin%surftype == surftype_sea .AND. ts%data%calcemis(i))) THEN

          ! Save the calculated emissivity for this channel and turn calcemis
          ! off so we can supply the perturbed emissivity to rttov_direct
          ts%data%direct%emissivity(i)%emis_in = ts%data%direct%emissivity(i)%emis_out
          ts%data%calcemis(i) = .FALSE.

        ENDIF

        IF (ASSOCIATED(ts%data%coefs%coef%ss_val_chn)) THEN
          IF (.NOT. (ts%data%calcrefl(i) .AND. &
                      (ts%data%direct%profiles(j)%skin%surftype == surftype_sea .OR. &
                      (ts%data%direct%profiles(j)%skin%surftype /= surftype_sea .AND. &
                      ts%data%coefs%coef%ss_val_chn(chan) == 1_jpim .AND. &
                      ts%data%direct%emissivity(i)%emis_in > 0._jprb)))) THEN

            ! Save the calculated reflectance for this channel and turn calcrefl
            ! off so we can supply the perturbed reflectance to rttov_direct
            ts%data%direct%reflectance(i)%refl_in = ts%data%direct%reflectance(i)%refl_out
            ts%data%calcrefl(i) = .FALSE.

          ENDIF
        ENDIF

      ENDDO
    ENDIF

    ! If TAYLOR_BY_CHAN is set Taylor ratios are calculated for every channel individually.
    ! Otherwise the ratios are calculated based on radiances/BTs/refls summed for each profile.
    ! For PC-RTTOV the Taylor test is always calculated per profile.
    IF (ts%defn%taylor_by_chan .AND. .NOT. ts%defn%opts%rt_ir%pc%addpc) THEN
      ALLOCATE(taylor_direct(niter,ts%defn%nchannels), taylor_tl(niter,ts%defn%nchannels))
    ELSE
      ALLOCATE(taylor_direct(niter,ts%defn%nprofiles), taylor_tl(niter,ts%defn%nprofiles))
    ENDIF
    DO iter = 1, niter

      ! Scale the profile increments in place by a factor of 0.1 at each iteration
      IF (iter > 1) THEN
        CALL rttov_scale_profile_inc(ts%data%tl%profiles, 0.1_jprb)
        ts%data%tl%emissivity(:)%emis_in = ts%data%tl%emissivity(:)%emis_in * 0.1_jprb
        ts%data%tl%reflectance(:)%refl_in = ts%data%tl%reflectance(:)%refl_in * 0.1_jprb
      ENDIF

      CALL rttov_copy_prof(ts%data%direct%profiles_pert, ts%data%direct%profiles)
      CALL rttov_add_prof(ts%data%direct%profiles_pert, ts%data%direct%profiles, ts%data%tl%profiles)

      ts%data%direct%emissivity_pert(:)%emis_in  = ts%data%direct%emissivity(:)%emis_in +  &
                                                   ts%data%tl%emissivity(:)%emis_in
      ts%data%direct%reflectance_pert(:)%refl_in = ts%data%direct%reflectance(:)%refl_in + &
                                                   ts%data%tl%reflectance(:)%refl_in
      ts%data%direct%reflectance_pert(:)%refl_cloud_top = ts%data%direct%reflectance(:)%refl_cloud_top

      CALL rttov_direct(                                 &
          ts%data%rttov_errorstatus,                     &
          ts%data%chanprof,                              &
          ts%defn%opts,                                  &
          ts%data%direct%profiles_pert,                  &
          ts%data%coefs,                                 &
          ts%data%direct%transmission,                   &
          ts%data%direct%radiance,                       &
          calcemis = ts%data%calcemis,                   &
          emissivity = ts%data%direct%emissivity_pert,   &
          calcrefl = ts%data%calcrefl,                   &
          reflectance = ts%data%direct%reflectance_pert, &
          aer_opt_param = ts%data%aer_opt_param,         &
          cld_opt_param = ts%data%cld_opt_param,         &
          pccomp       = ts%data%direct%pccomp,          &
          channels_rec = ts%data%channels_rec,           &
          traj         = traj)

      IF (ts%data%rttov_errorstatus /= 0) THEN
        err = errorstatus_fatal
        THROW(err.NE.0)
      ENDIF

      IF (ts%defn%opts%rt_ir%pc%addpc) THEN
        DO i = 1, ts%defn%nprofiles
          IF (ts%defn%opts%rt_ir%pc%addradrec) THEN
            nchanrec = ts%defn%nchannels_rec
            j = (i-1)*nchanrec+1
            taylor_direct(iter,i) = sum(ts%data%direct%pccomp%bt_pccomp(j:j+nchanrec-1) - &
                                        ts%data%direct%pccomp_saved%bt_pccomp(j:j+nchanrec-1))
            taylor_tl(iter,i) = sum(ts%data%tl%pccomp%bt_pccomp(j:j+nchanrec-1))
          ELSE
            npcscores = ts%defn%npcscores
            j = (i-1)*npcscores+1
            taylor_direct(iter,i) = sum(ts%data%direct%pccomp%pcscores(j:j+npcscores-1) - &
                                        ts%data%direct%pccomp_saved%pcscores(j:j+npcscores-1))
            taylor_tl(iter,i) = sum(ts%data%tl%pccomp%pcscores(j:j+npcscores-1))
          ENDIF
        ENDDO
      ELSE
        IF (ts%defn%taylor_by_chan) THEN
          DO i = 1, ts%defn%nchannels
!             IF (ts%data%direct%radiance%bt(i) > 0._jprb) THEN
!               taylor_direct(iter,i) = ts%data%direct%radiance%bt(i) - ts%data%direct%radiance_saved%bt(i)
!               taylor_tl(iter,i) = ts%data%tl%radiance%bt(i)
!             ELSEIF (ts%data%direct%radiance%refl(i) > 0._jprb) THEN
!               taylor_direct(iter,i) = ts%data%direct%radiance%refl(i) - ts%data%direct%radiance_saved%refl(i)
!               taylor_tl(iter,i) = ts%data%tl%radiance%refl(i)
!             ELSE
              taylor_direct(iter,i) = ts%data%direct%radiance%total(i) - ts%data%direct%radiance_saved%total(i)
              taylor_tl(iter,i) = ts%data%tl%radiance%total(i)
!             ENDIF
          ENDDO
        ELSE
          j = 1
          DO i = 1, ts%defn%nprofiles
            taylor_direct(iter,i) = 0._jprb
            taylor_tl(iter,i) = 0._jprb
            DO While (ts%data%chanprof(j)%prof == i)
!               IF (ts%data%direct%radiance%bt(i) > 0._jprb) THEN
!                 taylor_direct(iter,i) = taylor_direct(iter,i) + ts%data%direct%radiance%bt(j) - &
!                                                                 ts%data%direct%radiance_saved%bt(j)
!                 taylor_tl(iter,i) = taylor_tl(iter,i) + ts%data%tl%radiance%bt(j)
!               ELSEIF (ts%data%direct%radiance%refl(j) > 0._jprb) THEN
!                 taylor_direct(iter,i) = taylor_direct(iter,i) + ts%data%direct%radiance%refl(j) - &
!                                                                 ts%data%direct%radiance_saved%refl(j)
!                 taylor_tl(iter,i) = taylor_tl(iter,i) + ts%data%tl%radiance%refl(j)
!               ELSE
                taylor_direct(iter,i) = taylor_direct(iter,i) + ts%data%direct%radiance%total(j) - &
                                                                ts%data%direct%radiance_saved%total(j)
                taylor_tl(iter,i) = taylor_tl(iter,i) + ts%data%tl%radiance%total(j)
!               ENDIF
              j = j + 1
              IF (j > SIZE(ts%data%chanprof)) EXIT
            ENDDO
            IF (j > SIZE(ts%data%chanprof)) EXIT
          ENDDO
        ENDIF
      ENDIF
    ENDDO

    CALL rttov_get_lun (file_id)
    taylor_filename = TRIM(ts%path)//'/taylor_test.log'
    OPEN(file_id, file = taylor_filename, form = 'formatted', iostat = err)
    THROWM(err.NE.0,"Cannot open "//TRIM(taylor_filename))

    WRITE(file_id, '(a,i6)') 'nprof: ', SIZE(taylor_direct(1,:))
    WRITE(file_id, '(a,i6)') 'niter: ', niter
    WRITE(file_id, '(a)') 'Taylor test: profile, channel, iteration, (H(x*)-H(x))/H(x*-x)'
    DO i = 1, SIZE(taylor_direct(1,:))
      DO iter = 1, niter
        IF (taylor_tl(iter,i) /= 0._jprb) THEN
          ratio = taylor_direct(iter,i) * (10._jprb**(iter-1)) / taylor_tl(iter,i)
        ELSE
          ratio = 0._jprb
        ENDIF
        IF (ts%defn%taylor_by_chan .AND. .NOT. ts%defn%opts%rt_ir%pc%addpc) THEN
          WRITE(file_id, '(14x,i5,4x,i5,4x,i6,5x,7f20.16)') &
              ts%data%chanprof(i)%prof, ts%data%chanprof(i)%chan, iter, ratio
        ELSE
          WRITE(file_id, '(14x,i5,4x,a9,i6,5x,7f20.16)') &
              i, '   all   ', iter, ratio
        ENDIF
      ENDDO
      WRITE(file_id, '(a)') ''
    ENDDO

    CLOSE(file_id, iostat = err)
    THROWM(err.NE.0,"Cannot close "//TRIM(taylor_filename))
    CALL rttov_put_lun (file_id)

    DEALLOCATE(taylor_direct, taylor_tl)
  ENDIF

  ts%defn%do_print = .FALSE.

  CATCH
  END SUBROUTINE

  SUBROUTINE alloc_traj(err, ts, asw)

    INTEGER(jpim),      INTENT(OUT)           :: err
    TYPE(rttov_test_struct), INTENT(INOUT), TARGET :: ts
    INTEGER(jpim),      INTENT(IN)            :: asw

    TRY

!     IF (ts%defn%do_direct) THEN
      CALL rttov_alloc_traj(                               &
            err,                  ts%defn%nprofiles,       &
            ts%defn%nchannels,    ts%defn%opts,            &
            ts%defn%nlevels,      ts%data%coefs,           &
            asw,                  traj = ts%data%traj)
      THROW(err.NE.0)
!     ENDIF

    IF (ts%defn%do_tl) THEN
      CALL rttov_alloc_traj(                               &
            err,                  ts%defn%nprofiles,       &
            ts%defn%nchannels,    ts%defn%opts,            &
            ts%defn%nlevels,      ts%data%coefs,           &
            asw,                  traj_tl = ts%data%traj_tl)
      THROW(err.NE.0)
    ENDIF

    IF (ts%defn%do_ad) THEN
      CALL rttov_alloc_traj(                               &
            err,                  ts%defn%nprofiles,       &
            ts%defn%nchannels,    ts%defn%opts,            &
            ts%defn%nlevels,      ts%data%coefs,           &
            asw,                  traj_ad = ts%data%traj_ad)
      THROW(err.NE.0)
    ENDIF

    IF (ts%defn%do_k) THEN
      CALL rttov_alloc_traj(                               &
            err,                  ts%defn%nprofiles,       &
            ts%defn%nchannels,    ts%defn%opts,            &
            ts%defn%nlevels,      ts%data%coefs,           &
            asw,                  traj_k = ts%data%traj_k)
      THROW(err.NE.0)
    ENDIF

    CATCH
  END SUBROUTINE

  SUBROUTINE Setup(ts, path, err)
 !
    TYPE(rttov_test_struct), INTENT(INOUT), TARGET :: ts
    CHARACTER(LEN=*),        INTENT(IN)            :: path
    INTEGER(jpim),           INTENT(OUT)           :: err
 !
    INTEGER(jpim), POINTER :: kchannels(:), &  ! absolute channel number in coef file, full list of channels
                              ichannels(:), &  ! restricted list; each channel number appears once
                              lchannels(:)     ! absolute channel number -> relative channel number
    INTEGER(jpim) :: i, j, lchannelsmax, ichannelsmax, chan, ss_val
    INTEGER(jpim) :: nprofiles1, nchannels1, nlevels
    INTEGER(jpim) :: imult, k1, k2
    INTEGER(jpim) :: file_id
    INTEGER(jpim) :: file_id_nml
    LOGICAL(jplm) :: file_exists
    TYPE(rttov_test_defn) :: defn
    CHARACTER(Len=256) :: interp_filename, interp_msg
    NAMELIST / coef_nml / defn
    NAMELIST / rttov_test_nml / defn
    NAMELIST / htfrtc_opts_nml / defn
TRY

    ! pgf90 requires these optional variables to be initialised for multiple-instrument CALLs
    ! otherwise it will "remember" the values from the previous instrument if they are not
    ! overwritten with new values when the namelists are read in.
    defn%f_o3            = ""
    defn%f_co2           = ""
    defn%f_n2o           = ""
    defn%f_co            = ""
    defn%f_ch4           = ""
    defn%f_so2           = ""
    defn%f_clw           = ""
    defn%f_aer_opt_param = ""
    defn%f_cld_opt_param = ""
    defn%f_aerosl        = ""
    defn%f_cloud         = ""
    defn%f_cfrac         = ""
    defn%f_pcscores      = ""
    defn%f_channels_rec  = ""
    defn%f_scat          = ""
    defn%f_optp          = ""
    defn%f_pccomp        = ""

    CALL rttov_get_lun(file_id_nml)

    OPEN(file_id_nml, file = TRIM(path)//'/rttov_test.txt', iostat = err)
    THROWM(err.NE.0,"Cannot open "//TRIM(path)//'/rttov_test.txt')
    READ(file_id_nml, nml = rttov_test_nml, iostat = err)
    THROWM(err.NE.0,"Cannot read "//TRIM(path)//'/rttov_test.txt')
    CLOSE(file_id_nml, iostat = err)
    THROWM(err.NE.0,"Cannot close "//TRIM(path)//'/rttov_test.txt')

    IF (defn%opts%htfrtc_opts%htfrtc) THEN ! DAR: don't find the rttov coef file
      OPEN(file_id_nml, file = TRIM(path)//'/../in/htfrtc_opts.txt', iostat = err)
      THROWM(err.NE.0,"Cannot open "//TRIM(path)//'/../in/htfrtc_opts.txt')
      READ(file_id_nml, nml = htfrtc_opts_nml, iostat = err)
      THROWM(err.NE.0,"Cannot read "//TRIM(path)//'/../in/htfrtc_opts.txt')
      CLOSE(file_id_nml, iostat = err)
      THROWM(err.NE.0,"Cannot close "//TRIM(path)//'/../in/htfrtc_opts.txt')
    ELSE
      OPEN(file_id_nml, file = TRIM(path)//'/../in/coef.txt', iostat = err)
      THROWM(err.NE.0,"Cannot open "//TRIM(path)//'/../in/coef.txt')
      READ(file_id_nml, nml = coef_nml, iostat = err)
      THROWM(err.NE.0,"Cannot read "//TRIM(path)//'/../in/coef.txt')
      CLOSE(file_id_nml, iostat = err)
      THROWM(err.NE.0,"Cannot close "//TRIM(path)//'/../in/coef.txt')
    ENDIF

    CALL rttov_put_lun (file_id_nml)

    defn%opts%rt_ir%ozone_data = defn%f_o3     .NE. ""
    defn%opts%rt_ir%co2_data   = defn%f_co2    .NE. ""
    defn%opts%rt_ir%n2o_data   = defn%f_n2o    .NE. ""
    defn%opts%rt_ir%co_data    = defn%f_co     .NE. ""
    defn%opts%rt_ir%ch4_data   = defn%f_ch4    .NE. ""
    defn%opts%rt_ir%so2_data   = defn%f_so2    .NE. ""
    defn%opts%rt_mw%clw_data   = defn%f_clw    .NE. ""
    defn%opts%rt_ir%user_aer_opt_param = defn%f_aer_opt_param .NE. ""
    defn%opts%rt_ir%addaerosl  = defn%f_aerosl .NE. "" .OR. defn%opts%rt_ir%user_aer_opt_param
    defn%opts%rt_ir%user_cld_opt_param = defn%f_cld_opt_param .NE. ""
    defn%opts%rt_ir%addclouds  = (defn%f_cloud .NE. "" .OR. defn%opts%rt_ir%user_cld_opt_param) &
                                  .AND. defn%f_cfrac  .NE. ""
    defn%opts%rt_ir%pc%addpc     = defn%f_pcscores     .NE. "" .OR. defn%opts%htfrtc_opts%htfrtc
    defn%opts%rt_ir%pc%addradrec = defn%f_channels_rec .NE. "" .AND. defn%opts%rt_ir%pc%addpc

    ! Switchrad doesn't apply for PC-RTTOV unless addradrec is true: this avoids check_opts reporting an error
    IF (defn%opts%rt_ir%pc%addpc .AND. .NOT. defn%opts%rt_ir%pc%addradrec) defn%opts%rt_all%switchrad = .FALSE.

    IF (defn%opts%htfrtc_opts%htfrtc) THEN
      defn%opts%rt_ir%pc%addradrec = defn%opts%htfrtc_opts%reconstruct
      defn%user_check_opts = .FALSE.
      defn%npcscores = defn%opts%htfrtc_opts%n_pc_in
    ENDIF

    nprofiles1 = defn%nprofiles
    nchannels1 = defn%nchannels

    defn%nprofiles = defn%mult * defn%nprofiles
    defn%nchannels = defn%mult * defn%nchannels

    ts%defn = defn
    ts%path = path

    IF (ts%defn%do_taylor) THEN
      IF (ts%defn%do_ad   .OR. &
          ts%defn%do_k    .OR. &
          ts%defn%do_k_tl .OR. &
          ts%defn%do_k_ad .OR. &
          ts%defn%do_k_bf) THEN
        err = errorstatus_fatal
        THROWM(err.NE.0,"Taylor test must not be run with AD, K, K_TL, K_AD or K_BF")
      ENDIF
      ts%defn%do_direct = .TRUE.
      ts%defn%do_tl     = .TRUE.
    ENDIF

    IF (defn%opts%htfrtc_opts%htfrtc) THEN
      IF (ts%defn%do_tl .OR. ts%defn%do_k_tl .OR. &
          ts%defn%do_ad .OR. ts%defn%do_k_ad) THEN
        err = errorstatus_fatal
        THROWM(err.NE.0,"HT-FRTC: only direct and K models are available")
      ENDIF
    ENDIF

! read input data

    IF (ts%defn%opts%rt_ir%pc%addpc) THEN
      IF (ts%defn%opts%rt_ir%pc%addradrec) THEN
        ALLOCATE(ts%data%channels_rec(ts%defn%nchannels_rec), stat = err)
        THROW(err.NE.0)
        CALL reada(err, TRIM(ts%path)//'/../in/channels_rec.txt',  n1 = ts%data%channels_rec, foe = .TRUE._jplm)
        THROW(err.NE.0)
      ENDIF
    ENDIF

    ALLOCATE(                                       &
      ts%data%chanprof(defn%nchannels),             &
      ts%data%calcemis(defn%nchannels),             &
      ts%data%calcrefl(defn%nchannels),             &
      kchannels(nchannels1),                        &
      stat = err)
    THROWM(err.NE.0,"Cannot allocate ts%data")

    IF (.NOT. ts%defn%opts%htfrtc_opts%htfrtc) THEN
      CALL reada(err, TRIM(ts%path)//'/../in/channels.txt',  n1 = kchannels, foe = .TRUE._jplm)
      THROW(err.NE.0)
    ENDIF
    CALL reada(err, TRIM(ts%path)//'/../in/lprofiles.txt', n1 = ts%data%chanprof(1:nchannels1)%prof, foe = .TRUE._jplm)
    THROW(err.NE.0)


    IF (ts%defn%opts%rt_ir%pc%addpc .AND. .NOT. defn%opts%htfrtc_opts%htfrtc) THEN
      CALL reada(err, TRIM(ts%path)//'/../in/pcscores.txt', npcscores = ts%defn%npcscores, &
                 ipcreg = ts%defn%opts%rt_ir%pc%ipcreg, ipcbnd = ts%defn%opts%rt_ir%pc%ipcbnd, foe = .TRUE._jplm)
      THROW(err.NE.0)
    ENDIF

! Channel indices calculations

    ! kchannels(:) holds the full list of channels from channels.txt
    ! lchannels(:) is of size MAXVAL(kchannels): for every channel appearing
    !   in channels.txt, the corresponding entry in lchannels is set non-zero.
    !   This provides a lookup mapping actual channel numbers to the extracted
    !   channel indices.
    ! ichannelsmax is the number of channels to extract
    ! ichannels(:) contains the list of channel numbers to extract
    IF (.NOT. ts%defn%opts%htfrtc_opts%htfrtc) THEN
      lchannelsmax = MAXVAL(kchannels)
      ALLOCATE(lchannels(lchannelsmax), stat = err)
      THROWM(err.NE.0,"Cannot allocate lchannels")

      ! First set elements of lchannels to 1 for each channel present
      lchannels = 0
      DO i = 1, nchannels1
        lchannels(kchannels(i)) = 1
      ENDDO

      ! This gives the number of channels to extract
      ichannelsmax = SUM(lchannels)

      ! Now renumber the requested channels from 1 to ichannelsmax
      ! By doing it this way we allow for channels.txt to contain channels
      ! in non-consecutive order (e.g. chan 3 for prof 1, chan 2 for prof 2)
      j = 0
      DO i = 1, lchannelsmax
        IF (lchannels(i) > 0) THEN
          j = j + 1
          lchannels(i) = j
        ENDIF
      ENDDO

      ! Now populate the list of channels to extract by looping over
      ! lchannels and setting ichannel for every non-zero value
      ALLOCATE(ichannels(ichannelsmax), stat = err)
      THROWM(err.NE.0,"Cannot allocate ichannels")
      j = 0
      DO i = 1, lchannelsmax
        IF (lchannels(i) > 0) THEN
          j = j + 1
          ichannels(j) = i
        ENDIF
      ENDDO
!
! read coefficients
!
      IF (ts%defn%lallchans) THEN
        CALL rttov_read_coefs( &
            err, ts%data%coefs, ts%defn%opts, &
            file_coef   = TRIM(ts%defn%coef_prefix)//'/'//TRIM(ts%defn%f_coef),      &
            file_scaer  = TRIM(ts%defn%coef_prefix)//'/'//TRIM(ts%defn%f_scat),      &
            file_sccld  = TRIM(ts%defn%coef_prefix)//'/'//TRIM(ts%defn%f_optp),      &
            file_pccoef = TRIM(ts%defn%coef_prefix)//'/'//TRIM(ts%defn%f_pccomp))

        THROW(err.NE.0)
      ELSE
        CALL rttov_read_coefs( &
            err, ts%data%coefs, ts%defn%opts, &
            channels     = ichannels(1:ichannelsmax), &
            channels_rec = ts%data%channels_rec,                                      &
            file_coef    = TRIM(ts%defn%coef_prefix)//'/'//TRIM(ts%defn%f_coef),      &
            file_scaer   = TRIM(ts%defn%coef_prefix)//'/'//TRIM(ts%defn%f_scat),      &
            file_sccld   = TRIM(ts%defn%coef_prefix)//'/'//TRIM(ts%defn%f_optp),      &
            file_pccoef  = TRIM(ts%defn%coef_prefix) //'/'//TRIM(ts%defn%f_pccomp))

        THROW(err.NE.0)
      ENDIF

      IF (ts%defn%lallchans) THEN
        ts%data%chanprof(1:nchannels1)%chan = kchannels
      ELSE
!
! Renumber all channels
!
        ts%data%chanprof(1:nchannels1)%chan = lchannels(kchannels)
        IF (ts%defn%opts%rt_ir%pc%addpc) THEN
          IF (ts%defn%opts%rt_ir%pc%addradrec) THEN
            DO i = 1, ts%defn%nchannels_rec
              ts%data%channels_rec(i) = i
            ENDDO
          ENDIF
        ENDIF
      ENDIF

      DEALLOCATE(kchannels, lchannels, ichannels, stat = err)
      THROWM(err.NE.0,"Deallocation of kchannels, lchannels, ... failed")
    ENDIF

    CALL alloc_data(err, ts, ts%defn%nprofiles, ts%data%direct, do_taylor=ts%defn%do_taylor)

    IF (ts%defn%do_tl) THEN
      CALL alloc_data(err, ts, ts%defn%nprofiles, ts%data%tl)
      THROW(err.NE.0)
    ENDIF
    IF (ts%defn%do_ad) THEN
      CALL alloc_data(err, ts, ts%defn%nprofiles, ts%data%ad,   do_ad=.TRUE._jplm)
      THROW(err.NE.0)
    ENDIF
    IF (ts%defn%do_k) THEN
      CALL alloc_data(err, ts, ts%defn%nchannels, ts%data%k,    ts%data%data_k)
      THROW(err.NE.0)
    ENDIF
    IF (ts%defn%do_k_bf) THEN
      CALL alloc_data(err, ts, ts%defn%nchannels, ts%data%k_bf, ts%data%data_k_bf)
      THROW(err.NE.0)
    ENDIF
    IF (ts%defn%do_k_tl) THEN
      CALL alloc_data(err, ts, ts%defn%nchannels, ts%data%k_tl, ts%data%data_k_tl)
      THROW(err.NE.0)
    ENDIF
    IF (ts%defn%do_k_ad) THEN
      CALL alloc_data(err, ts, ts%defn%nchannels, ts%data%k_ad, ts%data%data_k_ad)
      THROW(err.NE.0)
    ENDIF

!
! emissivity
!
    ts%data%calcemis = .TRUE.
    ts%data%direct%emissivity%emis_in = 1.0_jprb
    INQUIRE(file=TRIM(ts%path)//'/../in/calcemis.txt', exist=file_exists)
    IF (file_exists) THEN
      CALL reada(err, TRIM(ts%path)//'/../in/calcemis.txt',    l1 = ts%data%calcemis(1:nchannels1))
      THROW(err.NE.0)
    ENDIF
    INQUIRE(file=TRIM(ts%path)//'/../in/emissivity.txt', exist=file_exists)
    IF (file_exists) THEN
      CALL reada(err, TRIM(ts%path)//'/../in/emissivity.txt',  r1 = ts%data%direct%emissivity(1:nchannels1)%emis_in)
      THROW(err.NE.0)
    ENDIF
    IF (ts%defn%fixedemis >= 0._jprb) THEN
      ts%data%calcemis = .FALSE.
      ts%data%direct%emissivity%emis_in = ts%defn%fixedemis
    ENDIF

!
! reflectance
!
    ts%data%calcrefl = .TRUE.
    ts%data%direct%reflectance%refl_in = 0.3_jprb * pi_r
    ts%data%direct%reflectance%refl_cloud_top = 0._jprb   ! If zero, RTTOV uses default values
    INQUIRE(file=TRIM(ts%path)//'/../in/calcrefl.txt', exist=file_exists)
    IF (file_exists) THEN
      CALL reada(err, TRIM(ts%path)//'/../in/calcrefl.txt', l1 = ts%data%calcrefl(1:nchannels1))
      THROW(err.NE.0)
    ENDIF
    INQUIRE(file=TRIM(ts%path)//'/../in/reflectance.txt', exist=file_exists)
    IF (file_exists) THEN
      CALL reada(err, TRIM(ts%path)//'/../in/reflectance.txt', r1 = ts%data%direct%reflectance(1:nchannels1)%refl_in)
      THROW(err.NE.0)
    ENDIF
    INQUIRE(file=TRIM(ts%path)//'/../in/reflectance_cloud_top.txt', exist=file_exists)
    IF (file_exists) THEN
      CALL reada(err, TRIM(ts%path)//'/../in/reflectance_cloud_top.txt', &
                  r1 = ts%data%direct%reflectance(1:nchannels1)%refl_cloud_top)
      THROW(err.NE.0)
    ENDIF
    IF (ts%defn%fixedrefl >= 0._jprb) THEN
      ts%data%calcrefl = .FALSE.
      ts%data%direct%reflectance%refl_in = ts%defn%fixedrefl
    ENDIF

!
! replicate emissivity and reflectance data
!
    DO imult = 2, ts%defn%mult
      k1 = 1 + (imult - 1) * nchannels1
      k2 = k1 + nchannels1 - 1
      ts%data%direct%emissivity(k1:k2)%emis_in         = ts%data%direct%emissivity(1:nchannels1)%emis_in
      ts%data%direct%reflectance(k1:k2)%refl_in        = ts%data%direct%reflectance(1:nchannels1)%refl_in
      ts%data%direct%reflectance(k1:k2)%refl_cloud_top = ts%data%direct%reflectance(1:nchannels1)%refl_cloud_top
      ts%data%chanprof(k1:k2)%chan                     = ts%data%chanprof(1:nchannels1)%chan
      ts%data%chanprof(k1:k2)%prof                     = ts%data%chanprof(1:nchannels1)%prof + (imult - 1) * nprofiles1
      ts%data%calcemis(k1:k2)                          = ts%data%calcemis(1:nchannels1)
      ts%data%calcrefl(k1:k2)                          = ts%data%calcrefl(1:nchannels1)
    ENDDO

    CALL read_profile_data(ts, err)
    THROW(err.NE.0)

    IF (ts%defn%fixed2m) THEN
      nlevels = ts%data%direct%profiles(1)%nlevels
      DO i = 1, defn%nprofiles
        ts%data%direct%profiles(i)%s2m%p = ts%data%direct%profiles(i)%p(nlevels)
        ts%data%direct%profiles(i)%s2m%t = ts%data%direct%profiles(i)%t(nlevels)
        ts%data%direct%profiles(i)%s2m%q = ts%data%direct%profiles(i)%q(nlevels)
        IF (defn%opts%rt_ir%ozone_data) ts%data%direct%profiles(i)%s2m%o = ts%data%direct%profiles(i)%o3(nlevels)
      ENDDO
    ENDIF
    IF (ts%defn%fixedzenang >= 0._jprb)    ts%data%direct%profiles(:)%zenangle = ts%defn%fixedzenang
    IF (ts%defn%fixedsunzenang >= 0._jprb) ts%data%direct%profiles(:)%sunzenangle = ts%defn%fixedsunzenang
    IF (ts%defn%fixedsurftype >= 0)        ts%data%direct%profiles(:)%skin%surftype = ts%defn%fixedsurftype

!
! Check pressure levels to determine whether interpolation is required
!
    ! User can set addinterp on commandline (false by default) and this is read
    ! into ts%defn%opts%interpolation%addinterp, but is overridden if profile
    ! pressure levels differ sufficiently from coef levels (tolerance is more
    ! strict than in rttov_checkinput to ensure we turn interpolator on for
    ! certain tests which require it).

    CALL rttov_get_lun (file_id)
    interp_filename = TRIM(ts%path)//'/interpolation.log'
    OPEN(file_id, file = interp_filename, form = 'formatted', iostat = err)
    THROWM(err.NE.0,"Cannot open "//TRIM(interp_filename))

    interp_msg = 'Interpolation is OFF'
    IF (ts%defn%opts%interpolation%addinterp) THEN
      interp_msg = 'User has set interpolation ON'
    ELSE
      DO i = 1, nprofiles1
        IF (ts%data%direct%profiles(i)%nlevels /= SIZE(ts%data%coefs%coef%ref_prfl_p(:))) THEN
          IF (.NOT. ts%defn%opts%interpolation%addinterp) &
            interp_msg = 'Number of input levels differs to coef file: switching interpolation ON'
          ts%defn%opts%interpolation%addinterp = .TRUE.
          EXIT
        ELSEIF (ANY(ABS(ts%data%direct%profiles(i)%p(:) - ts%data%coefs%coef%ref_prfl_p(:)) / &
                                   ts%data%coefs%coef%ref_prfl_p(:) > 0.005_jprb)) THEN
          IF (.NOT. ts%defn%opts%interpolation%addinterp) &
            interp_msg = 'Input pressures differ to coef levels: switching interpolation ON'
          ts%defn%opts%interpolation%addinterp = .TRUE.
          EXIT
        ENDIF
      ENDDO
    ENDIF

    WRITE(file_id, '(a)') TRIM(interp_msg)

    ! lgradp is only valid/useful if interpolation is switched on
    IF (.NOT. ts%defn%opts%interpolation%addinterp .AND. ts%defn%opts%interpolation%lgradp) THEN
      WRITE(file_id, '(a)') 'Interpolation is off: switching lgradp off'
      ts%defn%opts%interpolation%lgradp = .FALSE.
    ENDIF

    CLOSE(file_id, iostat = err)
    THROWM(err.NE.0,"Cannot close "//TRIM(interp_filename))
    CALL rttov_put_lun (file_id)

    IF (ts%defn%ltemp) THEN
      CALL alloc_traj(err, ts, 1_jpim)
      THROW(err.NE.0)
    ENDIF

    IF (ts%defn%do_tl) THEN
      CALL rttov_make_profile_inc(ts%data%tl%profiles, ts%data%direct%profiles, ts%defn%opts)

      ts%data%tl%emissivity(:)%emis_in = 0._jprb
      ts%data%tl%reflectance(:)%refl_in = 0._jprb
      DO i = 1, ts%defn%nchannels
        j = ts%data%chanprof(i)%prof
        chan = ts%data%chanprof(i)%chan

        IF (ts%data%coefs%coef%id_sensor == sensor_id_mw .OR. &
            ts%data%coefs%coef%id_sensor == sensor_id_po) THEN

          ! For MW sensors rttov_calcemis_mw_tl calculates the TL if calcemis(:) is true
          IF (.NOT. ts%data%calcemis(i)) THEN
            ts%data%tl%emissivity(i)%emis_in = -0.01_jprb * (MODULO(j, 3_jpim) + 1_jpim)
          ENDIF

        ELSE
          IF (ASSOCIATED(ts%data%coefs%coef%ss_val_chn)) THEN
            ss_val = ts%data%coefs%coef%ss_val_chn(chan)
          ELSE
            ss_val = 0_jpim
          ENDIF

          ! For IR sensors rttov_calcemis_ir_tl only calculates the TL if calcemis is true
          ! and the surface type is sea. Exclude pure-solar channels.
          ! (for ISEM the emissivity is not dependent on "active" variables, only
          !  zenith angle; in this case no emissivity perturbation is applied at all -
          !  this enables the Taylor test to pass with ISEM plus the do_lambertian option)
          IF (.NOT. (ss_val == 2_jpim .OR. &
              (ts%data%direct%profiles(j)%skin%surftype == surftype_sea .AND. ts%data%calcemis(i)))) THEN
            ts%data%tl%emissivity(i)%emis_in = -0.01_jprb * (MODULO(j, 3_jpim) + 1_jpim)
          ENDIF

          ! For IR sensors, rttov_calcsurfrefl_tl only calculates the TL for sea surfaces
          ! when calcrefl is true. However, over land and sea-ice, for thermal+solar channels,
          ! if there is a valid emissivity it will use this to calculate a reflectance_tl.
          ! If the input reflectance is set to zero, the reflectance_tl is set to zero.

          IF (.NOT. (ts%data%calcrefl(i) .AND. &
                      (ts%data%direct%profiles(j)%skin%surftype == surftype_sea .OR. &
                      (ts%data%direct%profiles(j)%skin%surftype /= surftype_sea .AND. &
                      ss_val < 2_jpim .AND. &
                      (ts%data%calcemis(i) .OR. ts%data%direct%emissivity(i)%emis_in > 0._jprb))))) THEN
            IF (ts%data%calcrefl(i) .OR. ts%data%direct%reflectance(i)%refl_in > 0._jprb) THEN
              ts%data%tl%reflectance(i)%refl_in = 0.01_jprb * (MODULO(j, 3_jpim) + 1_jpim)
            ENDIF
          ENDIF

        ENDIF

      ENDDO

      IF (ts%defn%scale_inc /= 1.0_jprb) THEN
        CALL rttov_scale_profile_inc(ts%data%tl%profiles, ts%defn%scale_inc)
        ts%data%tl%emissivity(:)%emis_in = ts%data%tl%emissivity(:)%emis_in * ts%defn%scale_inc
        ts%data%tl%reflectance(:)%refl_in = ts%data%tl%reflectance(:)%refl_in * ts%defn%scale_inc
      ENDIF
    ENDIF

    IF (ts%defn%do_ad) THEN
      IF (ts%defn%opts%rt_ir%pc%addpc) THEN
        CALL rttov_make_pccomp_inc(ts%data%ad%pccomp_saved, ts%defn%opts)
        IF (ts%defn%scale_inc /= 1.0_jprb) &
          CALL rttov_scale_pccomp_inc(ts%data%ad%pccomp_saved, ts%defn%scale_inc, &
                             ts%defn%opts)
      ELSE
        CALL rttov_make_radiance_inc(ts%data%coefs%coef, ts%data%ad%radiance_saved, &
           ts%data%chanprof(:)%chan, ts%defn%nchannels, ts%defn%opts)

        IF (ts%defn%scale_inc /= 1.0_jprb) &
          CALL rttov_scale_radiance_inc(ts%data%ad%radiance_saved, &
            ts%defn%scale_inc, ts%defn%opts)
      ENDIF
    ENDIF

    IF (ts%data%coefs%coef%pmc_shift) THEN
      INQUIRE(file=TRIM(ts%path)//'/../in/pmc.txt', exist=file_exists)
      IF (file_exists) THEN
        CALL rttov_get_lun (file_id)
        OPEN(file_id, file = TRIM(path)//'/../in/pmc.txt', iostat = err)
        THROWM(err.NE.0,"Cannot open "//TRIM(path)//'/../in/pmc.txt')
        READ(file_id, *, iostat = err) ts%data%coefs%coef%pmc_ppmc
        THROWM(err.NE.0,"Cannot read "//TRIM(path)//'/../in/pmc.txt')
        CLOSE(file_id, iostat = err)
        THROWM(err.NE.0,"Cannot close "//TRIM(path)//'/../in/pmc.txt')
      ELSE
        err = errorstatus_fatal
        THROWM(err.NE.0,'PMC coef file requires input pmc.txt file')
      ENDIF
    ENDIF

    CATCH
  END SUBROUTINE

  SUBROUTINE read_profile_data(ts, err)

    TYPE(rttov_test_struct), INTENT(INOUT), TARGET :: ts
    INTEGER(jpim),           INTENT(OUT)           :: err

    REAL(jprb)  :: becosbk(2)
    INTEGER(jpim) :: datetime(6)
    TYPE(rttov_test_defn), POINTER :: defn
    TYPE(rttov_input_data), POINTER :: direct
    INTEGER(jpim) :: iprof
    INTEGER(jpim) :: kprof
    INTEGER(jpim) :: imult
    CHARACTER(Len=6)   :: sproffmt
    CHARACTER(Len=8)   :: sprof
    CHARACTER(Len=256) :: in_dir
    INTEGER(jpim) :: nprofiles1
    LOGICAL(jplm) :: foe
    LOGICAL(jplm) :: file_exists
    INTEGER(jpim) :: file_id
    LOGICAL(jplm) :: gas_conv_flag
    CHARACTER(Len=256) :: gas_units_filename

    TYPE(rttov_options) :: opts

#ifdef _RTTOV_HDF
#include "rttov_hdf_save.intfb.h"
#endif

    TRY

    defn => ts%defn
    direct => ts%data%direct

    nprofiles1 = ts%defn%nprofiles / ts%defn%mult

    DO iprof = 1, nprofiles1

      foe = (iprof == 1)

      WRITE(sproffmt, "('(i',i1,'.',i1,')')") ts%defn%prof_ndigits, ts%defn%prof_ndigits
      WRITE(sprof, sproffmt) iprof
      in_dir =  TRIM(ts%path)//'/../in/profiles/'//TRIM(sprof)

      CALL reada(err, TRIM(in_dir)//'/ground/skin.txt', k0 = direct%profiles(iprof)%skin, &
                 foe = foe, k0_a = direct%profiles(1)%skin)
      THROW(err.NE.0)
      CALL reada(err, TRIM(in_dir)//'/ground/s2m.txt',  s0 = direct%profiles(iprof)%s2m,  &
                 foe = foe, s0_a = direct%profiles(1)%s2m)
      THROW(err.NE.0)
      CALL reada(err, TRIM(in_dir)//'/angles.txt', &
        zenangle    = direct%profiles(iprof)%zenangle,    azangle    = direct%profiles(iprof)%azangle,    &
        sunzenangle = direct%profiles(iprof)%sunzenangle, sunazangle = direct%profiles(iprof)%sunazangle, &
        latitude    = direct%profiles(iprof)%latitude,    longitude  = direct%profiles(iprof)%longitude,  &
        elevation   = direct%profiles(iprof)%elevation, &
        foe = foe, &
        zenangle_a    = direct%profiles(1)%zenangle,    azangle_a    = direct%profiles(1)%azangle,    &
        sunzenangle_a = direct%profiles(1)%sunzenangle, sunazangle_a = direct%profiles(1)%sunazangle, &
        latitude_a    = direct%profiles(1)%latitude,    longitude_a  = direct%profiles(1)%longitude,  &
        elevation_a   = direct%profiles(1)%elevation)
      THROW(err.NE.0)
      INQUIRE(file=TRIM(in_dir)//'/atm/simple_cloud.txt', exist=file_exists)
      IF (file_exists) THEN
        CALL reada(err, TRIM(in_dir)//'/atm/simple_cloud.txt', &
          ctp = direct%profiles(iprof)%ctp, cfraction = direct%profiles(iprof)%cfraction, &
          ctp_a = direct%profiles(1)%ctp, cfraction_a = direct%profiles(1)%cfraction, &
          foe = foe)
        THROW(err.NE.0)
      ENDIF
      CALL reada(err, TRIM(in_dir)//'/atm/p.txt',  r1 = direct%profiles(iprof)%p, foe = foe)
      THROW(err.NE.0)
      CALL reada(err, TRIM(in_dir)//'/atm/t.txt',  r1 = direct%profiles(iprof)%t, foe = foe)
      THROW(err.NE.0)
      CALL reada(err, TRIM(in_dir)//'/atm/q.txt',  r1 = direct%profiles(iprof)%q, foe = foe)
      THROW(err.NE.0)

      direct%profiles(iprof)%nlevels     = ts%defn%nlevels

      IF (defn%opts%rt_ir%ozone_data) THEN
        CALL reada(err, TRIM(in_dir)//'/atm/o3.txt',     &
          r1 = direct%profiles(iprof)%o3,  foe = foe)
        THROW(err.NE.0)
      ENDIF
      IF (defn%opts%rt_ir%co2_data) THEN
        CALL reada(err, TRIM(in_dir)//'/atm/co2.txt',    &
          r1 = direct%profiles(iprof)%co2, foe = foe)
        THROW(err.NE.0)
      ENDIF
      IF (defn%opts%rt_ir%n2o_data) THEN
        CALL reada(err, TRIM(in_dir)//'/atm/n2o.txt',    &
          r1 = direct%profiles(iprof)%n2o, foe = foe)
        THROW(err.NE.0)
      ENDIF
      IF (defn%opts%rt_ir%co_data) THEN
        CALL reada(err, TRIM(in_dir)//'/atm/co.txt',     &
          r1 = direct%profiles(iprof)%co,  foe = foe)
        THROW(err.NE.0)
      ENDIF
      IF (defn%opts%rt_ir%ch4_data) THEN
        CALL reada(err, TRIM(in_dir)//'/atm/ch4.txt',    &
          r1 = direct%profiles(iprof)%ch4, foe = foe)
        THROW(err.NE.0)
      ENDIF
      IF (defn%opts%rt_ir%so2_data) THEN
        CALL reada(err, TRIM(in_dir)//'/atm/so2.txt',    &
          r1 = direct%profiles(iprof)%so2, foe = foe)
        THROW(err.NE.0)
      ENDIF
      IF (defn%opts%rt_mw%clw_data) THEN
        CALL reada(err, TRIM(in_dir)//'/atm/clw.txt',    &
          r1 = direct%profiles(iprof)%clw, foe = foe)
        THROW(err.NE.0)
      ENDIF
      IF (defn%opts%rt_ir%addaerosl .AND. .NOT. defn%opts%rt_ir%user_aer_opt_param) THEN
        CALL reada(err, TRIM(in_dir)//'/atm/mmr_cldaer.txt', &
                    mmr_cldaer = direct%profiles(iprof)%mmr_cldaer, &
                    foe = .TRUE._jplm)
        THROW(err.NE.0)
        CALL reada(err, TRIM(in_dir)//'/atm/aerosl.txt', &
          r2 = direct%profiles(iprof)%aerosols, foe = foe)
        THROW(err.NE.0)
      ENDIF
      IF (defn%opts%rt_ir%addclouds) THEN
        CALL reada(err, TRIM(in_dir)//'/atm/cfrac.txt', &
          r1 = direct%profiles(iprof)%cfrac, foe = foe)
        THROW(err.NE.0)
        IF (.NOT. defn%opts%rt_ir%user_cld_opt_param) THEN
          CALL reada(err, TRIM(in_dir)//'/atm/mmr_cldaer.txt', &
                      mmr_cldaer = direct%profiles(iprof)%mmr_cldaer, &
                      foe = .TRUE._jplm)
          THROW(err.NE.0)
          CALL reada(err, TRIM(in_dir)//'/atm/cloud.txt', &
            r2 = direct%profiles(iprof)%cloud, foe = foe)
          THROW(err.NE.0)
          INQUIRE(file=TRIM(in_dir)//'/atm/icede.txt', exist=file_exists)
          IF (file_exists) THEN
            CALL reada(err, TRIM(in_dir)//'/atm/icede.txt', &
              r1 = direct%profiles(iprof)%icede, foe = foe)
            THROW(err.NE.0)
          ENDIF
          CALL reada(err, TRIM(in_dir)//'/atm/ice_scheme.txt', &
                     idg = direct%profiles(iprof)%idg, ice_scheme = direct%profiles(iprof)%ice_scheme, &
                     idg_a = direct%profiles(1)%idg, ice_scheme_a = direct%profiles(1)%ice_scheme, &
                     foe = foe)
          THROW(err.NE.0)
        ENDIF
      ENDIF

      INQUIRE(file=TRIM(in_dir)//'/datetime.txt', exist=file_exists)
      IF (file_exists) THEN
        CALL reada(err, TRIM(in_dir)//'/datetime.txt', &
          n1 = datetime(:), foe = foe)
        THROW(err.NE.0)
        direct%profiles(iprof)%date(1:3) = datetime(1:3)
        direct%profiles(iprof)%time(1:3) = datetime(4:6)
      ENDIF

      becosbk(1) = direct%profiles(1)%be
      becosbk(2) = direct%profiles(1)%cosbk

      INQUIRE(file=TRIM(in_dir)//'/be.txt', exist=file_exists)
      IF (file_exists) THEN
        CALL reada(err, TRIM(in_dir)//'/be.txt', r1 = becosbk, foe = foe)
        THROW(err.NE.0)
        direct%profiles(iprof)%be    = becosbk(1)
        direct%profiles(iprof)%cosbk = becosbk(2)
      ENDIF

      ! Sort out gas units:
      !   defn%input_gas_units: the units of the input gas profiles in q.txt/etc
      !   defn%gas_units: the gas units with which RTTOV is to be run
      !   Default value for both is ppmv wet

      ! valid values for both input_gas_units and run_gas_units:
      !   0 (ppmv dry), 1 (kg/kg wet), 2 (ppmv wet)

      ! If defn%input_gas_units was specified on commandline that value takes precedence;
      !   otherwise if gas_units.txt present then this is defn%input_gas_units;
      !   otherwise defn%input_gas_units = ppmv wet

      IF (defn%input_gas_units == -1) THEN
        INQUIRE(file=TRIM(in_dir)//'/gas_units.txt', exist=file_exists)
        IF (file_exists) THEN
          CALL reada(err, TRIM(in_dir)//'/gas_units.txt', &
                      gas_units = defn%input_gas_units, &
                      foe = .FALSE._jplm, gas_units_a = gas_unit_ppmv)
          THROW(err.NE.0)
        ELSE
          defn%input_gas_units = gas_unit_ppmv
        ENDIF
      ENDIF

      ! Default for gas_units is ppmv wet: all profiles get the same value
      direct%profiles(iprof)%gas_units = defn%run_gas_units

      ! If input_gas_units and run_gas_units differ do conversion
      gas_conv_flag = .TRUE.
      IF (defn%input_gas_units == gas_unit_ppmv) THEN
        IF (direct%profiles(iprof)%gas_units <= gas_unit_ppmvdry) THEN
          ! ppmv wet -> ppmv dry
          CALL ppmvwet2ppmvdry(direct%profiles(iprof))
        ELSEIF (direct%profiles(iprof)%gas_units == gas_unit_specconc) THEN
          ! ppmv wet -> kgkg wet
          CALL ppmvwet2kgkgwet(direct%profiles(iprof))
        ELSE
          gas_conv_flag = .FALSE.
        ENDIF
      ELSEIF (defn%input_gas_units == gas_unit_specconc) THEN
        IF (direct%profiles(iprof)%gas_units <= gas_unit_ppmvdry) THEN
          ! kgkg wet -> ppmv dry
          CALL kgkgwet2ppmvdry(direct%profiles(iprof))
        ELSEIF (direct%profiles(iprof)%gas_units == gas_unit_ppmv) THEN
          ! kgkg wet -> ppmv wet
          CALL kgkgwet2ppmvwet(direct%profiles(iprof))
        ELSE
          gas_conv_flag = .FALSE.
        ENDIF
      ELSE
        IF (direct%profiles(iprof)%gas_units == gas_unit_ppmv) THEN
          ! ppmv dry -> ppmv wet
          CALL ppmvdry2ppmvwet(direct%profiles(iprof))
        ELSEIF (direct%profiles(iprof)%gas_units == gas_unit_specconc) THEN
          ! ppmv dry -> kgkg wet
          CALL ppmvdry2kgkgwet(direct%profiles(iprof))
        ELSE
          gas_conv_flag = .FALSE.
        ENDIF
      ENDIF

      IF (iprof == 1) THEN
        CALL rttov_get_lun (file_id)
        gas_units_filename = TRIM(ts%path)//'/gas_units.log'
        OPEN(file_id, file = gas_units_filename, form = 'formatted', iostat = err)
        THROWM(err.NE.0,"Cannot open "//TRIM(gas_units_filename))

        IF (defn%input_gas_units == gas_unit_ppmv) THEN
          WRITE(file_id, '(a)') TRIM('Input files have gas units  : ppmv over moist air')
        ELSEIF (defn%input_gas_units == gas_unit_specconc) THEN
          WRITE(file_id, '(a)') TRIM('Input files have gas units  : kg/kg over moist air')
        ELSE
          WRITE(file_id, '(a)') TRIM('Input files have gas units  : ppmv over dry air')
        ENDIF
        IF (defn%run_gas_units == gas_unit_ppmv) THEN
          WRITE(file_id, '(a)') TRIM('Running RTTOV with gas units: ppmv over moist air')
        ELSEIF (defn%run_gas_units == gas_unit_specconc) THEN
          WRITE(file_id, '(a)') TRIM('Running RTTOV with gas units: kg/kg over moist air')
        ELSE
          WRITE(file_id, '(a)') TRIM('Running RTTOV with gas units: ppmv over dry air')
        ENDIF
        IF (gas_conv_flag) WRITE(file_id, '(a)') 'Test suite converted units of input profiles'

        CLOSE(file_id, iostat = err)
        THROWM(err.NE.0,"Cannot close "//TRIM(gas_units_filename))
        CALL rttov_put_lun (file_id)
      ENDIF

!
! if multiplicity > 1, then replicate profile data
!
      DO imult = 2, ts%defn%mult
        kprof = iprof + (imult-1) * nprofiles1
        CALL rttov_copy_prof(direct%profiles(kprof:kprof), direct%profiles(iprof:iprof))
      ENDDO

    ENDDO

! initialise data structures and read the aer/cld optical parameter files
    IF (defn%opts%rt_ir%user_aer_opt_param) THEN
      CALL read_opt_param(err, ts, TRIM(ts%path)//'/../in/aer_opt_param.txt', ts%data%aer_opt_param)
      THROWM(err.NE.0,"Error initialising aerosol optical parameters")
    ENDIF
    IF (defn%opts%rt_ir%user_cld_opt_param) THEN
      CALL read_opt_param(err, ts, TRIM(ts%path)//'/../in/cld_opt_param.txt', ts%data%cld_opt_param)
      THROWM(err.NE.0,"Error initialising cloud optical parameters")
    ENDIF

#ifdef _RTTOV_HDF
! aer/cld params are saved for all channels and multipicity (shall we remove multiplicity?)
    IF (ts%defn%savehdf5) THEN
      IF (defn%opts%rt_ir%user_aer_opt_param) THEN
        CALL RTTOV_HDF_SAVE(err, TRIM(ts%path)//"/AER_OPT_PARAM.H5",'/USER_AEROSOL_OPT_PARAM', &
                CREATE=.TRUE., OPT_PARAM = ts%data%aer_opt_param)
        THROW(err.NE.0)
        CALL RTTOV_HDF_SAVE(err, TRIM(ts%path)//"/AER_OPT_PARAM.H5",'/MISC', CREATE=.FALSE., &
                c0 = ts%defn%f_coef, SNAME='COEF_FILENAME')
        THROW(err.NE.0)
        CALL RTTOV_HDF_SAVE(err, TRIM(ts%path)//"/AER_OPT_PARAM.H5",'/CHANPROF', CREATE=.FALSE., &
                CHANPROF = ts%data%chanprof)
        THROW(err.NE.0)
      ENDIF

      IF (defn%opts%rt_ir%user_cld_opt_param) THEN
        CALL RTTOV_HDF_SAVE(err, TRIM(ts%path)//"/CLD_OPT_PARAM.H5",'/USER_CLOUD_OPT_PARAM', &
               CREATE=.TRUE., OPT_PARAM = ts%data%cld_opt_param)
        THROW(err.NE.0)
        CALL RTTOV_HDF_SAVE(err, TRIM(ts%path)//"/CLD_OPT_PARAM.H5",'/MISC', CREATE=.FALSE., &
                c0 = ts%defn%f_coef, SNAME='COEF_FILENAME')
        THROW(err.NE.0)
        CALL RTTOV_HDF_SAVE(err, TRIM(ts%path)//"/CLD_OPT_PARAM.H5",'/CHANPROF', CREATE=.FALSE., &
                CHANPROF = ts%data%chanprof)
        THROW(err.NE.0)
      ENDIF

      CALL RTTOV_HDF_SAVE(err, TRIM(ts%path)//"/PROFILES.H5",  '/PROFILES', &
                 CREATE=.TRUE., PROFILES = direct%profiles(1:nprofiles1))
      THROW(err.NE.0)

! opts is a local variable, so all fields have the default value
      opts%interpolation%addinterp = .TRUE.
      opts%rt_ir%addaerosl  = defn%opts%rt_ir%addaerosl
      opts%rt_ir%addclouds  = defn%opts%rt_ir%addclouds
      opts%rt_ir%ozone_data = defn%opts%rt_ir%ozone_data
      opts%rt_ir%co2_data   = defn%opts%rt_ir%co2_data
      opts%rt_ir%n2o_data   = defn%opts%rt_ir%n2o_data
      opts%rt_ir%co_data    = defn%opts%rt_ir%co_data
      opts%rt_ir%ch4_data   = defn%opts%rt_ir%ch4_data
      opts%rt_ir%so2_data   = defn%opts%rt_ir%so2_data
      opts%rt_mw%clw_data   = defn%opts%rt_mw%clw_data
      opts%rt_ir%user_aer_opt_param = defn%opts%rt_ir%user_aer_opt_param
      opts%rt_ir%user_cld_opt_param = defn%opts%rt_ir%user_cld_opt_param
      CALL RTTOV_HDF_SAVE(err, TRIM(ts%path)//"/PROFILES.H5",  '/OPTIONS', CREATE=.FALSE., OPTIONS = opts)
      THROW(err.NE.0)
      ENDIF
#endif

    CATCH
  END SUBROUTINE

  SUBROUTINE cleanup(ts, err)

    TYPE(rttov_test_struct), INTENT(INOUT), TARGET :: ts
    INTEGER(jpim),           INTENT(OUT)           :: err

    TRY

    DEALLOCATE(ts%data%chanprof, ts%data%calcemis, ts%data%calcrefl, stat = err)
    THROWM(err.NE.0,"Deallocation of ts%data failed")

    IF (ts%defn%opts%rt_ir%user_aer_opt_param) THEN
      CALL rttov_alloc_opt_param(err, ts%data%aer_opt_param, ts%defn%nchannels, &
                                 ts%defn%nlevels, ts%data%aer_opt_param%nmom, 1_jpim, 0_jpim)
      THROW(err.NE.0)
    ENDIF
    IF (ts%defn%opts%rt_ir%user_cld_opt_param) THEN
      CALL rttov_alloc_opt_param(err, ts%data%cld_opt_param, ts%defn%nchannels, &
                                 ts%defn%nlevels, ts%data%cld_opt_param%nmom, 1_jpim, 0_jpim)
      THROW(err.NE.0)
    ENDIF

    IF (ts%defn%opts%rt_ir%pc%addpc) THEN
     IF (ts%defn%opts%rt_ir%pc%addradrec) THEN
       DEALLOCATE(ts%data%channels_rec, stat = err)
       THROW(err.NE.0)
     ENDIF
    ENDIF

    IF (ts%defn%ltemp) THEN
      CALL alloc_traj(err, ts, 0_jpim)
      THROW(err.NE.0)
    ENDIF

    IF (ts%defn%do_tl) THEN
      CALL dealloc_data(err, ts, ts%defn%nprofiles, ts%data%tl)
      THROW(err.NE.0)
    ENDIF
    IF (ts%defn%do_ad) THEN
      CALL dealloc_data(err, ts, ts%defn%nprofiles, ts%data%ad,   do_ad=.TRUE._jplm)
      THROW(err.NE.0)
    ENDIF
    IF (ts%defn%do_k) THEN
      CALL dealloc_data(err, ts, ts%defn%nchannels, ts%data%k,    ts%data%data_k)
      THROW(err.NE.0)
    ENDIF
    IF (ts%defn%do_k_bf) THEN
      CALL dealloc_data(err, ts, ts%defn%nchannels, ts%data%k_bf, ts%data%data_k_bf)
      THROW(err.NE.0)
    ENDIF
    IF (ts%defn%do_k_tl) THEN
      CALL dealloc_data(err, ts, ts%defn%nchannels, ts%data%k_tl, ts%data%data_k_tl)
      THROW(err.NE.0)
    ENDIF
    IF (ts%defn%do_k_ad) THEN
      CALL dealloc_data(err, ts, ts%defn%nchannels, ts%data%k_ad, ts%data%data_k_ad)
      THROW(err.NE.0)
    ENDIF

    CALL dealloc_data(err, ts, ts%defn%nprofiles, ts%data%direct, do_taylor=ts%defn%do_taylor)
    THROW(err.NE.0)

    IF (.NOT. ts%defn%opts%htfrtc_opts%htfrtc) THEN
      CALL rttov_dealloc_coefs(err, ts%data%coefs)
      THROW(err.NE.0)
    ENDIF

    CATCH
  END SUBROUTINE

  SUBROUTINE reada(err, f,                                      &
    r1, r1_a, r2, r2_a, n1, n1_a, l1, l1_a, k0, k0_a, s0, s0_a, &
    gas_units, gas_units_a, mmr_cldaer,                         &
    zenangle,   azangle,   sunzenangle,   sunazangle,           &
    latitude,   longitude,   elevation,                         &
    zenangle_a, azangle_a, sunzenangle_a, sunazangle_a,         &
    latitude_a, longitude_a, elevation_a,                       &
    idg,   ice_scheme,                                          &
    idg_a, ice_scheme_a,                                        &
    ctp,   cfraction,                                           &
    ctp_a, cfraction_a,                                         &
    ipcreg, ipcbnd, npcscores,                                  &
    foe)

    INTEGER(jpim),      INTENT(OUT)   :: err
    CHARACTER(LEN=*),   INTENT(IN)    :: f
    REAL(jprb),         INTENT(INOUT), OPTIONAL :: r1(:),   r2(:,:)
    REAL(jprb),         INTENT(IN),    OPTIONAL :: r1_a(:), r2_a(:,:)
    INTEGER(kind=jpim), INTENT(INOUT), OPTIONAL :: n1(:)
    INTEGER(kind=jpim), INTENT(IN),    OPTIONAL :: n1_a(:)
    LOGICAL(jplm),      INTENT(INOUT), OPTIONAL :: l1(:)
    LOGICAL(jplm),      INTENT(IN),    OPTIONAL :: l1_a(:)
    TYPE(rttov_skin),   INTENT(INOUT), OPTIONAL :: k0
    TYPE(rttov_skin),   INTENT(IN),    OPTIONAL :: k0_a
    TYPE(rttov_s2m),    INTENT(INOUT), OPTIONAL :: s0
    TYPE(rttov_s2m),    INTENT(IN),    OPTIONAL :: s0_a
    INTEGER(jpim),      INTENT(INOUT), OPTIONAL :: gas_units
    INTEGER(jpim),      INTENT(IN),    OPTIONAL :: gas_units_a
    LOGICAL(jplm),      INTENT(INOUT), OPTIONAL :: mmr_cldaer
    REAL(jprb),         INTENT(INOUT), OPTIONAL :: zenangle, azangle, sunzenangle, sunazangle
    REAL(jprb),         INTENT(INOUT), OPTIONAL :: latitude, longitude, elevation
    REAL(jprb),         INTENT(IN),    OPTIONAL :: zenangle_a, azangle_a, sunzenangle_a, sunazangle_a
    REAL(jprb),         INTENT(IN),    OPTIONAL :: latitude_a, longitude_a, elevation_a
    REAL(jprb),         INTENT(INOUT), OPTIONAL :: ctp,   cfraction
    REAL(jprb),         INTENT(IN),    OPTIONAL :: ctp_a, cfraction_a
    INTEGER(jpim),      INTENT(INOUT), OPTIONAL :: idg,   ice_scheme
    INTEGER(jpim),      INTENT(IN),    OPTIONAL :: idg_a, ice_scheme_a
    INTEGER(jpim),      INTENT(INOUT), OPTIONAL :: ipcreg
    INTEGER(jpim),      INTENT(INOUT), OPTIONAL :: ipcbnd
    INTEGER(jpim),      INTENT(INOUT), OPTIONAL :: npcscores
    LOGICAL(jplm),      INTENT(IN),    OPTIONAL :: foe ! fail on data not present

    LOGICAL(jplm) :: foe1
    INTEGER(jpim) :: file_id, ipcreg1, ipcbnd1, npcscores1
    NAMELIST / pcscores / ipcreg, ipcbnd, npcscores
    NAMELIST / units / gas_units
    NAMELIST / cldaer_units / mmr_cldaer
    NAMELIST / angles / zenangle, azangle, sunzenangle, sunazangle, latitude, longitude, elevation
    NAMELIST / s2m / s0
    NAMELIST / ice_scheme_nml / idg, ice_scheme
    NAMELIST / simple_cloud / ctp, cfraction
    NAMELIST / skin / k0

    TRY

    foe1 = .FALSE.
    IF (PRESENT(foe)) foe1 = foe

    CALL rttov_get_lun (file_id)
    IF (foe1) THEN
      OPEN(file_id, file = TRIM(f), form = 'formatted', status = 'old', iostat = err)
      THROWM(err.NE.0,"Cannot open "//TRIM(f))
    ELSE
      OPEN(file_id, file = TRIM(f), form = 'formatted', status = 'old', iostat = err)
      IF (err .NE. 0) THEN
        IF (PRESENT(r1) .AND. PRESENT(r1_a)) THEN
          r1 = r1_a
        ELSEIF (PRESENT(r2) .AND. PRESENT(r2_a)) THEN
          r2 = r2_a
        ELSEIF (PRESENT(l1) .AND. PRESENT(l1_a)) THEN
          l1 = l1_a
        ELSEIF (PRESENT(n1) .AND. PRESENT(n1_a)) THEN
          n1 = n1_a
        ELSEIF (PRESENT(k0) .AND. PRESENT(k0_a)) THEN
          k0 = k0_a
        ELSEIF (PRESENT(gas_units) .AND. PRESENT(gas_units_a)) THEN
          gas_units = gas_units_a
        ELSEIF (PRESENT(s0) .AND. PRESENT(s0_a)) THEN
          s0 = s0_a
        ELSEIF (PRESENT(zenangle) .AND. PRESENT(zenangle_a)) THEN
          zenangle    = zenangle_a
          azangle     = azangle_a
          sunzenangle = sunzenangle_a
          sunazangle  = sunazangle_a
          latitude    = latitude_a
          longitude   = longitude_a
          elevation   = elevation_a
        ELSEIF (PRESENT(ice_scheme) .AND. PRESENT(ice_scheme_a)) THEN
          ice_scheme = ice_scheme_a
          idg = idg_a
        ELSEIF (PRESENT(ctp) .AND. PRESENT(ctp_a)) THEN
          ctp       = ctp_a
          cfraction = cfraction_a
        ELSE
          THROWM(err.NE.0,"Cannot open "//TRIM(f))
        ENDIF
        err = 0
      ENDIF
    ENDIF

    IF (PRESENT(r1)) THEN
      READ(file_id, *, iostat = err) r1
      THROWM(err.NE.0,"Cannot read from "//TRIM(f))
    ELSEIF (PRESENT(r2)) THEN
      READ(file_id, *, iostat = err) r2
      THROWM(err.NE.0,"Cannot read from "//TRIM(f))
    ELSEIF (PRESENT(l1)) THEN
      READ(file_id, *, iostat = err) l1
      THROWM(err.NE.0,"Cannot read from "//TRIM(f))
    ELSEIF (PRESENT(n1)) THEN
      READ(file_id, *, iostat = err) n1
      THROWM(err.NE.0,"Cannot read from "//TRIM(f))
    ELSEIF (PRESENT(k0)) THEN
      READ(file_id, nml = skin, iostat = err)
      THROWM(err.NE.0,"Cannot read from "//TRIM(f))
    ELSEIF (PRESENT(gas_units)) THEN
      READ(file_id, nml = units, iostat = err)
      THROWM(err.NE.0,"Cannot read from "//TRIM(f))
    ELSEIF (PRESENT(mmr_cldaer)) THEN
      READ(file_id, nml = cldaer_units, iostat = err)
      THROWM(err.NE.0,"Cannot read from "//TRIM(f))
    ELSEIF (PRESENT(s0)) THEN
      READ(file_id, nml = s2m, iostat = err)
      THROWM(err.NE.0,"Cannot read from "//TRIM(f))
    ELSEIF (PRESENT(zenangle)) THEN
      READ(file_id, nml = angles, iostat = err)
      THROWM(err.NE.0,"Cannot read from "//TRIM(f))
    ELSEIF (PRESENT(ice_scheme)) THEN
      READ(file_id, nml = ice_scheme_nml, iostat = err)
      THROWM(err.NE.0,"Cannot read from "//TRIM(f))
    ELSEIF (PRESENT(ctp)) THEN
      READ(file_id, nml = simple_cloud, iostat = err)
      THROWM(err.NE.0,"Cannot read from "//TRIM(f))
    ELSEIF (PRESENT(ipcreg) .AND. PRESENT(ipcbnd) .AND. PRESENT(npcscores)) THEN
      ipcreg1 = ipcreg
      ipcbnd1 = ipcbnd
      npcscores1 = npcscores
      READ(file_id, nml = pcscores, iostat = err)
      THROWM(err.NE.0,"Cannot read from "//TRIM(f))
      IF (ipcreg1 > 0) ipcreg = ipcreg1
      IF (ipcbnd1 > 0) ipcbnd = ipcbnd1
      IF (npcscores1 > 0) npcscores = npcscores1
      IF (ipcbnd < 0) ipcbnd = 1_jpim
    ENDIF

    CLOSE(file_id, iostat = err)
    THROWM(err.NE.0,"Cannot close "//TRIM(f))
    CALL rttov_put_lun (file_id)

    CATCH
  END SUBROUTINE

  SUBROUTINE read_opt_param(err, ts, f, opt_param)
    INTEGER(jpim),           INTENT(OUT)   :: err
    TYPE(rttov_test_struct), INTENT(IN)    :: ts
    CHARACTER(LEN=*),        INTENT(IN)    :: f
    TYPE(rttov_opt_param),   INTENT(INOUT) :: opt_param

    INTEGER(jpim) :: file_id, imult, chanlo, chanhi, nchannels1, nphangle, lay, i

    TRY

    CALL rttov_get_lun (file_id)
    OPEN(file_id, file = TRIM(f), form = 'formatted', status = 'old', iostat = err)
    THROWM(err.NE.0,"Cannot open "//TRIM(f))

    READ(file_id, *) opt_param%nmom, nphangle
    CALL rttov_alloc_opt_param(err, opt_param, ts%defn%nchannels, &
                               ts%defn%nlevels, opt_param%nmom, nphangle, 1_jpim)
    THROWM(err.NE.0,"Error allocating opt_param")

    nchannels1 = ts%defn%nchannels / ts%defn%mult

    READ(file_id, *) opt_param%abs(:,1:nchannels1)
    READ(file_id, *) opt_param%sca(:,1:nchannels1)
    READ(file_id, *) opt_param%bpr(:,1:nchannels1)
    opt_param%legcoef = 0.
    opt_param%pha = 0.
    IF (opt_param%nmom > 0) THEN
      DO i = 1, nchannels1
        DO lay = 1, ts%defn%nlevels - 1
          IF (opt_param%sca(lay,i) > 0._jprb) READ(file_id, *) opt_param%legcoef(:,lay,i)
        ENDDO
      ENDDO
    ENDIF
    IF (nphangle > 0) THEN
      READ(file_id, *) opt_param%phangle
      DO i = 1, nchannels1
        IF (ts%data%coefs%coef%ss_val_chn(ts%data%chanprof(i)%chan) > 0) THEN
          DO lay = 1, ts%defn%nlevels - 1
            IF (opt_param%sca(lay,i) > 0._jprb) READ(file_id, *) opt_param%pha(:,lay,i)
          ENDDO
        ENDIF
      ENDDO
    ENDIF

    CLOSE(file_id, iostat = err)
    THROWM(err.NE.0,"Cannot close "//TRIM(f))
    CALL rttov_put_lun (file_id)

    DO imult = 2, ts%defn%mult
       chanlo = (imult - 1) * nchannels1 + 1
       chanhi = imult * nchannels1
       opt_param%abs(:,chanlo:chanhi)  = opt_param%abs(:,1:nchannels1)
       opt_param%sca(:,chanlo:chanhi)  = opt_param%sca(:,1:nchannels1)
       opt_param%bpr(:,chanlo:chanhi)  = opt_param%bpr(:,1:nchannels1)
       opt_param%legcoef(:,:,chanlo:chanhi) = opt_param%legcoef(:,:,1:nchannels1)
       IF (nphangle > 0) THEN
         opt_param%pha(:,:,chanlo:chanhi) = opt_param%pha(:,:,1:nchannels1)
       ENDIF
    ENDDO
    CALL rttov_init_opt_param(err, ts%defn%opts, opt_param)
    THROWM(err.NE.0,"Failure initialising opt_param structure")
    CATCH
  END SUBROUTINE

  SUBROUTINE alloc_data(err, ts, nprofiles, dat, dat_k, do_ad, do_taylor)

    INTEGER(jpim),            INTENT(OUT)             :: err
    TYPE(rttov_test_struct),  INTENT(IN)              :: ts
    INTEGER(jpim),            INTENT(IN)              :: nprofiles
    TYPE(rttov_input_data),   INTENT(INOUT)           :: dat
    TYPE(rttov_k_input_data), INTENT(INOUT), OPTIONAL :: dat_k
    LOGICAL(jplm),            INTENT(IN),    OPTIONAL :: do_ad
    LOGICAL(jplm),            INTENT(IN),    OPTIONAL :: do_taylor

    LOGICAL(jplm) :: ldo_ad, ldo_taylor
    INTEGER(jpim) :: npcscores ! Local variable to hold different values for HTFRTC if necessary

    TRY

    ldo_ad = .FALSE._jplm
    IF (PRESENT(do_ad)) ldo_ad = do_ad
    ldo_taylor = .FALSE._jplm
    IF (PRESENT(do_taylor)) ldo_taylor = do_taylor

    ALLOCATE(                              &
      dat%emissivity(ts%defn%nchannels),   &
      dat%reflectance(ts%defn%nchannels),  &
      dat%profiles(nprofiles),  stat = err)
    THROWM(err.NE.0,"Cannot allocate dat")

    IF (ldo_taylor) THEN
      ALLOCATE(dat%profiles_pert(nprofiles),                       &
               dat%emissivity_pert(ts%defn%nchannels),             &
               dat%reflectance_pert(ts%defn%nchannels), stat = err)
      THROWM(err.NE.0,"Cannot allocate dat")
    ENDIF

    dat%emissivity%emis_in      = 0._jprb
    dat%emissivity%emis_out     = 0._jprb
    dat%reflectance%refl_in     = 0._jprb
    dat%reflectance%refl_out    = 0._jprb

    CALL rttov_alloc_prof(err, nprofiles, dat%profiles, ts%defn%nlevels, ts%defn%opts, 1_jpim, &
                          init = .TRUE._jplm, coefs = ts%data%coefs)
    THROW(err.NE.0)

    CALL rttov_alloc_rad(err, ts%defn%nchannels, dat%radiance, ts%defn%nlevels, 1_jpim, dat%radiance2, init = .TRUE._jplm)
    THROW(err.NE.0)

    CALL rttov_alloc_transmission(err, dat%transmission, ts%defn%nlevels, ts%defn%nchannels, &
                                  1_jpim, init = .TRUE._jplm)
    THROW(err.NE.0)

    npcscores = ts%defn%npcscores

    IF (ldo_taylor) THEN
      CALL rttov_alloc_prof(err, ts%defn%nprofiles, dat%profiles_pert, ts%defn%nlevels, ts%defn%opts, 1_jpim, &
                            init = .TRUE._jplm, coefs = ts%data%coefs)
      THROW(err.NE.0)
      dat%emissivity_pert(:)%emis_in = 0._jprb
      dat%reflectance_pert(:)%refl_in = 0._jprb

      IF (ts%defn%opts%rt_ir%pc%addpc) THEN
        IF (ts%defn%opts%rt_ir%pc%addradrec) THEN
          IF (ts%defn%opts%htfrtc_opts%htfrtc) npcscores = ts%defn%opts%htfrtc_opts%n_pc_in
          CALL rttov_alloc_pccomp(err, dat%pccomp_saved, npcscores * ts%defn%nprofiles, 1_jpim, &
                                  init = .TRUE._jplm, nchannels_rec = ts%defn%nchannels_rec * ts%defn%nprofiles)
        ELSE
          CALL rttov_alloc_pccomp(err, dat%pccomp_saved, npcscores * ts%defn%nprofiles, 1_jpim, &
                                  init = .TRUE._jplm)
        ENDIF
      ELSE
        CALL rttov_alloc_rad(err, ts%defn%nchannels, dat%radiance_saved, ts%defn%nlevels, 1_jpim)
      ENDIF
      THROW(err.NE.0)
    ENDIF

    IF (ts%defn%opts%rt_ir%pc%addpc) THEN
      IF (ts%defn%opts%rt_ir%pc%addradrec) THEN
        CALL rttov_alloc_pccomp(err, dat%pccomp, ts%defn%npcscores * ts%defn%nprofiles, 1_jpim, init = .TRUE._jplm, &
                                nchannels_rec = ts%defn%nchannels_rec * ts%defn%nprofiles)
      ELSE
        CALL rttov_alloc_pccomp(err, dat%pccomp, ts%defn%npcscores * ts%defn%nprofiles, 1_jpim, init = .TRUE._jplm)
      ENDIF
      THROW(err.NE.0)
    ENDIF

    IF (ldo_ad) THEN
      IF (ts%defn%opts%rt_ir%pc%addpc) THEN
        IF (ts%defn%opts%rt_ir%pc%addradrec) THEN
          CALL rttov_alloc_pccomp(err, dat%pccomp_saved, ts%defn%npcscores * ts%defn%nprofiles, 1_jpim, &
                                  init = .TRUE._jplm, nchannels_rec = ts%defn%nchannels_rec * ts%defn%nprofiles)
        ELSE
          CALL rttov_alloc_pccomp(err, dat%pccomp_saved, ts%defn%npcscores * ts%defn%nprofiles, 1_jpim, &
                                  init = .TRUE._jplm)
        ENDIF
      ELSE
        CALL rttov_alloc_rad(err, ts%defn%nchannels, dat%radiance_saved, ts%defn%nlevels, 1_jpim, &
                             init=.TRUE._jplm)
      ENDIF
      THROW(err.NE.0)
    ENDIF

    IF (PRESENT(dat_k)) THEN
      IF (ts%defn%opts%rt_ir%pc%addpc .OR. ts%defn%opts%htfrtc_opts%htfrtc) THEN
        IF (ts%defn%opts%rt_ir%pc%addradrec) THEN
          ALLOCATE(dat_k%profiles_k_rec(ts%defn%nchannels_rec * ts%defn%nprofiles), stat = err)
          THROW(err.NE.0)
          IF (ts%defn%opts%htfrtc_opts%htfrtc) THEN
            CALL rttov_alloc_prof(err, ts%defn%nchannels_rec * ts%defn%nprofiles, dat_k%profiles_k_rec, ts%defn%nlevels, &
                ts%defn%opts, 1_jpim, init = .TRUE._jplm)
          ELSE
            CALL rttov_alloc_prof(err, ts%defn%nchannels_rec * ts%defn%nprofiles, dat_k%profiles_k_rec, ts%defn%nlevels, &
                ts%defn%opts, 1_jpim, init = .TRUE._jplm, coefs = ts%data%coefs)
          ENDIF
          THROW(err.NE.0)
        ELSE
          ALLOCATE(dat_k%profiles_k_pc(npcscores * ts%defn%nprofiles), stat = err)
          THROW(err.NE.0)
          IF (ts%defn%opts%htfrtc_opts%htfrtc) THEN
            CALL rttov_alloc_prof(err, npcscores * ts%defn%nprofiles, &
                dat_k%profiles_k_pc, &
                ts%defn%nlevels, ts%defn%opts, 1_jpim, init = .TRUE._jplm)
          ELSE
            CALL rttov_alloc_prof(err, npcscores * ts%defn%nprofiles, &
                dat_k%profiles_k_pc, &
                ts%defn%nlevels, ts%defn%opts, 1_jpim, init = .TRUE._jplm, coefs = ts%data%coefs)
          ENDIF
          THROW(err.NE.0)
        ENDIF
      ENDIF
    ENDIF

    CATCH
  END SUBROUTINE

  SUBROUTINE dealloc_data(err, ts, nprofiles, dat, dat_k, do_ad, do_taylor)

    INTEGER(jpim),            INTENT(OUT)             :: err
    TYPE(rttov_test_struct),  INTENT(IN)              :: ts
    INTEGER(jpim),            INTENT(IN)              :: nprofiles
    TYPE(rttov_input_data),   INTENT(INOUT)           :: dat
    TYPE(rttov_k_input_data), INTENT(INOUT), OPTIONAL :: dat_k
    LOGICAL(jplm),            INTENT(IN),    OPTIONAL :: do_ad
    LOGICAL(jplm),            INTENT(IN),    OPTIONAL :: do_taylor

    LOGICAL(jplm) :: ldo_ad, ldo_taylor

    TRY

    ldo_ad = .FALSE._jplm
    IF (PRESENT(do_ad)) ldo_ad = do_ad
    ldo_taylor = .FALSE._jplm
    IF (PRESENT(do_taylor)) ldo_taylor = do_taylor

    CALL rttov_alloc_prof(err, nprofiles, dat%profiles, ts%defn%nlevels, ts%defn%opts, 0_jpim)
    THROW(err.NE.0)
    CALL rttov_alloc_rad(err, ts%defn%nchannels, dat%radiance, ts%defn%nlevels, 0_jpim, dat%radiance2)
    THROW(err.NE.0)
    CALL rttov_alloc_transmission(err, dat%transmission, ts%defn%nlevels, ts%defn%nchannels, 0_jpim)
    THROW(err.NE.0)

    IF (ldo_taylor) THEN
      CALL rttov_alloc_prof(err, nprofiles, dat%profiles_pert, ts%defn%nlevels, ts%defn%opts, 0_jpim)
      THROW(err.NE.0)
      IF (ts%defn%opts%rt_ir%pc%addpc) THEN
        CALL rttov_alloc_pccomp (err, dat%pccomp_saved, ts%defn%npcscores, 0_jpim)
      ELSE
        CALL rttov_alloc_rad(err, ts%defn%nchannels, dat%radiance_saved, ts%defn%nlevels, 0_jpim)
      ENDIF
      THROW(err.NE.0)
    ENDIF

    DEALLOCATE(dat%emissivity, dat%reflectance, dat%profiles, stat = err)
    THROWM(err.NE.0,"Deallocation of dat failed")

    IF (ldo_taylor) THEN
      DEALLOCATE(dat%profiles_pert, dat%emissivity_pert, dat%reflectance_pert, stat = err)
      THROWM(err.NE.0,"Cannot deallocate dat")
    ENDIF

    IF (ts%defn%opts%rt_ir%pc%addpc) THEN
      CALL rttov_alloc_pccomp (err, dat%pccomp, ts%defn%npcscores, 0_jpim)
      THROW(err.NE.0)
    ENDIF

    IF (ldo_ad) THEN
      IF (ts%defn%opts%rt_ir%pc%addpc) THEN
        CALL rttov_alloc_pccomp (err, dat%pccomp_saved, ts%defn%npcscores, 0_jpim)
      ELSE
        CALL rttov_alloc_rad(err, ts%defn%nchannels, dat%radiance_saved, ts%defn%nlevels, 0_jpim)
      ENDIF
      THROW(err.NE.0)
    ENDIF

    IF (PRESENT(dat_k)) THEN
      IF (ts%defn%opts%rt_ir%pc%addpc) THEN
        IF (ts%defn%opts%rt_ir%pc%addradrec) THEN
          CALL rttov_alloc_prof(err, ts%defn%nchannels_rec * ts%defn%nprofiles, dat_k%profiles_k_rec, &
                                ts%defn%nlevels, ts%defn%opts, 0_jpim)
          THROW(err.NE.0)

          DEALLOCATE(dat_k%profiles_k_rec, stat = err)
          THROW(err.NE.0)
        ELSE
          CALL rttov_alloc_prof(err, ts%defn%npcscores * ts%defn%nprofiles, dat_k%profiles_k_pc, &
                                ts%defn%nlevels, ts%defn%opts, 0_jpim)
          THROW(err.NE.0)

          DEALLOCATE(dat_k%profiles_k_pc, stat = err)
          THROW(err.NE.0)
        ENDIF
      ENDIF
    ENDIF

    CATCH
  END SUBROUTINE

! Print routines

  SUBROUTINE printprofiles(err, profiles, name, f)
    USE rttov_chain, ONLY : chain, chain_rttov_profile, print_chain, free_chain

    INTEGER(jpim),       INTENT(OUT)        :: err
    TYPE(rttov_profile), INTENT(IN), TARGET :: profiles(:) ! target because of chain_rttov_profile
    CHARACTER(LEN=*),    INTENT(IN)         :: name, f

    TYPE(chain) :: chain_prof
    INTEGER(jpim) :: file_id

    TRY

    CALL rttov_get_lun (file_id)
    OPEN(file_id, file = f, form = 'formatted', iostat = err)
    THROWM(err.NE.0,"Cannot open "//TRIM(f))

    CALL chain_rttov_profile(err, chain_prof, name, a1 = profiles)
    THROWM(err.NE.0,"Cannot chain profiles")

    CALL print_chain(INT(file_id,jpim), chain_prof, Gformat)

    CALL free_chain(chain_prof)

    CLOSE(file_id, iostat = err)
    THROWM(err.NE.0,"Cannot close "//TRIM(f))
    CALL rttov_put_lun (file_id)

    CATCH
  END SUBROUTINE

  SUBROUTINE printradiance(err, radiance, name, f, radiance2)
    USE rttov_chain, ONLY : print_array

    INTEGER(jpim),         INTENT(OUT)          :: err
    TYPE(rttov_radiance),  INTENT(IN)           :: radiance
    CHARACTER(LEN=*),      INTENT(IN)           :: name, f
    TYPE(rttov_radiance2), INTENT(IN), OPTIONAL :: radiance2

    INTEGER(jpim) :: file_id

    TRY

    CALL rttov_get_lun (file_id)
    OPEN(file_id, file = f, form = 'formatted', iostat = err)
    THROWM(err.NE.0,"Cannot open "//TRIM(f))

    WRITE(file_id, '(A," = (")') name//'%TOTAL'
    CALL Print_Array(INT(file_id,jpim), '(10000(' // TRIM(Gformat) // '))', A1 = radiance%total)
    WRITE(file_id, *) ')'

    IF (ANY(radiance%bt /= 0._jprb)) THEN
      WRITE(file_id, '(A," = (")') name//'%BT'
      CALL Print_Array(INT(file_id,jpim), '(10000(' // TRIM(Gformat) // '))', A1 = radiance%bt)
      WRITE(file_id, *) ')'
    ENDIF

    IF (ANY(radiance%refl /= 0._jprb)) THEN
      WRITE(file_id, '(A," = (")') name//'%REFL'
      CALL Print_Array(INT(file_id,jpim), '(10000(' // TRIM(Gformat) // '))', A1 = radiance%refl)
      WRITE(file_id, *) ')'
    ENDIF

    WRITE(file_id, '(A," = (")') name//'%CLEAR'
    CALL Print_Array(INT(file_id,jpim), '(10000(' // TRIM(Gformat) // '))', A1 = radiance%clear)
    WRITE(file_id, *) ')'

    IF (ANY(radiance%bt_clear /= 0._jprb)) THEN
      WRITE(file_id, '(A," = (")') name//'%BT_CLEAR'
      CALL Print_Array(INT(file_id,jpim), '(10000(' // TRIM(Gformat) // '))', A1 = radiance%bt_clear)
      WRITE(file_id, *) ')'
    ENDIF

    IF (ANY(radiance%refl_clear /= 0._jprb)) THEN
      WRITE(file_id, '(A," = (")') name//'%REFL_CLEAR'
      CALL Print_Array(INT(file_id,jpim), '(10000(' // TRIM(Gformat) // '))', A1 = radiance%refl_clear)
      WRITE(file_id, *) ')'
    ENDIF

    WRITE(file_id, '(A," = (")') name//'%OVERCAST'
    CALL Print_Array(INT(file_id,jpim), '(10000(' // TRIM(Gformat) // '))', A2 = radiance%overcast)
    WRITE(file_id, *) ')'

    WRITE(file_id, '(A," = (")') name//'%CLOUDY100%'
    CALL Print_Array(INT(file_id,jpim), '(10000(' // TRIM(Gformat) // '))', A1 = radiance%cloudy)
    WRITE(file_id, *) ')'

    IF (PRESENT(radiance2)) THEN

      WRITE(file_id, '(A," = (")') name//'%UPCLEAR'
      CALL Print_Array(INT(file_id,jpim), '(10000(' // TRIM(Gformat) // '))', A1 = radiance2%upclear)
      WRITE(file_id, *) ')'

      WRITE(file_id, '(A," = (")') name//'%DNCLEAR'
      CALL Print_Array(INT(file_id,jpim), '(10000(' // TRIM(Gformat) // '))', A1 = radiance2%dnclear)
      WRITE(file_id, *) ')'

      WRITE(file_id, '(A," = (")') name//'%REFLDNCLEAR'
      CALL Print_Array(INT(file_id,jpim), '(10000(' // TRIM(Gformat) // '))', A1 = radiance2%refldnclear)
      WRITE(file_id, *) ')'

      WRITE(file_id, '(A," = (")') name//'%UP'
      CALL Print_Array(INT(file_id,jpim), '(10000(' // TRIM(Gformat) // '))', A2 = radiance2%up)
      WRITE(file_id, *) ')'

      WRITE(file_id, '(A," = (")') name//'%DOWN'
      CALL Print_Array(INT(file_id,jpim), '(10000(' // TRIM(Gformat) // '))', A2 = radiance2%down)
      WRITE(file_id, *) ')'

      WRITE(file_id, '(A," = (")') name//'%SURF'
      CALL Print_Array(INT(file_id,jpim), '(10000(' // TRIM(Gformat) // '))', A2 = radiance2%surf)
      WRITE(file_id, *) ')'

    ENDIF

    CLOSE(file_id, iostat = err)
    THROWM(err.NE.0,"Cannot close "//TRIM(f))
    CALL rttov_put_lun (file_id)

    CATCH
  END SUBROUTINE

  SUBROUTINE printtransmission(err, transmission, name, f)
    USE rttov_chain, ONLY : print_array

    INTEGER(jpim),            INTENT(OUT) :: err
    TYPE(rttov_transmission), INTENT(IN) :: transmission
    CHARACTER(LEN=*),         INTENT(IN) :: name, f

    INTEGER(jpim) :: file_id

    TRY

    CALL rttov_get_lun (file_id)
    OPEN(file_id, file = f, form = 'formatted', iostat = err)
    THROWM(err.NE.0,"Cannot open "//TRIM(f))

    WRITE(file_id, '(A," = (")') name//'%TAU_TOTAL'
    CALL Print_Array(INT(file_id,jpim), '(10000(' // TRIM(Gformat) // '))', A1 = transmission%tau_total)
    WRITE(file_id, *) ')'

    IF (ANY(transmission%tausun_total_path1 /= 0._jprb)) THEN
      WRITE(file_id, '(A," = (")') name//'%TAUSUN_TOTAL_PATH1'
      CALL Print_Array(INT(file_id,jpim), '(10000(' // TRIM(Gformat) // '))', A1 = transmission%tausun_total_path1)
      WRITE(file_id, *) ')'
    ENDIF

    IF (ANY(transmission%tausun_total_path2 /= 0._jprb)) THEN
      WRITE(file_id, '(A," = (")') name//'%TAUSUN_TOTAL_PATH2'
      CALL Print_Array(INT(file_id,jpim), '(10000(' // TRIM(Gformat) // '))', A1 = transmission%tausun_total_path2)
      WRITE(file_id, *) ')'
    ENDIF

    WRITE(file_id, '(A," = (")') name//'%TAU_LAYERS'
    CALL Print_Array(INT(file_id,jpim), '(10000(' // TRIM(Gformat) // '))', A2 = transmission%tau_levels)
    WRITE(file_id, *) ')'

    IF (ANY(transmission%tausun_levels_path1 /= 0._jprb)) THEN
      WRITE(file_id, '(A," = (")') name//'%TAUSUN_LAYERS_PATH1'
      CALL Print_Array(INT(file_id,jpim), '(10000(' // TRIM(Gformat) // '))', A2 = transmission%tausun_levels_path1)
      WRITE(file_id, *) ')'
    ENDIF

    IF (ANY(transmission%tausun_levels_path2 /= 0._jprb)) THEN
      WRITE(file_id, '(A," = (")') name//'%TAUSUN_LAYERS_PATH2'
      CALL Print_Array(INT(file_id,jpim), '(10000(' // TRIM(Gformat) // '))', A2 = transmission%tausun_levels_path2)
      WRITE(file_id, *) ')'
    ENDIF

    CLOSE(file_id, iostat = err)
    THROWM(err.NE.0,"Cannot close "//TRIM(f))
    CALL rttov_put_lun (file_id)

    CATCH
  END SUBROUTINE

  SUBROUTINE PrintEmissivity (err, emissivity, name, f)
    USE rttov_chain, ONLY : print_array

    INTEGER(jpim), INTENT(OUT) :: err
    REAL(jprb),    INTENT(IN)  :: emissivity(:)
    CHARACTER(LEN=*),   INTENT(IN)  :: name, f

    INTEGER(jpim) :: file_id

    TRY

    CALL rttov_get_lun (file_id)
    OPEN(file_id, file = f, form = 'formatted', iostat = err)
    THROWM(err.NE.0,"Cannot open "//TRIM(f))

    WRITE(file_id, '(A," = (")') name
    CALL Print_Array(INT(file_id,jpim), '(10000(' // TRIM(Gformat) // '))', A1 = emissivity)
    WRITE(file_id, *) ')'

    CLOSE(file_id, iostat = err)
    THROWM(err.NE.0,"Cannot close "//TRIM(f))
    CALL rttov_put_lun (file_id)

    CATCH
  END SUBROUTINE

  SUBROUTINE printreflectance(err, reflectance, name, f)
    USE rttov_chain, ONLY : print_array

    INTEGER(jpim),    INTENT(OUT) :: err
    REAL(jprb),       INTENT(IN)  :: reflectance(:)
    CHARACTER(LEN=*), INTENT(IN)  :: name, f

    INTEGER(jpim) :: file_id

    TRY

    CALL rttov_get_lun (file_id)
    OPEN(file_id, file = f, form = 'formatted', iostat = err)
    THROWM(err.NE.0,"Cannot open "//TRIM(f))

    WRITE(file_id, '(A," = (")') name
    CALL Print_Array(INT(file_id,jpim), '(10000(' // TRIM(Gformat) // '))', A1 = reflectance)
    WRITE(file_id, *) ')'

    CLOSE(file_id, iostat = err)
    THROWM(err.NE.0,"Cannot close "//TRIM(f))
    CALL rttov_put_lun (file_id)

    CATCH
  END SUBROUTINE

  SUBROUTINE printpcscores(err, pccomp, name, f)
    USE rttov_chain, ONLY : print_array

    INTEGER(jpim),      INTENT(OUT) :: err
    TYPE(rttov_pccomp), INTENT(IN)  :: pccomp
    CHARACTER(LEN=*),   INTENT(IN)  :: name, f

    INTEGER(jpim) :: file_id

    TRY

    CALL rttov_get_lun (file_id)
    OPEN(file_id, file = f, form = 'formatted', iostat = err)
    THROWM(err.NE.0,"Cannot open "//TRIM(f))

    IF (ASSOCIATED(pccomp%pcscores)) THEN
      WRITE(file_id, '(A," = (")') name//'%PCSCORES'
      CALL Print_Array(INT(file_id,jpim), '(10000(' // TRIM(Gformat) // '))', A1 = pccomp%pcscores)
      WRITE(file_id, *) ')'
    ENDIF

    IF (ASSOCIATED(pccomp%total_pccomp)) THEN
      WRITE(file_id, '(A," = (")') name//'%TOTAL_PCCOMP'
      CALL Print_Array(INT(file_id,jpim), '(10000(' // TRIM(Gformat) // '))', A1 = pccomp%total_pccomp)
      WRITE(file_id, *) ')'
    ENDIF

    IF (ASSOCIATED(pccomp%bt_pccomp)) THEN
      WRITE(file_id, '(A," = (")') name//'%BT_PCCOMP'
      CALL Print_Array(INT(file_id,jpim), '(10000(' // TRIM(Gformat) // '))', A1 = pccomp%bt_pccomp)
      WRITE(file_id, *) ')'
    ENDIF

    CLOSE(file_id, iostat = err)
    THROWM(err.NE.0,"Cannot close "//TRIM(f))
    CALL rttov_put_lun (file_id)

    CATCH
  END SUBROUTINE

  SUBROUTINE ppmvdry2ppmvwet(prof)
    TYPE(rttov_profile), INTENT(INOUT) :: prof

    ! Convert q first
    prof%q =  prof%q / (1._jprb + 1.E-06_jprb * prof%q)
    prof%s2m%q =  prof%s2m%q / (1._jprb + 1.E-06_jprb * prof%s2m%q)

    ! q is now ppmv wet
    IF (ASSOCIATED(prof%o3)) THEN
      prof%o3 = prof%o3 * (1._jprb - 1.E-06_jprb * prof%q)
      prof%s2m%o = prof%s2m%o * (1._jprb - 1.E-06_jprb * prof%s2m%q)
    ENDIF
    IF (ASSOCIATED(prof%co2)) THEN
      prof%co2 = prof%co2 * (1._jprb - 1.E-06_jprb * prof%q)
    ENDIF
    IF (ASSOCIATED(prof%co)) THEN
      prof%co = prof%co * (1._jprb - 1.E-06_jprb * prof%q)
    ENDIF
    IF (ASSOCIATED(prof%ch4)) THEN
      prof%ch4 = prof%ch4 * (1._jprb - 1.E-06_jprb * prof%q)
    ENDIF
    IF (ASSOCIATED(prof%so2)) THEN
      prof%so2 = prof%so2 * (1._jprb - 1.E-06_jprb * prof%q)
    ENDIF
    IF (ASSOCIATED(prof%n2o)) THEN
      prof%n2o = prof%n2o * (1._jprb - 1.E-06_jprb * prof%q)
    ENDIF
  END SUBROUTINE

  SUBROUTINE ppmvdry2kgkgwet(prof)
    TYPE(rttov_profile), INTENT(INOUT) :: prof

    IF (ASSOCIATED(prof%o3)) THEN
      prof%o3 = gas_mass(gas_id_ozone) * prof%o3 / (Mair * 1.E06_jprb + gas_mass(gas_id_watervapour) * prof%q)
      prof%s2m%o = gas_mass(gas_id_ozone) * prof%s2m%o / (Mair * 1.E06_jprb + gas_mass(gas_id_watervapour) * prof%s2m%q)
    ENDIF
    IF (ASSOCIATED(prof%co2)) THEN
      prof%co2 = gas_mass(gas_id_co2) * prof%co2 / (Mair * 1.E06_jprb + gas_mass(gas_id_watervapour) * prof%q)
    ENDIF
    IF (ASSOCIATED(prof%co)) THEN
      prof%co = gas_mass(gas_id_co) * prof%co / (Mair * 1.E06_jprb + gas_mass(gas_id_watervapour) * prof%q)
    ENDIF
    IF (ASSOCIATED(prof%ch4)) THEN
      prof%ch4 = gas_mass(gas_id_ch4) * prof%ch4 / (Mair * 1.E06_jprb + gas_mass(gas_id_watervapour) * prof%q)
    ENDIF
    IF (ASSOCIATED(prof%so2)) THEN
      prof%so2 = gas_mass(gas_id_so2) * prof%so2 / (Mair * 1.E06_jprb + gas_mass(gas_id_watervapour) * prof%q)
    ENDIF
    IF (ASSOCIATED(prof%n2o)) THEN
      prof%n2o = gas_mass(gas_id_n2o) * prof%n2o / (Mair * 1.E06_jprb + gas_mass(gas_id_watervapour) * prof%q)
    ENDIF

    ! Convert q last
    prof%q = gas_mass(gas_id_watervapour) * prof%q / (Mair * 1.E06_jprb  + gas_mass(gas_id_watervapour) * prof%q)
    prof%s2m%q = gas_mass(gas_id_watervapour) * prof%s2m%q / (Mair * 1.E06_jprb  + gas_mass(gas_id_watervapour) * prof%s2m%q)

  END SUBROUTINE

  SUBROUTINE ppmvwet2ppmvdry(prof)
    TYPE(rttov_profile), INTENT(INOUT) :: prof

    ! q is ppmv wet
    IF (ASSOCIATED(prof%o3)) THEN
      prof%o3 = prof%o3 / (1._jprb - 1.E-06_jprb * prof%q)
      prof%s2m%o = prof%s2m%o / (1._jprb - 1.E-06_jprb * prof%s2m%q)
    ENDIF
    IF (ASSOCIATED(prof%co2)) THEN
      prof%co2 = prof%co2 / (1._jprb - 1.E-06_jprb * prof%q)
    ENDIF
    IF (ASSOCIATED(prof%co)) THEN
      prof%co = prof%co / (1._jprb - 1.E-06_jprb * prof%q)
    ENDIF
    IF (ASSOCIATED(prof%ch4)) THEN
      prof%ch4 = prof%ch4 / (1._jprb - 1.E-06_jprb * prof%q)
    ENDIF
    IF (ASSOCIATED(prof%so2)) THEN
      prof%so2 = prof%so2 / (1._jprb - 1.E-06_jprb * prof%q)
    ENDIF
    IF (ASSOCIATED(prof%n2o)) THEN
      prof%n2o = prof%n2o / (1._jprb - 1.E-06_jprb * prof%q)
    ENDIF

    ! Convert q last
    prof%q =  prof%q / (1._jprb - 1.E-06_jprb * prof%q)
    prof%s2m%q =  prof%s2m%q / (1._jprb - 1.E-06_jprb * prof%s2m%q)

  END SUBROUTINE

  SUBROUTINE ppmvwet2kgkgwet(prof)
    TYPE(rttov_profile), INTENT(INOUT) :: prof

    CALL ppmvwet2ppmvdry(prof)
    CALL ppmvdry2kgkgwet(prof)

  END SUBROUTINE

  SUBROUTINE kgkgwet2ppmvdry(prof)
    TYPE(rttov_profile), INTENT(INOUT) :: prof

    IF (ASSOCIATED(prof%o3)) THEN
      prof%o3 = (1.E06_jprb * Mair / gas_mass(gas_id_ozone)) * prof%o3 / (1._jprb - prof%q)
      prof%s2m%o = (1.E06_jprb * Mair / gas_mass(gas_id_ozone)) * prof%s2m%o / (1._jprb - prof%s2m%q)
    ENDIF
    IF (ASSOCIATED(prof%co2)) THEN
      prof%co2 = (1.E06_jprb * Mair / gas_mass(gas_id_co2)) * prof%co2 / (1._jprb - prof%q)
    ENDIF
    IF (ASSOCIATED(prof%co)) THEN
      prof%co = (1.E06_jprb * Mair / gas_mass(gas_id_co)) * prof%co / (1._jprb - prof%q)
    ENDIF
    IF (ASSOCIATED(prof%ch4)) THEN
      prof%ch4 = (1.E06_jprb * Mair / gas_mass(gas_id_ch4)) * prof%ch4 / (1._jprb - prof%q)
    ENDIF
    IF (ASSOCIATED(prof%so2)) THEN
      prof%so2 = (1.E06_jprb * Mair / gas_mass(gas_id_so2)) * prof%so2 / (1._jprb - prof%q)
    ENDIF
    IF (ASSOCIATED(prof%n2o)) THEN
      prof%n2o = (1.E06_jprb * Mair / gas_mass(gas_id_n2o)) * prof%n2o / (1._jprb - prof%q)
    ENDIF

    ! Convert q last
    prof%q = (1.E06_jprb * Mair / gas_mass(gas_id_watervapour)) * prof%q / (1._jprb - prof%q)
    prof%s2m%q = (1.E06_jprb * Mair / gas_mass(gas_id_watervapour)) * prof%s2m%q / (1._jprb - prof%s2m%q)

  END SUBROUTINE

  SUBROUTINE kgkgwet2ppmvwet(prof)
    TYPE(rttov_profile), INTENT(INOUT) :: prof

    CALL kgkgwet2ppmvdry(prof)
    CALL ppmvdry2ppmvwet(prof)

  END SUBROUTINE

END PROGRAM





