!
SUBROUTINE rttov_direct( &
            & errorstatus,    &
            & chanprof,       &
            & opts,           &
            & profiles,       &
            & coefs,          &
            & transmission,   &
            & radiancedata,   &
            & radiancedata2,  &
            & calcemis,       &
            & emissivity,     &
            & calcrefl,       &
            & reflectance,    &
            & aer_opt_param,  &
            & cld_opt_param,  &
            & traj,           &
            & traj_dyn,       &
            & traj_sta,       &
            & pccomp,         &
            & channels_rec,   &
            & lbl_check)
!
! Description:
! to compute multi-channel level to space transmittances,
! top of atmosphere and level to space radiances and brightness
! temperatures and optionally surface emissivities, for many
! profiles in a single call, for satellite
! infrared or microwave sensors. The code requires a coefficient file
! for each sensor for which simulated radiances are requested.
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
!    Copyright 2002, EUMETSAT, All Rights Reserved.
!
! Method: The methodology is described in the following:
!
! Eyre J.R. and H.M. Woolf  1988 Transmittance of atmospheric gases
! in the microwave region: a fast model. Applied Optics 27  3244-3249
!
! Eyre J.R. 1991 A fast radiative transfer model for satellite sounding
! systems.  ECMWF Research Dept. Tech. Memo. 176 (available from the
! librarian at ECMWF).
!
! Saunders R.W., M. Matricardi and P. Brunel 1999 An Improved Fast Radiative
! Transfer Model for Assimilation of Satellite Radiance Observations.
! QJRMS, 125, 1407-1425.
!
! Matricardi, M., F. Chevallier and S. Tjemkes 2001 An improved general
! fast radiative transfer model for the assimilation of radiance
! observations. ECMWF Research Dept. Tech. Memo. 345
! (available from the librarian at ECMWF).
!
! Matricardi, M. 2003 RTIASI-4, a new version of the ECMWF fast radiative
! transfer model for the infrared atmospheric sounding interferometer.
! ECMWF Research Dept. Tech. Memo. 425 (available from the librarian at ECMWF)
!
! Rochon Y.J., L. Garand, D.S. Turner and S. Polavarapu Jacobian mapping
! between  vertical coordinate systems in data assimilation (submitted QJRMS
! June 2006)
!
! Matricardi, M. 2009: An Observation operator for the assimilation of
! principal component scores into a NWP system. Available from EUMETSAT
!
! Current Code Owner: SAF NWP
!
! History:
! Version   Date     Comment
! -------   ----     -------
!          13/8/92.  For version 2.
!                    ksat added to argument list; ssu included;
!                    internal changes to move big arrays from commons to
!                    arguments and to introduce taskcommons
!           8/7/97   added ozone and extended water vapour in control vector
!        01/05/2000  F90 code
!        21/08/2000  Interface to rtint changed to include pref (surface traj0%thermrefl).
!                    (Stephen English)
!        31/01/2001  More cloud computations. stored in radov (F. Chevallier)
!        6/2/2001    pgrody and knav etc arrays removed from call (R Saunders)
!        18/01/2002  Thread safe (D.Salmond)
!        01/12/2002  New F90 code with structures (P Brunel A Smith)
!        02/01/2003  More comments added (R Saunders)
!        24/01/2003  Error return code by input profile (P Brunel)
!                    Add WV Continuum and CO2 capability
!        02/06/2004  Change tests on id_comp_lvl == 7 by tests on fmv_model_ver (P. Brunel)
!        08/12/2005  Added surface humidity to lowest mean layer q (R Saunders)
!        16/01/2006  Marco Matricardi (ECMWF):
!              --    IASI capability added.
!              --    Variable trace gases added for IASI and AIRS.
!              --    Solar radiation added for IASI and AIRS
!              --    Altitude dependent local zenith angle added.
!              --    Linear in tau approximation for RT equation added.
!         1/07/2006  Marco Matricardi (ECMWF):
!              --    Parameterization of multiple scattering for aerosols
!                    and clouds added
!        22/01/2007  Removed polarisation indexing R. Saunders.
!        29/06/2007  Introduce interpolator (P.J.Rayer)
!              --    Profiles on USER levs -> COEF levs
!              --    Duplicate profaux and setgeometry (USER and COEF levs)
!              --    Predict atm/sol optical depths on COEF levs -> USER levs
!              --    Calculate transmittance and integrate RT on USER levs
!        22/08/2007  Remove Allocates (D Salmond)
!        11/10/2007  Move iaernum and iaertyp to profile_aux P.Marguinaud
!        26/09/2008  Nullify temp pointers; this is for the NEC
!                    under -Chopt. P. Marguinaud
!        03/10/2008  Fix bug in checking addsolar
!        20/01/2009  Deallocate profile memory if profile outside limits R Saunders
!        27/02/2009  Profile levels to include ToA. Distinguish between layer
!                    arrays  and level arrays - size, index labels, looping
!                    (P. Rayer)
!        03/11/2009  Transmittances on levels (A Geer)
!        02/12/2009  Introduced principal component capability. Marco Matricardi. ECMWF
!        17/06/2010  Introduced optional spacetop flag to zero opdeps at user's
!                    model-top in Zeeman channels (P Rayer)
!        05/07/2010  Remove addsolar flag from profiles structure (J Hocking)
!        14/10/2010  Remove rt8_mode (J Hocking)
!        18/10/2010  Add control on regression channels for PC calcs (P Brunel)
!        14/12/2010  Use traj0_sta%solar array to flag channels for which solar calculations
!                    should be performed (J Hocking)
!
! 2010/03 Code cleaning Pascal Brunel, Philippe Marguinaud
!
!
! Code Description:
!   Language:           Fortran 90.
!   Software Standards: "European Standards for Writing and
!     Documenting Exchangeable Fortran 90 Code".
! A user guide and technical documentation is available at
! http://www.metoffice.com/research/interproj/nwpsaf/rtm/index.html
!
! Declarations:
! Modules used:
! Imported Parameters:
!INTF_OFF
#include "throw.h"
!INTF_ON
! Imported Type Definitions:
  USE rttov_types, ONLY :   &
       & rttov_coefs,       &
       & rttov_pccomp,      &
       & profile_Type,      &
       & transmission_type, &
       & radiance_Type,     &
       & radiance2_Type,    &
       & rttov_options,     &
       & rttov_chanprof,    &
       & rttov_emissivity,  &
       & rttov_reflectance, &
       & rttov_opt_param,   &
       & rttov_traj,        &
       & rttov_traj_dyn,    &
       & rttov_traj_sta,    &
       & rttov_lbl_check
  USE parkind1, ONLY : jpim, jplm

!INTF_OFF

!#ifdef RTTOV_INTEL_MKL
!  USE mkl95_blas
!  USE mkl95_precision 
!#endif

  USE parkind1, ONLY : jprb
  USE rttov_const, ONLY :  &
       & sensor_id_mw, &
       & sensor_id_ir, &
       & sensor_id_hi, &
       & sensor_id_po, &
       & ncldtyp,      &
       & max_sol_zen,  &
       & surftype_sea
  USE yomhook, ONLY : LHOOK, DR_HOOK
#ifdef NECSX
use rttov_options_default_mod
#endif
!INTF_ON
  IMPLICIT NONE
!subroutine arguments:
  INTEGER(KIND=jpim)     , INTENT(OUT)                     :: errorstatus     ! return flag
  TYPE(profile_Type  )   , INTENT(IN)                      :: profiles(:)     ! Atmospheric profiles supplied on
                                                                              ! user levels (nprofiles)
  TYPE(rttov_chanprof)   , INTENT(IN)                      :: chanprof(:)     ! Profile/channel indices (nchanprof)
  TYPE(rttov_options )   , INTENT(IN)                      :: opts
  TYPE(rttov_coefs   )   , INTENT(IN)   , TARGET           :: coefs           ! It is necessary to have "Target"
                                                                              ! attribute here
  TYPE(transmission_type), INTENT(INOUT)                   :: transmission    ! transmittances
  TYPE(radiance_Type    ), INTENT(INOUT)                   :: radiancedata    ! radiances (mw/cm-1/ster/sq.m),
                                                                              ! BTs (degK) and reflectances (BRF)
  TYPE(radiance2_Type   ), INTENT(INOUT), OPTIONAL         :: radiancedata2
  LOGICAL(KIND=jplm)     , INTENT(IN)   , OPTIONAL         :: calcemis(size(chanprof))    ! switches for emis calcs
  TYPE(rttov_emissivity) , INTENT(INOUT), OPTIONAL         :: emissivity(size(chanprof))  ! surface emis
  LOGICAL(KIND=jplm)     , INTENT(IN)   , OPTIONAL         :: calcrefl(size(chanprof))    ! switches for refl calcs
  TYPE(rttov_reflectance), INTENT(INOUT), OPTIONAL         :: reflectance(size(chanprof)) ! surface refl
  TYPE(rttov_opt_param)  , INTENT(IN)   , OPTIONAL         :: aer_opt_param
  TYPE(rttov_opt_param)  , INTENT(IN)   , OPTIONAL         :: cld_opt_param
  TYPE(rttov_traj  )     , INTENT(INOUT), OPTIONAL, TARGET :: traj            ! Target is *NEEDED* here (see
                                                                              ! rttov_check_traj)
  TYPE(rttov_traj_dyn)   , INTENT(INOUT), OPTIONAL, TARGET :: traj_dyn
  TYPE(rttov_traj_sta)   , INTENT(INOUT), OPTIONAL, TARGET :: traj_sta
  TYPE(rttov_pccomp)     , INTENT(INOUT), OPTIONAL         :: pccomp
  INTEGER(KIND=jpim)     , INTENT(IN)   , OPTIONAL         :: channels_rec(:)
  TYPE(rttov_lbl_check)  , INTENT(IN)   , OPTIONAL         :: lbl_check
!INTF_END
#include "rttov_errorreport.intfb.h"
#include "rttov_cldstr.intfb.h"
#include "rttov_checkinput.intfb.h"
#include "rttov_profaux.intfb.h"
#include "rttov_setgeometry.intfb.h"
#include "rttov_setpredictors_7.intfb.h"
#include "rttov_setpredictors_8.intfb.h"
#include "rttov_setpredictors_9.intfb.h"
#include "rttov_setpredictors_9_solar.intfb.h"
#include "rttov_opdpscattir.intfb.h"
#include "rttov_fresnel.intfb.h"
#include "rttov_opdep.intfb.h"
#include "rttov_opdep_9.intfb.h"
#include "rttov_opdep_9_solar.intfb.h"
#include "rttov_transmit.intfb.h"
#include "rttov_transmit_9_solar.intfb.h"
#include "rttov_calcemis_ir.intfb.h"
#include "rttov_calcemis_mw.intfb.h"
#include "rttov_calcsurfrefl.intfb.h"
#include "rttov_integrate.intfb.h"
#include "rttov_intavg_chan.intfb.h"
#include "rttov_intavg_prof.intfb.h"
#include "rttov_refsun.intfb.h"
#include "rttov_check_traj.intfb.h"
#include "rttov_calc_solar_spec_esd.intfb.h"
#include "rttov_init_prof.intfb.h"
#include "rttov_init_raytracing.intfb.h"
#include "rttov_reconstruct.intfb.h"
#include "rttov_pcscores.intfb.h"
#include "rttov_calcbt_pc.intfb.h"
#include "rttov_copy_raytracing.intfb.h"
#include "rttov_copy_prof.intfb.h"
#include "rttov_copy_aux_prof.intfb.h"
#include "rttov_copy_opdp_path.intfb.h"
#include "rttov_alloc_traj_dyn.intfb.h"
#include "rttov_alloc_traj_sta.intfb.h"
#include "rttov_checkpcchan.intfb.h"
#include "rttov_nlte_bias_correction.intfb.h"
#include "rttov_calcbt.intfb.h"
#include "rttov_calcsatrefl.intfb.h"

!local variables:
  INTEGER(KIND=jpim)               :: i, j, prof, chan                                      ! loop index
  INTEGER(KIND=jpim)               :: nlevels
  LOGICAL(KIND=jplm) :: addcosmic! switch for adding temp of cosmic background

  TYPE(rttov_options)              :: opts_COEF
!
  TYPE(rttov_traj), TARGET  :: traj1
  TYPE(rttov_traj), POINTER :: traj0
  TYPE(rttov_traj_dyn), TARGET  :: traj1_dyn
  TYPE(rttov_traj_dyn), POINTER :: traj0_dyn
  TYPE(rttov_traj_sta), TARGET  :: traj1_sta
  TYPE(rttov_traj_sta), POINTER :: traj0_sta
  LOGICAL(KIND=jplm) :: ltraj_dyn_dealloc
  LOGICAL(KIND=jplm) :: ltraj_sta_dealloc
  INTEGER(KIND=jpim) :: nprofiles                    ! Number of profiles
  INTEGER(KIND=jpim) :: nchannels                    ! Number of radiances computed (channels used * profiles)
  INTEGER(KIND=jpim) :: npcscores
  INTEGER(KIND=jpim) :: ERR

  REAL(KIND=JPRB)     :: ZHOOK_HANDLE

!- End of header ------------------------------------------------------

  TRY
!-------------
!0. initialize
!-------------
!#ifdef RTTOV_INTEL_MKL
!  INTEGER(jpim) :: oldmode
!  INCLUDE 'mkl_vml.f90'
!  oldmode = vmlsetmode(VML_HA)
!#endif


  IF (LHOOK) CALL DR_HOOK('RTTOV_DIRECT', 0_jpim, ZHOOK_HANDLE)
! Compiler workaround. REK (11-Apr-2012)
#ifdef NECSX
  call rttov_options_default(opts_COEF)
#endif
  nprofiles                 = size(profiles)
  nchannels                 = size(chanprof)
  nlevels                   = profiles(1)%nlevels
  opts_COEF                 = opts
  opts_COEF%rt_ir%addclouds = .FALSE._jplm
  opts_COEF%rt_ir%addaerosl = .FALSE._jplm
  errorstatus               = errorstatus_success

  ltraj_dyn_dealloc   = .FALSE.
  ltraj_sta_dealloc   = .FALSE.
  NULLIFY (traj0, traj0_dyn, traj0_sta)

  IF (opts%rt_ir%user_aer_opt_param .AND. .NOT. PRESENT(aer_opt_param)) THEN
    err = errorstatus_fatal
    THROWM(err.ne.0, "if opts%rt_ir%user_aer_opt_param is TRUE then aer_opt_param is mandatory")
  ENDIF

  IF (opts%rt_ir%user_cld_opt_param .AND. .NOT. PRESENT(cld_opt_param)) THEN
    err = errorstatus_fatal
    THROWM(err.ne.0, "if opts%rt_ir%user_cld_opt_param is TRUE then cld_opt_param is mandatory")
  ENDIF

  IF (MAXVAL(chanprof(:)%chan) > coefs%coef%fmv_chn) THEN
    err = errorstatus_fatal
    THROWM(err.ne.0, "Channel index out of range for coefficients")
  ENDIF

  IF (opts%rt_ir%pc%addpc) THEN
    npcscores = size(pccomp%pcscores)

    Call rttov_checkpcchan( & 
       & nprofiles,         &
       & nchannels,         &
       & opts,              &
       & chanprof,          &
       & coefs,             &
       & ERR                )
    THROWM( ERR .NE. 0 , "rttov_checkpcchan fatal error")
  ENDIF

  CALL rttov_check_traj( &
        & ERR,           &
        & nprofiles,     &
        & nchannels,     &
        & opts,          &
        & nlevels,       &
        & coefs,         &
        & 1_jpim,        &
        & traj0 = traj0, &
        & traj1 = traj1, &
        & traj2 = traj)
  THROWM( ERR .NE. 0 , "rttov_check_traj fatal error")

  IF (Present (traj_sta)) THEN
    traj0_sta => traj_sta
  ELSE
    traj0_sta => traj1_sta
  ENDIF
  ltraj_sta_dealloc = .not. Present(traj_sta)

  CALL rttov_alloc_traj_sta (err, traj0_sta, opts, coefs%coef, nlevels, nchannels, nprofiles, &
                            & 1_jpim, npcscores, channels_rec)
  THROW(err.ne.0)

!----------------------------------------------------------------------------------
! Determine whether thermal and/or solar calculations are required for each channel
!----------------------------------------------------------------------------------

! Set flags to indicate if thermal and/or solar calculations should be performed for each channel.
! If RTTOV is called for solar-only channels, but addsolar is FALSE, the resulting radiances will be zero.

  traj0_sta%thermal(:) = .TRUE._jplm
  traj0_sta%solar(:)   = .FALSE._jplm

  traj0_sta%dothermal  = .TRUE._jplm
  traj0_sta%dosolar    = .FALSE._jplm

  ! Turn off thermal calculations for any pure-solar channels
  IF (ASSOCIATED(coefs%coef%ss_val_chn)) THEN
    DO j = 1, nchannels
      chan = chanprof(j)%chan

      IF ((coefs%coef%ss_val_chn(chan) == 2_jpim)) THEN
        traj0_sta%thermal(j) = .FALSE.
      ENDIF
    ENDDO
  ENDIF

  IF (.NOT. ANY(traj0_sta%thermal(:))) traj0_sta%dothermal = .FALSE._jplm

  IF (opts%rt_ir%addsolar) THEN ! If addsolar is FALSE, no solar calculations will be done at all

    IF ((coefs%coef%id_sensor == sensor_id_ir .OR. coefs%coef%id_sensor == sensor_id_hi) .AND. &
         coefs%coef%fmv_model_ver == 9) THEN

      IF (ASSOCIATED(coefs%coef%ss_val_chn)) THEN
        DO j = 1, nchannels
          prof = chanprof(j)%prof
          chan = chanprof(j)%chan

          IF (profiles(prof)%sunzenangle >= 0.0_jprb .AND. &
              profiles(prof)%sunzenangle < max_sol_zen) THEN

            ! ss_val_chn = 0 => thermal-only
            ! ss_val_chn = 1 => thermal + solar
            ! ss_val_chn = 2 => solar-only
            IF ((coefs%coef%ss_val_chn(chan) > 0_jpim)) THEN
              traj0_sta%solar(j) = .TRUE._jplm
            ENDIF

          ENDIF
        ENDDO
      ENDIF

      IF (ANY(traj0_sta%solar(:))) THEN
        traj0_sta%dosolar   = .TRUE._jplm
      ENDIF

    ENDIF
  ENDIF

  IF (traj0_sta%dothermal .AND. .NOT. (PRESENT(calcemis) .AND. PRESENT(emissivity))) THEN
    err = errorstatus_fatal
    THROWM(err.ne.0, "calcemis and emissivity parameters required")
  END IF
  IF (traj0_sta%dosolar .AND. .NOT. (PRESENT(calcrefl) .AND. PRESENT(reflectance))) THEN
    err = errorstatus_fatal
    THROWM(err.ne.0, "calcrefl and reflectance parameters required")
  END IF

  IF (traj0_sta%dosolar) CALL rttov_calc_solar_spec_esd(coefs%coef, chanprof, profiles, traj0_sta%solar_spec_esd)


  ! Determine whether Lambertian option should be switched on for each channel

  traj0_sta%do_lambertian(:) = .FALSE.
  IF (PRESENT(calcemis)) THEN
    IF (coefs%coef%id_sensor == sensor_id_mw .OR. coefs%coef%id_sensor == sensor_id_po) THEN
      IF (opts%rt_mw%do_lambertian) THEN
        DO i = 1, nchannels
          traj0_sta%do_lambertian(i) = profiles(chanprof(i)%prof)%skin%surftype /= surftype_sea .OR. .NOT. calcemis(i)
        END DO
      END IF
    END IF
  END IF

!-----------------------------------------------------------------------
!1. interpolator first call - input profiles from USER levs to COEF levs
!-----------------------------------------------------------------------

  CALL rttov_init_prof(traj0%profiles_COEF, p = coefs%coef%ref_prfl_p)

  IF (opts%interpolation%addinterp) THEN
! set up profile variables for interpolation
! easy extension to more trace following gas id codes in rttov_const
!    nvar=ngases_max
! add more trace gases here if appropriate
    CALL rttov_intavg_prof( &
          & opts,                           &
          & nlevels,                        &
          & coefs%coef%nlevels,             &
          & profiles,                       &
          & traj0%profiles_COEF,            &
          & coefs%coef) !inout  target variables
  ELSE
    CALL rttov_copy_prof( &
          & traj0%profiles_COEF,  &
          & profiles,             &
          & larray = .TRUE._jplm, &
          & lscalar = .FALSE._jplm)
  ENDIF

  CALL rttov_copy_prof( &
        & traj0%profiles_COEF,   &
        & profiles,              &
        & larray = .FALSE._jplm, &
        & lscalar = .TRUE._jplm)
  CALL rttov_init_raytracing(traj0%raytracing)

!------------------------------------------------------------------
!2. check input data is within suitable physical limits - COEF levs
!------------------------------------------------------------------

  IF (opts%config%do_checkinput) THEN

    IF (opts%config%apply_reg_limits) THEN
      CALL rttov_copy_prof (traj0_sta%profiles_coef_ref, traj0%profiles_coef)
    ENDIF

    CALL rttov_checkinput( &
           & opts,                   &
           & traj0%profiles_COEF,    &
           & coefs%coef,             &
           & coefs%coef_pccomp,      &
           & err)
    THROW(err.eq.errorstatus_fatal)
  ENDIF


!------------------------------------------------------------------------
!3. determine cloud top, surface levels, ice cloud parameters
!------------------------------------------------------------------------

!3.2 COEF levs
!-------------

  CALL rttov_profaux( &
    & opts_COEF,           &
    & traj0%profiles_COEF, &
    & coefs%coef,          &
    & traj0%aux_prof_COEF, &
    on_coef_levels = (coefs%coef%fmv_model_ver == 7))

!3.1 USER levs
!-------------
  IF (opts%interpolation%addinterp .OR. opts%rt_ir%addclouds) THEN
    CALL rttov_profaux( &
      & opts,           &
      & profiles,       &
      & coefs%coef,     &
      & traj0%aux_prof, on_coef_levels = .FALSE.) 
  ELSE
    CALL rttov_copy_aux_prof(traj0%aux_prof, traj0%aux_prof_COEF)
  ENDIF

!------------------------------------------------------------------------
!4. set up common geometric variables for the RT integration
!------------------------------------------------------------------------

!4.2 COEF levs
!-------------
  CALL rttov_setgeometry( &
    & opts,                  &
    & traj0%profiles_COEF,   &
    & traj0%aux_prof_COEF,   &
    & coefs%coef,            &
    & traj0_sta%angles_COEF, &
    & traj0%raytracing_COEF)

!4.1 USER levs
!-------------
  IF (opts%interpolation%addinterp) THEN
    CALL rttov_setgeometry( &
      & opts,             &
      & profiles,         &
      & traj0%aux_prof,   &
      & coefs%coef,       &
      & traj0_sta%angles, &
      & traj0%raytracing)
  ELSE
    traj0_sta%angles = traj0_sta%angles_COEF
    CALL rttov_copy_raytracing(traj0%raytracing, traj0%raytracing_COEF)
  ENDIF


  IF (Present (lbl_check)) THEN
!
! For lbl checks, we may want to test in a plane geometry
!
    IF( lbl_check%plane_geometry ) THEN
      DO i = 1, nprofiles
        traj0%raytracing%PATHSAT(:,i) = traj0_sta%angles(i)%seczen
        traj0%raytracing%zasat(:,i)   = traj0_sta%angles(i)%sinview
      ENDDO
      traj0%raytracing%PATHSAT_SQRT  = SQRT(traj0%raytracing%PATHSAT)
      traj0%raytracing%PATHSAT_RSQRT = 1.0_JPRB/traj0%raytracing%PATHSAT_SQRT
      
      DO i = 1, nprofiles
        traj0%raytracing_COEF%PATHSAT(:,i) = traj0_sta%angles_COEF(i)%seczen
        traj0%raytracing_COEF%zasat(:,i)   = traj0_sta%angles_COEF(i)%sinview
      ENDDO
      traj0%raytracing_COEF%PATHSAT_SQRT  = SQRT(traj0%raytracing_COEF%PATHSAT)
      traj0%raytracing_COEF%PATHSAT_RSQRT = 1.0_JPRB/traj0%raytracing_COEF%PATHSAT_SQRT
    ENDIF
    
    IF (traj0_sta%dosolar) THEN
      DO i = 1, nprofiles
        traj0%raytracing%zasun(:,i)   = traj0_sta%angles(i)%sinzen_sun
        traj0%raytracing%PATHSUN(:,i) = &
          & 1.0_JPRB/SQRT(1.0_JPRB - traj0_sta%angles(i)%sinzen_sun**2_JPIM)
      ENDDO

      DO i = 1, nprofiles
        traj0%raytracing_COEF%zasun(:,i)   = traj0_sta%angles_COEF(i)%sinzen_sun
        traj0%raytracing%PATHSUN(:,i) = &
          & 1.0_JPRB/SQRT(1.0_JPRB - traj0_sta%angles(i)%sinzen_sun**2_JPIM)

      ENDDO
    ENDIF
    
  ENDIF

!---------------------------------------------------
!5. calculate atm/sol predictors - atm/sol COEF levs
!---------------------------------------------------

  IF (coefs%coef%fmv_model_ver == 7) THEN
    CALL rttov_setpredictors_7( &
          & opts,                   &
          & traj0%profiles_COEF,    &
          & traj0_sta%angles_COEF,  &
          & coefs%coef,             &
          & traj0%aux_prof_COEF,    &
          & traj0%predictors,       &
          & traj0%predictors%path1, &
          & traj0%raytracing_COEF)! inout  (in because of mem allocation)
  ELSE IF (coefs%coef%fmv_model_ver == 8) THEN
    CALL rttov_setpredictors_8( &
          & opts,                   &
          & traj0%profiles_COEF,    &
          & traj0_sta%angles_COEF,  &
          & coefs%coef,             &
          & traj0%aux_prof_COEF,    &
          & traj0%predictors,       &
          & traj0%predictors%path1, &
          & traj0%raytracing_COEF)! inout  (in because of mem allocation)
  ELSE IF (coefs%coef%fmv_model_ver == 9) THEN
    IF (traj0_sta%dothermal) THEN
      CALL rttov_setpredictors_9( &
            & opts,                   &
            & traj0%profiles_COEF,    &
            & traj0_sta%angles_COEF,  &
            & coefs%coef_pccomp,      &
            & coefs%coef,             &
            & traj0%predictors,       &
            & traj0%predictors%path1, &
            & traj0%raytracing_COEF)! inout  (in because of mem allocation)
    ENDIF
    IF (traj0_sta%dosolar) THEN
      CALL rttov_setpredictors_9_solar( &
            & opts,                   &
            & traj0%profiles_COEF,    &
            & coefs%coef,             &
            & traj0%predictors%path2, &
            & traj0%raytracing_COEF)
    ENDIF
  ELSE
    err = errorstatus_fatal
    THROWM( ERR .NE. 0 , "Unexpected RTTOV compatibility version number")
  ENDIF

!  End Do ! Profile loop
!--------------------------------------------------------------------
!6. predict atmospheric and solar optical depths - atm/sol COEF levs
!--------------------------------------------------------------------

  IF (coefs%coef%fmv_model_ver == 9) THEN
    IF (traj0_sta%dothermal) THEN
      ! Calculate thermal path1 optical depths for all thermal channels
      CALL rttov_opdep_9( &
            & coefs%coef%nlayers,     &
            & chanprof,               &
            & traj0_sta%thermal,      &
            & traj0%predictors,       &
            & traj0%predictors%path1, &
            & traj0%aux_prof_COEF,    &
            & coefs%coef,             &
            & coefs%coef%thermal,     &
            & traj0%opdp_path_COEF%atm_level,   &
            & traj0_sta%thermal_path1%opdp_ref_COEF)
    ENDIF
    IF (traj0_sta%dosolar) THEN
      ! Calculate solar path2 optical depths for all solar channels
      CALL rttov_opdep_9_solar( &
            & coefs%coef%nlayers,     &
            & chanprof,               &
            & traj0_sta%solar,        &
            & traj0%predictors%path2, &
            & coefs%coef,             &
            & coefs%coef%solar,       &
            & traj0%opdp_path_COEF,   &
            & traj0_sta%solar_path2%opdp_ref_COEF)
    ENDIF
  ELSE
    CALL rttov_opdep( &
          & coefs%coef%nlayers,     &
          & chanprof,               &
          & traj0%predictors,       &
          & traj0%predictors%path1, &
          & traj0%aux_prof_COEF,    &
          & coefs%coef,             &
          & coefs%coef%thermal,     &
          & traj0%opdp_path_COEF,   &
          & traj0_sta%thermal_path1%opdp_ref_COEF)
  ENDIF

!--------------------------------------------------------------------------
!7. interpolator second  call - optical depths from COEF levs to USER levs
!--------------------------------------------------------------------------

  IF (opts%interpolation%addinterp) THEN
    CALL rttov_intavg_chan( &
          & opts,                           &
          & traj0_sta%thermal,              &
          & traj0_sta%solar,                &
          & coefs%coef%nlevels,             &
          & nlevels,                        &
          & chanprof,                       &
          & traj0%profiles_COEF,            &
          & profiles,                       &
          & traj0%opdp_path_COEF,           &
          & traj0%opdp_path)
  ELSE
    CALL rttov_copy_opdp_path(opts, traj0%opdp_path, traj0%opdp_path_COEF)
  ENDIF

  IF (opts%interpolation%spacetop) THEN
    traj0%opdp_path%atm_level(1,:) = 0._jprb
    IF (opts%rt_ir%addsolar) THEN
      traj0%opdp_path%sun_level_path2(1,:) = 0._jprb
    ENDIF
  ENDIF

   !
   ! This is for coefficient testing; we replace the optical depths
   ! with those from the line-by-line convoluated with ISRF
   !

  IF (Present (lbl_check)) THEN
    IF (Associated (lbl_check%atm_layer)) THEN
      traj0%opdp_path%atm_level(1,:) = 0._jprb
      traj0%opdp_path%atm_level(2:,:) = lbl_check%atm_layer(:,:)
    ENDIF
  ENDIF


!--------------------------------------------------------------------
!8. If clouds are present,calculate the number of streams and
!   the cloud distribution  in each stream - remains on USER levs
!--------------------------------------------------------------------
  IF (Present (traj_dyn)) THEN
    traj0_dyn => traj_dyn
  ELSE
    traj0_dyn => traj1_dyn
  ENDIF
  ltraj_dyn_dealloc = .not. Present(traj_dyn)

  traj0_dyn%nstreams = 0_jpim

  IF (opts%rt_ir%addclouds) THEN
    CALL rttov_cldstr( &
          & opts,                        &
          & profiles,                    &
          & opts%rt_ir%cldstr_threshold, &
          & traj0%ircld,                 &
          & traj0_dyn%nstreams)
  ELSE
    traj0%ircld%XSTRCLR = 1._jprb
    traj0%ircld%NSTREAM = 0_jpim
  ENDIF

  CALL rttov_alloc_traj_dyn (err, traj0_dyn, opts, nchannels, profiles(1)%nlayers, &
                             traj0_dyn%nstreams, ncldtyp, 1_jpim)
  THROW(ERR .NE. 0)

!----------------------------------------------------------------------------
!9. Calculate optical depths of aerosols and/or clouds - USER levs
!----------------------------------------------------------------------------

  IF (opts%rt_ir%addaerosl .OR. opts%rt_ir%addclouds) THEN
    CALL rttov_opdpscattir( &
          & profiles(1)%nlayers,                    &
          & chanprof,                               &
          & opts,                                   &
          & traj0%aux_prof,                         &
          & profiles,                               &
          & aer_opt_param,                          &
          & cld_opt_param,                          &
          & traj0_sta%solar,                        &
          & coefs%coef,                             &
          & coefs%coef_scatt_ir,                    &
          & traj0%raytracing,                       &
          & traj0%transmission_scatt_ir,            &
          & traj0_dyn%transmission_scatt_ir_stream, &
          & coefs%optp,                             &
          & traj0%ircld)
  ENDIF

!----------------------------------------
!10. calculate transmittances - USER levs
!----------------------------------------

  IF (traj0_sta%dothermal) THEN
    ! Thermal path1 transmittances for all thermal channels
    CALL rttov_transmit( &
          & opts%rt_ir%addaerosl,                     &
          & opts%rt_ir%addclouds,                     &
          & traj0_sta%do_lambertian,                  &
          & profiles(1)%nlayers,                      &
          & chanprof,                                 &
          & traj0_sta%thermal,                        &
          & traj0%aux_prof,                           &
          & coefs%coef,                               &
          & traj0%ircld,                              &
          & traj0_sta%angles,                         &
          & traj0%opdp_path%atm_level,                &
          & traj0_sta%thermal_path1%od_level,         &
          & transmission%tau_levels,                  &
          & transmission%tau_total,                   &
          & traj0_dyn%transmission_aux,               &
          & traj0_dyn%transmission_aux%thermal_path1, &
          & traj0_dyn%transmission_scatt_ir_stream,   &
          & traj0_sta%thermal_path1%tau_ref,          &
          & traj0_sta%thermal_path1%tau_ref_surf,     &
          & traj0_sta%thermal_path1%tau_surf,         &
          & traj0_sta%thermal_path1%tau_level)
  ENDIF

  IF (traj0_sta%dosolar) THEN
    ! Solar path2 transmittances for all solar channels
    CALL rttov_transmit_9_solar( &
          & opts%rt_ir%addaerosl,                   &
          & opts%rt_ir%addclouds,                   &
          & profiles(1)%nlayers,                    &
          & chanprof,                               &
          & traj0_sta%solar,                        &
          & traj0%aux_prof,                         &
          & coefs%coef,                             &
          & traj0%raytracing,                       &
          & traj0%ircld,                            &
          & traj0%opdp_path,                        &
          & traj0_sta%solar_path2,                  &
          & traj0_sta%solar_path1,                  &
          & transmission,                           &
          & traj0_dyn%transmission_aux,             &
          & traj0_dyn%transmission_scatt_ir_stream)

  ENDIF

!-------------------------------------------------
!11. calculate channel emissivity values - SURFACE
!-------------------------------------------------

  IF (traj0_sta%dothermal) THEN
  
    WHERE (.NOT. calcemis)
      emissivity%emis_out = emissivity%emis_in
    ELSEWHERE
      emissivity%emis_out = 0._jprb
    ENDWHERE
  
    traj0%thermrefl = 1.0_jprb - emissivity%emis_out

    IF (ANY(calcemis) .OR. opts%rt_ir%pc%addpc) THEN
      ! Calculate surface emissivity and traj0%thermrefl for selected channels
  
      IF (coefs%coef%id_sensor == sensor_id_ir) THEN
        ! Infrared
        CALL rttov_calcemis_ir( &
              & profiles,             &
              & traj0_sta%angles,     &
              & coefs%coef,           &
              & opts%rt_ir%pc%addpc,  &
              & coefs%coef_pccomp,    &
              & traj0_sta%thermal,    &
              & chanprof,             &
              & calcemis,             &
              & emissivity%emis_out,  &
              & err)
        THROWM( ERR .NE. 0 , "calcemis_ir")
        traj0%thermrefl(:) = 1 - emissivity(:)%emis_out
        
      ELSE IF (coefs%coef%id_sensor == sensor_id_mw .OR. coefs%coef%id_sensor == sensor_id_po) THEN
        ! Microwave
        CALL rttov_calcemis_mw( &
              & opts,                          &
              & profiles,                      &
              & traj0_sta%angles,              &
              & coefs%coef,                    &
              & chanprof,                      &
              & traj0_dyn%transmission_aux,    &
              & calcemis,                      &
              & emissivity%emis_out,           &
              & traj0%thermrefl,            &
              & err)
        THROWM( ERR .NE. 0 , "calcemis_mw")
        
      ELSE
        ! Hi-res - separate from IR to match TL/AD/K 
        CALL rttov_calcemis_ir( &
              & profiles,             &
              & traj0_sta%angles,     &
              & coefs%coef,           &
              & opts%rt_ir%pc%addpc,  &
              & coefs%coef_pccomp,    &
              & traj0_sta%thermal,    &
              & chanprof,             &
              & calcemis,             &
              & emissivity%emis_out,  &
              & err)
        THROWM( ERR .NE. 0 , "hi-res calcemis_ir")
        traj0%thermrefl(:) = 1 - emissivity(:)%emis_out
        
      ENDIF
  
    ENDIF ! calcemis

  ELSE IF (PRESENT(emissivity)) THEN

    emissivity%emis_out = 0._jprb

  ENDIF ! dothermal


!-------------------------------------------------------
!12. Compute surface reflectance 
!-------------------------------------------------------

  IF (traj0_sta%dosolar) THEN
  
    WHERE (.NOT. calcrefl)
      reflectance%refl_out = reflectance%refl_in
    ELSEWHERE
      reflectance%refl_out = 0._jprb
    ENDWHERE

    IF (ANY(calcrefl)) THEN  

      CALL rttov_refsun( &
            & profiles,         &
            & coefs%coef,       &
            & traj0%aux_prof,   &
            & traj0%sunglint,   &
            & traj0%raytracing)

      CALL rttov_fresnel( &
            & chanprof,        &
            & profiles,        &
            & traj0_sta%solar, &
            & coefs%coef,      &
            & traj0%sunglint,  &
            & traj0%fresnrefl)

    ENDIF

    ! rttov_calcsurfrefl populates refl_norm(:) so is called regardless of calcrefl
    CALL rttov_calcsurfrefl(     &
          & coefs%coef,          &
          & profiles,            &
          & traj0%sunglint,      &
          & traj0%fresnrefl,     &
          & traj0_sta%solar,     &
          & chanprof,            &
          & traj0_sta%refl_norm, &
          & calcrefl,            &
          & emissivity,          &
          & reflectance%refl_out)
    THROWM( ERR .NE. 0 , "calcsurfrefl")

  ELSE IF (PRESENT(reflectance)) THEN

    reflectance%refl_out = 0._jprb

  ENDIF

!---------------------------------------------------------
!13. integrate the radiative transfer equation - USER levs
!---------------------------------------------------------
! for new modeltop - '% layer' renamed '% air' (use of 'layer' now misleading)

  addcosmic = (coefs%coef%id_sensor == sensor_id_mw .OR. coefs%coef%id_sensor == sensor_id_po)
  CALL rttov_integrate( &
        & addcosmic,                              &
        & opts,                                   &
        & traj0_dyn%nstreams,                     &
        & chanprof,                               &
        & emissivity,                             &
        & reflectance,                            &
        & traj0_sta%refl_norm,                    &
        & traj0%thermrefl,                        &
        & traj0_sta%do_lambertian,                &
        & traj0_sta%thermal,                      &
        & traj0_sta%dothermal,                    &
        & traj0_sta%solar,                        &
        & traj0_sta%dosolar,                      &
        & traj0_sta%solar_spec_esd,               &
        & traj0_dyn%transmission_aux,             &
        & traj0_dyn%transmission_scatt_ir_stream, &
        & profiles,                               &
        & traj0%aux_prof,                         &
        & coefs%coef,                             &
        & traj0%raytracing,                       &
        & traj0%ircld,                            &
        & radiancedata,                           &
        & radiancedata2,                          &
        & traj0_sta%auxrad,                       &
        & traj0_dyn%auxrad_stream)


!---------------------------------------------------------
! 14. Calculate output BTs/reflectances/PCscores
!---------------------------------------------------------

  IF (opts%rt_ir%pc%addpc) THEN
    CALL rttov_pcscores( &
          & opts,                        &
          & chanprof,                    &
          & traj0_sta%chanprof_pc,       &
          & pccomp,                      &
          & coefs%coef_pccomp,           &
          & radiancedata)

    IF (opts%rt_ir%pc%addradrec) THEN
      CALL rttov_reconstruct( &
            & opts,                        &
            & traj0_sta%chanprof_in,       &
            & traj0_sta%chanprof_pc,       &
            & pccomp,                      &
            & coefs%coef_pccomp)
    ENDIF
  ENDIF

! Do NLTE bias correction for hyperspectral instruments (not PC-RTTOV)
  IF (.NOT. opts%rt_ir%pc%addpc) THEN
    IF (coefs%coef%nltecoef) THEN
      IF (opts%rt_ir%do_nlte_correction .AND. &
          coefs%coef%id_sensor == sensor_id_hi) THEN
        CALL rttov_nlte_bias_correction(coefs%coef, profiles, traj0_sta%angles, chanprof, radiancedata)
      ENDIF
    ENDIF
  ENDIF

  IF (opts%rt_ir%pc%addpc) THEN

    IF (opts%rt_ir%pc%addradrec) &
      CALL rttov_calcbt_pc(traj0_sta%chanprof_in, coefs%coef_pccomp, pccomp)

  ELSE

    IF (traj0_sta%dothermal) THEN
      CALL rttov_calcbt(chanprof, coefs%coef, traj0_sta%thermal, radiancedata)
    ELSE
      radiancedata%bt_clear(:) = 0._jprb
      radiancedata%bt(:) = 0._jprb
    ENDIF
    IF (traj0_sta%dosolar) THEN
      CALL rttov_calcsatrefl(chanprof, profiles, traj0_sta%solar_spec_esd, traj0_sta%solar, radiancedata)
    ELSE
      radiancedata%refl_clear(:) = 0._jprb
      radiancedata%refl(:) = 0._jprb
    ENDIF
  ENDIF

!---------------------
!15. deallocate memory
!---------------------

  CALL cleanup()

  IF (LHOOK) CALL DR_HOOK('RTTOV_DIRECT', 1_jpim, ZHOOK_HANDLE)
  CATCH_C
  errorstatus = ERR
  IF (LHOOK) CALL DR_HOOK('RTTOV_DIRECT', 1_jpim, ZHOOK_HANDLE)

CONTAINS

  SUBROUTINE cleanup()
    INTEGER(KIND=jpim) :: error

    IF (ltraj_dyn_dealloc) THEN
      IF ( ASSOCIATED(traj0_dyn) ) THEN
        CALL rttov_alloc_traj_dyn (error, traj0_dyn, opts, nchannels, profiles(1)%nlayers, &
                                   traj0_dyn%nstreams, ncldtyp, 0_jpim)
      ENDIF
    ENDIF

    IF (ltraj_sta_dealloc) THEN
      IF ( ASSOCIATED(traj0_sta) ) THEN
        CALL rttov_alloc_traj_sta (error, traj0_sta, opts, coefs%coef, nlevels, nchannels, nprofiles, &
                                   0_jpim, npcscores, channels_rec)
      ENDIF
    ENDIF

    IF ( ASSOCIATED(traj0) ) THEN
      CALL rttov_check_traj( &
            & error,         &
            & nprofiles,     &
            & nchannels,     &
            & opts,          &
            & nlevels,       &
            & coefs,         &
            & 0_jpim,        &
            & traj0 = traj0, &
            & traj1 = traj1, &
            & traj2 = traj)
    ENDIF
  END SUBROUTINE cleanup

END SUBROUTINE rttov_direct
