!
SUBROUTINE rttov_transmit( &
            & addaerosl,                    &
            & addclouds,                    &
            & nlayers,                      &
            & chanprof,                     &
            & aux,                          &
            & coef,                         &
            & ircld,                        &
            & opdp_path,                    &
            & od_level,                     &
            & transmission,                 &
            & transmission_aux,             &
            & transmission_scatt_ir_stream, &
            & tau_ref,                      &
            & tau_ref_surf,                 &
            & tau_surf,                     &
            & tau_level)
!
! Description:
!  To calculate optical depths for a number of channels
!  and profiles from every pressure level to space.
! To interpolate optical depths on to levels of radiative transfer model
! (which, at present, entails only surface transmittance, as
! other optical depths are on *rt* levels) and to convert
! optical depths to transmittances.
!
! Code based on OPDEP and RTTAU from previous versions of RTTOV
! Only one profile per call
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
! Method:
!
! Current Code Owner: SAF NWP
!
! History:
! Version   Date     Comment
! -------   ----     -------
!  1.0    01/06/2005  Marco Matricardi (ECMWF):
!            --       New routine based on rttov_transmit.F90.
!                     Variable trace gases, CO2, N2O,CO and CH4
!                     have been introduced for AIRS and IASI
!  1.1    29/01/2007  Removed polarisation R Saunders
!  1.2    22/08/2007  Optimised (D Salmond)
!  1.3    04/06/2008  Fix od_frac and od_frac_ac calculation near surface level (PB PM)
!  1.4    27/02/2009  Profile levels to include ToA. Distinguish between
!                     layer arrays and level arrays - size, index
!                     labels, looping (P. Rayer)
!  1.5    03/11/2009  Transmittances on levels (A Geer)
!  1.6    08/03/2010  Missing levsurf assignment (N Bormann)
!
! 2010/03 Code cleaning Pascal Brunel, Philippe Marguinaud
!
!
! Code Description:
!   Language:           Fortran 90.
!   Software Standards: "European Standards for Writing and
!     Documenting Exchangeable Fortran 90 Code".
!
! Declarations:
! Modules used:
! Imported Parameters:
! Imported Type Definitions:
  USE rttov_types, ONLY :  &
       & rttov_chanprof,             &
       & rttov_coef,                 &
       & opdp_path_Type,             &
       & transmission_Type,          &
       & transmission_Type_aux,      &
       & transmission_scatt_ir_type, &
       & profile_aux,                &
       & ircld_type
  USE parkind1, ONLY : jpim, jprb, jplm
!INTF_OFF
  USE rttov_const, ONLY : sensor_id_hi, max_optical_depth
  USE yomhook, ONLY : LHOOK, DR_HOOK
!INTF_ON
  IMPLICIT NONE
!subroutine arguments:
  LOGICAL(KIND=jplm), INTENT(IN)    :: addaerosl
  LOGICAL(KIND=jplm), INTENT(IN)    :: addclouds
  INTEGER(KIND=jpim)              , INTENT(IN)    :: nlayers                                     ! Number of pressure levels
  TYPE(rttov_chanprof            ), INTENT(IN)    :: chanprof(:)                                 ! Channel indices
  TYPE(rttov_coef                ), INTENT(IN)    :: coef                                        ! Coefficients
  TYPE(opdp_path_Type            ), INTENT(INOUT) :: opdp_path
  TYPE(transmission_Type         ), INTENT(INOUT) :: transmission                                ! Transmittances and single-layer od
  TYPE(transmission_Type_aux     ), INTENT(INOUT) :: transmission_aux                            ! Transmittances and single-layer od
  TYPE(transmission_scatt_ir_type), INTENT(INOUT) :: transmission_scatt_ir_stream
  TYPE(profile_aux               ), INTENT(IN)    :: aux                                         ! auxillary profiles informations
  TYPE(ircld_type                ), INTENT(IN)    :: ircld
  REAL(KIND=jprb)                 , INTENT(OUT)   :: tau_ref     (nlayers + 1   , size(chanprof))
  REAL(KIND=jprb)                 , INTENT(OUT)   :: tau_ref_surf(size(chanprof)                )
  REAL(KIND=jprb)                 , INTENT(OUT)   :: od_level    (nlayers + 1   , size(chanprof))! sat to level optical depth
  REAL(KIND=jprb)                 , INTENT(OUT)   :: tau_level   (nlayers + 1   , size(chanprof))! sat to level transmittance
  REAL(KIND=jprb)                 , INTENT(OUT)   :: tau_surf    (size(chanprof)                )! sat to surfacetransmittance
!INTF_END
!local variables:
  REAL   (KIND=jprb) :: od_surf(size(chanprof))                                       ! sat to surface optical depth
  REAL   (KIND=jprb) :: od_surf_ac
  REAL   (KIND=jprb) :: od_frac       (size(chanprof)                )
  REAL   (KIND=jprb) :: od_singlelayer(nlayers       , size(chanprof))                ! sat to layer optical depth
  INTEGER(KIND=jpim) :: lev         , lay    , chan   , j, prof, ist, klevels, klayers! loop variables
  INTEGER(KIND=jpim) :: nlevels
! cloud liquid water local variables
  INTEGER(KIND=jpim) :: levsurf
  INTEGER(KIND=jpim) :: nchannels                                                     ! Number of radiances computed (channels used * profiles)
  REAL   (KIND=JPRB) :: ZHOOK_HANDLE
!- End of header --------------------------------------------------------
!--------------------------------------------------------------
!1. Assemble layer optical depths and convert to transmittances
!--------------------------------------------------------------
! - optical depths here are negative except for od_singlelayer
! - in rttov_opdep, already checked that value of opticaldepth is sensible
  IF (LHOOK) CALL DR_HOOK('RTTOV_TRANSMIT', 0_jpim, ZHOOK_HANDLE)
  nchannels = size(chanprof)
  nlevels   = nlayers + 1
! single layer optical depths local variable
  DO j = 1, nchannels
    DO lay = 1, nlayers
      od_singlelayer(lay, j) =  - (opdp_path%atm_level(lay + 1, j) - opdp_path%atm_level(lay, j))
    ENDDO
  ENDDO
! level to space optical depths - local variable
! Introduce klevels/layers to stop NEC compiler merging next 2 loops
  klevels = nlevels
  klayers = nlayers
! gamma correction of local variables
  DO j = 1, nchannels
    DO lev = 1, klevels
      od_level(lev, j) = opdp_path%atm_level(lev, j)
      od_level(lev, j) = coef%ff_gam(chanprof(j)%chan) * od_level(lev, j)
    ENDDO
    DO lay = 1, klayers
      od_singlelayer(lay, j) = coef%ff_gam(chanprof(j)%chan) * od_singlelayer(lay, j)
    ENDDO
  ENDDO
! On some computers when optical depth is too thick
! there is an underflow during the conversion in
! transmittances. In that case uncomment following line
! and the declaration statement of max_optical_depth
!cdir NODEP
!cdir COLLAPSE
  DO j = 1, nchannels
    DO lev = 1, nlevels
      od_level(lev, j)                = Max(od_level(lev, j),  - max_optical_depth)
      tau_level(lev, j)               = Exp(od_level(lev, j))
      tau_ref(lev, j)                 = tau_level(lev, j)
      transmission%tau_levels(lev, j) = tau_level(lev, j)
    ENDDO
  ENDDO
! On IBM suggest replace Exp above by vector version:
!    CALL VEXP(tau_level,od_level,nlevels*nchannels)
  IF (coef%id_sensor == sensor_id_hi .AND. coef%fmv_model_ver >= 9) THEN
    DO j = 1, nchannels
      chan = chanprof(j)%chan
      IF (coef%tt_val_chn(chan) == 1) THEN
        DO lev = 1, nlevels
          IF (tau_level(lev, j) < coef%tt_a0(chan)) THEN
            tau_level(lev, j)               = coef%tt_a1(chan)
            transmission%tau_levels(lev, j) = tau_level(lev, j)
          ENDIF
        ENDDO
      ENDIF
    ENDDO
  ENDIF
!---------------------------------------------------------------------------------------
!2. Compute optical depth and transmittance at surface
!---------------------------------------------------------------------------------------
  DO j = 1, nchannels
    prof       = chanprof(j)%prof
! as defined in rttov_profaux
    levsurf    = aux%s(prof)%nearestlev_surf
! layer above this
! NB all od_level -ve
! if surface below nlevels, pfraction -ve
    od_surf(j) = od_level(levsurf, j) + aux%s(prof)%pfraction_surf * (od_level(levsurf - 1, j) - od_level(levsurf, j))
    IF (aux%s(prof)%pfraction_surf >= 0._jprb) THEN
      od_frac(j) = od_surf(j) - od_level(levsurf - 1, j)
    ELSE
      od_frac(j) = od_surf(j) - od_level(levsurf, j)
    ENDIF
    tau_surf(j)     = Exp(od_surf(j))
    tau_ref_surf(j) = tau_surf(j)
  ENDDO
  IF (coef%id_sensor == sensor_id_hi .AND. coef%fmv_model_ver >= 9) THEN
    DO j = 1, nchannels
      chan = chanprof(j)%chan
      IF (coef%tt_val_chn(chan) == 1) THEN
        IF (tau_surf(j) < coef%tt_a0(chan)) THEN
          tau_surf(j) = coef%tt_a1(chan)
        ENDIF
      ENDIF
    ENDDO
  ENDIF
!---Loop over the streams-----------------------------------------------------------------
  IF (addaerosl .OR. addclouds) THEN
    DO j = 1, nchannels
      prof = chanprof(j)%prof
      levsurf    = aux%s(prof)%nearestlev_surf
! recall previous local definition of laysurf
! all arrays here based on layers, not levels
      DO ist = 0, ircld%nstream(prof)
        od_surf_ac = transmission_scatt_ir_stream%opdpac(ist, j, levsurf) + aux%s(prof)%pfraction_surf * (     &
          & transmission_scatt_ir_stream%opdpac(ist, j, levsurf - 1) - transmission_scatt_ir_stream%opdpac(ist, j, levsurf))
        IF (aux%s(prof)%pfraction_surf >= 0._jprb) THEN
          transmission_aux%od_frac_ac(ist, j) = od_surf_ac - transmission_scatt_ir_stream%opdpac(ist, j, levsurf - 1)
        ELSE
          transmission_aux%od_frac_ac(ist, j) = od_surf_ac - transmission_scatt_ir_stream%opdpac(ist, j, levsurf)
        ENDIF
        transmission_aux%tau_surf_ac(ist, j)     = Exp( - od_surf_ac)
        transmission_aux%tau_ref_surf_ac(ist, j) = transmission_aux%tau_surf_ac(ist, j)
        transmission_aux%od_frac_t(ist, j)       =  - od_frac(j) + transmission_aux%od_frac_ac(ist, j)
        IF (tau_surf(j) >= 0) THEN
          transmission_aux%tau_surf_t(ist, j) = tau_surf(j) * transmission_aux%tau_surf_ac(ist, j)
        ELSE
          transmission_aux%tau_surf_t(ist, j) = tau_surf(j)
        ENDIF
        transmission_aux%tau_ref_surf_t(ist, j) = transmission_aux%tau_surf_t(ist, j)
      ENDDO
    ENDDO
  ENDIF
!-----------------------------------------------------------------------------------------
!---------------------------------------------------------------------------------------
!3. Store transmittances for other streams and single stream for o/p
!---------------------------------------------------------------------------------------
  IF (addaerosl .OR. addclouds) THEN
    DO j = 1, nchannels
      transmission%tau_total(j) = transmission_aux%tau_surf_t(0, j)
    ENDDO
    DO j = 1, nchannels
      prof = chanprof(j)%prof! Profile index
      DO ist = 0, ircld%nstream(prof)
        DO lev = 1, nlevels
          IF (tau_level(lev, j) >= 0) THEN
            transmission_aux%tau_level(lev, ist, j) =      &
              & tau_level(lev, j) * exp( - transmission_scatt_ir_stream%opdpac(ist, j, lev))
          ELSE
            transmission_aux%tau_level(lev, ist, j) = tau_level(lev, j)
            transmission_aux%od_level(lev, ist, j)  = od_level(lev, j)
          ENDIF
        ENDDO
        DO lay = 1, nlayers
          transmission_aux%od_singlelayer(lay, ist, j) =      &
            & od_singlelayer(lay, j) + transmission_scatt_ir_stream%opdpacl(ist, j, lay)
        ENDDO
      ENDDO
      DO ist = 0, ircld%nstream(prof)
        transmission_aux%od_sfrac(ist, j) = transmission_aux%od_frac_t(ist, j)
        transmission_aux%tau_surf(ist, j) = transmission_aux%tau_surf_t(ist, j)
      ENDDO
    ENDDO
    DO j = 1, nchannels
      DO lev = 1, nlevels
        IF (tau_level(lev, j) >= 0) THEN
          transmission%tau_levels(lev, j) = transmission_aux%tau_level(lev, 0, j)
        ENDIF
      ENDDO
    ENDDO
  ELSE
    DO j = 1, nchannels
      transmission%tau_total(j) = tau_surf(j)
    ENDDO
    DO j = 1, nchannels
      prof = chanprof(j)%prof! Profile index
      DO ist = 0, ircld%nstream(prof)
        DO lev = 1, nlevels
          transmission_aux%tau_level(lev, ist, j) = tau_level(lev, j)
          transmission_aux%od_level(lev, ist, j)  = od_level(lev, j)
        ENDDO
        DO lay = 1, nlayers
          transmission_aux%od_singlelayer(lay, ist, j) = od_singlelayer(lay, j)
        ENDDO
      ENDDO
      DO ist = 0, ircld%nstream(prof)
        transmission_aux%od_sfrac(ist, j) =  - od_frac(j)
        transmission_aux%tau_surf(ist, j) = tau_surf(j)
      ENDDO
    ENDDO
  ENDIF
  IF (LHOOK) CALL DR_HOOK('RTTOV_TRANSMIT', 1_jpim, ZHOOK_HANDLE)
END SUBROUTINE rttov_transmit
