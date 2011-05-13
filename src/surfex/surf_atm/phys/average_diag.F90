MODULE MODI_AVERAGE_DIAG
!
INTERFACE
!
      SUBROUTINE AVERAGE_DIAG(K2M, OSURF_BUDGET, OSURF_BUDGETC, OCOEF,          &
                               PFRAC_TILE,                                       &
                               PRN_TILE, PH_TILE, PLE_TILE, PLEI_TILE ,          &
                               PGFLUX_TILE, PRI_TILE, PCD_TILE, PCH_TILE,        &
                               PCE_TILE, PT2M_TILE, PTS_TILE, PQ2M_TILE,         &
                               PHU2M_TILE, PZON10M_TILE, PMER10M_TILE,           &
                               PZ0_TILE, PZ0H_TILE,                              &
                               PSWD_TILE, PSWU_TILE, PSWBD_TILE, PSWBU_TILE,     &
                               PLWD_TILE, PLWU_TILE, PFMU_TILE, PFMV_TILE,       &
                               PRNC_TILE, PHC_TILE, PLEC_TILE, PGFLUXC_TILE,     &
                               PSWDC_TILE, PSWUC_TILE, PLWDC_TILE, PLWUC_TILE,   &
                               PFMUC_TILE, PFMVC_TILE, PT2M_MIN_TILE,            &
                               PT2M_MAX_TILE, PLEIC_TILE,                        &
                               PRN, PH, PLE, PLEI, PGFLUX, PRI, PCD, PCH, PCE,   &
                               PT2M, PTS, PQ2M, PHU2M, PZON10M, PMER10M,         &
                               PZ0, PZ0H, PUREF, PZREF,                          &
                               PSWD, PSWU, PSWBD, PSWBU,PLWD, PLWU, PFMU, PFMV,  &
                               PRNC, PHC, PLEC, PGFLUXC, PSWDC, PSWUC, PLWDC,    &
                               PLWUC, PFMUC, PFMVC, PT2M_MIN, PT2M_MAX, PLEIC,   &
                               PHU2M_MIN_TILE, PHU2M_MAX_TILE, PHU2M_MIN,        &
                               PHU2M_MAX, PWIND10M_TILE, PWIND10M_MAX_TILE,      &
                               PWIND10M, PWIND10M_MAX                            ) 
!
!
!*      0.1    declarations of arguments
!
INTEGER,              INTENT(IN) :: K2M          ! Flag for 2m and 10m diagnostics
LOGICAL,              INTENT(IN) :: OSURF_BUDGET ! Flag for surface energy budget
LOGICAL,              INTENT(IN) :: OSURF_BUDGETC! Flag for surface cumulated energy budget
LOGICAL,              INTENT(IN) :: OCOEF        ! Flag for transfer coefficients
REAL, DIMENSION(:,:), INTENT(IN) :: PFRAC_TILE   ! Fraction in a mesh-area of 
!                                                ! a given surface
!* fields for each tile
REAL, DIMENSION(:,:), INTENT(IN) :: PRN_TILE      ! Net radiation       (W/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PH_TILE       ! Sensible heat flux  (W/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PLE_TILE      ! Total latent heat flux       (W/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PLEI_TILE     ! Sublimation latent heat flux (W/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PGFLUX_TILE   ! Storage flux        (W/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PRI_TILE      ! Richardson number   (-)
REAL, DIMENSION(:,:), INTENT(IN) :: PCD_TILE      ! drag coefficient for wind (W/s2)
REAL, DIMENSION(:,:), INTENT(IN) :: PCH_TILE      ! drag coefficient for heat (W/s)
REAL, DIMENSION(:,:), INTENT(IN) :: PCE_TILE      ! drag coefficient for evaporation (W/s/K)
REAL, DIMENSION(:,:), INTENT(IN) :: PT2M_TILE     ! temperature at 2m   (K)
REAL, DIMENSION(:,:), INTENT(IN) :: PTS_TILE      ! surface temperature         (K)
REAL, DIMENSION(:,:), INTENT(IN) :: PT2M_MIN_TILE ! minimum temperature at 2m   (K)
REAL, DIMENSION(:,:), INTENT(IN) :: PT2M_MAX_TILE ! maximum temperature at 2m   (K)
REAL, DIMENSION(:,:), INTENT(IN) :: PQ2M_TILE     ! humidity at 2m      (kg/kg)
REAL, DIMENSION(:,:), INTENT(IN) :: PHU2M_TILE    ! relative humidity at 2m (-)
REAL, DIMENSION(:,:), INTENT(IN) :: PHU2M_MAX_TILE! maximum relative humidity at 2m (-)
REAL, DIMENSION(:,:), INTENT(IN) :: PHU2M_MIN_TILE! minimum relative humidity at 2m (-)
REAL, DIMENSION(:,:), INTENT(IN) :: PZON10M_TILE  ! zonal wind at 10m   (m/s)
REAL, DIMENSION(:,:), INTENT(IN) :: PMER10M_TILE  ! meridian wind at 10m(m/s)
REAL, DIMENSION(:,:), INTENT(IN) :: PWIND10M_TILE ! wind at 10m (m/s)
REAL, DIMENSION(:,:), INTENT(IN) :: PWIND10M_MAX_TILE  ! maximum wind at 10m(m/s)
REAL, DIMENSION(:,:), INTENT(IN) :: PZ0_TILE      ! roughness lenght for momentum (m)
REAL, DIMENSION(:,:), INTENT(IN) :: PZ0H_TILE     ! roughness lenght for heat     (m)
REAL, DIMENSION(:,:), INTENT(IN) :: PSWD_TILE     ! short wave incoming radiation (W/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PSWU_TILE     ! short wave outgoing radiation (W/m2)
REAL, DIMENSION(:,:,:), INTENT(IN) :: PSWBD_TILE  ! short wave incoming radiation for each spectral band (W/m2)
REAL, DIMENSION(:,:,:), INTENT(IN) :: PSWBU_TILE  ! short wave outgoing radiation for each spectral band (W/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PLWD_TILE     ! long wave incoming radiation (W/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PLWU_TILE     ! long wave outgoing radiation (W/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PFMU_TILE     ! zonal friction
REAL, DIMENSION(:,:), INTENT(IN) :: PFMV_TILE     ! meridian friction
REAL, DIMENSION(:,:), INTENT(IN) :: PRNC_TILE      ! Net radiation       (J/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PHC_TILE       ! Sensible heat flux  (J/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PLEC_TILE      ! Total latent heat flux    (J/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PLEIC_TILE     ! Sublimation latent heat flux    (J/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PGFLUXC_TILE   ! Storage flux        (J/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PSWDC_TILE     ! short wave incoming radiation (J/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PSWUC_TILE     ! short wave outgoing radiation (J/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PLWDC_TILE     ! long wave incoming radiation (J/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PLWUC_TILE     ! long wave outgoing radiation (J/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PFMUC_TILE     ! zonal friction
REAL, DIMENSION(:,:), INTENT(IN) :: PFMVC_TILE     ! meridian friction
!
REAL, DIMENSION(:), INTENT(IN) :: PUREF      ! reference height for wind  (m)
REAL, DIMENSION(:), INTENT(IN) :: PZREF      ! reference height for T,q   (m)
!
!* aggregated fields
REAL, DIMENSION(:), INTENT(OUT) :: PRN      ! Net radiation       (W/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PH       ! Sensible heat flux  (W/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PLE      ! Total latent heat flux    (W/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PLEI     ! Sublimation latent heat flux    (W/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PGFLUX   ! Storage flux        (W/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PRI      ! Richardson number   (-)
REAL, DIMENSION(:), INTENT(OUT) :: PCD      ! drag coefficient for wind (W/s2)
REAL, DIMENSION(:), INTENT(OUT) :: PCH      ! drag coefficient for heat (W/s)
REAL, DIMENSION(:), INTENT(OUT) :: PCE      ! drag coefficient for evaporation (W/s/K)
REAL, DIMENSION(:), INTENT(OUT) :: PT2M     ! temperature at 2m   (K)
REAL, DIMENSION(:), INTENT(OUT) :: PTS      ! surface temperature (K)
REAL, DIMENSION(:), INTENT(OUT) :: PQ2M     ! humidity at 2m      (kg/kg)
REAL, DIMENSION(:), INTENT(OUT) :: PHU2M    ! relative humidity at 2m (-)
REAL, DIMENSION(:), INTENT(OUT) :: PZON10M  ! zonal wind at 10m   (m/s)
REAL, DIMENSION(:), INTENT(OUT) :: PMER10M  ! meridian wind at 10m(m/s)
REAL, DIMENSION(:), INTENT(OUT) :: PZ0      ! roughness lenght for momentum (m)
REAL, DIMENSION(:), INTENT(OUT) :: PZ0H     ! roughness lenght for heat     (m)
REAL, DIMENSION(:), INTENT(OUT) :: PSWD     ! short wave incoming radiation (W/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PSWU     ! short wave outgoing radiation (W/m2)
REAL, DIMENSION(:,:), INTENT(OUT) :: PSWBD  ! short wave incoming radiation for each spectral band (W/m2)
REAL, DIMENSION(:,:), INTENT(OUT) :: PSWBU  ! short wave outgoing radiation for each spectral band (W/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PLWD     ! long wave incoming radiation (W/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PLWU     ! long wave outgoing radiation (W/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PFMU     ! zonal friction
REAL, DIMENSION(:), INTENT(OUT) :: PFMV     ! meridian friction
REAL, DIMENSION(:), INTENT(OUT) :: PRNC     ! Net radiation       (J/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PHC      ! Sensible heat flux  (J/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PLEC     ! Total latent heat flux    (J/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PLEIC    ! Sublimation latent heat flux    (J/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PGFLUXC  ! Storage flux        (J/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PSWDC    ! incoming short wave radiation (J/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PSWUC    ! outgoing short wave radiation (J/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PLWDC    ! incoming long wave radiation (J/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PLWUC    ! outgoing long wave radiation (J/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PFMUC    ! zonal friction
REAL, DIMENSION(:), INTENT(OUT) :: PFMVC    ! meridian friction
!
REAL, DIMENSION(:), INTENT(OUT) :: PHU2M_MIN! Minimum relative humidity at 2m (-)
REAL, DIMENSION(:), INTENT(OUT) :: PHU2M_MAX! Maximum relative humidity at 2m (-)
REAL, DIMENSION(:), INTENT(OUT) :: PT2M_MIN ! Minimum temperature at 2m   (K)
REAL, DIMENSION(:), INTENT(OUT) :: PT2M_MAX ! Maximum temperature at 2m   (K)
REAL, DIMENSION(:), INTENT(OUT) :: PWIND10M ! wind at 10m(m/s)
REAL, DIMENSION(:), INTENT(OUT) :: PWIND10M_MAX ! Maximum wind at 10m(m/s)
!
END SUBROUTINE AVERAGE_DIAG
!
END INTERFACE
!
!
!
END MODULE MODI_AVERAGE_DIAG
!     ######################################################################
      SUBROUTINE AVERAGE_DIAG(K2M, OSURF_BUDGET, OSURF_BUDGETC, OCOEF,          &
                               PFRAC_TILE,                                       &
                               PRN_TILE, PH_TILE, PLE_TILE, PLEI_TILE ,          &
                               PGFLUX_TILE, PRI_TILE, PCD_TILE, PCH_TILE,        &
                               PCE_TILE, PT2M_TILE, PTS_TILE, PQ2M_TILE,         &
                               PHU2M_TILE, PZON10M_TILE, PMER10M_TILE,           &
                               PZ0_TILE, PZ0H_TILE,                              &
                               PSWD_TILE, PSWU_TILE, PSWBD_TILE, PSWBU_TILE,     &
                               PLWD_TILE, PLWU_TILE, PFMU_TILE, PFMV_TILE,       &
                               PRNC_TILE, PHC_TILE, PLEC_TILE, PGFLUXC_TILE,     &
                               PSWDC_TILE, PSWUC_TILE, PLWDC_TILE, PLWUC_TILE,   &
                               PFMUC_TILE, PFMVC_TILE, PT2M_MIN_TILE,            &
                               PT2M_MAX_TILE, PLEIC_TILE,                        &
                               PRN, PH, PLE, PLEI, PGFLUX, PRI, PCD, PCH, PCE,   &
                               PT2M, PTS, PQ2M, PHU2M, PZON10M, PMER10M,         &
                               PZ0, PZ0H, PUREF, PZREF,                          &
                               PSWD, PSWU, PSWBD, PSWBU,PLWD, PLWU, PFMU, PFMV,  &
                               PRNC, PHC, PLEC, PGFLUXC, PSWDC, PSWUC, PLWDC,    &
                               PLWUC, PFMUC, PFMVC, PT2M_MIN, PT2M_MAX, PLEIC,   &
                               PHU2M_MIN_TILE, PHU2M_MAX_TILE, PHU2M_MIN,        &
                               PHU2M_MAX, PWIND10M_TILE, PWIND10M_MAX_TILE,      &
                               PWIND10M, PWIND10M_MAX                            ) 
!     ######################################################################
!
!
!!****  *AVERAGE_DIAG*  
!!
!!    PURPOSE
!!    -------
!      Average the fluxes from the land and water surfaces depending on the
!      fraction of each surface cover type in the mesh area.
!     
!!**  METHOD
!!    ------
!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------ 
!!
!!      
!!    REFERENCE
!!    ---------
!!      
!!    AUTHOR
!!    ------
!!    V. Masson * Meteo-France-
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    06/2003
!!      Modified    08/2009 (B. Decharme) : new diag
!     02/2010 - S. Riette - Security for wind average in case of XUNDEF values
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
!
USE MODD_SURF_PAR,        ONLY : XUNDEF
!
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
INTEGER,              INTENT(IN) :: K2M          ! Flag for 2m and 10m diagnostics
LOGICAL,              INTENT(IN) :: OSURF_BUDGET ! Flag for surface energy budget
LOGICAL,              INTENT(IN) :: OSURF_BUDGETC! Flag for surface cumulated energy budget
LOGICAL,              INTENT(IN) :: OCOEF        ! Flag for transfer coefficients
REAL, DIMENSION(:,:), INTENT(IN) :: PFRAC_TILE   ! Fraction in a mesh-area of 
!                                                ! a given surface
!* fields for each tile
REAL, DIMENSION(:,:), INTENT(IN) :: PRN_TILE      ! Net radiation       (W/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PH_TILE       ! Sensible heat flux  (W/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PLE_TILE      ! Total latent heat flux       (W/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PLEI_TILE     ! Sublimation latent heat flux (W/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PGFLUX_TILE   ! Storage flux        (W/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PRI_TILE      ! Richardson number   (-)
REAL, DIMENSION(:,:), INTENT(IN) :: PCD_TILE      ! drag coefficient for wind (W/s2)
REAL, DIMENSION(:,:), INTENT(IN) :: PCH_TILE      ! drag coefficient for heat (W/s)
REAL, DIMENSION(:,:), INTENT(IN) :: PCE_TILE      ! drag coefficient for evaporation (W/s/K)
REAL, DIMENSION(:,:), INTENT(IN) :: PT2M_TILE     ! temperature at 2m   (K)
REAL, DIMENSION(:,:), INTENT(IN) :: PTS_TILE      ! surface temperature         (K)
REAL, DIMENSION(:,:), INTENT(IN) :: PT2M_MIN_TILE ! minimum temperature at 2m   (K)
REAL, DIMENSION(:,:), INTENT(IN) :: PT2M_MAX_TILE ! maximum temperature at 2m   (K)
REAL, DIMENSION(:,:), INTENT(IN) :: PQ2M_TILE     ! humidity at 2m      (kg/kg)
REAL, DIMENSION(:,:), INTENT(IN) :: PHU2M_TILE    ! relative humidity at 2m (-)
REAL, DIMENSION(:,:), INTENT(IN) :: PHU2M_MAX_TILE! maximum relative humidity at 2m (-)
REAL, DIMENSION(:,:), INTENT(IN) :: PHU2M_MIN_TILE! minimum relative humidity at 2m (-)
REAL, DIMENSION(:,:), INTENT(IN) :: PZON10M_TILE  ! zonal wind at 10m   (m/s)
REAL, DIMENSION(:,:), INTENT(IN) :: PMER10M_TILE  ! meridian wind at 10m(m/s)
REAL, DIMENSION(:,:), INTENT(IN) :: PWIND10M_TILE ! wind at 10m (m/s)
REAL, DIMENSION(:,:), INTENT(IN) :: PWIND10M_MAX_TILE  ! maximum wind at 10m(m/s)
REAL, DIMENSION(:,:), INTENT(IN) :: PZ0_TILE      ! roughness lenght for momentum (m)
REAL, DIMENSION(:,:), INTENT(IN) :: PZ0H_TILE     ! roughness lenght for heat     (m)
REAL, DIMENSION(:,:), INTENT(IN) :: PSWD_TILE     ! short wave incoming radiation (W/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PSWU_TILE     ! short wave outgoing radiation (W/m2)
REAL, DIMENSION(:,:,:), INTENT(IN) :: PSWBD_TILE  ! short wave incoming radiation for each spectral band (W/m2)
REAL, DIMENSION(:,:,:), INTENT(IN) :: PSWBU_TILE  ! short wave outgoing radiation for each spectral band (W/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PLWD_TILE     ! long wave incoming radiation (W/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PLWU_TILE     ! long wave outgoing radiation (W/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PFMU_TILE     ! zonal friction
REAL, DIMENSION(:,:), INTENT(IN) :: PFMV_TILE     ! meridian friction
REAL, DIMENSION(:,:), INTENT(IN) :: PRNC_TILE      ! Net radiation       (J/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PHC_TILE       ! Sensible heat flux  (J/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PLEC_TILE      ! Total latent heat flux    (J/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PLEIC_TILE     ! Sublimation latent heat flux    (J/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PGFLUXC_TILE   ! Storage flux        (J/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PSWDC_TILE     ! short wave incoming radiation (J/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PSWUC_TILE     ! short wave outgoing radiation (J/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PLWDC_TILE     ! long wave incoming radiation (J/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PLWUC_TILE     ! long wave outgoing radiation (J/m2)
REAL, DIMENSION(:,:), INTENT(IN) :: PFMUC_TILE     ! zonal friction
REAL, DIMENSION(:,:), INTENT(IN) :: PFMVC_TILE     ! meridian friction
!
REAL, DIMENSION(:), INTENT(IN) :: PUREF      ! reference height for wind  (m)
REAL, DIMENSION(:), INTENT(IN) :: PZREF      ! reference height for T,q   (m)
!
!* aggregated fields
REAL, DIMENSION(:), INTENT(OUT) :: PRN      ! Net radiation       (W/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PH       ! Sensible heat flux  (W/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PLE      ! Total latent heat flux    (W/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PLEI     ! Sublimation latent heat flux    (W/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PGFLUX   ! Storage flux        (W/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PRI      ! Richardson number   (-)
REAL, DIMENSION(:), INTENT(OUT) :: PCD      ! drag coefficient for wind (W/s2)
REAL, DIMENSION(:), INTENT(OUT) :: PCH      ! drag coefficient for heat (W/s)
REAL, DIMENSION(:), INTENT(OUT) :: PCE      ! drag coefficient for evaporation (W/s/K)
REAL, DIMENSION(:), INTENT(OUT) :: PT2M     ! temperature at 2m   (K)
REAL, DIMENSION(:), INTENT(OUT) :: PTS      ! surface temperature (K)
REAL, DIMENSION(:), INTENT(OUT) :: PQ2M     ! humidity at 2m      (kg/kg)
REAL, DIMENSION(:), INTENT(OUT) :: PHU2M    ! relative humidity at 2m (-)
REAL, DIMENSION(:), INTENT(OUT) :: PZON10M  ! zonal wind at 10m   (m/s)
REAL, DIMENSION(:), INTENT(OUT) :: PMER10M  ! meridian wind at 10m(m/s)
REAL, DIMENSION(:), INTENT(OUT) :: PZ0      ! roughness lenght for momentum (m)
REAL, DIMENSION(:), INTENT(OUT) :: PZ0H     ! roughness lenght for heat     (m)
REAL, DIMENSION(:), INTENT(OUT) :: PSWD     ! short wave incoming radiation (W/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PSWU     ! short wave outgoing radiation (W/m2)
REAL, DIMENSION(:,:), INTENT(OUT) :: PSWBD  ! short wave incoming radiation for each spectral band (W/m2)
REAL, DIMENSION(:,:), INTENT(OUT) :: PSWBU  ! short wave outgoing radiation for each spectral band (W/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PLWD     ! long wave incoming radiation (W/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PLWU     ! long wave outgoing radiation (W/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PFMU     ! zonal friction
REAL, DIMENSION(:), INTENT(OUT) :: PFMV     ! meridian friction
REAL, DIMENSION(:), INTENT(OUT) :: PRNC     ! Net radiation       (J/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PHC      ! Sensible heat flux  (J/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PLEC     ! Total latent heat flux    (J/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PLEIC    ! Sublimation latent heat flux    (J/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PGFLUXC  ! Storage flux        (J/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PSWDC    ! incoming short wave radiation (J/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PSWUC    ! outgoing short wave radiation (J/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PLWDC    ! incoming long wave radiation (J/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PLWUC    ! outgoing long wave radiation (J/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PFMUC    ! zonal friction
REAL, DIMENSION(:), INTENT(OUT) :: PFMVC    ! meridian friction
!
REAL, DIMENSION(:), INTENT(OUT) :: PHU2M_MIN! Minimum relative humidity at 2m (-)
REAL, DIMENSION(:), INTENT(OUT) :: PHU2M_MAX! Maximum relative humidity at 2m (-)
REAL, DIMENSION(:), INTENT(OUT) :: PT2M_MIN ! Minimum temperature at 2m   (K)
REAL, DIMENSION(:), INTENT(OUT) :: PT2M_MAX ! Maximum temperature at 2m   (K)
REAL, DIMENSION(:), INTENT(OUT) :: PWIND10M ! wind at 10m(m/s)
REAL, DIMENSION(:), INTENT(OUT) :: PWIND10M_MAX ! Maximum wind at 10m(m/s)
!
!*      0.2    declarations of local variables
!
INTEGER                            :: JSWB  ! band loop counter
INTEGER                            :: JTILE, JI ! tile loop counter
REAL                               :: ZSUM
LOGICAL, DIMENSION(:), ALLOCATABLE :: GMASK
REAL, DIMENSION(SIZE(PRN))         :: ZWORK
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
!       1.     Grid-Box average fluxes
!              -----------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_AVERAGE_DIAG:AVERAGE_DIAG',0,ZHOOK_HANDLE)
IF (OSURF_BUDGET) THEN
  !
  ALLOCATE(GMASK(SIZE(PRN)))
  GMASK(:) = .TRUE.
  DO JTILE=1,SIZE(PRN_TILE,2)
    WHERE (PRN_TILE(:,JTILE)==XUNDEF .AND. PFRAC_TILE(:,JTILE)/=0.) GMASK(:) = .FALSE.
  END DO
!
! Net radiation
!
  PRN(:) = 0.
  DO JTILE=1,SIZE(PRN_TILE,2)
    PRN(:) = PRN(:) + PFRAC_TILE(:,JTILE) * PRN_TILE(:,JTILE)
  END DO
  WHERE(.NOT. GMASK(:)) PRN(:) = XUNDEF

!
! Sensible heat flux
!
  PH(:) = 0.
  DO JTILE=1,SIZE(PH_TILE,2)
    PH(:) = PH(:) + PFRAC_TILE(:,JTILE) * PH_TILE(:,JTILE)
  END DO
  WHERE(.NOT. GMASK(:)) PH(:) = XUNDEF
!
! Total latent heat flux
!
  PLE(:) = 0.
  DO JTILE=1,SIZE(PLE_TILE,2)
    PLE(:) = PLE(:) + PFRAC_TILE(:,JTILE) * PLE_TILE(:,JTILE)
  END DO
  WHERE(.NOT. GMASK(:)) PLE(:) = XUNDEF
!
! Sublimation latent heat flux
!
  PLEI(:) = 0.
  DO JTILE=1,SIZE(PLEI_TILE,2)
    PLEI(:) = PLEI(:) + PFRAC_TILE(:,JTILE) * PLEI_TILE(:,JTILE)
  END DO
  WHERE(.NOT. GMASK(:)) PLEI(:) = XUNDEF
!
! Storage flux
!
  PGFLUX(:) = 0.
  DO JTILE=1,SIZE(PGFLUX_TILE,2)
    PGFLUX(:) = PGFLUX(:) + PFRAC_TILE(:,JTILE) * PGFLUX_TILE(:,JTILE)
  END DO
  WHERE(.NOT. GMASK(:)) PGFLUX(:) = XUNDEF
!
! Downwards short wave radiation
!
  PSWD(:) = 0.
  DO JTILE=1,SIZE(PSWD_TILE,2)
    PSWD(:) = PSWD(:) + PFRAC_TILE(:,JTILE) * PSWD_TILE(:,JTILE)
  END DO
  WHERE(.NOT. GMASK(:)) PSWD(:) = XUNDEF
!
! Upwards short wave radiation
!
  PSWU(:) = 0.
  DO JTILE=1,SIZE(PSWU_TILE,2)
    PSWU(:) = PSWU(:) + PFRAC_TILE(:,JTILE) * PSWU_TILE(:,JTILE)
  END DO
  WHERE(.NOT. GMASK(:)) PSWU(:) = XUNDEF
!
! Downwards long wave radiation
!
  PLWD(:) = 0.
  DO JTILE=1,SIZE(PLWD_TILE,2)
    PLWD(:) = PLWD(:) + PFRAC_TILE(:,JTILE) * PLWD_TILE(:,JTILE)
  END DO
  WHERE(.NOT. GMASK(:)) PLWD(:) = XUNDEF
!
! Upwards long wave radiation
!
  PLWU(:) = 0.
  DO JTILE=1,SIZE(PLWU_TILE,2)
    PLWU(:) = PLWU(:) + PFRAC_TILE(:,JTILE) * PLWU_TILE(:,JTILE)
  END DO
  WHERE(.NOT. GMASK(:)) PLWU(:) = XUNDEF
!
! Zonal wind stress
!
  PFMU(:) = 0.
  DO JTILE=1,SIZE(PFMU_TILE,2)
    PFMU(:) = PFMU(:) + PFRAC_TILE(:,JTILE) * PFMU_TILE(:,JTILE)
  END DO
  WHERE(.NOT. GMASK(:)) PFMU(:) = XUNDEF
!
! Meridian wind stress
!
  PFMV(:) = 0.
  DO JTILE=1,SIZE(PFMV_TILE,2)
    PFMV(:) = PFMV(:) + PFRAC_TILE(:,JTILE) * PFMV_TILE(:,JTILE)
  END DO
  WHERE(.NOT. GMASK(:)) PFMV(:) = XUNDEF
!
! Downwards short wave radiation for each spectral band
!
  PSWBD(:,:) = 0.
  DO JSWB=1,SIZE(PSWBD_TILE,3)
    DO JTILE=1,SIZE(PSWBD_TILE,2)
      PSWBD(:,JSWB) = PSWBD(:,JSWB) + PFRAC_TILE(:,JTILE) * PSWBD_TILE(:,JTILE,JSWB)
    END DO
  WHERE(.NOT. GMASK(:)) PSWBD(:,JSWB) = XUNDEF
  END DO
!
! Upwards short wave radiation for each spectral band
!
  PSWBU(:,:) = 0.
  DO JSWB=1,SIZE(PSWBU_TILE,3)
    DO JTILE=1,SIZE(PSWBU_TILE,2)
      PSWBU(:,JSWB) = PSWBU(:,JSWB) + PFRAC_TILE(:,JTILE) * PSWBU_TILE(:,JTILE,JSWB)
    END DO
  WHERE(.NOT. GMASK(:)) PSWBU(:,JSWB) = XUNDEF
  END DO
!
  DEALLOCATE(GMASK)
!
END IF
!
IF (OSURF_BUDGETC) THEN
  !
  ALLOCATE(GMASK(SIZE(PRNC)))
  GMASK(:) = .TRUE.
  DO JTILE=1,SIZE(PRNC_TILE,2)
    WHERE (PRNC_TILE(:,JTILE)==XUNDEF .AND. PFRAC_TILE(:,JTILE)/=0.) GMASK(:) = .FALSE.
  END DO
!
! Net radiation
!
  PRNC(:) = 0.
  DO JTILE=1,SIZE(PRNC_TILE,2)
    PRNC(:) = PRNC(:) + PFRAC_TILE(:,JTILE) * PRNC_TILE(:,JTILE)
  END DO
  WHERE(.NOT. GMASK(:)) PRNC(:) = XUNDEF

!
! Sensible heat flux
!
  PHC(:) = 0.
  DO JTILE=1,SIZE(PHC_TILE,2)
    PHC(:) = PHC(:) + PFRAC_TILE(:,JTILE) * PHC_TILE(:,JTILE)
  END DO
  WHERE(.NOT. GMASK(:)) PHC(:) = XUNDEF
!
! Total latent heat flux
!
  PLEC(:) = 0.
  DO JTILE=1,SIZE(PLEC_TILE,2)
    PLEC(:) = PLEC(:) + PFRAC_TILE(:,JTILE) * PLEC_TILE(:,JTILE)
  END DO
  WHERE(.NOT. GMASK(:)) PLEC(:) = XUNDEF
!
! Sublimation latent heat flux
!
  PLEIC(:) = 0.
  DO JTILE=1,SIZE(PLEIC_TILE,2)
    PLEIC(:) = PLEIC(:) + PFRAC_TILE(:,JTILE) * PLEIC_TILE(:,JTILE)
  END DO
  WHERE(.NOT. GMASK(:)) PLEIC(:) = XUNDEF
!
! Storage flux
!
  PGFLUXC(:) = 0.
  DO JTILE=1,SIZE(PGFLUXC_TILE,2)
    PGFLUXC(:) = PGFLUXC(:) + PFRAC_TILE(:,JTILE) * PGFLUXC_TILE(:,JTILE)
  END DO
  WHERE(.NOT. GMASK(:)) PGFLUXC(:) = XUNDEF
!
! Downwards short wave radiation
!
  PSWDC(:) = 0.
  DO JTILE=1,SIZE(PSWDC_TILE,2)
    PSWDC(:) = PSWDC(:) + PFRAC_TILE(:,JTILE) * PSWDC_TILE(:,JTILE)
  END DO
  WHERE(.NOT. GMASK(:)) PSWDC(:) = XUNDEF
!
! Upwards short wave radiation
!
  PSWUC(:) = 0.
  DO JTILE=1,SIZE(PSWUC_TILE,2)
    PSWUC(:) = PSWUC(:) + PFRAC_TILE(:,JTILE) * PSWUC_TILE(:,JTILE)
  END DO
  WHERE(.NOT. GMASK(:)) PSWUC(:) = XUNDEF
!
! Downwards long wave radiation
!
  PLWDC(:) = 0.
  DO JTILE=1,SIZE(PLWDC_TILE,2)
    PLWDC(:) = PLWDC(:) + PFRAC_TILE(:,JTILE) * PLWDC_TILE(:,JTILE)
  END DO
  WHERE(.NOT. GMASK(:)) PLWDC(:) = XUNDEF
!
! Upwards long wave radiation
!
  PLWUC(:) = 0.
  DO JTILE=1,SIZE(PLWUC_TILE,2)
    PLWUC(:) = PLWUC(:) + PFRAC_TILE(:,JTILE) * PLWUC_TILE(:,JTILE)
  END DO
  WHERE(.NOT. GMASK(:)) PLWUC(:) = XUNDEF
!
! Zonal wind stress
!
  PFMUC(:) = 0.
  DO JTILE=1,SIZE(PFMUC_TILE,2)
    PFMUC(:) = PFMUC(:) + PFRAC_TILE(:,JTILE) * PFMUC_TILE(:,JTILE)
  END DO
  WHERE(.NOT. GMASK(:)) PFMUC(:) = XUNDEF
!
! Meridian wind stress
!
  PFMVC(:) = 0.
  DO JTILE=1,SIZE(PFMVC_TILE,2)
    PFMVC(:) = PFMVC(:) + PFRAC_TILE(:,JTILE) * PFMVC_TILE(:,JTILE)
  END DO
  WHERE(.NOT. GMASK(:)) PFMVC(:) = XUNDEF
!
  DEALLOCATE(GMASK)
!
END IF
!
!-------------------------------------------------------------------------------
!
!       2.     Richardson number
!              -----------------
!
IF (K2M>=1) THEN
  !
  ALLOCATE(GMASK(SIZE(PT2M)))
  GMASK(:) = .TRUE.
  DO JTILE=1,SIZE(PT2M_TILE,2)
    WHERE (PT2M_TILE(:,JTILE)==XUNDEF .AND. PFRAC_TILE(:,JTILE)/=0.) GMASK(:) = .FALSE.
  END DO

  PRI(:) = 0.
  DO JTILE=1,SIZE(PRI_TILE,2)
    PRI(:) = PRI(:) + PFRAC_TILE(:,JTILE) * PRI_TILE(:,JTILE)
  END DO
  WHERE(.NOT. GMASK(:)) PRI(:) = XUNDEF
!
!-------------------------------------------------------------------------------
!
!       3.     Operational parameters at surface, 2 and 10 meters
!              --------------------------------------------------
!
!
! Surface temperature
!
  PTS(:) = 0.
  DO JTILE=1,SIZE(PTS_TILE,2)
    PTS(:) = PTS(:) + PFRAC_TILE(:,JTILE) * PTS_TILE(:,JTILE)
  END DO
  WHERE(.NOT. GMASK(:)) 
        PTS(:) = XUNDEF
  ENDWHERE
!
! Temperature at 2 meters
!
  PT2M    (:) = 0.
  PT2M_MIN(:) = 0.
  PT2M_MAX(:) = 0.
  DO JTILE=1,SIZE(PT2M_TILE,2)
    PT2M    (:) = PT2M    (:) + PFRAC_TILE(:,JTILE) * PT2M_TILE    (:,JTILE)
    PT2M_MIN(:) = PT2M_MIN(:) + PFRAC_TILE(:,JTILE) * PT2M_MIN_TILE(:,JTILE)
    PT2M_MAX(:) = PT2M_MAX(:) + PFRAC_TILE(:,JTILE) * PT2M_MAX_TILE(:,JTILE)
  END DO
  WHERE(.NOT. GMASK(:)) 
        PT2M    (:) = XUNDEF
        PT2M_MIN(:) = XUNDEF
        PT2M_MAX(:) = XUNDEF
  ENDWHERE
!
! Relative humidity at 2 meters
!
  PHU2M    (:) = 0.
  PHU2M_MIN(:) = 0.
  PHU2M_MAX(:) = 0.
  DO JTILE=1,SIZE(PHU2M_TILE,2)
    PHU2M    (:) = PHU2M    (:) + PFRAC_TILE(:,JTILE) * PHU2M_TILE    (:,JTILE)
    PHU2M_MIN(:) = PHU2M_MIN(:) + PFRAC_TILE(:,JTILE) * PHU2M_MIN_TILE(:,JTILE)
    PHU2M_MAX(:) = PHU2M_MAX(:) + PFRAC_TILE(:,JTILE) * PHU2M_MAX_TILE(:,JTILE)
  END DO
  WHERE(.NOT. GMASK(:)) 
        PHU2M(:) = XUNDEF
        PHU2M_MIN(:) = XUNDEF
        PHU2M_MAX(:) = XUNDEF
  ENDWHERE
!
! Specific humidity at 2 meters
!
  PQ2M(:) = 0.
  DO JTILE=1,SIZE(PQ2M_TILE,2)
    PQ2M(:) = PQ2M(:) + PFRAC_TILE(:,JTILE) * PQ2M_TILE(:,JTILE)
  END DO
  WHERE(.NOT. GMASK(:)) PQ2M(:) = XUNDEF
!
! Wind at 10 meters
!
  PZON10M(:) = 0.
  DO JTILE=1,SIZE(PZON10M_TILE,2)
    WHERE(PZON10M_TILE(:,JTILE)/=XUNDEF .and. PZON10M(:)/=XUNDEF)
      PZON10M(:) = PZON10M(:) + PFRAC_TILE(:,JTILE) * PZON10M_TILE(:,JTILE)
    ELSE WHERE(PFRAC_TILE(:,JTILE)/=0.)
      PZON10M(:) = XUNDEF
    END WHERE
  END DO
  WHERE(.NOT. GMASK(:)) PZON10M(:) = XUNDEF
!
  PMER10M(:) = 0.
  DO JTILE=1,SIZE(PMER10M_TILE,2)
    WHERE(PMER10M_TILE(:,JTILE)/=XUNDEF .and. PMER10M(:)/=XUNDEF)
      PMER10M(:) = PMER10M(:) + PFRAC_TILE(:,JTILE) * PMER10M_TILE(:,JTILE)
    ELSE WHERE(PFRAC_TILE(:,JTILE)/=0.)
      PMER10M(:) = XUNDEF
    END WHERE
  END DO
  WHERE(.NOT. GMASK(:)) PMER10M(:) = XUNDEF
!
  PWIND10M    (:) = 0.
  PWIND10M_MAX(:) = 0.
  DO JTILE=1,SIZE(PWIND10M_TILE,2)
    PWIND10M    (:) = PWIND10M    (:) + PFRAC_TILE(:,JTILE) * PWIND10M_TILE    (:,JTILE)
    PWIND10M_MAX(:) = PWIND10M_MAX(:) + PFRAC_TILE(:,JTILE) * PWIND10M_MAX_TILE(:,JTILE)
  END DO
  WHERE(.NOT. GMASK(:)) 
        PWIND10M    (:) = XUNDEF
        PWIND10M_MAX(:) = XUNDEF
  ENDWHERE
!
  DEALLOCATE(GMASK)
END IF
!-------------------------------------------------------------------------------
!
!       4.     Transfer coeffients and roughness lengths
!              -----------------------------------------
!
IF (OCOEF) THEN
  !
  ALLOCATE(GMASK(SIZE(PCD)))
  GMASK(:) = .TRUE.
  DO JTILE=1,SIZE(PCD_TILE,2)
    WHERE (PCD_TILE(:,JTILE)==XUNDEF .AND. PFRAC_TILE(:,JTILE)/=0.) GMASK(:) = .FALSE.
  END DO

  PCD(:) = 0.
  DO JTILE=1,SIZE(PCD_TILE,2)
    PCD(:) = PCD(:) + PFRAC_TILE(:,JTILE) * PCD_TILE(:,JTILE)
  END DO
  WHERE(.NOT. GMASK(:)) PCD(:) = XUNDEF
!
  PCH(:) = 0.
  DO JTILE=1,SIZE(PCH_TILE,2)
    PCH(:) = PCH(:) + PFRAC_TILE(:,JTILE) * PCH_TILE(:,JTILE)
  END DO
  WHERE(.NOT. GMASK(:)) PCH(:) = XUNDEF
!
  PCE(:) = 0.
  DO JTILE=1,SIZE(PCE_TILE,2)
    PCE(:) = PCE(:) + PFRAC_TILE(:,JTILE) * PCE_TILE(:,JTILE)
  END DO
  WHERE(.NOT. GMASK(:)) PCE(:) = XUNDEF
!
  ZWORK(:) = 0.
  DO JTILE=1,SIZE(PZ0_TILE,2)
    ZWORK(:) = ZWORK(:) + PFRAC_TILE(:,JTILE) *  1./(LOG(PUREF(:)/PZ0_TILE(:,JTILE)))**2
  END DO
  WHERE (ZWORK(:) == 0.)
    PZ0(:) = XUNDEF
  ELSEWHERE
    PZ0(:) = PUREF(:) * EXP( - SQRT(1./ZWORK(:)) )
  ENDWHERE
  WHERE(.NOT. GMASK(:)) PZ0(:) = XUNDEF
!
  ZWORK(:) = 0.
  DO JTILE=1,SIZE(PZ0H_TILE,2)
    ZWORK(:) = ZWORK(:) + PFRAC_TILE(:,JTILE) *  1./(LOG(PZREF(:)/PZ0H_TILE(:,JTILE)))**2
  END DO
  WHERE (ZWORK(:) == 0.)
    PZ0H(:) = XUNDEF
  ELSEWHERE
    PZ0H(:) = PZREF(:) * EXP( - SQRT(1./ZWORK(:)) )
  ENDWHERE
  WHERE(.NOT. GMASK(:)) PZ0H(:) = XUNDEF
!
  DEALLOCATE(GMASK)
ENDIF
IF (LHOOK) CALL DR_HOOK('MODI_AVERAGE_DIAG:AVERAGE_DIAG',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE AVERAGE_DIAG
