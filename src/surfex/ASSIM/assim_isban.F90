!     ###############################################################################
SUBROUTINE ASSIM_ISBA_n (DGMI, IG, I, U, &
                         HPROGRAM,KI,                                   &
                        PCON_RAIN, PSTRAT_RAIN, PCON_SNOW, PSTRAT_SNOW,&
                        PCLOUDS,   PLSM,        PEVAPTR,   PEVAP,      &
                        PSWEC,     PTSC,        PUCLS,     PVCLS,      &
                        PTS,       PT2M,        PHU2M,     PSWE,       &
                        HTEST,     OD_MASKEXT,  PLON_IN,   PLAT_IN )

!     ###############################################################################
!
!!****  *ASSIM_ISBA_n * - Chooses the surface assimilation schemes for ISBA
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!!
!!    REFERENCE
!!    ---------
!!      
!!
!!    AUTHOR
!!    ------
!!     T. Aspelien
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    04/2012
!!      Trygve Aspelien, Separating IO  06/2013
!!--------------------------------------------------------------------
!
!
!
USE MODD_DIAG_MISC_ISBA_n, ONLY : DIAG_MISC_ISBA_t
USE MODD_ISBA_GRID_n, ONLY : ISBA_GRID_t
USE MODD_ISBA_n, ONLY : ISBA_t
USE MODD_SURF_ATM_n, ONLY : SURF_ATM_t
!
USE MODD_SURFEX_MPI, ONLY : NRANK, NPIO
USE MODD_SURF_PAR,       ONLY : XUNDEF
USE MODD_ISBA_n,         ONLY : TSNOW,XWG,XWGI,XTG,XZS,NPATCH
USE YOMHOOK,             ONLY : LHOOK,   DR_HOOK
USE PARKIND1,            ONLY : JPRB
!
USE MODI_ABOR1_SFX
USE MODI_OI_HOR_EXTRAPOL_SURF
USE MODI_ASSIM_ISBA_UPDATE_SNOW
USE MODI_ASSIM_NATURE_ISBA_EKF
USE MODI_ASSIM_NATURE_ISBA_ENKF
USE MODI_ASSIM_NATURE_ISBA_OI
USE MODI_AVERAGE_DIAG_MISC_ISBA_n
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
!
TYPE(DIAG_MISC_ISBA_t), INTENT(INOUT) :: DGMI
TYPE(ISBA_GRID_t), INTENT(INOUT) :: IG
TYPE(ISBA_t), INTENT(INOUT) :: I
TYPE(SURF_ATM_t), INTENT(INOUT) :: U
!
CHARACTER(LEN=6),    INTENT(IN) :: HPROGRAM  ! program calling surf. schemes
INTEGER,             INTENT(IN) :: KI
REAL, DIMENSION(KI), INTENT(IN) :: PCON_RAIN
REAL, DIMENSION(KI), INTENT(IN) :: PSTRAT_RAIN
REAL, DIMENSION(KI), INTENT(IN) :: PCON_SNOW
REAL, DIMENSION(KI), INTENT(IN) :: PSTRAT_SNOW
REAL, DIMENSION(KI), INTENT(IN) :: PCLOUDS
REAL, DIMENSION(KI), INTENT(IN) :: PLSM
REAL, DIMENSION(KI), INTENT(IN) :: PEVAPTR
REAL, DIMENSION(KI), INTENT(IN) :: PEVAP
REAL, DIMENSION(KI), INTENT(IN) :: PSWEC
REAL, DIMENSION(KI), INTENT(IN) :: PTSC
REAL, DIMENSION(KI), INTENT(IN) :: PUCLS
REAL, DIMENSION(KI), INTENT(IN) :: PVCLS
REAL, DIMENSION(KI), INTENT(IN) :: PTS
REAL, DIMENSION(KI), INTENT(IN) :: PT2M
REAL, DIMENSION(KI), INTENT(IN) :: PHU2M
REAL, DIMENSION(KI), INTENT(IN) :: PSWE
CHARACTER(LEN=2),    INTENT(IN) :: HTEST ! must be equal to 'OK'
LOGICAL,  DIMENSION (KI), INTENT(IN) ::  OD_MASKEXT
REAL(KIND=JPRB), DIMENSION (:), INTENT(IN) ::  PLON_IN
REAL(KIND=JPRB), DIMENSION (:), INTENT(IN) ::  PLAT_IN
!
!*      0.2    declarations of local variables
!
!-------------------------------------------------------------------------------------
!
REAL(KIND=JPRB)                    :: ZHOOK_HANDLE
LOGICAL, DIMENSION(:), ALLOCATABLE :: OINTERP_NATURE
LOGICAL, DIMENSION(:), ALLOCATABLE :: OINTERP_SN
REAL,    DIMENSION(:), ALLOCATABLE :: PLON
REAL,    DIMENSION(:), ALLOCATABLE :: PLAT
REAL,    DIMENSION(:), ALLOCATABLE :: PTS_EP,ZTS_EP
REAL,    DIMENSION(:), ALLOCATABLE :: PTP_EP,ZTP_EP
REAL,    DIMENSION(:), ALLOCATABLE :: PT3_EP,ZT3_EP
REAL,    DIMENSION(:), ALLOCATABLE :: PWS_EP,ZWS_EP
REAL,    DIMENSION(:), ALLOCATABLE :: PWP_EP,ZWP_EP
REAL,    DIMENSION(:), ALLOCATABLE :: PTL_EP,ZTL_EP
REAL,    DIMENSION(:), ALLOCATABLE :: PSWE_EP,ZSWE_EP
REAL,    DIMENSION(:), ALLOCATABLE :: PSNR_EP,ZSNR_EP
REAL,    DIMENSION(:), ALLOCATABLE :: PSNA_EP,ZSNA_EP
REAL,    DIMENSION(:), ALLOCATABLE :: ZALT
REAL,    DIMENSION(KI)             :: ZSWE
REAL,    DIMENSION(KI)             :: ZSWE_ORIG
INTEGER                            :: I,NLAYER,JPATCH

IF (LHOOK) CALL DR_HOOK('ASSIM_ISBA_N',0,ZHOOK_HANDLE)

NLAYER=TSNOW%NLAYER
IF (HTEST/='OK') THEN
  CALL ABOR1_SFX('ASSIM_ISBA_n: FATAL ERROR DURING ARGUMENT TRANSFER')
END IF

ZSWE=PSWE
! Snow analysis/update. Store the original field in the surfex fiele
IF (LAESNM) THEN
  WRITE(*,*) 'UPDATE SNOW FROM ANALYSED VALUES'
  CALL ASSIM_ISBA_UPDATE_SNOW(HPROGRAM,KI,ZSWE,HTEST)
ELSE
  WRITE(*,*) 'SNOW IS NOT UPDATED FROM ANALYSED VALUES'
ENDIF

! Soil assimilation
IF ( CASSIM_ISBA == 'EKF  ' ) THEN

  ! Run EKF for soil
  CALL ASSIM_NATURE_ISBA_EKF(I, &
                             HPROGRAM, KI, PT2M, PHU2M, HTEST)
  !
ELSEIF ( CASSIM_ISBA == 'ENKF ') THEN
  !
  CALL ASSIM_NATURE_ISBA_ENKF(I, HPROGRAM, KI, PT2M, PHU2M, HTEST)
  !  
ELSEIF ( CASSIM_ISBA == 'OI   ' ) THEN

  ! Run OI for soil
  CALL ASSIM_NATURE_ISBA_OI(I, &
                            HPROGRAM, KI,                                  &
                            PCON_RAIN, PSTRAT_RAIN, PCON_SNOW, PSTRAT_SNOW,&
                            PCLOUDS,   PLSM,        PEVAPTR,   PEVAP,      &
                            PSWEC,     PTSC,                               &
                            PTS,       PT2M,        PHU2M,                 &
                            HTEST )

ELSE
  CALL ABOR1_SFX(CASSIM_ISBA//' is not a defined scheme for ASSIM_ISBA_N')
ENDIF

! Extrapolation if requested
IF ( LEXTRAP_NATURE ) THEN
  ALLOCATE(OINTERP_NATURE(KI))
  ALLOCATE(OINTERP_SN(KI))
  ALLOCATE(PLON(KI))
  ALLOCATE(PLAT(KI))
  ALLOCATE(PTS_EP(KI),ZTS_EP(KI))
  ALLOCATE(PTP_EP(KI),ZTP_EP(KI))
  ALLOCATE(PT3_EP(KI),ZT3_EP(KI))
  ALLOCATE(PWS_EP(KI),ZWS_EP(KI))
  ALLOCATE(PWP_EP(KI),ZWP_EP(KI))
  ALLOCATE(PTL_EP(KI),ZTL_EP(KI))
  ALLOCATE(PSWE_EP(KI),ZSWE_EP(KI))
  ALLOCATE(PSNR_EP(KI),ZSNR_EP(KI))
  ALLOCATE(PSNA_EP(KI),ZSNA_EP(KI))
  ALLOCATE(ZALT(KI))

  ! Set longitudes/latitudes for nature points
  ZALT(:)=XZS(:)
  DO I=1,KI
    PLON(I)=XLON(NR_NATURE(I))
    PLAT(I)=XLAT(NR_NATURE(I))
  ENDDO

  IF ( NLAYER /= 1 ) CALL ABOR1_SFX ('Extrapolation of ISBA points can only be berformed for one layer snow schemes')
  ! Loop all patches
  DO JPATCH=1,NPATCH
    PWS_EP=XWG(:,1,JPATCH)
    PWP_EP=XWG(:,2,JPATCH)
    PTS_EP=XTG(:,1,JPATCH)
    PTP_EP=XTG(:,2,JPATCH)
    PT3_EP=XTG(:,3,JPATCH)
    PTL_EP=XWGI(:,2,JPATCH)
    PSWE_EP=TSNOW%WSNOW(:,NLAYER,JPATCH)
    PSNR_EP=TSNOW%RHO(:,NLAYER,JPATCH)
    PSNA_EP=TSNOW%ALB(:,JPATCH)
    ! Search for the nearest grid point values for land surface fields
    ! at locations where the CANARI land fraction is less than 50%
    ! and therefore useless values MIGTH be given

    OINTERP_NATURE = .FALSE.
    OINTERP_SN     = .FALSE.

    ! Snow albedo and density are also extrapolated in points 
    ! which get initial snow in the snow analysis
    WHERE ( PSWE_EP(:) < 1.0E-10 .AND. PSWE(:)>= 1.0E-10 )
      OINTERP_SN(:) = .TRUE.
      PSNA_EP(:)    = XUNDEF
      PSNR_EP(:)    = XUNDEF
    END WHERE
    PSWE_EP(:)      = PSWE(:)

    WHERE ( PLSM(:) < 0.5 )
      OINTERP_NATURE(:) = .TRUE.
      OINTERP_SN(:) = .TRUE.
      PTS_EP(:)     = XUNDEF
      PTP_EP(:)     = XUNDEF
      PT3_EP(:)     = XUNDEF
      PWS_EP(:)     = XUNDEF
      PWP_EP(:)     = XUNDEF
      PTL_EP(:)     = XUNDEF
      PSWE_EP(:)    = XUNDEF
      PSNA_EP(:)    = XUNDEF
      PSNR_EP(:)    = XUNDEF
    END WHERE

    ZTS_EP(:) = PTS_EP(:)
    CALL OI_HOR_EXTRAPOL_SURF(KI,PLAT,PLON,ZTS_EP,PLAT,PLON,PTS_EP,OINTERP_NATURE,ZALT)
    ZTP_EP(:) = PTP_EP(:)
    CALL OI_HOR_EXTRAPOL_SURF(KI,PLAT,PLON,ZTP_EP,PLAT,PLON,PTP_EP,OINTERP_NATURE,ZALT)
    ZT3_EP(:) = PT3_EP(:)
    CALL OI_HOR_EXTRAPOL_SURF(KI,PLAT,PLON,ZT3_EP,PLAT,PLON,PT3_EP,OINTERP_NATURE,ZALT)
    ZWS_EP(:) = PWS_EP(:)
    CALL OI_HOR_EXTRAPOL_SURF(KI,PLAT,PLON,ZWS_EP,PLAT,PLON,PWS_EP,OINTERP_NATURE)
    ZWP_EP(:) = PWP_EP(:)
    CALL OI_HOR_EXTRAPOL_SURF(KI,PLAT,PLON,ZWP_EP,PLAT,PLON,PWP_EP,OINTERP_NATURE)
    ZTL_EP(:) = PTL_EP(:)
    CALL OI_HOR_EXTRAPOL_SURF(KI,PLAT,PLON,ZTL_EP,PLAT,PLON,PTL_EP,OINTERP_NATURE)
    ZSWE_EP(:) = PSWE_EP(:)
    CALL OI_HOR_EXTRAPOL_SURF(KI,PLAT,PLON,ZSWE_EP,PLAT,PLON,PSWE_EP,OINTERP_NATURE)
    ZSNA_EP(:) = PSNA_EP(:)
    CALL OI_HOR_EXTRAPOL_SURF(KI,PLAT,PLON,ZSNA_EP,PLAT,PLON,PSNA_EP,OINTERP_SN)
    ZSNR_EP(:) = PSNR_EP(:)
    CALL OI_HOR_EXTRAPOL_SURF(KI,PLAT,PLON,ZSNR_EP,PLAT,PLON,PSNR_EP,OINTERP_SN)

    !
    ! PRINT values produced by OI_HO_EXTRAPOL_SURF for TS
    !
    IF ( NPRINTLEV > 2 ) THEN
      DO I=1,KI
       IF (OINTERP_NATURE(I)) THEN
         PRINT *,'Surface temperature set to ',PTS_EP(I),'from nearest neighbour at I=',NR_NATURE(I)
       ENDIF
      ENDDO
    ENDIF

    ! Set extrapolated fields to global
    XWG(:,1,JPATCH)=PWS_EP
    XWG(:,2,JPATCH)=PWP_EP
    XTG(:,1,JPATCH)=PTS_EP
    XTG(:,2,JPATCH)=PTP_EP
    XTG(:,3,JPATCH)=PT3_EP
    XWGI(:,2,JPATCH)=PTL_EP
    TSNOW%WSNOW(:,NLAYER,JPATCH)=PSWE_EP
    TSNOW%RHO(:,NLAYER,JPATCH)=PSNR_EP
    TSNOW%ALB(:,JPATCH)=PSNA_EP
  ENDDO

  DEALLOCATE(OINTERP_NATURE)
  DEALLOCATE(OINTERP_SN)
  DEALLOCATE(PLON)
  DEALLOCATE(PLAT)
  DEALLOCATE(PTS_EP,ZTS_EP)
  DEALLOCATE(PTP_EP,ZTP_EP)
  DEALLOCATE(PT3_EP,ZT3_EP)
  DEALLOCATE(PWS_EP,ZWS_EP)
  DEALLOCATE(PWP_EP,ZWP_EP)
  DEALLOCATE(PTL_EP,ZTL_EP)
  DEALLOCATE(PSWE_EP,ZSWE_EP)
  DEALLOCATE(PSNR_EP,ZSNR_EP)
  DEALLOCATE(PSNA_EP,ZSNA_EP)
  DEALLOCATE(ZALT)
ENDIF

! Snow analysis/update security
IF (LAESNM) THEN

  ! Loop all patches
  DO JPATCH=1,NPATCH

    ! removes very small values due to computation precision
    WHERE(TSNOW%WSNOW(:,NLAYER,JPATCH) < 1.0E-10) TSNOW%WSNOW(:,NLAYER,JPATCH) = 0.0

    ! No SNOW
    WHERE ( TSNOW%WSNOW(:,NLAYER,JPATCH) == 0.0 )
      TSNOW%RHO(:,NLAYER,JPATCH) = XUNDEF
      TSNOW%ALB(:,JPATCH)        = XUNDEF
    END WHERE
  ENDDO
ENDIF
!
!to be improved later - needed for surfex course
 CALL AVERAGE_DIAG_MISC_ISBA_n(DGMI, I)
 !
IF (LHOOK) CALL DR_HOOK('ASSIM_ISBA_N',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------------
!
END SUBROUTINE ASSIM_ISBA_n
