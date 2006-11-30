SUBROUTINE AC_CLOUD_MODEL(                            &
 & KIDIA    ,KFDIA    ,KLON     ,KTDIA    ,KLEV     , &
 & PEPSNEB  ,PDELP    ,PNEB     ,PQI      ,PQL      , &
 & PR       ,PRES     ,PT       ,PBSFSI   ,PBSFSL   , &
 & PBSFTI   ,PBSFTL   ,PEOASI   ,PEOASL   ,PEOATI   , &
 & PEOATL   ,PEODSI   ,PEODSL   ,PEODTI   ,PEODTL   , &
 & PUSAI    ,PUSAL    ,PUSBI    ,PUSBL    ,CDLOCK     &
 & )

! Purpose:
! --------
!   AC_CLOUD_MODEL - Computes cloud optical coefficients taking into account
!   liquid/ice water content and non-local saturation effect caused by cloud
!   layers above and below.

! Interface:
! ----------
! INPUT:
!   KIDIA   - initial index for horizontal loops
!   KFDIA   - final index for horizontal loops
!   KLON    - horizontal dimension of arrays
!   KTDIA   - initial index for vertical loops (usually 1)
!   KLEV    - vertical dimension of full level arrays
!   PDELP   - pressure difference across layers
!   PNEB    - cloud fraction (0-1)
!   PEPSNEB - treshold for cloud fraction in divisions
!   PQI     - specific mass of ice INSIDE CLOUD
!   PQL     - specific mass of liquid water INSIDE CLOUD
!   PR      - gas constant of air
!   PRES    - full level pressure
!   PT      - temperature
!   CDLOCK  - lock argument
!
! OUTPUT:
!   PBSF[X][Y] - back scatter fraction beta
!   PEOA[X][Y] - absorption coefficient k_abs
!   PEOD[X][Y] - scattering coefficient k_scat (D = diffuse)
!   PUSA[Y]    - coefficient in numerator of upscatter fraction   (solar band)
!   PUSB[Y]    - coefficient in denominator of upscatter fraction (solar band)
!
!     [X] - spectral band: S - solar
!                          T - thermal
!     [Y] - water phase:   I - ice
!                          L - liquid

! Externals:
! ----------
!   ABOR1

! Method:
! -------
!

! Reference:
! ----------
!

! Author:
! -------
!   23-Feb-2006 J.-F. Geleyn, J. Masek

! Modifications:
! --------------
! End Modifications
!-------------------------------------------------------------------------------

USE PARKIND1 , ONLY: JPIM     ,JPRB

USE YOMCST   , ONLY: RG

USE YOMHOOK  , ONLY: LHOOK    ,DR_HOOK

USE YOMPHY   , ONLY: LRNUMX   ,LCLSATUR

USE YOMPHY3  , ONLY: BSFSI    ,BSFSN    ,BSFTI    ,BSFTN    ,EOASI    , &
 &                   EOASN    ,EOATI    ,EOATN    ,EODSI    ,EODSN    , &
 &                   EODTI    ,EODTN    ,FCM_DEL_A,FCM_DEL_D,FCM_MU_A , &
 &                   FCM_MU_D ,FCM_N_AI ,FCM_N_AL ,FCM_N_DI ,FCM_N_DL , &
 &                   FCM_N_GI ,FCM_N_GL ,FCM_P_AI ,FCM_P_AL ,FCM_P_DI , &
 &                   FCM_P_DL ,FCM_P_GI ,FCM_P_GL ,FCM_Q_AI ,FCM_Q_AL , &
 &                   FCM_Q_DI ,FCM_Q_DL ,FCM_Q_GI ,FCM_Q_GL ,N_SPBAND , &
 &                   REXP_NEB ,USAI     ,USAN     , &
 &                   USBI     ,USBN
                   
IMPLICIT NONE

INTEGER(KIND = JPIM), INTENT(IN)  :: KIDIA
INTEGER(KIND = JPIM), INTENT(IN)  :: KFDIA
INTEGER(KIND = JPIM), INTENT(IN)  :: KLON
INTEGER(KIND = JPIM), INTENT(IN)  :: KTDIA
INTEGER(KIND = JPIM), INTENT(IN)  :: KLEV

REAL   (KIND = JPRB), INTENT(IN)  :: PEPSNEB
REAL   (KIND = JPRB), INTENT(IN)  :: PDELP  (KLON, KLEV)
REAL   (KIND = JPRB), INTENT(IN)  :: PNEB   (KLON, KLEV)
REAL   (KIND = JPRB), INTENT(IN)  :: PQI    (KLON, KLEV)
REAL   (KIND = JPRB), INTENT(IN)  :: PQL    (KLON, KLEV)
REAL   (KIND = JPRB), INTENT(IN)  :: PR     (KLON, KLEV)
REAL   (KIND = JPRB), INTENT(IN)  :: PRES   (KLON, KLEV)
REAL   (KIND = JPRB), INTENT(IN)  :: PT     (KLON, KLEV)

REAL   (KIND = JPRB), INTENT(OUT) :: PBSFSI (KLON, KLEV)
REAL   (KIND = JPRB), INTENT(OUT) :: PBSFSL (KLON, KLEV)
REAL   (KIND = JPRB), INTENT(OUT) :: PBSFTI (KLON, KLEV)
REAL   (KIND = JPRB), INTENT(OUT) :: PBSFTL (KLON, KLEV)
REAL   (KIND = JPRB), INTENT(OUT) :: PEOASI (KLON, KLEV)
REAL   (KIND = JPRB), INTENT(OUT) :: PEOASL (KLON, KLEV)
REAL   (KIND = JPRB), INTENT(OUT) :: PEOATI (KLON, KLEV)
REAL   (KIND = JPRB), INTENT(OUT) :: PEOATL (KLON, KLEV)
REAL   (KIND = JPRB), INTENT(OUT) :: PEODSI (KLON, KLEV)
REAL   (KIND = JPRB), INTENT(OUT) :: PEODSL (KLON, KLEV)
REAL   (KIND = JPRB), INTENT(OUT) :: PEODTI (KLON, KLEV)
REAL   (KIND = JPRB), INTENT(OUT) :: PEODTL (KLON, KLEV)
REAL   (KIND = JPRB), INTENT(OUT) :: PUSAI  (KLON, KLEV)
REAL   (KIND = JPRB), INTENT(OUT) :: PUSAL  (KLON, KLEV)
REAL   (KIND = JPRB), INTENT(OUT) :: PUSBI  (KLON, KLEV)
REAL   (KIND = JPRB), INTENT(OUT) :: PUSBL  (KLON, KLEV)

CHARACTER(LEN = *)  , INTENT(IN)  :: CDLOCK

INTEGER(KIND = JPIM) :: ILEV_LAST
INTEGER(KIND = JPIM) :: JB, JLEV, JLEV2, JLON

REAL   (KIND = JPRB) :: ZCA, ZCD
REAL   (KIND = JPRB) :: ZEPSNEB1
REAL   (KIND = JPRB) :: ZHOOK_HANDLE
REAL   (KIND = JPRB) :: ZRHO

REAL   (KIND = JPRB) :: ZDEL0    (KLON, KLEV)
REAL   (KIND = JPRB) :: ZDEL0_EFF(KLON, KLEV)
REAL   (KIND = JPRB) :: ZEOAI    (KLON, KLEV)
REAL   (KIND = JPRB) :: ZEOAL    (KLON, KLEV)
REAL   (KIND = JPRB) :: ZEODI    (KLON, KLEV)
REAL   (KIND = JPRB) :: ZEODL    (KLON, KLEV)
REAL   (KIND = JPRB) :: ZGI      (KLON, KLEV)
REAL   (KIND = JPRB) :: ZGL      (KLON, KLEV)
REAL   (KIND = JPRB) :: ZIWC     (KLON, KLEV)
REAL   (KIND = JPRB) :: ZLWC     (KLON, KLEV)
REAL   (KIND = JPRB) :: ZNEB1    (KLON, KLEV)

REAL   (KIND = JPRB) :: ZGEOM    (KLON, KLEV, KLEV)

#include "abor1.intfb.h"

!-------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('AC_CLOUD_MODEL',0,ZHOOK_HANDLE)

! 1. Check number of arguments
! ----------------------------

IF (CDLOCK /= 'AC_CLOUD_MODEL') THEN
  CALL ABOR1('AC_CLOUD_MODEL: WRONG NUMBER OF ARGUMENTS!')
ENDIF

! 2. Computation of cloud optical properties
! ------------------------------------------

IF ( .NOT.LCLSATUR ) THEN

  ! 2.1 Old scheme
  ! --------------
  ! Old scheme ignores dependency of cloud optical coefficients on
  ! liquid/ice water content. Only mean saturation effect is taken 
  ! into account.

  ! fill arrays with namelist values
  DO JLEV = KTDIA, KLEV
    DO JLON = KIDIA, KFDIA

      ! absorption coefficient
      PEOASI(JLON, JLEV) = EOASI
      PEOASL(JLON, JLEV) = EOASN
      PEOATI(JLON, JLEV) = EOATI
      PEOATL(JLON, JLEV) = EOATN

      ! scattering coefficient
      PEODSI(JLON, JLEV) = EODSI
      PEODSL(JLON, JLEV) = EODSN
      PEODTI(JLON, JLEV) = EODTI
      PEODTL(JLON, JLEV) = EODTN

      ! back scatter fraction
      PBSFSI(JLON, JLEV) = BSFSI
      PBSFSL(JLON, JLEV) = BSFSN
      PBSFTI(JLON, JLEV) = BSFTI
      PBSFTL(JLON, JLEV) = BSFTN

      ! coefficients for computation of upscatter fraction
      PUSAI (JLON, JLEV) = USAI
      PUSAL (JLON, JLEV) = USAN
      PUSBI (JLON, JLEV) = USBI
      PUSBL (JLON, JLEV) = USBN

    ENDDO
  ENDDO

ELSE

  ! 2.2 New scheme
  ! --------------
  ! New scheme assumes dependency of cloud optical coefficients on
  ! liquid/ice water content. Saturation effect depends on cloud
  ! layers above and below.

  ZEPSNEB1 = PEPSNEB**REXP_NEB

  ! 2.2.1 Geometry factors
  ! ----------------------

  DO JLEV = KTDIA, KLEV
    DO JLON = KIDIA, KFDIA
      ZNEB1(JLON, JLEV) = PNEB(JLON, JLEV)**REXP_NEB
    ENDDO
  ENDDO

  IF ( LRNUMX ) THEN

    DO JLEV = KTDIA, KLEV
      DO JLEV2 = KTDIA, KLEV
        DO JLON = KIDIA, KFDIA
          ZGEOM(JLON, JLEV, JLEV2) = MIN( 1.0_JPRB, &
           & ZNEB1(JLON, JLEV2)/MAX(ZNEB1(JLON, JLEV), ZEPSNEB1) )
        ENDDO
      ENDDO
    ENDDO

  ELSE

    DO JLEV = KTDIA, KLEV
      DO JLEV2 = KTDIA, KLEV
        DO JLON = KIDIA, KFDIA
          ZGEOM(JLON, JLEV, JLEV2) = ZNEB1(JLON, JLEV2)
        ENDDO
      ENDDO
    ENDDO

  ENDIF

  ! reset diagonal elements to one
  DO JLEV = KTDIA, KLEV
    DO JLON = KIDIA, KFDIA
      ZGEOM(JLON, JLEV, JLEV) = 1.0_JPRB
    ENDDO
  ENDDO

  ! 2.2.2 Liquid/ice water content
  ! ------------------------------

  DO JLEV = KTDIA, KLEV
    DO JLON = KIDIA, KFDIA
      ZRHO             = PRES(JLON, JLEV)/(PR(JLON, JLEV)*PT(JLON, JLEV))
      ZIWC(JLON, JLEV) = ZRHO*PQI(JLON, JLEV)  ! cloud ice water content
      ZLWC(JLON, JLEV) = ZRHO*PQL(JLON, JLEV)  ! cloud liquid water content
    ENDDO
  ENDDO

  ! loop through spectral bands
  DO JB = 1, N_SPBAND

    ! 2.2.3 Pade approximants for k_abs, k_scat and g
    ! -----------------------------------------------

    CALL FIT1(ZIWC, FCM_N_AI(JB), FCM_P_AI(JB, :), FCM_Q_AI(JB, :), ZEOAI)
    CALL FIT1(ZLWC, FCM_N_AL(JB), FCM_P_AL(JB, :), FCM_Q_AL(JB, :), ZEOAL)
    CALL FIT1(ZIWC, FCM_N_DI(JB), FCM_P_DI(JB, :), FCM_Q_DI(JB, :), ZEODI)
    CALL FIT1(ZLWC, FCM_N_DL(JB), FCM_P_DL(JB, :), FCM_Q_DL(JB, :), ZEODL)
    CALL FIT1(ZIWC, FCM_N_GI(JB), FCM_P_GI(JB, :), FCM_Q_GI(JB, :), ZGI  )
    CALL FIT1(ZLWC, FCM_N_GL(JB), FCM_P_GL(JB, :), FCM_Q_GL(JB, :), ZGL  )

    DO JLEV = KTDIA, KLEV
      DO JLON = KIDIA, KFDIA

        ! temporary step (division by gravity acceleration), will be
        ! removed when the new fits are introduced
        ZEOAI(JLON, JLEV) = ZEOAI(JLON, JLEV)/RG
        ZEOAL(JLON, JLEV) = ZEOAL(JLON, JLEV)/RG
        ZEODI(JLON, JLEV) = ZEODI(JLON, JLEV)/RG
        ZEODL(JLON, JLEV) = ZEODL(JLON, JLEV)/RG

        ! 2.2.4 Truncation of asymmetry factor
        ! ------------------------------------

        ZGI(JLON, JLEV) = MIN(ZGI(JLON, JLEV), 1.0_JPRB)
        ZGL(JLON, JLEV) = MIN(ZGL(JLON, JLEV), 1.0_JPRB)

        ! 2.2.5 Unsaturated optical depth delta0
        ! --------------------------------------

        ZDEL0(JLON, JLEV) = PDELP(JLON, JLEV)*( &
         & PQI(JLON, JLEV)*(ZEOAI(JLON, JLEV) + ZEODI(JLON, JLEV)) + &
         & PQL(JLON, JLEV)*(ZEOAL(JLON, JLEV) + ZEODL(JLON, JLEV)) )

      ENDDO
    ENDDO

    ! Loop through levels have to be interrupted here since the
    ! computation of delta0_eff requires information from all levels.

    ! loop through levels
    DO JLEV = KTDIA, KLEV

      ! 2.2.6 Effective optical depth delta0_eff
      ! ----------------------------------------

      ! JB = 1 (solar band)   => ILEV_LAST = JLEV (current layer)
      ! JB = 2 (thermal band) => ILEV_LAST = KLEV (bottom layer)
      ILEV_LAST = JLEV*(2 - JB) + KLEV*(JB - 1)

      DO JLON = KIDIA, KFDIA
        ZDEL0_EFF(JLON, JLEV) = 0.0_JPRB
      ENDDO

      DO JLEV2 = KTDIA, ILEV_LAST
        DO JLON = KIDIA, KFDIA
          ZDEL0_EFF(JLON, JLEV) = ZDEL0_EFF(JLON, JLEV) + &
           & ZGEOM(JLON, JLEV, JLEV2)*ZDEL0(JLON, JLEV2)
        ENDDO
      ENDDO

      ! 2.2.7 Saturated k_abs, k_scat
      ! -----------------------------

      DO JLON = KIDIA, KFDIA

        ! saturation factors c_abs, c_scat
        ZCA = 1.0_JPRB/( 1.0_JPRB + &
         & (ZDEL0_EFF(JLON, JLEV)/FCM_DEL_A(JB))**FCM_MU_A(JB) )
        ZCD = 1.0_JPRB/( 1.0_JPRB + &
         & (ZDEL0_EFF(JLON, JLEV)/FCM_DEL_D(JB))**FCM_MU_D(JB) )

        ! saturated absorption coefficient k_abs
        ZEOAI(JLON, JLEV) = ZCA*ZEOAI(JLON, JLEV)
        ZEOAL(JLON, JLEV) = ZCA*ZEOAL(JLON, JLEV)

        ! saturated scattering coefficient k_scat
        ZEODI(JLON, JLEV) = ZCD*ZEODI(JLON, JLEV)
        ZEODL(JLON, JLEV) = ZCD*ZEODL(JLON, JLEV)

      ENDDO

    ! end of loop through levels
    ENDDO

    ! 2.2.8 Fill output arrays
    ! ------------------------

    IF ( JB == 1 ) THEN

      ! solar band
      DO JLEV = KTDIA, KLEV
        DO JLON = KIDIA, KFDIA
          PEOASI(JLON, JLEV) = ZEOAI(JLON, JLEV)
          PEOASL(JLON, JLEV) = ZEOAL(JLON, JLEV)
          PEODSI(JLON, JLEV) = ZEODI(JLON, JLEV)
          PEODSL(JLON, JLEV) = ZEODL(JLON, JLEV)
          PBSFSI(JLON, JLEV) = (4.0_JPRB + ZGI(JLON, JLEV))/ &
           & (8.0_JPRB + 8.0_JPRB*ZGI(JLON, JLEV))
          PBSFSL(JLON, JLEV) = (4.0_JPRB + ZGL(JLON, JLEV))/ &
           & (8.0_JPRB + 8.0_JPRB*ZGL(JLON, JLEV))
        ENDDO
      ENDDO

    ELSEIF ( JB == 2 ) THEN

      ! thermal band
      DO JLEV = KTDIA, KLEV
        DO JLON = KIDIA, KFDIA
          PEOATI(JLON, JLEV) = ZEOAI(JLON, JLEV)
          PEOATL(JLON, JLEV) = ZEOAL(JLON, JLEV)
          PEODTI(JLON, JLEV) = ZEODI(JLON, JLEV)
          PEODTL(JLON, JLEV) = ZEODL(JLON, JLEV)
          PBSFTI(JLON, JLEV) = (4.0_JPRB + ZGI(JLON, JLEV))/ &
           & (8.0_JPRB + 8.0_JPRB*ZGI(JLON, JLEV))
          PBSFTL(JLON, JLEV) = (4.0_JPRB + ZGL(JLON, JLEV))/ &
           & (8.0_JPRB + 8.0_JPRB*ZGL(JLON, JLEV))
        ENDDO
      ENDDO

    ENDIF

  ! end of loop through spectral bands
  ENDDO

  ! coefficients for computation of upscatter fraction (solar band)
  DO JLEV = KTDIA, KLEV
    DO JLON = KIDIA, KFDIA
      PUSAI(JLON, JLEV) = 2.0_JPRB*PBSFSI(JLON, JLEV) - 1.0_JPRB
      PUSAL(JLON, JLEV) = 2.0_JPRB*PBSFSL(JLON, JLEV) - 1.0_JPRB
      PUSBI(JLON, JLEV) = 0.0_JPRB
      PUSBL(JLON, JLEV) = 0.0_JPRB
    ENDDO
  ENDDO

ENDIF

IF (LHOOK) CALL DR_HOOK('AC_CLOUD_MODEL',1,ZHOOK_HANDLE)

! ------------------------------------------------------------------------------

CONTAINS

! Private subroutines/functions
! -----------------------------

! P.1 Subroutine for evaluating Pade approximants
! -----------------------------------------------

SUBROUTINE FIT1(PCWC, PN, PP, PQ, POUT)

! Interface:
! ----------
! INPUT:
!   PCWC - liquid or ice water content
!   PN   - scaling exponent
!   PP   - Pade coefficients in numerator
!   PQ   - Pade coefficients in denominator
!
! OUTPUT:
!   POUT - fitted quantity

REAL(KIND = JPRB), INTENT(IN)  :: PCWC(KLON, KLEV)
REAL(KIND = JPRB), INTENT(IN)  :: PN
REAL(KIND = JPRB), INTENT(IN)  :: PP(0:3)
REAL(KIND = JPRB), INTENT(IN)  :: PQ(1:3)

REAL(KIND = JPRB), INTENT(OUT) :: POUT(KLON, KLEV)

INTEGER(KIND = JPIM) :: JLON, JLEV

REAL(KIND = JPRB) :: ZCWC1, ZP, ZQ

REAL(KIND = JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('AC_CLOUD_MODEL:FIT1',0,ZHOOK_HANDLE)

DO JLEV = KTDIA, KLEV
  DO JLON = KIDIA, KFDIA

    ZCWC1 = PCWC(JLON, JLEV)**PN

    ZP = PP(0)    + ZCWC1*( PP(1) + ZCWC1*( PP(2) + ZCWC1*PP(3) ) )
    ZQ = 1.0_JPRB + ZCWC1*( PQ(1) + ZCWC1*( PQ(2) + ZCWC1*PQ(3) ) )

    POUT(JLON, JLEV) = EXP(ZP/ZQ)

  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('AC_CLOUD_MODEL:FIT1',1,ZHOOK_HANDLE)

END SUBROUTINE FIT1

END SUBROUTINE AC_CLOUD_MODEL
