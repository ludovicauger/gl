SUBROUTINE AC_CLOUD_MODEL2(                          &
 & KIDIA    ,KFDIA    ,KLON     ,KTDIA    ,KLEV     ,&
 & PEPSNEB  ,PDELP    ,PNEB     ,PQI      ,PQL      ,&
 & PR       ,PAPRSF   ,PT       ,PBSFSI   ,PBSFSL   ,&
 & PBSFTI   ,PBSFTL   ,PEOASI   ,PEOASL   ,PEOATI   ,&
 & PEOATL   ,PEODSI   ,PEODSL   ,PEODTI   ,PEODTL   ,&
 & PUSAI    ,PUSAL    ,PUSBI    ,PUSBL               &
 & )

! Purpose:
! --------
!   AC_CLOUD_MODEL2 - Computes cloud optical coefficients taking into
!   account liquid/ice water content and in case of solar absorption
!   also non-local saturation effect caused by cloud layers above.
!   This version is part of ACRANEB2 scheme, original ACRANEB uses
!   frozen version of AC_CLOUD_MODEL.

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
!   PAPRSF  - full level pressure
!   PT      - temperature

! OUTPUT:
!   PBSF[X][Y] - back scatter fraction beta
!   PEOA[X][Y] - absorption coefficient k_abs
!   PEOD[X][Y] - scattering coefficient k_scat (D = diffuse)
!   PUSA[Y]    - coefficient in numerator of upscatter fraction   (solar band)
!   PUSB[Y]    - coefficient in denominator of upscatter fraction (solar band)

!     [X] - spectral band: S - solar
!                          T - thermal
!     [Y] - water phase:   I - ice
!                          L - liquid

! Externals:
! ----------

! Method:
! -------


! Reference:
! ----------


! Author:
! -------
!   2006-02, J.-F. Geleyn, J. Masek (original AC_CLOUD_MODEL)

! Modifications:
! --------------
!   2006-06, R. Brozkova
!   Code optimization.
!
!   2009-07, K. Yessad
!   Remove CDLOCK + some cleanings.
!
!   2013-11, J. Masek
!   Ice clouds based on Edwards et al. 2007 data, unified saturation
!   formula for cloud solar absorption, revised geometry factors for
!   effective cloud optical depth. Upgraded to AC_CLOUD_MODEL2,
!   phasing to cy40t1.
! End Modifications
!-------------------------------------------------------------------------------

USE PARKIND1 ,ONLY: JPIM     ,JPRB

USE YOMCST   ,ONLY: RG

USE YOMHOOK  ,ONLY: LHOOK    ,DR_HOOK

USE YOMPHY   ,ONLY: YRPHY

USE YOMPHY3  ,ONLY: YRPHY3, N_SPBAND

!-------------------------------------------------------------------------------
                   
IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA
INTEGER(KIND=JPIM),INTENT(IN) :: KFDIA
INTEGER(KIND=JPIM),INTENT(IN) :: KLON
INTEGER(KIND=JPIM),INTENT(IN) :: KTDIA
INTEGER(KIND=JPIM),INTENT(IN) :: KLEV

REAL(KIND=JPRB),INTENT(IN)  :: PEPSNEB
REAL(KIND=JPRB),INTENT(IN)  :: PDELP  (KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)  :: PNEB   (KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)  :: PQI    (KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)  :: PQL    (KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)  :: PR     (KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)  :: PAPRSF (KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)  :: PT     (KLON,KLEV)
REAL(KIND=JPRB),INTENT(OUT) :: PBSFSI (KLON,KLEV)
REAL(KIND=JPRB),INTENT(OUT) :: PBSFSL (KLON,KLEV)
REAL(KIND=JPRB),INTENT(OUT) :: PBSFTI (KLON,KLEV)
REAL(KIND=JPRB),INTENT(OUT) :: PBSFTL (KLON,KLEV)
REAL(KIND=JPRB),INTENT(OUT) :: PEOASI (KLON,KLEV)
REAL(KIND=JPRB),INTENT(OUT) :: PEOASL (KLON,KLEV)
REAL(KIND=JPRB),INTENT(OUT) :: PEOATI (KLON,KLEV)
REAL(KIND=JPRB),INTENT(OUT) :: PEOATL (KLON,KLEV)
REAL(KIND=JPRB),INTENT(OUT) :: PEODSI (KLON,KLEV)
REAL(KIND=JPRB),INTENT(OUT) :: PEODSL (KLON,KLEV)
REAL(KIND=JPRB),INTENT(OUT) :: PEODTI (KLON,KLEV)
REAL(KIND=JPRB),INTENT(OUT) :: PEODTL (KLON,KLEV)
REAL(KIND=JPRB),INTENT(OUT) :: PUSAI  (KLON,KLEV)
REAL(KIND=JPRB),INTENT(OUT) :: PUSAL  (KLON,KLEV)
REAL(KIND=JPRB),INTENT(OUT) :: PUSBI  (KLON,KLEV)
REAL(KIND=JPRB),INTENT(OUT) :: PUSBL  (KLON,KLEV)

!-------------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JB,JLEV,JLEV2,JLON

REAL(KIND=JPRB) :: ZCA,ZRHO,ZRRG,ZTRLI
REAL(KIND=JPRB) :: ZHOOK_HANDLE

REAL(KIND=JPRB) :: ZDEL0_EFF(KLON,KLEV)
REAL(KIND=JPRB) :: ZDEL0    (KLON,KLEV,N_SPBAND)
REAL(KIND=JPRB) :: ZEOAI    (KLON,KLEV,N_SPBAND)
REAL(KIND=JPRB) :: ZEOAL    (KLON,KLEV,N_SPBAND)
REAL(KIND=JPRB) :: ZEODI    (KLON,KLEV,N_SPBAND)
REAL(KIND=JPRB) :: ZEODL    (KLON,KLEV,N_SPBAND)
REAL(KIND=JPRB) :: ZGI      (KLON,KLEV,N_SPBAND)
REAL(KIND=JPRB) :: ZGL      (KLON,KLEV,N_SPBAND)
REAL(KIND=JPRB) :: ZIWC1    (KLON,KLEV)
REAL(KIND=JPRB) :: ZLWC1    (KLON,KLEV)
REAL(KIND=JPRB) :: ZNEB1    (KLON,KLEV)

REAL(KIND=JPRB) :: ZGEOM(KLON,KLEV,KLEV)
 
LOGICAL :: LLQI(KLON,KLEV),LLQL(KLON,KLEV)

!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AC_CLOUD_MODEL2',0,ZHOOK_HANDLE)
ASSOCIATE(FCM_Q_DI=>YRPHY3%FCM_Q_DI, USAI=>YRPHY3%USAI, &
 & FCM_Q_DL=>YRPHY3%FCM_Q_DL, EODSI=>YRPHY3%EODSI, EODSN=>YRPHY3%EODSN, &
 & USAN=>YRPHY3%USAN, FCM_P_DL=>YRPHY3%FCM_P_DL, FCM_P_DI=>YRPHY3%FCM_P_DI, &
 & BSFTI=>YRPHY3%BSFTI, BSFTN=>YRPHY3%BSFTN, FCM_Q_GI=>YRPHY3%FCM_Q_GI, &
 & FCM_Q_GL=>YRPHY3%FCM_Q_GL, EODTN=>YRPHY3%EODTN, EODTI=>YRPHY3%EODTI, &
 & EOATI=>YRPHY3%EOATI, FCM_Q_AI=>YRPHY3%FCM_Q_AI, EOATN=>YRPHY3%EOATN, &
 & FCM_Q_AL=>YRPHY3%FCM_Q_AL, USBN=>YRPHY3%USBN, REXP_NEB=>YRPHY3%REXP_NEB, &
 & USBI=>YRPHY3%USBI, FCM_P_GI=>YRPHY3%FCM_P_GI, BSFSN=>YRPHY3%BSFSN, &
 & BSFSI=>YRPHY3%BSFSI, FCM_P_GL=>YRPHY3%FCM_P_GL, FCM_P_AL=>YRPHY3%FCM_P_AL, &
 & FCM_P_AI=>YRPHY3%FCM_P_AI, EOASN=>YRPHY3%EOASN, EOASI=>YRPHY3%EOASI, &
 & FCM_DEL_A=>YRPHY3%FCM_DEL_A, &
 & LCLSATUR=>YRPHY%LCLSATUR)
!-------------------------------------------------------------------------------

! 1. Computation of cloud optical properties
! ------------------------------------------

IF ( .NOT.LCLSATUR ) THEN

  ! 1.1 Old scheme
  ! --------------
  ! Old scheme ignores dependency of cloud optical coefficients on
  ! liquid/ice water content. Only mean saturation effect is taken 
  ! into account.

  ! fill arrays with namelist values
  DO JLEV=KTDIA,KLEV
    DO JLON=KIDIA,KFDIA

      ! absorption coefficient
      PEOASI(JLON,JLEV)=EOASI
      PEOASL(JLON,JLEV)=EOASN
      PEOATI(JLON,JLEV)=EOATI
      PEOATL(JLON,JLEV)=EOATN

      ! scattering coefficient
      PEODSI(JLON,JLEV)=EODSI
      PEODSL(JLON,JLEV)=EODSN
      PEODTI(JLON,JLEV)=EODTI
      PEODTL(JLON,JLEV)=EODTN

      ! back scatter fraction
      PBSFSI(JLON,JLEV)=BSFSI
      PBSFSL(JLON,JLEV)=BSFSN
      PBSFTI(JLON,JLEV)=BSFTI
      PBSFTL(JLON,JLEV)=BSFTN

      ! coefficients for computation of upscatter fraction
      PUSAI (JLON,JLEV)=USAI
      PUSAL (JLON,JLEV)=USAN
      PUSBI (JLON,JLEV)=USBI
      PUSBL (JLON,JLEV)=USBN

    ENDDO
  ENDDO

ELSE

  ! 1.2 New scheme
  ! --------------
  ! New scheme assumes dependency of cloud optical coefficients on
  ! liquid/ice water content. It introduces solar cloud saturation
  ! depending on cloud layers above and below.

  ! auxiliary parameters
  ZTRLI=EXP(-250._JPRB)
  ZRRG =1._JPRB/RG

  ! logical keys for skipping points without cloud liquid/ice
  LLQI(:,:)=PQI(:,:) > 0._JPRB
  LLQL(:,:)=PQL(:,:) > 0._JPRB

  ! 1.2.1 Cloud geometry factors
  ! ----------------------------

  DO JLEV=KTDIA,KLEV
    DO JLON=KIDIA,KFDIA
      ZNEB1(JLON,JLEV)=PNEB(JLON,JLEV)**REXP_NEB
    ENDDO
  ENDDO

  DO JLEV=KTDIA,KLEV
    DO JLEV2=KTDIA,KLEV
      DO JLON=KIDIA,KFDIA
        ZGEOM(JLON,JLEV,JLEV2)=ZNEB1(JLON,JLEV2)
      ENDDO
    ENDDO
  ENDDO

  ! reset diagonal elements to one
  DO JLEV=KTDIA,KLEV
    DO JLON=KIDIA,KFDIA
      ZGEOM(JLON,JLEV,JLEV)=1.0_JPRB
    ENDDO
  ENDDO

  ! 1.2.2 Liquid/ice water content
  ! ------------------------------

  DO JLEV=KTDIA,KLEV
    DO JLON=KIDIA,KFDIA
      ZRHO=PAPRSF(JLON,JLEV)/(PR(JLON,JLEV)*PT(JLON,JLEV))

      ! cloud ice water content
      IF ( LLQI(JLON,JLEV) ) THEN
        ZIWC1(JLON,JLEV)=LOG(MAX(ZRHO*PQI(JLON,JLEV),ZTRLI))
      ELSE
        ZIWC1(JLON,JLEV)=0._JPRB
      ENDIF

      ! cloud liquid water content
      IF ( LLQL(JLON,JLEV) ) THEN
        ZLWC1(JLON,JLEV)=LOG(MAX(ZRHO*PQL(JLON,JLEV),ZTRLI))
      ELSE
        ZLWC1(JLON,JLEV)=0._JPRB
      ENDIF

    ENDDO
  ENDDO

  ! 1.2.3 Unsaturated optical depths
  ! --------------------------------

  ! initialize arrays for the case of no clouds
  ZEOAI(:,:,:)=0._JPRB
  ZEOAL(:,:,:)=0._JPRB
  ZEODI(:,:,:)=0._JPRB
  ZEODL(:,:,:)=0._JPRB
  ZGI  (:,:,:)=0._JPRB
  ZGL  (:,:,:)=0._JPRB

  ! loop through spectral bands
  DO JB=1,N_SPBAND

    ! Pade approximants for k_abs, k_scat and g
    CALL FIT1(ZIWC1,FCM_P_AI(JB,:),FCM_Q_AI(JB,:),ZEOAI(1,1,JB))
    CALL FIT1(ZLWC1,FCM_P_AL(JB,:),FCM_Q_AL(JB,:),ZEOAL(1,1,JB))
    CALL FIT1(ZIWC1,FCM_P_DI(JB,:),FCM_Q_DI(JB,:),ZEODI(1,1,JB))
    CALL FIT1(ZLWC1,FCM_P_DL(JB,:),FCM_Q_DL(JB,:),ZEODL(1,1,JB))
    CALL FIT1(ZIWC1,FCM_P_GI(JB,:),FCM_Q_GI(JB,:),ZGI  (1,1,JB))
    CALL FIT1(ZLWC1,FCM_P_GL(JB,:),FCM_Q_GL(JB,:),ZGL  (1,1,JB))

    DO JLEV=KTDIA,KLEV
      DO JLON=KIDIA,KFDIA

        ! unscale k_abs, k_scat, convert units to [1/Pa],
        ! unscale asymmetry factor
        IF ( LLQI(JLON,JLEV) ) THEN
          ZEOAI(JLON,JLEV,JB)=EXP(ZEOAI(JLON,JLEV,JB))*ZRRG
          ZEODI(JLON,JLEV,JB)=EXP(ZEODI(JLON,JLEV,JB))*ZRRG
          ZGI  (JLON,JLEV,JB)=1.0_JPRB/ &
           & (1.0_JPRB+EXP(-2.0_JPRB*ZGI(JLON,JLEV,JB)))
        ENDIF
        IF ( LLQL(JLON,JLEV) ) THEN
          ZEOAL(JLON,JLEV,JB)=EXP(ZEOAL(JLON,JLEV,JB))*ZRRG
          ZEODL(JLON,JLEV,JB)=EXP(ZEODL(JLON,JLEV,JB))*ZRRG
          ZGL  (JLON,JLEV,JB)=1.0_JPRB/ &
           & (1.0_JPRB+EXP(-2.0_JPRB*ZGL(JLON,JLEV,JB)))
        ENDIF

        ! unsaturated optical depth delta0
        ZDEL0(JLON,JLEV,JB)=PDELP(JLON,JLEV)*(                       &
         & PQI(JLON,JLEV)*(ZEOAI(JLON,JLEV,JB)+ZEODI(JLON,JLEV,JB))+ &
         & PQL(JLON,JLEV)*(ZEOAL(JLON,JLEV,JB)+ZEODL(JLON,JLEV,JB)))

      ENDDO
    ENDDO

  ! end of loop through spectral bands
  ENDDO

  ! 1.2.4 Solar saturation
  ! ----------------------

  JB=1

  ! loop through levels
  DO JLEV=KTDIA,KLEV

    ! sum effective optical depth: 1, ..., JLEV
    DO JLON=KIDIA,KFDIA
      ZDEL0_EFF(JLON,JLEV)=0._JPRB
    ENDDO
!cdir outerunroll=8
    DO JLEV2=KTDIA,JLEV
      DO JLON=KIDIA,KFDIA
        ZDEL0_EFF(JLON,JLEV)=ZDEL0_EFF(JLON,JLEV)+ &
         & ZGEOM(JLON,JLEV,JLEV2)*ZDEL0(JLON,JLEV2,JB)
      ENDDO
    ENDDO

    DO JLON=KIDIA,KFDIA

      ! saturation factor c_abs
      ZCA=FCM_DEL_A(JB)/(FCM_DEL_A(JB)+ZDEL0_EFF(JLON,JLEV))

      ! saturated absorption coefficient k_abs
      ZEOAI(JLON,JLEV,JB)=ZCA*ZEOAI(JLON,JLEV,JB)
      ZEOAL(JLON,JLEV,JB)=ZCA*ZEOAL(JLON,JLEV,JB)

    ENDDO

  ! end of loop through levels
  ENDDO

  ! 1.2.5 Fill output arrays
  ! ------------------------

  ! solar band
  JB=1
  DO JLEV=KTDIA,KLEV
    DO JLON=KIDIA,KFDIA
      PEOASI(JLON,JLEV)=ZEOAI(JLON,JLEV,JB)
      PEOASL(JLON,JLEV)=ZEOAL(JLON,JLEV,JB)
      PEODSI(JLON,JLEV)=ZEODI(JLON,JLEV,JB)
      PEODSL(JLON,JLEV)=ZEODL(JLON,JLEV,JB)
      PBSFSI(JLON,JLEV)=(4.0_JPRB+ZGI(JLON,JLEV,JB))/ &
       & (8.0_JPRB+8.0_JPRB*ZGI(JLON,JLEV,JB))
      PBSFSL(JLON,JLEV)=(4.0_JPRB+ZGL(JLON,JLEV,JB))/ &
       & (8.0_JPRB+8.0_JPRB*ZGL(JLON,JLEV,JB))

      ! coefficients for computation of upscatter fraction
      PUSAI(JLON,JLEV)=2.0_JPRB*PBSFSI(JLON,JLEV)-1.0_JPRB
      PUSAL(JLON,JLEV)=2.0_JPRB*PBSFSL(JLON,JLEV)-1.0_JPRB
      PUSBI(JLON,JLEV)=0.0_JPRB
      PUSBL(JLON,JLEV)=0.0_JPRB
    ENDDO
  ENDDO

  ! thermal band
  JB=2
  DO JLEV=KTDIA,KLEV
    DO JLON=KIDIA,KFDIA
      PEOATI(JLON,JLEV)=ZEOAI(JLON,JLEV,JB)
      PEOATL(JLON,JLEV)=ZEOAL(JLON,JLEV,JB)
      PEODTI(JLON,JLEV)=ZEODI(JLON,JLEV,JB)
      PEODTL(JLON,JLEV)=ZEODL(JLON,JLEV,JB)
      PBSFTI(JLON,JLEV)=(4.0_JPRB+ZGI(JLON,JLEV,JB))/ &
       & (8.0_JPRB+8.0_JPRB*ZGI(JLON,JLEV,JB))
      PBSFTL(JLON,JLEV)=(4.0_JPRB+ZGL(JLON,JLEV,JB))/ &
       & (8.0_JPRB+8.0_JPRB*ZGL(JLON,JLEV,JB))
    ENDDO
  ENDDO

ENDIF

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('AC_CLOUD_MODEL2',1,ZHOOK_HANDLE)

! ------------------------------------------------------------------------------

CONTAINS

! Private subroutines/functions
! -----------------------------

! P.1 Subroutine for evaluating Pade approximants
! -----------------------------------------------

SUBROUTINE FIT1(PCWC1,PP,PQ,POUT)

! Interface:
! ----------
! INPUT:
!   PCWC1 - scaled liquid or ice water content
!   PP    - Pade coefficients in numerator
!   PQ    - Pade coefficients in denominator

! OUTPUT:
!   POUT - scaled fitted quantity

REAL(KIND=JPRB),INTENT(IN)  :: PCWC1(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)  :: PP(0:3)
REAL(KIND=JPRB),INTENT(IN)  :: PQ(1:3)
REAL(KIND=JPRB),INTENT(OUT) :: POUT(KLON,KLEV)

INTEGER(KIND=JPIM) :: JLON,JLEV

REAL(KIND=JPRB) :: ZCWC1,ZP,ZQ

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('AC_CLOUD_MODEL2:FIT1',0,ZHOOK_HANDLE)
ASSOCIATE(FCM_Q_DI=>YRPHY3%FCM_Q_DI, USAI=>YRPHY3%USAI, &
 & FCM_Q_DL=>YRPHY3%FCM_Q_DL, EODSI=>YRPHY3%EODSI, EODSN=>YRPHY3%EODSN, &
 & USAN=>YRPHY3%USAN, FCM_P_DL=>YRPHY3%FCM_P_DL, FCM_P_DI=>YRPHY3%FCM_P_DI, &
 & BSFTI=>YRPHY3%BSFTI, BSFTN=>YRPHY3%BSFTN, FCM_Q_GI=>YRPHY3%FCM_Q_GI, &
 & FCM_Q_GL=>YRPHY3%FCM_Q_GL, EODTN=>YRPHY3%EODTN, EODTI=>YRPHY3%EODTI, &
 & EOATI=>YRPHY3%EOATI, FCM_Q_AI=>YRPHY3%FCM_Q_AI, EOATN=>YRPHY3%EOATN, &
 & FCM_Q_AL=>YRPHY3%FCM_Q_AL, USBN=>YRPHY3%USBN, REXP_NEB=>YRPHY3%REXP_NEB, &
 & USBI=>YRPHY3%USBI, FCM_P_GI=>YRPHY3%FCM_P_GI, BSFSN=>YRPHY3%BSFSN, &
 & BSFSI=>YRPHY3%BSFSI, FCM_P_GL=>YRPHY3%FCM_P_GL, FCM_P_AL=>YRPHY3%FCM_P_AL, &
 & FCM_P_AI=>YRPHY3%FCM_P_AI, EOASN=>YRPHY3%EOASN, EOASI=>YRPHY3%EOASI, &
 & FCM_DEL_A=>YRPHY3%FCM_DEL_A, &
 & LCLSATUR=>YRPHY%LCLSATUR)

DO JLEV=KTDIA,KLEV
  DO JLON=KIDIA,KFDIA
    ZCWC1=PCWC1(JLON,JLEV)
    ZP=PP(0)   +ZCWC1*(PP(1)+ZCWC1*(PP(2)+ZCWC1*PP(3)))
    ZQ=1.0_JPRB+ZCWC1*(PQ(1)+ZCWC1*(PQ(2)+ZCWC1*PQ(3)))
    POUT(JLON,JLEV)=ZP/ZQ
  ENDDO
ENDDO

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('AC_CLOUD_MODEL2:FIT1',1,ZHOOK_HANDLE)

END SUBROUTINE FIT1

END SUBROUTINE AC_CLOUD_MODEL2
