      SUBROUTINE ARO_GROUND_DIAG_2ISBA( KBL, KGPCOMP, KLON, KST, KEND, &
           & KDGUNG, KDGUXG, KDLUNG, KDLUXG, OSURFEX_KFROM, &
           & PINDX, PINDY, PLSM, PARG, PSAB, PD2, PTSN, PWSN, &
           & PTP2, PWS2, PWP2, PWSI2, PWPI2, PWR2, PSNA2, PSND2, PHV2 )

      USE PARKIND1, ONLY : JPRB, JPIM
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK

!!****  *ARO_GROUND_DIAG_2ISBA*

!!    PURPOSE
!!    -------
!      Get surface diagnostics corresponding to the "old isba" scheme in ALADIN/ARPEGE

!!**  METHOD
!!    ------

!!    EXTERNAL
!!    --------

!!    IMPLICIT ARGUMENTS
!!    ------------------

!!    REFERENCE
!!    ---------

!!    AUTHOR
!!    ------
!       F. Taillefer  06/2016

!!    MODIFICATIONS
!!    -------------
!-------------------------------------------------------------------------------------
!*       0.     DECLARATIONS
!               ------------

USE MODD_SURF_PAR,     ONLY : XUNDEF
USE MODD_CSTS,         ONLY : XTT, XRHOLW
USE MODD_FROMMPA,      ONLY : CPROGRAM_MSE
USE MODD_SURFEX_ARO,   ONLY : YSURFEX_ARO_CUR

<<<<<<< HEAD
=======
USE MODI_GOTO_SURFEX
>>>>>>> mf-CY46T1_bf.02
USE MODI_GET_SURF_VAR_2ISBA

USE YOMCT0, ONLY : LELAM
USE YOMPHY1, ONLY : YRPHY1

IMPLICIT NONE

!*      0.1    declarations of arguments

INTEGER(KIND=JPIM), INTENT(IN)  :: KBL       ! NPROMA-packet number
INTEGER(KIND=JPIM), INTENT(IN)  :: KGPCOMP
INTEGER(KIND=JPIM), INTENT(IN)  :: KLON      ! horizontal dimension
INTEGER(KIND=JPIM), INTENT(IN)  :: KST       ! start of physical values
INTEGER(KIND=JPIM), INTENT(IN)  :: KEND      ! end of physical values
INTEGER(KIND=JPIM), INTENT(IN)  :: KDGUNG, KDGUXG,KDLUNG, KDLUXG ! dim param to fill E-Zone

LOGICAL,            INTENT(IN)  :: OSURFEX_KFROM  ! for communications

REAL(KIND=JPRB), DIMENSION(KLON), INTENT(IN) :: PINDX     ! x coordinate on the plane
REAL(KIND=JPRB), DIMENSION(KLON), INTENT(IN) :: PINDY     ! y coordinate on the plane

REAL(KIND=JPRB), DIMENSION(KLON), INTENT(IN) :: PLSM      ! Atmospheric land-sea mask
REAL(KIND=JPRB), DIMENSION(KLON), INTENT(IN) :: PARG      ! Atmospheric clay
REAL(KIND=JPRB), DIMENSION(KLON), INTENT(IN) :: PSAB      ! Atmospheric sand
REAL(KIND=JPRB), DIMENSION(KLON), INTENT(IN) :: PD2       ! Atmospheric layers depth (m)
REAL(KIND=JPRB), DIMENSION(KLON), INTENT(IN) :: PTSN      ! Surface temperature
REAL(KIND=JPRB), DIMENSION(KLON), INTENT(IN) :: PWSN      ! Snow reservoir

REAL(KIND=JPRB), DIMENSION(KLON), INTENT(INOUT) :: PTP2    ! Soil Temperature  (K)
REAL(KIND=JPRB), DIMENSION(KLON), INTENT(INOUT) :: PWP2    ! Soil Water Content (mm)
REAL(KIND=JPRB), DIMENSION(KLON), INTENT(INOUT) :: PWS2    ! Surf Water Content (mm)
REAL(KIND=JPRB), DIMENSION(KLON), INTENT(INOUT) :: PWSI2   ! Surf Ice Content (mm)
REAL(KIND=JPRB), DIMENSION(KLON), INTENT(INOUT) :: PWPI2   ! Soil Ice Content (mm)
REAL(KIND=JPRB), DIMENSION(KLON), INTENT(INOUT) :: PWR2    ! Water Intercepted (kg/m2)
REAL(KIND=JPRB), DIMENSION(KLON), INTENT(INOUT) :: PSNA2   ! Snow albedo
REAL(KIND=JPRB), DIMENSION(KLON), INTENT(INOUT) :: PSND2   ! Snow density  (kg/m2)
REAL(KIND=JPRB), DIMENSION(KLON), INTENT(INOUT) :: PHV2    ! Halstead coefficient

!*      0.2    declarations of local variables

REAL, DIMENSION(KLON) :: ZNATURE

REAL, DIMENSION(KLON) :: ZSWI1, ZSWI2, ZTG2, ZWGI1, ZWGI2, ZSNA, ZSND, ZWR, ZHV
REAL, DIMENSION(KLON) :: ZWWILT, ZWFC, ZWSAT
REAL, DIMENSION(KLON) :: ZWS,ZWP

INTEGER :: JI   ! loop counter

REAL :: ZD1              ! Depth of the first layer

REAL :: ZDGUN            ! y dimension of C+I+E zone
REAL :: ZDGUX            ! y dimension of C+I zone
REAL :: ZDLUN            ! x dimension of C+I+E zone
REAL :: ZDLUX            ! x dimension of C+I zone
REAL, DIMENSION(KLON)    :: ZEMASK  ! E-zone mask

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ARO_GROUND_DIAG_2ISBA',0,ZHOOK_HANDLE)

ASSOCIATE(GWFC=>YRPHY1%GWFC,GWWILT=>YRPHY1%GWWILT,G1WSAT=>YRPHY1%G1WSAT, &
 & GWPIMX=>YRPHY1%GWPIMX,EWWILT=>YRPHY1%EWWILT,EWFC=>YRPHY1%EWFC, &
 & G2WSAT=>YRPHY1%G2WSAT)

<<<<<<< HEAD
CALL GET_SURF_VAR_2ISBA(YSURFEX_ARO_CUR%U,YSURFEX_ARO_CUR%IM%I,YSURFEX_ARO_CUR%IM%ID%DM,CPROGRAM_MSE,KLON,ZNATURE, &
=======
!CALL GOTO_SURFEX(KBL,OSURFEX_KFROM)

CALL GET_SURF_VAR_2ISBA(YSURFEX_ARO_CUR%U,YSURFEX_ARO_CUR%IM%I,YSURFEX_ARO_CUR%IM%DGMI,CPROGRAM_MSE,KLON,ZNATURE, &
>>>>>>> mf-CY46T1_bf.02
!                      & ZTG2,ZWG1,ZWG2,ZWGI1,ZWGI2,ZWR,ZSNA,ZSND)
                      & ZTG2,ZSWI1,ZSWI2,ZWGI1,ZWGI2,ZWR,ZSNA,ZSND,ZHV)

! Initialize PTP2 with PTSN to get values over sea/water
PTP2(:)=PTSN(:)

! Initialize snow properties as fresh snow ones
PSND2(:)=0.1_JPRB
PSNA2(:)=0.85_JPRB

! Initialize variables with "a priori" values -to prevent lsm incoherences-
PWSI2(:) = 0.0_JPRB
PWPI2(:) = 0.0_JPRB
PWS2(:) = 0.0_JPRB
PWP2(:) = 0.0_JPRB
PWR2(:) = 0.0_JPRB
PHV2(:) = 1.0_JPRB

! Transform to isba variables (use of atmosphere lsm) (transform m3/m3 to mm)
ZD1=1.E-2_JPRB

DO JI = KST,KEND
  IF (PLSM(JI)>0.5_JPRB) THEN
    IF (ZNATURE(JI)>0.0_JPRB) THEN
      PTP2(JI) = ZTG2(JI)
      ZWWILT(JI)=GWWILT*(PARG(JI)**EWWILT)
      ZWSAT(JI)=(G1WSAT*PSAB(JI))+G2WSAT
      ZWFC(JI)=GWFC*(PARG(JI)**EWFC)
      ZWS(JI)=(ZSWI1(JI)*(ZWFC(JI)-ZWWILT(JI)))+ZWWILT(JI)
      PWS2(JI) = MAX(0.0_JPRB,MIN(ZWS(JI),ZWSAT(JI)))*ZD1*XRHOLW
      ZWP(JI)=(ZSWI2(JI)*(ZWFC(JI)-ZWWILT(JI)))+ZWWILT(JI)
      PWP2(JI) = MAX(0.0_JPRB,MIN(ZWP(JI),ZWSAT(JI)))*PD2(JI)*XRHOLW
      PWSI2(JI) = MAX(0.0_JPRB,ZWGI1(JI)*ZD1*XRHOLW)
      PWPI2(JI) = MAX(0.0_JPRB,MIN(GWPIMX,ZWGI2(JI)*PD2(JI)*XRHOLW))
      PWR2(JI) = MAX(0.0_JPRB,ZWR(JI))
      IF (PWSN(JI)>0.0_JPRB) THEN
        PSNA2(JI) = ZSNA(JI)
        PSND2(JI) = ZSND(JI)/XRHOLW
      ENDIF
      PHV2(JI) = MAX(0.0_JPRB,MIN(1.0_JPRB,ZHV(JI)))
    ENDIF
  ELSE
    PWS2(JI) = 10.0_JPRB
    PWP2(JI) = 8000.0_JPRB
  ENDIF
ENDDO

IF (LELAM) THEN
!  In E zone
  ZDGUN = REAL(KDGUNG,JPRB)
  ZDGUX = REAL(KDGUXG,JPRB)
  ZDLUN = REAL(KDLUNG,JPRB)
  ZDLUX = REAL(KDLUXG,JPRB)
  DO JI=KST,KEND
    ZEMASK(JI)=MAX(0.0_JPRB,SIGN(1.0_JPRB,(PINDX(JI)-ZDLUN)*(ZDLUX-PINDX(JI))))&
     & *MAX(0.0_JPRB,SIGN(1.0_JPRB,(PINDY(JI)-ZDGUN)*(ZDGUX-PINDY(JI))))
  ENDDO
  WHERE (ZEMASK(:) == 0._JPRB)
    PTP2(:)  = XTT
    PWS2(:)  = 0.0_JPRB
    PWP2(:)  = 0.0_JPRB
    PWSI2(:) = 0.0_JPRB
    PWPI2(:) = 0.0_JPRB
    PWR2(:)  = 0.0_JPRB
    PSNA2(:) = 0.0_JPRB
    PSND2(:) = 0.0_JPRB
    PHV2(:)  = 0.0_JPRB
  END WHERE
ENDIF
!
!-------------------------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ARO_GROUND_DIAG_2ISBA',1,ZHOOK_HANDLE)
END SUBROUTINE ARO_GROUND_DIAG_2ISBA
