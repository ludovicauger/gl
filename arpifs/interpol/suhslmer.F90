SUBROUTINE SUHSLMER(KGLN,KGLX,LDEQMER)

!**** *SUHSLMER*  Sets-up quantities involved in interpolator:
!                 intermediate quantities to compute horizontal meridian weights.
!                 (currently RIPI,RSLD,RSLDW,R3DTW)

!     Purpose.
!     -------

!     Interface.
!     ---------
!        *CALL*  *SUHSLMER*

!        Explicit arguments :
!        ------------------
!         KGLN    : lower latitude   (in)
!         KGLX    : upper latitude   (in)
!         LDEQMER : T if regular meridian spacing (like for plane geometry)  (in)

!        Implicit arguments :
!        ------------------
!        see above "USE MODULE"

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Author.
!     ------
!        Mats Hamrud  * ECMWF * (91-01-15) in SUHSLMER.
!        K. Yessad (Jun 2012) from SUHSLMER code.

!     Modifications.
!     -------------
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN_IFSAUX,ONLY: NULOUT

! arp/ifs dependencies to be solved later
USE YOMCT0   , ONLY : LALLOPR  ,NPRINTLEV
USE YOMMP    , ONLY : YRMP
USE YOMDIM   , ONLY : YRDIM
USE YOMLEG   , ONLY : YRCSGLEG
USE YOMDYNA  , ONLY : LSLHD    ,LSLHDQUAD,SLHDEPSH ,L3DTURB

USE EINT_MOD , ONLY : RIPI     ,RSLD     ,RSLDW    ,R3DTW

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KGLN
INTEGER(KIND=JPIM),INTENT(IN) :: KGLX
LOGICAL,INTENT(IN)            :: LDEQMER

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IGLGLO, IU, JGL
LOGICAL :: LLP
REAL(KIND=JPRB) :: ZD1, ZD2, ZD3, ZD4, ZD5, ZD6

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -------------------------------------------------------------------
ASSOCIATE(NDGLG=>YRDIM%NDGLG, &
 & NFRSTLOFF=>YRMP%NFRSTLOFF)
IF (LHOOK) CALL DR_HOOK('SUHSLMER',0,ZHOOK_HANDLE)
!    -------------------------------------------------------------------

LLP = NPRINTLEV >= 1.OR. LALLOPR
IU = NULOUT

! allocations:
ALLOCATE(RIPI(KGLN:KGLX,3))
IF (LLP) WRITE(IU,9) 'RIPI     ',SIZE(RIPI),SHAPE(RIPI)
ALLOCATE(RSLD(KGLN:KGLX,3))
IF (LLP) WRITE(IU,9) 'RSLD     ',SIZE(RSLD),SHAPE(RSLD)
ALLOCATE(RSLDW(3,3,KGLN:KGLX))
IF (LLP) WRITE(IU,9) 'RSLDW    ',SIZE(RSLDW),SHAPE(RSLDW)
ALLOCATE(R3DTW(3,3,KGLN:KGLX))
IF (LLP) WRITE(IU,9) 'R3DTW    ',SIZE(R3DTW),SHAPE(R3DTW)

! set-up:
IF(LDEQMER) THEN

  ! Meridian spacing is regular.

  DO JGL= KGLN,KGLX
    IGLGLO=JGL+NFRSTLOFF

    ! * RIPI arrays
    RIPI(JGL,1)=-1.0_JPRB
    RIPI(JGL,2)= 1.0_JPRB
    RIPI(JGL,3)=-1.0_JPRB

    ! * RSLD arrays
    IF (LSLHDQUAD) THEN
      RSLD(JGL,1)=-1.0_JPRB
      RSLD(JGL,2)=-1.0_JPRB
      RSLD(JGL,3)=-0.25_JPRB
    ELSE
      ! put an absurd value in these arrays which should not be used in this case.
      RSLD(JGL,1)=-9999._JPRB
      RSLD(JGL,2)=-9999._JPRB
      RSLD(JGL,3)=-9999._JPRB
    ENDIF
    IF (LSLHD) THEN
      RSLDW(1,1,JGL)=1.0_JPRB-2.0_JPRB*SLHDEPSH
      RSLDW(1,2,JGL)=SLHDEPSH
      RSLDW(1,3,JGL)=0.0_JPRB
      RSLDW(2,1,JGL)=SLHDEPSH
      RSLDW(2,2,JGL)=1.0_JPRB-2.0_JPRB*SLHDEPSH
      RSLDW(2,3,JGL)=0.0_JPRB
      RSLDW(3,1,JGL)=0.0_JPRB
      RSLDW(3,2,JGL)=SLHDEPSH
      RSLDW(3,3,JGL)=1.0_JPRB
    ELSE
      ! put an absurd value in this array which should not be used in this case.
      RSLDW(:,:,JGL)=-9999._JPRB
    ENDIF
    IF (L3DTURB) THEN
      R3DTW(1,1,JGL)=0.0_JPRB
      R3DTW(1,2,JGL)=0.5_JPRB
      R3DTW(1,3,JGL)=0.0_JPRB
      R3DTW(2,1,JGL)=0.5_JPRB
      R3DTW(2,2,JGL)=0.0_JPRB
      R3DTW(2,3,JGL)=0.0_JPRB
      R3DTW(3,1,JGL)=0.0_JPRB
      R3DTW(3,2,JGL)=0.5_JPRB
      R3DTW(3,3,JGL)=1.0_JPRB
    ELSE
      ! put an absurd value in this array which should not be used in this case.
      R3DTW(:,:,JGL)=-9999._JPRB
    ENDIF
  ENDDO ! JGL

ELSE

  ! Meridian spacing is irregular and meridian coordinate is computational space latitude.
  DO JGL= KGLN,KGLX
    IGLGLO=JGL+NFRSTLOFF

    IF(IGLGLO >= 0.AND.IGLGLO <= NDGLG) THEN
      ! assumes that ndgsag <= -1 and ndgeng >= ndglg+2

      ! * RIPI arrays
      ZD1=YRCSGLEG%RLATIG(IGLGLO-1)-YRCSGLEG%RLATIG(IGLGLO)
      ZD2=YRCSGLEG%RLATIG(IGLGLO-1)-YRCSGLEG%RLATIG(IGLGLO+1)
      ZD3=YRCSGLEG%RLATIG(IGLGLO-1)-YRCSGLEG%RLATIG(IGLGLO+2)
      ZD4=YRCSGLEG%RLATIG(IGLGLO  )-YRCSGLEG%RLATIG(IGLGLO+1)
      ZD5=YRCSGLEG%RLATIG(IGLGLO  )-YRCSGLEG%RLATIG(IGLGLO+2)
      ZD6=YRCSGLEG%RLATIG(IGLGLO+1)-YRCSGLEG%RLATIG(IGLGLO+2)

      RIPI(JGL,1)=-1.0_JPRB/(ZD1*ZD4*ZD5)
      RIPI(JGL,2)= 1.0_JPRB/(ZD2*ZD4*ZD6)
      RIPI(JGL,3)=-1.0_JPRB/(ZD3*ZD5*ZD6)

      ! * RSLD arrays
      IF (LSLHDQUAD) THEN
        RSLD(JGL,1)=(ZD6-ZD2)/ZD4
        RSLD(JGL,2)=(ZD1-ZD5)/ZD4
        RSLD(JGL,3)=-ZD4*ZD4/(ZD1*ZD2+ZD5*ZD6)
      ELSE
        ! put an absurd value in these arrays which should not be used in this case.
        RSLD(JGL,1)=-9999._JPRB
        RSLD(JGL,2)=-9999._JPRB
        RSLD(JGL,3)=-9999._JPRB
      ENDIF
      IF (LSLHD) THEN
        RSLDW(1,1,JGL)=1.0_JPRB-2.0_JPRB*SLHDEPSH*ZD4/ZD1
        RSLDW(1,2,JGL)=2.0_JPRB*SLHDEPSH*ZD4/ZD5
        RSLDW(1,3,JGL)=0.0_JPRB
        RSLDW(2,1,JGL)=2.0_JPRB*SLHDEPSH*ZD4/ZD2
        RSLDW(2,2,JGL)=1.0_JPRB-2.0_JPRB*SLHDEPSH*ZD4/ZD6
        RSLDW(2,3,JGL)=0.0_JPRB
        RSLDW(3,1,JGL)=0.0_JPRB
        RSLDW(3,2,JGL)=2.0_JPRB*SLHDEPSH*(ZD4*ZD4)/(ZD5*ZD6)
        RSLDW(3,3,JGL)=1.0_JPRB
      ELSE
        ! put an absurd value in this array which should not be used in this case.
        RSLDW(:,:,JGL)=-9999._JPRB 
      ENDIF
      IF (L3DTURB) THEN
        R3DTW(1,1,JGL)=1.0_JPRB-1.0_JPRB*ZD4/ZD1
        R3DTW(1,2,JGL)=1.0_JPRB*ZD4/ZD5
        R3DTW(1,3,JGL)=0.0_JPRB
        R3DTW(2,1,JGL)=1.0_JPRB*ZD4/ZD2
        R3DTW(2,2,JGL)=1.0_JPRB-1.0_JPRB*ZD4/ZD6
        R3DTW(2,3,JGL)=0.0_JPRB
        R3DTW(3,1,JGL)=0.0_JPRB
        R3DTW(3,2,JGL)=1.0_JPRB*(ZD4*ZD4)/(ZD5*ZD6)
        R3DTW(3,3,JGL)=1.0_JPRB
      ELSE
        ! put an absurd value in this array which should not be used in this case.
        R3DTW(:,:,JGL)=-9999._JPRB 
      ENDIF

    ELSE

      ! fill arrays with absurd values (these parts of arrays should not be used).
      RIPI(JGL,:)=-9999._JPRB
      RSLD(JGL,:)=-9999._JPRB
      RSLDW(:,:,JGL)=-9999._JPRB 
      R3DTW(:,:,JGL)=-9999._JPRB 

    ENDIF ! IGLGLO
  ENDDO ! JGL

ENDIF ! LDEQMER

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUHSLMER',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SUHSLMER
