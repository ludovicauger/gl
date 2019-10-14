!OPTIONS XOPT(NOEVAL)
SUBROUTINE ACCH_HDEN(KIDIA,KFDIA,KLON,PWS,PWN,PT,PDENS)

!     Sujet.
!     ------

!**   Interface.
!     ----------
!        *CALL* *ACCH_HDEN*

!     Externes.
!     ---------

!     Methode.
!     --------
!     PWS AND PWN ARE WT FRACTION,
!     FITTED TO 0.05 < PWS + PWN < 0.70 WT FRACTION, BUT EXTRAPOLATES WELL 185 < T (K)

!     Auteur.
!     -------
!        00-08, H. Teyssedre, V.-H. Peuch, code MOCAGE

!     Modifications.
!     --------------
!        10-04, H. Teyssedre, D. Saint-Martin, version ARPEGE-Climat
!        12-03, H. Teyssedre, suppression des CDLOCK
!        18-09, M. Michou, routine adapted from ARPEGE-Climat 6.3 to ARPIFS cy 46
!--------------------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK,  ONLY : LHOOK, DR_HOOK

IMPLICIT NONE

! -- ARGUMENTS
INTEGER(KIND=JPIM), INTENT(IN)    :: KIDIA                   ! START OF HORIZONTAL LOOP
INTEGER(KIND=JPIM), INTENT(IN)    :: KFDIA                   ! END OF HORIZONTAL LOOP
INTEGER(KIND=JPIM), INTENT(IN)    :: KLON                    ! HORIZONTAL DIMENSION
REAL(KIND=JPRB),    INTENT(IN)    :: PT(KLON)                ! TEMPERATURE
REAL(KIND=JPRB),    INTENT(IN)    :: PWS(KLON)               ! 
REAL(KIND=JPRB),    INTENT(IN)    :: PWN(KLON)               ! 
REAL(KIND=JPRB),    INTENT(OUT)   :: PDENS(KLON)             ! 

! -- LOCAL VARIABLES
REAL (KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: I
REAL(KIND=JPRB) :: ZT, ZW, ZWH, ZV1, ZVS, ZVN, ZVMCAL
REAL(KIND=JPRB), DIMENSION(22) :: ZX

! CHECK RELIABILITY OF INPUT ARGUMENTS.
IF (LHOOK) CALL DR_HOOK('ACCH_HDEN',0,ZHOOK_HANDLE)

ZX(1)  = 2.393284E-02
ZX(2)  = -4.359335E-05
ZX(3)  = 7.961181E-08
ZX(4)  = 0.0
ZX(5)  = -0.198716351
ZX(6)  = 1.39564574E-03
ZX(7)  = -2.020633E-06
ZX(8)  = 0.51684706
ZX(9)  = -3.0539E-03
ZX(10) = 4.505475E-06
ZX(11) = -0.30119511
ZX(12) = 1.840408E-03
ZX(13) = -2.7221253742E-06
ZX(14) = -0.11331674116
ZX(15) = 8.47763E-04
ZX(16) = -1.22336185E-06
ZX(17) = 0.3455282
ZX(18) = -2.2111E-03
ZX(19) = 3.503768245E-06
ZX(20) = -0.2315332
ZX(21) = 1.60074E-03
ZX(22) = -2.5827835E-06

DO I=KIDIA,KFDIA
  ZT  = PT(I)
  ZW  = PWS(I) + PWN(I)
  ZWH = 1.0 - ZW
  ZV1 = ZX(1)+ZX(2)*ZT+ZX(3)*ZT**2+ZX(4)*ZT**3
  ZVS = ZX(5)+ZX(6)*ZT+ZX(7)*ZT**2+(ZX(8)+ZX(9)*ZT+ZX(10)*ZT**2)*ZW  &
 &  +(ZX(11)+ZX(12)*ZT+ZX(13)*ZT**2)*ZW*ZW
  ZVN = ZX(14)+ZX(15)*ZT+ZX(16)*ZT**2+(ZX(17)+ZX(18)*ZT+ZX(19)*ZT**2)*ZW &
 &  +(ZX(20)+ZX(21)*ZT+ZX(22)*ZT**2)*ZW*ZW
  ZVMCAL = ZWH/18.0160*ZV1 + ZVS*PWS(I)/98.080                           &
 &  + ZVN*PWN(I)/63.0160
  PDENS(I) = 1.0/ZVMCAL*0.001
ENDDO

IF (LHOOK) CALL DR_HOOK('ACCH_HDEN',1,ZHOOK_HANDLE)
END SUBROUTINE ACCH_HDEN
