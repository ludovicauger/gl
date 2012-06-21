

FUNCTION FSIGDZ(PETZS,PETZI,PS,PI,PKZ)  ! bator_yomfonc

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
implicit none
REAL(KIND=JPRB) :: FSIGDZ
REAL(KIND=JPRB) :: PETZS,PETZI,PS,PI,PKZ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('FSIGDZ',0,ZHOOK_HANDLE)
FSIGDZ = SQRT( PETZS**2 + PETZI**2 &
 & - 2. *PETZS*PETZI/(1.0_JPRB + PKZ * ((PI-PS) * (PI-PS))) )  

IF (LHOOK) CALL DR_HOOK('FSIGDZ',1,ZHOOK_HANDLE)
END FUNCTION FSIGDZ

!=====================================================================

SUBROUTINE DDFF(zuu,zvv,zdd,zff)

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

implicit none

REAL(KIND=JPRB), INTENT(IN) :: zuu,zvv
REAL(KIND=JPRB), INTENT(OUT) :: zdd,zff
REAL(KIND=JPRB) :: RAD2DEG, zdir
RAD2DEG(zdir) = 57.295779513082323_JPRB * zdir
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('DDFF',0,ZHOOK_HANDLE)
zff = SQRT(zuu*zuu + zvv*zvv)
if ((zuu==0).and.(zvv == 0)) then
  zdd=0
else
  zdd = RAD2DEG(ATAN2(zuu,zvv))+180
endif
zdd=nint(zdd)

IF (LHOOK) CALL DR_HOOK('DDFF',1,ZHOOK_HANDLE)
RETURN
END

!=====================================================================
