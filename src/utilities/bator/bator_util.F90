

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

SUBROUTINE bator_verifdate(kdate,kerr)

USE BATOR_MODULE
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
 
implicit none
INTEGER(KIND=JPIM), INTENT(IN) :: kdate(6)
INTEGER(KIND=JPIM), INTENT(OUT) :: kerr
INTEGER(KIND=JPIM) :: idate
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('BATOR_VERIFDATE',0,ZHOOK_HANDLE)

kerr=1
! tests validite
if ((kdate(2) > 12).or.(kdate(3) > 31).or. &
 & (kdate(4) > 59).or.(kdate(5) > 59).or.(kdate(6) > 59)) return

! test zone horaire
idate=kdate(1)*1000000+kdate(2)*10000+kdate(3)*100+kdate(4)
if ((idate < IDATDEB).or.(idate > IDATFIN)) return
kerr=0

IF (LHOOK) CALL DR_HOOK('BATOR_VERIFDATE',1,ZHOOK_HANDLE)
END SUBROUTINE bator_verifdate

!=================================================================
