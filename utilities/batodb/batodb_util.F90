!=====================================================================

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

SUBROUTINE CMALEN(kpool,K_ICMALEN,K_ILENOBS,K_ILENDDR)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATODB_MODULE

implicit none

INTEGER(KIND=JPIM), INTENT(IN) :: kpool
INTEGER(KIND=JPIM) :: jobs, iotp, K_ICMALEN, icmawg, K_ILENOBS, K_ILENDDR, j
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('CMALEN',0,ZHOOK_HANDLE)
K_ILENOBS=15684
K_ILENDDR=3072
K_ICMALEN=0
do j=1,ITNBOPO(kpool)
  jobs=int(sum(ITNBOPO(0:kpool-1)))+j
  iotp=int(ZDATALOC(jobs,3))
  K_ICMALEN = K_ICMALEN + 42  ! loco standard
  if (iotp == 7) K_ICMALEN = K_ICMALEN + 357   ! tovs preproc et brut
  icmawg = 36  ! 20 + 3*4+3 + 1
  if (iotp == 1) icmawg = icmawg + 1
  if ((iotp == 5).or.(iotp == 6)) icmawg = icmawg + 4
  if (iotp == 7) icmawg = icmawg + 3
  K_ICMALEN = K_ICMALEN + icmawg*int(ZDATALOC(jobs,1))
enddo

IF (LHOOK) CALL DR_HOOK('CMALEN',1,ZHOOK_HANDLE)
END

!=====================================================================
