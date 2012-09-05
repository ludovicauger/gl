SUBROUTINE SUFPGAW

!**** *SUFPGAW*  - SETUP GAUSSIAN GRID - FULLPOS

!     PURPOSE.
!     --------
!        COMPUTE LINEAR TO QUADRATIC GLOBAL GRID & SINES OF LATITUDES

!**   INTERFACE. *CALL* *SUFPGAW*
!     ----------

!        EXPLICIT ARGUMENTS :
!        ------------------

!        IMPLICIT ARGUMENTS
!        ------------------
!        YOMFPC, YOMFPD, YOMFPG
!        YOMGEM, YOMLEG

!     EXTERNALS.
!     ----------
!      Calls SUGAWA, REMARK2

!     AUTHOR.    RYAD EL KHATIB *METEO-FRANCE*
!     -------
!        25-Juk-2012 ORIGINAL from previous SUFPG1

!     MODIFICATIONS.
!     --------------
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LELAM
USE YOMFPC   , ONLY : CFPFMT   ,LTRACEFP
USE YOMFPD   , ONLY : NLAT
USE YOMFPG   , ONLY : RFPMU
USE YOMFPTRANS,ONLY : NFPRESOL
USE YOMLEG   , ONLY : YRCSGLEG

!-----------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZW(NLAT(1))
REAL(KIND=JPRB) :: ZFPMU(NLAT(1))

INTEGER(KIND=JPIM) :: J, JGL

REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTERFACE
#include "trans_inq.h"
END INTERFACE

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUFPGAW',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------

!*       1. ALLOCATE
!           --------

ALLOCATE(RFPMU(NLAT(1)))
IF (LTRACEFP) THEN
  WRITE(NULOUT,9) 'RFPMU    ',SIZE(RFPMU   ),SHAPE(RFPMU   )
ENDIF

!*       2. INQUIRE SINES OF LATITUDES
!           --------------------------

! Possible only if the spectral transforms have been called
IF (CFPFMT == 'GAUSS'.OR.(CFPFMT == 'MODEL' .AND. .NOT.LELAM)) THEN
  CALL TRANS_INQ(KRESOL=NFPRESOL(1),PMU=RFPMU)
ENDIF

!*       4. PRINT OUT FINAL VALUES
!           ----------------------

IF (LTRACEFP .AND. (CFPFMT == 'GAUSS').OR.(CFPFMT == 'MODEL' .AND. .NOT.LELAM)) THEN
  WRITE(UNIT=NULOUT,FMT='('' SUFPGAW PRINTOUTS'')')
  WRITE(UNIT=NULOUT,FMT='('' (J,RFPMU) '')')
  WRITE(UNIT=NULOUT,FMT='(8(1X,''('',I4,E13.6,'')''))')&
   & (J,RFPMU(J),J = 1,(NLAT(1)+1)/2)  
ENDIF

!-----------------------------------------------------------------------
9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

IF (LHOOK) CALL DR_HOOK('SUFPGAW',1,ZHOOK_HANDLE)
END SUBROUTINE SUFPGAW
