SUBROUTINE SU_MCICA

!**** *SU_MCICA*   - INITIALIZE COMMON YOE_MCICA

!     PURPOSE.
!     --------
!           INITIALIZE YOE_MCICA, THE COMMON THAT CONTAINS COEFFICIENTS
!           NEEDED TO RUN THE RAISANEN-COLE-BARKER VERSION OF McICA

!**   INTERFACE.
!     ----------
!        *CALL* *SU_MCICA* FROM *SUECRAD*


!        IMPLICIT ARGUMENTS :
!        --------------------
!        COMMON YOE_MCICA


!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE *ECMWF*
!        from Jason Cole's XCW_DATA.dat

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2006-01-05
!     G.Mozdzynski March 2011 read constants from files
!     T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB, JPIM
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK
USE YOE_MCICA, ONLY : NMCI1, NMCI2, XCW
USE YOMLUN    ,ONLY : RESERVE_LUN, FREE_LUN
USE YOMMP0    ,ONLY : NPROC, MYPROC
USE MPL_MODULE,ONLY : MPL_BROADCAST
USE YOMTAG    ,ONLY : MTAGRAD

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IULTMP

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SU_MCICA',0,ZHOOK_HANDLE)

NMCI1 = 1000
NMCI2 = 140

IF( MYPROC==1 )THEN
  IULTMP = RESERVE_LUN()
  OPEN(IULTMP,FILE='MCICA',FORM="UNFORMATTED",ACTION="READ",ERR=1000)
  READ(IULTMP,ERR=1001) XCW
  CLOSE(IULTMP)
  CALL FREE_LUN(IULTMP)

ENDIF
IF( NPROC>1 )THEN
  CALL MPL_BROADCAST (XCW,MTAGRAD,1,CDSTRING='SU_MCICA:')
ENDIF
  
!     ----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SU_MCICA',1,ZHOOK_HANDLE)
RETURN

1000 CONTINUE
CALL ABOR1("SU_MCICA:ERROR OPENING FILE MCICA")
1001 CONTINUE
CALL ABOR1("SU_MCICA:ERROR READING FILE MCICA")

END SUBROUTINE SU_MCICA
