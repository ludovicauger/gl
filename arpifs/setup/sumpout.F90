SUBROUTINE SUMPOUT

!**** *SUMPOUT*   - Additional printings for basic distributed memory environment

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SUMPOUT

!        explicit arguments :
!        --------------------

!        implicit arguments :
!        --------------------

!     method.
!     -------
!        see documentation

!     externals.
!     ----------

!     reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     author.
!     -------
!        MPP Group *ECMWF*

!     modifications.
!     --------------
!        original : 95-10-01
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        R. El Khatib : 26-Feb-2008 Portability fix
!        K. Yessad (Oct 2013): cleanings; calculation of LOUTPUT moved in SUMPINI
!        T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMMP0   , ONLY : LOUTPUT, MYPROC, MYSETA, MYSETB
USE YOMLUN   , ONLY : NULOUT

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER (LEN = 6) :: CLOUT
CHARACTER (LEN = 10) :: CLDATEOD,CLTIMEOD,CLZONEOD
INTEGER(KIND=JPIM) :: IVALUES(8)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUMPOUT',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

IF (LOUTPUT) THEN
  WRITE(CLOUT,'(I3.3,A1,I2.2)') MYSETA,'_',MYSETB
  OPEN (UNIT=NULOUT, FILE='NODE.'//CLOUT)  !,ACTION='WRITE',STATUS='REPLACE')
  CALL DATE_AND_TIME(CLDATEOD,CLTIMEOD,CLZONEOD,IVALUES)
  WRITE(NULOUT,'(/A,I4,A)')&
   & '--- Start of IFS output from processor ',&
   & MYPROC,' ----------------------------------'  
  WRITE(NULOUT,'(A,A,'':'',A,'':'',A/)') ' TIME OF START= ',&
   & CLTIMEOD(1:2),CLTIMEOD(3:4),CLTIMEOD(5:10)   
ELSE
  OPEN(UNIT=NULOUT, FILE='/dev/null')
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUMPOUT',1,ZHOOK_HANDLE)
END SUBROUTINE SUMPOUT
