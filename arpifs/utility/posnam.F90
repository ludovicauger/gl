SUBROUTINE POSNAM(KULNAM,CDNAML)

!**** *POSNAM* - position namelist file for reading

!     Purpose.
!     --------
!     To position namelist file at correct place for reading
!     namelist CDNAML. Replaces use of Cray specific ability
!     to skip to the correct namelist.

!**   Interface.
!     ----------
!        *CALL* *POSNAM*(..)

!        Explicit arguments :     KULNAM - file unit number (input)
!        --------------------     CDNAML - namelist name    (input)

!        Implicit arguments :     None
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.   None
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-06-22
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     --------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)    :: KULNAM 
CHARACTER(LEN=*)  ,INTENT(IN)    :: CDNAML 
! === END OF INTERFACE BLOCK ===
CHARACTER (LEN = 40) ::  CLINE
CHARACTER (LEN = 1) ::  CLTEST

INTEGER(KIND=JPIM) :: ILEN, IND1
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!*       1.    POSITION FILE
!              -------------
IF (LHOOK) CALL DR_HOOK('POSNAM',0,ZHOOK_HANDLE)
CLINE='                                        '
REWIND(KULNAM)
ILEN=LEN(CDNAML)
102 CONTINUE
READ(KULNAM,'(A)') CLINE
IND1=INDEX(CLINE(1:10),'&')
IF(IND1 == 0) GO TO 102
IND1=INDEX(CLINE,'&'//CDNAML)
IF(IND1 == 0) GO TO 102
CLTEST=CLINE(IND1+ILEN+1:IND1+ILEN+1)
IF((LGE(CLTEST,'0').AND.LLE(CLTEST,'9')).OR.&
 & (LGE(CLTEST,'A').AND.LLE(CLTEST,'Z'))) GO TO 102  
BACKSPACE(KULNAM)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('POSNAM',1,ZHOOK_HANDLE)
END SUBROUTINE POSNAM

