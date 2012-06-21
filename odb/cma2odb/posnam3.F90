SUBROUTINE POSNAM3(KOUT,KULNAM,CDNAML)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE


!**** *POSNAM* - position namelist file for reading

!     Purpose.
!     --------
!     To position namelist file at correct place for reading
!     namelist CDNAML. Replaces use of Cray specific ability
!     to skip to the correct namelist.

!**   Interface.
!     ----------
!        *CALL* *POSNAM*(..)

!        Explicit arguments :     KOUT   - output file un. no. (input)
!        --------------------     KULNAM - file unit number    (input)
!                                 CDNAML - namelist name       (input)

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
!     --------------------------------------------------------------
INTEGER(KIND=JPIM) :: KOUT, KULNAM
CHARACTER*(*) CDNAML
! === END OF INTERFACE BLOCK ===
!INTEGER(KIND=JPIM) :: ILEN, IND1, INDEX
INTEGER(KIND=JPIM) :: ILEN, IND1
INTEGER(KIND=JPIM) :: IER
CHARACTER*120 CLINE
CHARACTER*1 CLTEST

!*       1.    POSITION FILE
!              -------------
REWIND(KULNAM)
ILEN=LEN(CDNAML)
102 CONTINUE
CLINE=' '
READ(KULNAM,'(A)',END=99,ERR=99,IOSTAT=IER) CLINE
IND1=INDEX(CLINE,'&'//CDNAML)
IF(IND1 == 0) GO TO 102
CLTEST=CLINE(IND1+ILEN+1:IND1+ILEN+1)
IF((LGE(CLTEST,'0').AND.LLE(CLTEST,'9')).OR.&
   &(LGE(CLTEST,'A').AND.LLE(CLTEST,'Z'))) GO TO 102
BACKSPACE(KULNAM)

!     ------------------------------------------------------------------

RETURN
99 continue
write(KOUT,'('' Error in POSNAM3; Unable to locate the namelist '',A)')CDNAML
call abor1('Error in POSNAM3; Unable to locate the namelist '//trim(CDNAML))
END SUBROUTINE POSNAM3





