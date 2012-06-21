SUBROUTINE ADDBODY(PREPORT,KREPORT,KREPLEN,PBODYE,KBODYE,KBODYEL)

!**** SUBROUTINE ADDBODY - ADD A BODY ENTRY TO A REPORT

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        STORE CONSTRUCTED REPORT'S BODY ENTRY INTO REPORT

!**   INTERFACE
!     ---------

!        CALL ADDBODY(PREPORT,KREPPOS,PBODYE,KBODYEL)
!     WHERE:
!           PREPORT = CMA REPORT'S ARRAY
!           KREPORT = CMA REPORT'S ARRAY
!           KREPLEN = CURRENT REPORT'S ARRAY LEN.
!           PBODYE  = CMA REPORT'S BODY ENTRY ARRAY
!           KBODYE  = CMA REPORT'S BODY ENTRY ARRAY
!           KBODYEL = REPORT'S BODY ENTRY ARRAY LEN.

!        ADDBODY IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        SIMPLE COPY OF THE CONTENT OF THE BODY ENTRY ARRAY INTO 
!     REPORT'S ARRAY.

!     EXTERNALS
!     ---------

!        NONE

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMCMA   , ONLY : NMXCRL
USE YOMIOD   , ONLY : NOUT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KBODYEL
INTEGER(KIND=JPIM) :: KREPLEN

REAL(KIND=JPRB) ::PREPORT(NMXCRL) , PBODYE (KBODYEL)

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) ::KREPORT(NMXCRL) , KBODYE (KBODYEL)

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: INEWLEN, JCOPY


!-----------------------------------------------------------------------

!*

!        1.             STORE NEW BODY ENTRY INTO REPORT
!                       --------------------------------


!*          1.1         CHECK IF IT CAN BE ADDED

INEWLEN = KREPLEN+KBODYEL
IF(INEWLEN > NMXCRL)      THEN
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE ADDBODY'')')
  WRITE(NOUT,'('' CMA REPORT ARRAY NOT BIG ENOUGH'')')
  WRITE(NOUT,'('' LEN. TO BE   :'',I10)') INEWLEN
  WRITE(NOUT,'('' EXPECTED LEN.:'',I10)') NMXCRL
  CALL ABOR1('SUBROUTINE ADDBODY')
ENDIF

!*          1.2         ADD IT

DO JCOPY = 1 , KBODYEL
  PREPORT(KREPLEN+JCOPY) = PBODYE (JCOPY)
ENDDO

DO JCOPY = 1 , KBODYEL
  KREPORT(KREPLEN+JCOPY) = KBODYE (JCOPY)
ENDDO
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE ADDBODY
