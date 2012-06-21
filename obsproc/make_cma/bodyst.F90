SUBROUTINE BODYST(KNOBDYE,KREPLEN,KBODYEL)

!**** SUBROUTINE BODYST - UPDATE REPORTS BODY STATISTICS

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        ACCOUNT FOR A NEW REPORTS BODY ENTRY

!**   INTERFACE
!     ---------

!        CALL BODYST(KNOBDYE,KREPLEN,KBODYEL)
!     WHERE:
!            KNOBDYE - NO. OF BODY ENTRIES COUNTER
!            KREPLEN - TOTAL LENGTH OF A REPORT
!            KBODYEL - BODY ENTRY LENGTH

!        BODYST IS CALLED BY SUBROUTINES

!     METHOD
!     ------

!        NO. OF BODY ENTRIES IS UPDATED AS WELL AS TOTAL LENGTH OF A 
!     REPORT.


!     EXTERNALS
!     ---------

!        NONE

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------





!           1.          ACCOUNT FOR A NEW BODY ENTRY


USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KBODYEL
INTEGER(KIND=JPIM) :: KNOBDYE
INTEGER(KIND=JPIM) :: KREPLEN

KNOBDYE=KNOBDYE+1
KREPLEN=KREPLEN+KBODYEL
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE BODYST
