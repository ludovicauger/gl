SUBROUTINE READU(KUNIT ,PBUF  ,KLEN  ,KREC  ,KRECLT,KTBLEN,&
                 &KNUMDD,KDDLEN                             )

!**** SUBROUTINE READU - READ RECORD FROM UNBLOCKED FILE

!        D. VASILJEVIC   ECMWF     20/8/84

!     PURPOSE
!     -------

!        READ A RECORD FROM AN UNBLOCKED FILE

!**   INTERFACE
!     ---------

!        CALL READU(KUNIT ,PBUF  ,KLEN  ,KREC  ,KRECLT,KTBLEN,
!   &               KNUMDD,KDDLEN                             )

!     WHERE KUNIT   = I/O DEVICE NUMBER
!           PBUF    = ADDRESS OF READ
!           KLEN    = RECORD LENGTH
!           KREC    = FILE INFORMATION TABLE (LENGTHS OF RECORDS)
!                     ENTRY OR DDR NUMBER,IF KNUMDD=0
!           KRECLT  = FILE INFORMATION TABLE (LENGTHS OF RECORDS)
!           KTBLEN  = TABLE LENGTH
!           KNUMDD  = NUMBER OF DDR'S BEFORE FIRST DATA RECORD, OR 0
!                     IF THIS RECORD IS A DDR
!           KDDLEN  = MAX DDR LENGTH

!     RESULT
!     ------

!        RECORD KREC IS READ INTO THE ARRAY PBUF(KLEN)

!     METHOD
!     ------

!        KNUMDD IS INSPECTED TO SEE IF THE RECORD IS A DDR OR A DATA
!     RECORD. SETPOS IS CALLED TO POSITION THE FILE AT THE BEGINNING
!     OF THE RECORD. THE READ IS THEN INITIATED BY A CALL TO BUFFER IN.

!     EXTERNALS
!     ---------

!        SETPOS - POSITION FILE (CRAY SYSTEM ROUTINE)

!-----------------------------------------------------------------------


#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDDLEN
INTEGER_M :: KLEN
INTEGER_M :: KNUMDD
INTEGER_M :: KREC
INTEGER_M :: KRECLT
INTEGER_M :: KTBLEN
INTEGER_M :: KUNIT

!     DUMMY REAL SCALARS
REAL_B :: PBUF

D I M E N S I O NPBUF  (  KLEN),KRECLT(KTBLEN)

!-----------------------------------------------------------------------

!*       1.       READ UNBLOCKED FILE
!                 -------------------

#ifdef CRAY

!*          1.1   POSITION FILE AT START OF DDR (IF KNUMDD=0) OR
!                 AT START OF DATA RECORD
IF (KNUMDD == 0) THEN
  IPOS=(KREC-1)*KDDLEN
ELSE
  IDATLN    =    0
  DO JLEN   =    2   ,   KREC
    IDATLN    =    IDATLN + KRECLT(JLEN-1)
  ENDDO
  IPOS=KNUMDD*KDDLEN+IDATLN
ENDIF
CALL SETPOS(KUNIT,IPOS)

!*          1.2   READ RECORD
BUFFER IN(KUNIT,1) (PBUF(1),PBUF(KLEN))
#endif

RETURN
END SUBROUTINE READU



