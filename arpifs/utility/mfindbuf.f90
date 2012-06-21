FUNCTION MFINDBUF(KPCT,KBUFP,KBUFS)

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LMESSP

#ifdef DOC

!**** *MFINDBUF* - Find the buffer containing a specific packet

!     Purpose.
!     --------
!        To find the buffer containing packet KPCT.

!**   Interface.
!     ----------
!        *IBUF=MFINdBUF(...)*


!        Explicit arguments :  KPCT    - packet number
!        -------------------
!                              KBUFP   - buffer pointer array
!                              KBUFS   - number of buffers
!                              IBUF    - buffer number

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-02-01

!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


INTEGER_M :: MFINDBUF

INTEGER_M,INTENT(IN) :: KPCT,KBUFS
INTEGER_M,INTENT(IN) :: KBUFP(2,KBUFS)
! === END OF INTERFACE BLOCK ===

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBUF, JBUF



!     ------------------------------------------------------------------

IF (LMESSP) THEN
  MFINDBUF=1
ELSE

!*       1.    SEARCH FOR PACKET
!              -----------------

  DO JBUF=1,KBUFS
    IF(KBUFP(1,JBUF) == KPCT) THEN
      IBUF=JBUF
      GO TO 200
    ENDIF
  ENDDO
  PRINT *,' MFINDBUF CAN NOT FIND PCT ',KPCT
  CALL ABOR1('MFINDBUF: ABOR1 CALLED')

!     ------------------------------------------------------------------

!*       2.    RETURN BUFFER NUMBER.
!              ---------------------

  200 CONTINUE
  MFINDBUF=IBUF
ENDIF

!     ------------------------------------------------------------------

RETURN
END FUNCTION MFINDBUF


