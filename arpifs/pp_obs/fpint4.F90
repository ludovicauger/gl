SUBROUTINE FPINT4(KFIELDS,KGPST,KGPEND,KFPROMA,KFLDSIZB,KFLDBUF,KFLDOFF,KDER, &
 & KDMP,LDNRST,KBOX,KL0,PW,LDMASK,PBUF,PROW)

#ifdef DOC

!**** *FPINT4*  - FULL-POS horizontal interpolator.

!     PURPOSE.
!     --------

!        Performs interpolations for each point of a row and for a set 
!        of fields.
!        Numbering of the points (I is the interpolation point):


!                              1       2        
!                                 (I)
!                              3       4        


!**   INTERFACE.
!     ----------
!       *CALL* *FPINT4*

!        EXPLICIT ARGUMENTS
!        --------------------

!        INPUT:
!         KFIELDS  : number of fields in row.
!         KGPST    : first output point in row.
!         KGPEND   : last output point in row.
!         KFPROMA  : length of the output row.
!         KFLDSIZB : dimension of a field in the buffer.
!         KFLDBUF  : number of fields in input buffer
!         KFLDOFF  : offset between two consecutive fields in input buffer
!         KDER     : number of "boxes" for each field (used for
!                    "horizontal derivative" in stretched mode). 
!         KDMP     : subdomain number for each field in input buffer (if relevent)
!         LDNRST   : .TRUE. to replace interpolations by the search of 
!                    the nearest point
!         KBOX     : index of the subdomain each point belongs.
!                    Used for for pp. of stretched filtred derivatives.
!         KL0      : indexes of the western points, from north to south :
!                    4 points (n³13, 7, 9, 15)
!         PW       : weights for interpolations.
!         LDMASK   : logical mask : .TRUE. => no computation
!         PBUF     : buffer which contain the fields to interpolate.
!        OUTPUT:
!         PROW     : interpolated fields.

!        IMPLICIT ARGUMENTS
!        --------------------
!          None

!     METHOD.
!     -------
!        Horizontal interpolations : with 4 or the nearest point(s).
!        Note that the adress of the input field may depend of the 
!        output point (in the case  field is considered as an 
!        "horizontal derivative".
!        Anyway, the computation is done only if the logical mask is .TRUE.

!     EXTERNALS.
!     ----------
!      None

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        See documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 98-09-07 from FPINT12
!       Modified  : 2000-03-01 by  Jaouad Boutahar (Debug bilinear interpolation) 
!    R. El Khatib : 03-04-17 Fullpos improvemnts
!     -----------------------------------------------------------------------
!
#endif


#include "tsmbkind.h"

USE YOMSC2   , ONLY : NFPWIDE

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KFIELDS, KFLDSIZB
INTEGER_M, INTENT(IN) :: KGPST, KGPEND, KFPROMA, KDER(KFIELDS)
INTEGER_M, INTENT(IN) :: KFLDBUF, KFLDOFF, KBOX(KFPROMA)
INTEGER_M, INTENT(IN) :: KDMP(KFLDBUF)
INTEGER_M, INTENT(IN) :: KL0(KFPROMA,NFPWIDE+1)
LOGICAL,   INTENT(IN) :: LDNRST(KFIELDS), LDMASK(KFIELDS)
REAL_B,    INTENT(IN) :: PW(KFPROMA,4), PBUF(KFLDSIZB*KFLDBUF)

REAL_B,    INTENT(OUT) :: PROW(KFPROMA,KFIELDS)

!     IADD : field index in input buffer.
!     INRST: location in input buffer of the points with highest weight 

INTEGER_M :: IADD(KFPROMA), INRST(KFPROMA)
INTEGER_M :: IADDFLD, IMAX0(KFPROMA,1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JDER, JF, JI, IPW, IFLDBUF

!     ------------------------------------------------------------------

!*    1. CHECK DIMENSIONS
!        ----------------

IF (NFPWIDE == 3) THEN
  IPW=4
ELSE
  CALL ABOR1('FPINT12 : ERROR NFPWIDE')
ENDIF

!*    2. FIND NEAREST POINT AND A LAND-SEA COMPATIBLE POINT TO START
!        -----------------------------------------------------------

IF (ANY(LDNRST)) THEN
! Search the nearest land-sea compatible point
  DO JI=KGPST,KGPEND
    IMAX0(JI,1:1)=MAXLOC(PW(JI,1:IPW))
  ENDDO
  DO JI=KGPST,KGPEND
    SELECT CASE (IMAX0(JI,1))
      CASE (1)
        INRST(JI)=KL0(JI,2)+1
      CASE (2)
        INRST(JI)=KL0(JI,2)+2
      CASE (3)
        INRST(JI)=KL0(JI,3)+1
      CASE (4)
        INRST(JI)=KL0(JI,3)+2
    END SELECT
  ENDDO
ENDIF

!*    3. LOOP ON ALL FIELDS
!        ------------------

IADDFLD=0
DO JF = 1, KFIELDS

!*      3.1 SKIP THE FIELD IF THE LOGICAL MASK IS .FALSE.

  IF (.NOT.LDMASK(JF)) THEN

!*      3.2 COMPUTE INPUT FIELD ADRESS

    IADD(KGPST:KGPEND)=KFLDOFF*IADDFLD
    IF (KDER(JF) > 1) THEN
!     Modify gp adresses to point onto the right subdomain
      DO JDER=1,KDER(JF)
        IFLDBUF=IADDFLD+JDER
        DO JI=KGPST,KGPEND
          IF (KBOX(JI) == KDMP(IFLDBUF)) THEN
            IADD(JI)=KFLDOFF*(IADDFLD+JDER-1)
          ENDIF
        ENDDO
      ENDDO
    ENDIF

!*      3.3 COMPUTE OUTPUT POINT

    IF (.NOT.LDNRST(JF)) THEN
      DO JI=KGPST,KGPEND
        PROW(JI,JF)=&
         &( PW(JI, 1)*PBUF(IADD(JI)+KL0(JI,2)+1)&
         &+ PW(JI, 2)*PBUF(IADD(JI)+KL0(JI,2)+2)&
         &+ PW(JI, 3)*PBUF(IADD(JI)+KL0(JI,3)+1)&
         &+ PW(JI, 4)*PBUF(IADD(JI)+KL0(JI,3)+2) )
      ENDDO
    ELSE
      DO JI=KGPST,KGPEND
        PROW(JI,JF) = PBUF(IADD(JI)+INRST(JI))
      ENDDO
    ENDIF

  ENDIF

  IADDFLD=IADDFLD+KDER(JF)
  IF (IADDFLD > KFLDBUF) THEN
    CALL ABOR1('FPINT4 : INTERNAL ERROR IADDFLD')
  ENDIF

ENDDO
!     ------------------------------------------------------------------

RETURN
END SUBROUTINE FPINT4
