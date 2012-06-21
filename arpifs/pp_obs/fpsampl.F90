SUBROUTINE FPSAMPL(KFIELDS,KFLDROW,KGPST,KGPEND,KFPROMA,KFLDSIZB,&
 &KFLDOFF,KFLDBUF,PBUF,PROW,PW,KL0,KW,LDONE,LDSAMPL)


#ifdef DOC

!**** *FPSAMPL*  - FULL-POS horizontal sampling

!     PURPOSE.
!     --------
!        To sample input buffer (when the output grid is a subset of the 
!        input grid or the same grid)
!        Numbering of the neighbouring points (I is the target point):

!                      13      5       6      14

!                      7       1       2       8
!                                 (I)
!                      9       3       4      10

!                      15     11      12      16


!**   INTERFACE.
!     ----------
!       *CALL* *FPSAMPL*

!        EXPLICIT ARGUMENTS
!        --------------------

!        INPUT:
!         KFIELDS  : number of fields to treat
!         KFLDOFF  : offset between two consecutive fields in input buffer
!         KGPST    : first output point in row.
!         KGPEND   : last output point in row.
!         PW       : weights for interpolations.
!         PBUF     : buffer which contain the fields to interpolate.
!         KL0      : indexes of the western points, from north to south :
!                    4 points (n³13,7,9,15) if NFPWIDE=3 ;
!         KFLDROW  : number of fields in row.
!         KFPROMA  : length of the output row.
!         KFLDBUF  : number of fields in input buffer
!         KFLDSIZB : dimension of a field in the buffer.
!         KW       : Number of weights for the pseudo-interpolations : 
!                    KW=3 : 12 weights => subgrid
!                    KW=1 : 4 weights  => subgrid
!                    KW=0 : no interpolations : input and output grids are the same
!         LDONE    : Logical mask : .FALSE. if transfer/sampling should be done
!        OUTPUT:
!         PROW     : interpolated fields.
!         LDSAMPL  : .TRUE. if sampling has been done

!        IMPLICIT ARGUMENTS
!        --------------------
!          See #include below. 

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!      Calls FPINT12, FPINT4

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        See documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 98-09-09
!        Modified :2000-03-01 by  Jaouad Boutahar (bilinear interpolation)
!     --------------------------------------------------------------------
!
#endif


#include "tsmbkind.h"

USE YOMSC2   , ONLY : NFPWIDE

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KFIELDS, KFLDOFF, KGPST, KGPEND, KW
INTEGER_M, INTENT(IN) :: KFLDROW, KFPROMA, KFLDBUF, KFLDSIZB
INTEGER_M, INTENT(IN) :: KL0(KFPROMA,NFPWIDE+1)
REAL_B,    INTENT(IN) :: PW(KFPROMA,4*KW), PBUF(KFLDSIZB*KFLDBUF)
LOGICAL, INTENT(IN) :: LDONE(KFIELDS)

REAL_B,    INTENT(OUT) :: PROW(KFPROMA,KFLDROW)
LOGICAL, INTENT(OUT) :: LDSAMPL(KFIELDS)

!     IDER   : number of "boxes" for each field (for derivatives)
!     LLMISS : .TRUE. for "missing point" esoteric option
!     LLMONO : .TRUE. for monotonic interpolations
!     LLMNMX : .TRUE. to replace interpolations by the search of the 
!              nearest point

LOGICAL LLMISS(KFIELDS), LLMONO(KFIELDS), LLMNMX(KFIELDS)

INTEGER_M :: IBOX(KFPROMA), IDER(KFIELDS)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IADD, JF, JFLD, JI


!     ------------------------------------------------------------------

!*    1. BUFFER TRANSFER OR ACTUAL SAMPLING
!        ----------------------------------

IF (KW == 0) THEN

!       Buffer copy of all fields
  DO JF = 1, KFIELDS
    IF (.NOT.LDONE(JF)) THEN
      IADD=KFLDOFF*(JF-1)
      DO JI=KGPST,KGPEND
        PROW(JI,JF)=PBUF(KL0(JI,1)+IADD)
      ENDDO
    ENDIF
  ENDDO

ELSE

!       No interpolations => :  
  IDER(:)=1
  IBOX(:)=1
  LLMISS(:)=.FALSE.
  LLMONO(:)=.FALSE.

!       Search for the nearest point in all cases : 
  LLMNMX(:)=.TRUE.
  IF (KW == 3) THEN
! temporarily ; later the setup should be so that KW=1
    CALL FPINT12(KFIELDS,KFLDROW,KGPST,KGPEND,KFPROMA,KFLDSIZB,&
     &KFLDBUF,KFLDOFF,IDER,LLMISS,LLMNMX,LLMONO,IBOX,KL0,PW,&
     &LDONE,PBUF,PROW)        
  ELSEIF(KW == 1) THEN
    CALL FPINT4(KFIELDS,KFLDROW,KGPST,KGPEND,KFPROMA,KFLDSIZB,&
     &KFLDBUF,KFLDOFF,IDER,LLMISS,LLMNMX,IBOX,KL0,PW,LDONE,PBUF,&
     &PROW)
  ELSE
    CALL ABOR1('FPSAMPL : INTERNAL ERROR ON KW')
  ENDIF

ENDIF


!*    2. CONTROL
!        -------

!     Set to zero remaining fields for security (useful ?)
IF (KFLDROW > KFIELDS) THEN
  PROW(KGPST:KGPEND,KFIELDS+1:KFLDROW)=_ZERO_
ENDIF

!     Signal sampling has been done
DO JFLD=1,KFIELDS
  LDSAMPL(JFLD)=.NOT.LDONE(JFLD)
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE FPSAMPL
