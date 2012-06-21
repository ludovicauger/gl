SUBROUTINE CPGEOB(KSTART, KPROF, KPROMA, KFIELDS,&
                  &KVEC, LDU, PARITY, PGNORDL, PGNORDM, PBUF) 

#ifdef DOC

!**** *CPGEOB*  - COMPUTE GRIDPOINT VECTORS FROM WORK SPHERE TO GEOGRAPHICAL SPHERE

!     PURPOSE.
!     --------
!        FILL THE INTERPOLATION BUFFERS WITH VECTOR FIELD WITHIN THE 
!        GEOGRAPHICAL SPHERE

!**   INTERFACE.
!     ----------
!       *CALL* *CPGEOB*

!        EXPLICIT ARGUMENTS
!        --------------------
!          KFIELDS : number of fields in buffer
!          PARITY  : parity array : 1=scalar ; -1=vector
!          LDU     : .TRUE. if current field is a zonal momentum
!          KSTART  : start index in buffer
!          KPROF   : end index in buffer
!          KVEC    : position in buffer of corresponding meridional momentum 
!          PGNORDM,
!          PGNORDL : direction of geographical north (times map factor)
!          PBUF    : buffer
!          KPROMA  : horizontal dimension in model

!        IMPLICIT ARGUMENTS
!        --------------------
!             None.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 95-09-06
!        Modified FEB 1997 by K. YESSAD: removal of KLEFT, KPROMH.
!     ------------------------------------------------------------------
#endif


#include "tsmbkind.h"

IMPLICIT NONE


INTEGER_M, INTENT(IN)    :: KSTART, KPROF, KPROMA
INTEGER_M, INTENT(IN)    :: KFIELDS
INTEGER_M, INTENT(IN)    :: KVEC(KFIELDS)
LOGICAL, INTENT(IN)    :: LDU(KFIELDS)
REAL_B,    INTENT(INOUT) :: PBUF(KPROMA,KFIELDS)
REAL_B,    INTENT(IN)    :: PGNORDL(KPROMA), PGNORDM(KPROMA)
REAL_B,    INTENT(IN)    :: PARITY(KFIELDS)

!     local array

REAL_B :: ZBUF(KPROMA,KFIELDS)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IU, IV, JFLD, JROF



!*       1. LOOP ON FIELDS
!           --------------

DO JFLD=1,KFIELDS
  IF (PARITY(JFLD) == -1.AND.LDU(JFLD)) THEN
    IU=JFLD
    IV=KVEC(JFLD)
    DO JROF=KSTART,KPROF
      ZBUF(JROF,IU)=PBUF(JROF,IU)
      ZBUF(JROF,IV)=PBUF(JROF,IV)
      PBUF(JROF,IU)=PGNORDM(JROF)*ZBUF(JROF,IU)-PGNORDL(JROF)*ZBUF(JROF,IV)
      PBUF(JROF,IV)=PGNORDM(JROF)*ZBUF(JROF,IV)+PGNORDL(JROF)*ZBUF(JROF,IU)
    ENDDO
  ENDIF
ENDDO

RETURN
END SUBROUTINE CPGEOB




