SUBROUTINE CPGEOB(KSTART, KPROF, KPROMA, KFIELDS,&
 & KVEC, LDU, PARITY, PGNORDL, PGNORDM, PBUF)   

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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVEC(KFIELDS) 
LOGICAL           ,INTENT(IN)    :: LDU(KFIELDS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PARITY(KFIELDS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PBUF(KPROMA,KFIELDS) 
!     local array

REAL(KIND=JPRB) :: ZBUF(KPROMA,KFIELDS)

INTEGER(KIND=JPIM) :: IU, IV, JFLD, JROF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!*       1. LOOP ON FIELDS
!           --------------

IF (LHOOK) CALL DR_HOOK('CPGEOB',0,ZHOOK_HANDLE)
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

IF (LHOOK) CALL DR_HOOK('CPGEOB',1,ZHOOK_HANDLE)
END SUBROUTINE CPGEOB

