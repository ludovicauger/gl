SUBROUTINE FILLB(KWRDS,PIN,PBUF,KSTA)

!**** *FILLB  *  - Pack or just copy into buffer

!     Purpose.
!     --------
!           Pack or just copy from array into user supplied buffer .
!           Update buffer pointer.

!**   Interface.
!     ----------
!        *CALL* *FILLB(...)*

!        Explicit arguments : KWRDS   - number of words to unpack (copy)
!        -------------------- PIN     - array containing unpacked data
!                             PBUF    - buffer containing (packed) data
!                             KSTA    - start adress in buffer,
!                                       updated by routine

!        Implicit arguments : None
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud  *ECMWF*
!      Original : 93-01-01

!     Modifications.
!     --------------
!      Modification : 93-06-01 M.Hamrud (comments added)
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KWRDS 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIN(KWRDS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PBUF(:) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KSTA 

INTEGER(KIND=JPIM) :: J
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FILLB',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    PACK DATA.
!              ----------

DO J=1,KWRDS
  PBUF(KSTA+J-1)=PIN(J)
ENDDO
KSTA=KSTA+KWRDS

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('FILLB',1,ZHOOK_HANDLE)
END SUBROUTINE FILLB

