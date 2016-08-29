SUBROUTINE EMPTB(KWRDS,POUT,PBUF,KSTA)

!**** *EMPTB  *  - Unpack ot just copy from buffer

!     Purpose.
!     --------
!           Unpack or just copy from user supplied buffer into array.
!           Update buffer pointer.

!**   Interface.
!     ----------
!        *CALL* *EMPTB(...)*

!        Explicit arguments : KWRDS   - number of words to unpack (copy)
!        -------------------- POUT    - array to recieve unpacked data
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
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KWRDS 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POUT(KWRDS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBUF(:) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KSTA 

INTEGER(KIND=JPIM) :: J
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EMPTB',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    UNPACK DATA.
!              ------------

DO J=1,KWRDS
  POUT(J)=PBUF(KSTA+J-1)
ENDDO
KSTA=KSTA+KWRDS

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EMPTB',1,ZHOOK_HANDLE)
END SUBROUTINE EMPTB

