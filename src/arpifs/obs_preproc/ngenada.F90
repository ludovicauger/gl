SUBROUTINE NGENADA(KOBS,KNADA)

!**** SUBROUTINE GENADA - GET NUMBER OF ACTIVE DATA IN THE REPORT

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995

!*    PURPOSE
!     -------

!        GET NUMBER OF ACTIVE DATA IN THE REPORT

!**   INTERFACE
!     ---------

!     ***CALL NGENADA(...)
!     WHERE KOBS  = CURRENT REP POINTER
!           KNADA   = NUMBER OF ACTIVE DATA IN THE REPORT

!        NGENADA IS CALLED BY SUBROUTINE REDUN

!*    METHOD
!     ------

!        LOOP OVER THE REPORT AND COLLECT THE NUMBER OF ACTIVE DATA

!*    EXTERNALS
!     ---------

!        NGEDSTA  - GET DATUM STATUS

!**   MODIFICATIONS
!     -------------
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDB
USE YOMCMBDY , ONLY : NCMDACBP ,NCMDACOC ,&
 & NCMDREBP ,NCMDREOC ,NCMDBLBP ,NCMDBLOC   

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KOBS 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KNADA 
INTEGER(KIND=JPIM) :: JL

LOGICAL :: LNANQ
LOGICAL :: LLACT, LLREJ, LLBLA
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcobs.h"
#include "openmp_obs.h"
!*
!     ------------------------------------------------------------------

!        1.       LOOP OVER THE REPORT, DATUM BY DATUM
!                 ------------------------------------
IF (LHOOK) CALL DR_HOOK('NGENADA',0,ZHOOK_HANDLE)
KNADA = 0

IF(ASSOCIATED(MLNKH2B))THEN
  DO JL=MLNKH2B(KOBS),MLNKH2B(KOBS+1)-1
    IF(ROBODY(JL,MDBDSTA) > 11111111.0_JPRB .OR. ROBODY(JL,MDBDSTA) < 0.0_JPRB)THEN
       write(0,*)'WARNING from NGENADA - JL, KOBS, STATUS, OBSTYPE, CODETYPE',&
        & JL,KOBS,&
        & ROBODY(JL,MDBDSTA), &
        & ROBHDR(KOBS,MDBOTP),&
        & ROBHDR(KOBS,MDB_CODETYPE_AT_HDR)
    ELSEIF (LNANQ(ROBODY(JL,MDBDSTA))) THEN
       write(0,*)'WARNING from NGENADA - JL, KOBS, STATUS, OBSTYPE, CODETYPE',&
        & JL,KOBS,'NANQ', &
        & ROBHDR(KOBS,MDBOTP),&
        & ROBHDR(KOBS,MDB_CODETYPE_AT_HDR)
    ELSE
      LLACT = IBITS(INT(ROBODY(JL,MDBDSTA)), NCMDACBP, NCMDACOC) == 1
      LLREJ = IBITS(INT(ROBODY(JL,MDBDSTA)), NCMDREBP, NCMDREOC) == 1
      LLBLA = IBITS(INT(ROBODY(JL,MDBDSTA)), NCMDBLBP, NCMDBLOC) == 1

      IF((LLREJ .OR. LLBLA) .AND. .NOT.LLACT) CYCLE

      KNADA=KNADA+1
    ENDIF
  ENDDO
ENDIF

IF (LHOOK) CALL DR_HOOK('NGENADA',1,ZHOOK_HANDLE)
END SUBROUTINE NGENADA

logical function lnanq(KA)
USE PARKIND1  ,ONLY : JPIB
implicit none
INTEGER(KIND=JPIB),INTENT(IN)    :: KA 
INTEGER(KIND=JPIB)  :: I_mask1,I_mask2,I_mask3,I_mask4
#ifdef RS6K
data I_mask1/z7FF8000000000000/
data I_mask2/z7FFFFFFFFFFFFFFF/
data I_mask3/zFFF8000000000000/
data I_mask4/zFFFFFFFFFFFFFFFF/
#endif
  lnanq=((KA >= I_mask1.and.KA <= I_mask2) .or. (KA >= I_mask3.and.KA <= I_mask4))
end function lnanq

logical function lnans(KA)
USE PARKIND1  ,ONLY : JPIB
implicit none
INTEGER(KIND=JPIB),INTENT(IN)    :: KA
INTEGER(KIND=JPIB)  :: I_mask1,I_mask2,I_mask3,I_mask4
#ifdef RS6K
data I_mask1/z7FF0000000000000/
data I_mask2/z7FF7FFFFFFFFFFFF/
data I_mask3/zFFF0000000000000/
data I_mask4/zFFF7FFFFFFFFFFFF/
#endif
  lnans=((KA >= I_mask1.and.KA <= I_mask2) .or. (KA >= I_mask3.and.KA <= I_mask4))
end function lnans


