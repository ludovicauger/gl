SUBROUTINE NCHDEVE2(KOBS,KOBODY,KDATEV2)

!**** SUBROUTINE NCHDEVE2 - SET A DATUM EVENT TO EVENT WORD NUMBER 2

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995 (CHDEVE2)
!          SAMI SAARINEN     ECMWF          23/JUN/1999 for ODB

!*    PURPOSE
!     -------

!        SET A DATUM EVENT TO EVENT WORD NUMBER 2

!**   INTERFACE
!     ---------

!     ***CALL NCHDEVE2(KOBS,KOBODY,KDATEV2)
!     WHERE KOBS    = CURRENT OBSERVATION
!           KOBODY  = EVENT2 WORD TO BE UPDATED
!           KDATEV2 = DATUM EVENT NUMBER FOR EVENT WORD 2

!        CHDEVE2 IS CALLED BY SUBROUTINES

!*    METHOD
!     ------

!*    EXTERNALS
!     ---------

!**   MODIFICATIONS  Ph. Caille 11/98  modif. getting body obs.dependant
!     -------------                    section

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMCMHDR , ONLY : NCDTBP   ,NCDTOC
USE YOMNMEV  , ONLY : ND2EVENT
USE YOMDB

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KOBS 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KOBODY 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDATEV2 
INTEGER(KIND=JPIM) :: ICDSQNO, ICDTYP, ICMOCH,&
 & IDEVEN2, IDEVLN2, IDEVNO2, IOBSQNO, &
 & IOBTYP  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cmoctmap.intfb.h"

#include "fcobs.h"

#include "openmp_obs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

!*
!     ------------------------------------------------------------------

!        2.       SET A DATUM EVENT TO EVENT WORD NUMBER 2
!                 ----------------------------------------

!*          2.1   OBERVATION AND CODE TYPES AND THEIR SEQUENCE NUMBERS

IF (LHOOK) CALL DR_HOOK('NCHDEVE2',0,ZHOOK_HANDLE)
IOBTYP = MOBHDR(KOBS,MDBOTP)
ICMOCH = MOBHDR(KOBS,MDBOCH)
ICDTYP = IBITS(ICMOCH,NCDTBP,NCDTOC)
CALL CMOCTMAP('CODETOSQ',NULOUT,IOBTYP,ICDTYP,IOBSQNO,ICDSQNO)

!*          2.2   GET DATUM EVENT WORD NO. 2

IDEVEN2 = KOBODY

!*          2.3   CHANGE DATUM EVENT

IDEVNO2 = ND2EVENT(KDATEV2,IOBSQNO)
IDEVLN2 = 1
IDEVEN2 = INSERT(IDEVEN2, IDEVLN2, IDEVNO2-1)
KOBODY = IDEVEN2

IF (LHOOK) CALL DR_HOOK('NCHDEVE2',1,ZHOOK_HANDLE)
END SUBROUTINE NCHDEVE2
