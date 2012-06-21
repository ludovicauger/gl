SUBROUTINE NCHDEVE2(KCURPO,KOBODY,KDATEV2)

!**** SUBROUTINE NCHDEVE2 - SET A DATUM EVENT TO EVENT WORD NUMBER 2

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995 (CHDEVE2)
!          SAMI SAARINEN     ECMWF          23/JUN/1999 for ODB

!*    PURPOSE
!     -------

!        SET A DATUM EVENT TO EVENT WORD NUMBER 2

!**   INTERFACE
!     ---------

!     ***CALL NCHDEVE2(KCURPO,KOBODY,KDATEV2)
!     WHERE KCURPO  = CURRENT POSITION OF OBS (HDR-PART)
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


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMCMHDR , ONLY : NCDTBP   ,NCDTOC
USE YOMNMEV  , ONLY : ND2EVENT
USE YOMDB    , ONLY : MDBOTP   ,MDBOCH, MOBHDR


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KOBODY, KCURPO
INTEGER_M :: KDATEV2

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICDSQNO, ICDTYP, ICMOCH,&
             &IDEVEN2, IDEVLN2, IDEVNO2, IOBSQNO, &
             &IOBTYP


#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

!*
!     ------------------------------------------------------------------

!        2.       SET A DATUM EVENT TO EVENT WORD NUMBER 2
!                 ----------------------------------------

!*          2.1   OBERVATION AND CODE TYPES AND THEIR SEQUENCE NUMBERS

2 CONTINUE
IOBTYP = MOBHDR(KCURPO,MDBOTP)
ICMOCH = MOBHDR(KCURPO,MDBOCH)
ICDTYP = IBITS(ICMOCH,NCDTBP,NCDTOC)
CALL CMOCTMAP('CODETOSQ',NULOUT,IOBTYP,ICDTYP,IOBSQNO,ICDSQNO)

!*          2.2   GET DATUM EVENT WORD NO. 2

IDEVEN2 = KOBODY

!*          2.3   CHANGE DATUM EVENT

IDEVNO2 = ND2EVENT(KDATEV2,IOBSQNO)
IDEVLN2 = 1
IDEVEN2 = INSERT(IDEVEN2, IDEVLN2, IDEVNO2-1)
KOBODY = IDEVEN2

!*
!     ------------------------------------------------------------------

!        3.       RETURN
!                 ------
RETURN
END SUBROUTINE NCHDEVE2


