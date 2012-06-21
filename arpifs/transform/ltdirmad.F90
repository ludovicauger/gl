SUBROUTINE LTDIRMAD(CDCONF,PLPBUF,KLENB)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NTMAX    ,NLED1    ,NLED2    ,&
            &NLED3    ,NLED4    ,NLED5    ,NUMP
USE YOMMUL   , ONLY : M
USE YOMLAP   , ONLY : MYMS
USE YOMIOS   , ONLY : NBLIOLP  ,NIOBFLP

#ifdef DOC

!**** *LTDIRMAD* - Multi tasking interface to LTDIRAD

!     Purpose.
!     --------
!        Multi tasking interface (also calls LTDIRAD single-tasked if
!        multi-tasking not requested).

!**   Interface.
!     ----------
!        *CALL* *LTDIRMAD(CDCONF,PLPBUF,KELNB)*

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  PLPBUF,KLENB - for IO scheme

!        Implicit arguments : None.
!        --------------------

!     Method.
!     -------

!     Externals.   LTDIRAD - Direct Legendre tranform
!     ----------   INCINT - increment integer under lock


!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-02-22
!        Modified : 91-07-01 Philippe Courtier/Mats Hamrud - Rewrite
!                            for uv formulation
!        Modified : 95-06-06 L.Isaksen - Reordering of spectral arrays
!        Modified : 04/06/99 D.Salmond : change order of AIA and SIA
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: INCINT



!     DUMMY INTEGER SCALARS
INTEGER_M :: KLENB


REAL_B :: PLPBUF(NBLIOLP,NIOBFLP)

!*    ZSIA etc. - work space for tranforms (see documentation)

REAL_B :: ZSIA(NLED2,0:NLED1),       ZAIA(NLED2,0:NLED1)
REAL_B :: ZLEPO(NLED3,0:NLED1),      ZEPSNM(0:NTMAX+2)
REAL_B :: ZOA1(NLED4,NLED2),         ZOA2(NLED4,NLED2)
REAL_B :: ZBUF(KLENB,NDGL)
CHARACTER*1 CDCONF

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICOUNT, IM

!     ------------------------------------------------------------------

!*       1.    LOOP OVER ZONAL WAVENUMBER M.
!              -----------------------------

100 CONTINUE
ICOUNT=INCINT(M,1)
IF(ICOUNT <= NUMP) THEN
  IM=MYMS(ICOUNT)
  CALL LTDIRAD(CDCONF,IM,ICOUNT,ZSIA,ZAIA,ZLEPO,ZEPSNM,ZOA1,&
   &ZOA2,PLPBUF,KLENB,ZBUF)
  GO TO 100
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LTDIRMAD
