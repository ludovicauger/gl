SUBROUTINE LTDIRM(CDCONF,PLPBUF,KLENB,KLENTCB)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NTMAX    ,NLED1    ,NLED2    ,&
            &NLED3    ,NLEDTC2  ,NLEDTC3  ,NLEDTC4  ,NLED4    ,&
            &NLED5    ,NUMP
USE YOMMUL   , ONLY : M
USE YOMLAP   , ONLY : MYMS
USE YOMIOS   , ONLY : NBLIOLP  ,NIOBFLP

#ifdef DOC

!**** *LTDIRM* - Multi tasking interface to LTDIR

!     Purpose.
!     --------
!        Multi tasking interface (also calls LTDIR single-tasked if
!        multi-tasking not requested).

!**   Interface.
!     ----------
!        *CALL* *LTDIRM(CDCONF,PLPBUF,KLENB)*

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  PLPBUF,KLENB - for IO scheme

!        Implicit arguments : None.
!        --------------------

!     Method.
!     -------

!     Externals.   LTDIR - Direct Legendre tranform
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
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!        MPP Group: 95-10-01 Support for Distributed Memory version
!        Modified : 96-08    modifications for radiation coefficients    
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: INCINT



!     DUMMY INTEGER SCALARS
INTEGER_M :: KLENB
INTEGER_M :: KLENTCB



REAL_B :: PLPBUF(NBLIOLP,NIOBFLP)

!*    ZSIA etc. - work space for tranforms (see documentation)

REAL_B :: ZSIA(0:NLED1,NLED2),       ZAIA(0:NLED1,NLED2)
REAL_B :: ZSIATC(0:NLED1,NLEDTC2),   ZAIATC(0:NLED1,NLEDTC2)
REAL_B :: ZLEPO(NLED3,0:NLED1)
REAL_B :: ZLEPOTC(NLEDTC3,0:NLED1)
REAL_B :: ZEPSNM(0:NTMAX+2)
REAL_B :: ZOA1(NLED4,NLED2),         ZOA2(NLED4,NLED5)
REAL_B :: ZOATC1(NLEDTC4,NLEDTC2)
REAL_B :: ZBUF(KLENB,NDGL)
CHARACTER*1 CDCONF

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICOUNT, IM

!     ------------------------------------------------------------------

!*       1.    LOOP OVER ZONAL WAVENUMBER M.
!              -----------------------------

DO
  ICOUNT=INCINT(M,1)
  IF(ICOUNT > NUMP) EXIT
  IM=MYMS(ICOUNT)
  CALL LTDIR(CDCONF,IM,ICOUNT,ZSIA,ZAIA,ZSIATC,ZAIATC,&
   &ZLEPO,ZLEPOTC,ZEPSNM,&
   &ZOA1,ZOATC1,ZOA2,PLPBUF,KLENB,KLENTCB,ZBUF)
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LTDIRM
