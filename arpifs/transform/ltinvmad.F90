SUBROUTINE LTINVMAD(CDCONF,PLPBUF,KLENB)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NTMAX    ,NLEI1    ,NLEI2    ,&
            &NLEI3    ,NLEI4    ,NUMP
USE YOMMUL   , ONLY : M
USE YOMLAP   , ONLY : MYMS
USE YOMIOS   , ONLY : NBLIOLP  ,NIOBFLP

#ifdef DOC

!**** *LTINVMAD* - Multi tasking interface to LTINVAD.

!     Purpose.
!     --------
!        Multi tasking interface (also calls LTINVAD single-tasked if
!        multi-tasking not requested).

!**   Interface.
!     ----------
!        *CALL* *LTINVMAD(...)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  PLPBUF - IO-buffer for leg.pol.
!                              KLENB  - for IO scheme

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   LTINVAD - Perform inverse Legendre tranform step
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
!        Modified : 95-10-01 MPP Group - Support for Distributed Memory
!        Modified : 04/06/99 D.Salmond : change order of AOA1 and SOA1
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: INCINT



!     DUMMY INTEGER SCALARS
INTEGER_M :: KLENB


REAL_B :: PLPBUF(NBLIOLP,NIOBFLP)
!*    ZIA etc - workspace for transforms (see documentation)

REAL_B :: ZIA(NLEI1,NLEI2)
REAL_B :: ZLEPO(0:NLEI3,NLEI4),       ZEPSNM(0:NTMAX+2)
REAL_B :: ZSOA1(NLEI2,0:NLEI3),       ZAOA1(NLEI2,0:NLEI3)
REAL_B :: ZBUF(KLENB,NDGL)

CHARACTER*1 CDCONF

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICOUNT, IM

!     ------------------------------------------------------------------

!*       1.    LOOP OVER ZONAL WAVENUMBER M.
!              -----------------------------

DO
  ICOUNT = INCINT(M,1)
  IF (ICOUNT > NUMP) EXIT
  IM = MYMS(ICOUNT)
  CALL LTINVAD(CDCONF,IM,ICOUNT,ZIA,ZLEPO,ZEPSNM,ZSOA1,ZAOA1,&
   &PLPBUF,KLENB,ZBUF)
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LTINVMAD


