SUBROUTINE LTINVM(CDCONF,PLPBUF,KLENB,KLENTCB)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NTMAX    ,NLEI1    ,NLEI2    ,&
            &NLEI3    ,NLEI4    ,NLEITC1  ,NLEITC2  ,NUMP
USE YOMCT0   , ONLY : LMLTSK
USE YOMMUL   , ONLY : M
USE YOMLAP   , ONLY : MYMS
USE YOMIOS   , ONLY : NBLIOLP  ,NIOBFLP

#ifdef DOC

!**** *LTINVM* - Multi tasking interface to LTINV

!     Purpose.
!     --------
!        Multi tasking interface (also calls LTINV single-tasked if
!        multi-tasking not requested).

!**   Interface.
!     ----------
!        *CALL* *LTINVM(...)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  PLPBUF - IO-buffer for leg.pol.
!                              KLENB  - for IO scheme

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   LTINV - Perform inverse Legendre tranform step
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
!        MPP Group: 95-10-01 Support for Distributed Memory version
!        K. Yessad: 96-08-   spectral transforms for radiation coeff.
!        Modified : 97-01-29 M.Hamrud - cleaning/F90
!        Modified : 04/06/99 D.Salmond : change order of AOA1 and SOA1
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: INCINT



!     DUMMY INTEGER SCALARS
INTEGER_M :: KLENB
INTEGER_M :: KLENTCB


REAL_B :: PLPBUF(NBLIOLP,NIOBFLP)
!*    ZIA etc - workspace for transforms (see documentation)

REAL_B :: ZIA(NLEI1,NLEI2)
REAL_B :: ZIATC(NLEITC1,NLEITC2)
REAL_B :: ZLEPO(0:NLEI3,NLEI4),       ZEPSNM(0:NTMAX+2)
REAL_B :: ZSOA1(NLEI2,0:NLEI3),       ZAOA1(NLEI2,0:NLEI3)
REAL_B :: ZSOATC1(0:NLEI3,NLEITC2),   ZAOATC1(0:NLEI3,NLEITC2)
REAL_B :: ZBUF(KLENB,NDGL)
CHARACTER*1 CDCONF

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICOUNT, IM, JM

!     ------------------------------------------------------------------

!*       1.    LOOP OVER ZONAL WAVENUMBER M.
!              -----------------------------

IF (LMLTSK) THEN
  DO
    ICOUNT = INCINT(M,1)
    IF (ICOUNT > NUMP) EXIT
    IM = MYMS(ICOUNT)
    CALL LTINV(CDCONF,IM,ICOUNT,ZIA,ZIATC,ZLEPO,ZEPSNM,ZSOA1 &
     &,ZAOA1,ZSOATC1,ZAOATC1,PLPBUF,KLENB,KLENTCB,ZBUF)
  ENDDO
ELSE
!$OMP PARALLEL DO SCHEDULE(STATIC,1) PRIVATE(JM,IM,ZIA,ZIATC,ZLEPO,ZEPSNM,ZSOA1,ZAOA1,ZSOATC1,ZAOATC1,PLPBUF,ZBUF)
  DO JM=1,NUMP
    IM=MYMS(JM)
    CALL LTINV(CDCONF,IM,JM,ZIA,ZIATC,ZLEPO,ZEPSNM,ZSOA1 &
     &,ZAOA1,ZSOATC1,ZAOATC1,PLPBUF,KLENB,KLENTCB,ZBUF)
  ENDDO
!$OMP END PARALLEL DO
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LTINVM
