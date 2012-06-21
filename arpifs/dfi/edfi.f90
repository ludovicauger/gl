SUBROUTINE EDFI


#include "tsmbkind.h"

USE YOMDFI   , ONLY : NEDFI    ,NSTDFI   ,NSTDFIA  ,RTDFI    ,&
            &RTDFIA   ,LADIFH
USE YOMINI   , ONLY : LINITER

#ifdef DOC

!**** *EDFI*  - Controls integration for digital filter initialization
!                on highest level

!     Purpose.
!     --------
!     CONTROLS  DIGITAL FILTER INITIALIZATION ON HIGHEST LEVEL

!**   Interface.
!     ----------
!        *CALL* *EDFI

!        Explicit arguments : None
!        --------------------

!        Implicit arguments : Common YEMDFI
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!        EDFI1: next level DFI control routine

!     Reference.
!     ----------
!     ARPEGE/ALADIN DOCUMENTATION

!     Author.
!     -------
!       Gabor Radnoti GMAP/MICECO

!     Modifications.
!     --------------
!        Original : 92-12-24
!        D. Giard : 93-07-28 SUEFW called by SUEDFI now ; EINIBACK,EDIACORR,
!                            EINIFIE replaced by ECOPSP and EDIFSP
!        D. Giard : 93-08-28 temporary allocation for recursive filter
!        D. Giard : 93-10-15 simplification of recursive filter
!        D. Giard : 94-10-18 adiabatic time-step
!        D. Giard : 96-01-18 no more filtering of boundary fields
!        D.Giard, J.Latour : 96-09-20 call to EDFI1 changed (spectral arrays)
!        D. Giard : 98-01-29 horizontal diffusion for adiabatic integrations
!        D. Giard : 99-07-19 LINITER moved from YOMNMIA to YOMINI
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: IDFITYP, ISTDFI, ISTDFIA

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLDIFH

!     LOCAL REAL SCALARS
REAL_B :: ZSTEP, ZSTEPA


!* Set up dummy argument values for EDFI1
!  --------------------------------------

IF (NEDFI == 0) RETURN
IDFITYP= NEDFI
ISTDFI = NSTDFI
ZSTEP  = RTDFI
ISTDFIA= NSTDFIA
ZSTEPA = RTDFIA
LLDIFH = LADIFH

!* Call EDFI1
!  ----------

LINITER=.TRUE.
CALL EDFI1(IDFITYP,ISTDFI,ZSTEP,ISTDFIA,ZSTEPA,LLDIFH)
LINITER=.FALSE.

RETURN
END SUBROUTINE EDFI
