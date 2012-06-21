SUBROUTINE GNHSIMAD(KSTART,KPROF,&
                  &POROGL ,POROGM,&
                  &PUT1   ,PVT1   ,PTT1   ,PSVD1,&
                  &PLHU   ,PLHV   ,PLNPR,&
                  &PE3Y   ,PERR   ,PEGHL  ,PEGHM,&
                  &PGSPD1,&
                  &PUT15  ,PVT15  ,PTT15  ,PSVD15,&
                  &PLHU5  ,PLHV5  ,PLNPR5,&
                  &PE3Y5  ,PERR5  ,PEGHL5 ,PEGHM5)
#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMCT0   , ONLY : LSLAG    ,LTWOTL
USE YOMIOPNH , ONLY : LTRAJNH
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : SIDPHI   ,TDT      ,BETADT   ,VESL     ,XIDT
USE YOMLUN   , ONLY : NULOUT

#ifdef DOC
!**** *GNHSIMAD* - Prepare the "Y" non linear term of D3 in elastic dyn.
!                  for the adjoint model.

!     Purpose.
!     --------
!           The non-linear part of the total divergence D3 is
!           calculated and ready in the "Y" table for the next
!           iteration of the S.-I. solver for the adjoint model.

!**   Interface.
!     ----------
!        *CALL* *GNHSIMAD(...)*

!        Explicit arguments :
!        --------------------
!        Input :

!        KSTART    : start of work in message passing version
!        KPROF     : end   of work in message passing version
!        POROGL    : x- component of orography gradient
!        POROGM    : y- component of orography gradient
!        PUT1      : x- component of wind "guess"
!  trajectory
!        PUT15     : x- component of wind "guess"
!        PVT1      : y- component of wind "guess"
!  trajectory
!        PVT15     : y- component of wind "guess"
!        PTT1      : temperature "guess"
!  trajectory
!        PTT15     : temperature "guess"
!        PSVD1     : vertical divergence "guess"
!  trajectory
!        PSVD15    : vertical divergence "guess"
!        PLHU      : u-half-level wind "guess"
!  trajectory
!        PLHU5     : u-half-level wind "guess"
!        PLHV      : v-half-level wind "guess"
!  trajectory
!        PLHV5     : v-half-level wind "guess"
!        PLNPR     : log press thickness "guess"
!  trajectory
!        PLNPR5    : log press thickness "guess"
!        PE3Y      : stranger: "Y" (combined 2*Y(0) - Y(9))
!  trajectory
!        PE3Y5     : stranger: "Y" (combined 2*Y(0) - Y(9))
!        PERR      : stranger: "reduced" gas constant level 0
!  trajectory
!        PERR5     : stranger: "reduced" gas constant level 0
!        PEGHL     : stranger:half-level x-geopotential gradient level 0
!  trajectory
!        PEGHL5    : stranger:half-level x-geopotential gradient level 0
!        PEGHM     : stranger:half-level y-geopotential gradient level 0
!  trajectory
!        PEGHM5    : stranger:half-level y-geopotential gradient level 0

!        In/Output:

!        PGSPD1    : result combination: Y(1) + Y(9) - 2* Y(0)
!                    multiplied by 0.5 * BETA * delta(t) decentralized
!                    if semi-Lagrangian scheme.
!                    pointer MSLB2PD1

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ALADIN documentation on non hydrostatic

!     Author.
!     -------
!        Martin Charron    *CNRM/GMAP - visiteur *

!     Modifications.
!     --------------
!      Original : November 1998
!      Modified 99-12-27 by C. Fischer: add call to rdittrajm for nsiter>0
!      C. Fischer 00-07-12 add kslb2 and make compliant with DM scanning
!      Modified : 01-03-14  C. Fischer : move call inside cpgad
!     ----------------------------------------------------------------------
#endif

!*     Pointer blocks.
!      ---------------


IMPLICIT NONE



!     DUMMY INTEGER SCALARS
INTEGER_M :: KPROF
INTEGER_M :: KSTART


REAL_B :: POROGL(NPROMA), POROGM(NPROMA)
REAL_B :: PUT1  (NPROMA,  NFLEVG)
REAL_B :: PUT15 (NPROMA,  NFLEVG)
REAL_B :: PVT1  (NPROMA,  NFLEVG)
REAL_B :: PVT15 (NPROMA,  NFLEVG)
REAL_B :: PTT1  (NPROMA,  NFLEVG)
REAL_B :: PTT15 (NPROMA,  NFLEVG)
REAL_B :: PSVD1 (NPROMA,  NFLEVG)
REAL_B :: PSVD15(NPROMA,  NFLEVG)
REAL_B :: PE3Y  (NPROMA,  NFLEVG)
REAL_B :: PE3Y5 (NPROMA,  NFLEVG)
REAL_B :: PERR  (NPROMA,  NFLEVG)
REAL_B :: PERR5 (NPROMA,  NFLEVG)
REAL_B :: PEGHL5(NPROMA,  NFLEVG)
REAL_B :: PEGHL (NPROMA,  NFLEVG)
REAL_B :: PEGHM5(NPROMA,  NFLEVG)
REAL_B :: PEGHM (NPROMA,  NFLEVG)
REAL_B :: PGSPD1(NPROMA,  NFLEVG)
REAL_B :: PLHU (NPROMA,0:NFLEVG)
REAL_B :: PLHU5(NPROMA,0:NFLEVG)
REAL_B :: PLHV (NPROMA,0:NFLEVG)
REAL_B :: PLHV5(NPROMA,0:NFLEVG)
REAL_B :: PLNPR (NPROMA,  NFLEVG)
REAL_B :: PLNPR5(NPROMA,  NFLEVG)


!*     Pointer blocks.
!      ---------------
!* local arrays:

REAL_B :: ZGPHL      (NPROMA,0:NFLEVG),    ZGPHM  (NPROMA,0:NFLEVG)
REAL_B :: ZGPHL5     (NPROMA,0:NFLEVG),    ZGPHM5 (NPROMA,0:NFLEVG)
REAL_B :: ZYY        (NPROMA,  NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IITFIELDS, JLEV, JROF

!     LOCAL REAL SCALARS
REAL_B :: ZBDT, ZDELF, ZDELF5, ZLVG1, ZLVG15



!     ------------------------------------------------------------------

!*       1.    Depth of work, semi-Lagrangian buffers.
!              -----------------------------------------

ZBDT = _HALF_ * TDT * BETADT

IF(LSLAG) THEN
  WRITE(NULOUT,'(A)') ' ADJOINT OF SEMILAGRANGIAN NOT CODED'
  CALL ABOR1('GNHSIMAD')
ENDIF

!     ------------------------------------------------------------------
ZGPHL  = _ZERO_
ZGPHM  = _ZERO_
ZYY    = _ZERO_
ZDELF  = _ZERO_
ZLVG1  = _ZERO_

DO JROF=KSTART,KPROF
  ZGPHL5(JROF,NFLEVG) = POROGL(JROF)
  ZGPHM5(JROF,NFLEVG) = POROGM(JROF)
ENDDO
!     ------------------------------------------------------------------
!*          2.    Compute pressures and half-level winds (trajectory).
!                 ----------------------------------------------------
DO JLEV = 1, NFLEVG
  DO JROF = KSTART,KPROF
    ZGPHL5(JROF,JLEV-1) = PEGHL5(JROF,JLEV)
    ZGPHM5(JROF,JLEV-1) = PEGHM5(JROF,JLEV)
  ENDDO
ENDDO

!     ------------------------------------------------------------------
!*          4.    Copy result to PB2
!                 -------------------
DO JLEV = NFLEVG,1,-1
  DO JROF = KPROF,KSTART,-1
    ZYY(JROF,JLEV) = ZYY(JROF,JLEV) + PGSPD1(JROF,JLEV)
    PGSPD1(JROF,JLEV) = _ZERO_
  ENDDO
ENDDO

!*          3.    X- term and Y- term
!                 -------------------
DO JLEV=NFLEVG,1,-1
  DO JROF=KPROF,KSTART,-1
    ZDELF5 = PLNPR5(JROF,JLEV)*PTT15(JROF,JLEV)*PERR5(JROF,JLEV)
    ZLVG15= ((PLHU5(JROF,JLEV)-PUT15(JROF,JLEV))*ZGPHL5(JROF,JLEV)&
     &+(PLHV5(JROF,JLEV)-PVT15(JROF,JLEV))*ZGPHM5(JROF,JLEV)&
     &+(PUT15(JROF,JLEV)-PLHU5(JROF,JLEV-1))*ZGPHL5(JROF,JLEV-1)&
     &+(PVT15(JROF,JLEV)-PLHV5(JROF,JLEV-1))*ZGPHM5(JROF,JLEV-1)&
     &)/ZDELF5

    PE3Y (JROF,JLEV)=PE3Y (JROF,JLEV)-ZBDT*ZYY (JROF,JLEV)
    ZYY (JROF,JLEV)=ZYY (JROF,JLEV)*ZBDT

    PSVD1(JROF,JLEV)=PSVD1(JROF,JLEV)+(SIDPHI(JLEV)/ZDELF5-_ONE_)*&
     &ZYY (JROF,JLEV)
    ZDELF=ZDELF-SIDPHI(JLEV)/ZDELF5**2 *PSVD15(JROF,JLEV)*ZYY (JROF,JLEV)
    ZLVG1=ZLVG1+ZYY (JROF,JLEV)
    ZYY (JROF,JLEV)=_ZERO_

    ZGPHL (JROF,JLEV  )=ZGPHL (JROF,JLEV  )+_ONE_/ZDELF5 *&
     &( PLHU5(JROF,JLEV)-PUT15(JROF,JLEV  ) ) * ZLVG1
    PLHU (JROF,JLEV)=PLHU (JROF,JLEV)+_ONE_/ZDELF5 *&
     &ZGPHL5(JROF,JLEV  ) * ZLVG1
    PUT1 (JROF,JLEV  )=PUT1 (JROF,JLEV  )-_ONE_/ZDELF5 *&
     &(ZGPHL5(JROF,JLEV  ) - ZGPHL5(JROF,JLEV-1)) * ZLVG1
    ZGPHM (JROF,JLEV  )=ZGPHM (JROF,JLEV  )+_ONE_/ZDELF5 *&
     &( PLHV5(JROF,JLEV)-PVT15(JROF,JLEV  ) ) * ZLVG1
    PLHV (JROF,JLEV)=PLHV (JROF,JLEV)+_ONE_/ZDELF5 *&
     &ZGPHM5(JROF,JLEV  ) * ZLVG1
    PVT1 (JROF,JLEV  )=PVT1 (JROF,JLEV  )-_ONE_/ZDELF5 *&
     &(ZGPHM5(JROF,JLEV  ) - ZGPHM5(JROF,JLEV-1)) * ZLVG1
    ZGPHL (JROF,JLEV-1)=ZGPHL (JROF,JLEV-1)+_ONE_/ZDELF5 *&
     &( PUT15(JROF,JLEV)-PLHU5(JROF,JLEV-1) ) * ZLVG1
    PLHU (JROF,JLEV-1)=PLHU (JROF,JLEV-1)-_ONE_/ZDELF5 *&
     &ZGPHL5(JROF,JLEV-1) * ZLVG1
    ZGPHM (JROF,JLEV-1)=ZGPHM (JROF,JLEV-1)+_ONE_/ZDELF5 *&
     &( PVT15(JROF,JLEV)-PLHV5(JROF,JLEV-1) ) * ZLVG1
    PLHV (JROF,JLEV-1)=PLHV (JROF,JLEV-1)-_ONE_/ZDELF5 *&
     &ZGPHM5(JROF,JLEV-1) * ZLVG1
    ZDELF=ZDELF-_ONE_/(ZDELF5)**2 *&
     &( ( PLHU5(JROF,JLEV)-PUT15(JROF,JLEV  ) ) *ZGPHL5(JROF,JLEV  )&
     &+( PLHV5(JROF,JLEV)-PVT15(JROF,JLEV  ) ) *ZGPHM5(JROF,JLEV  )&
     &+( PUT15(JROF,JLEV)-PLHU5(JROF,JLEV-1) ) *ZGPHL5(JROF,JLEV-1)&
     &+( PVT15(JROF,JLEV)-PLHV5(JROF,JLEV-1) ) *ZGPHM5(JROF,JLEV-1) )&
     &* ZLVG1
    ZLVG1=_ZERO_

    PERR (JROF,JLEV)=PERR (JROF,JLEV)+&
     &PLNPR5(JROF,JLEV)*PTT15(JROF,JLEV)*ZDELF
    PTT1 (JROF,JLEV)=PTT1 (JROF,JLEV)+&
     &PLNPR5(JROF,JLEV)*PERR5(JROF,JLEV)*ZDELF
    PLNPR(JROF,JLEV)=PLNPR(JROF,JLEV)+PTT15(JROF,JLEV)*PERR5(JROF,JLEV)*ZDELF
    ZDELF=_ZERO_
  ENDDO
ENDDO

!     ------------------------------------------------------------------
!*          2.    Compute pressures and half-level winds.
!                 ---------------------------------------

DO JLEV = NFLEVG,1,-1
  DO JROF = KPROF,KSTART,-1
    PEGHL (JROF,JLEV)=PEGHL (JROF,JLEV)+ZGPHL (JROF,JLEV-1)
    ZGPHL (JROF,JLEV-1)=_ZERO_
    PEGHM (JROF,JLEV)=PEGHM (JROF,JLEV)+ZGPHM (JROF,JLEV-1)
    ZGPHM (JROF,JLEV-1)=_ZERO_
  ENDDO
ENDDO

RETURN
END SUBROUTINE GNHSIMAD
