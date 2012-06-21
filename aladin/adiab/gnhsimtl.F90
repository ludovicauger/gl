SUBROUTINE GNHSIMTL(KLAT1,KLAT2,KSTART,KPROF,KSTGLO,KSLB2,&
                  &PGM    ,POROG  ,POROGL ,POROGM,&
                  &POROGLL,POROGMM,POROGLM,&
                  &PUT1   ,PVT1   ,PTT1   ,PSVD1  ,PSPT1,&
                  &PE3Y   ,PERR   ,PEGHL  ,PEGHM  ,PEWW ,&
                  &PB2    ,PVORT0 ,PDIVT0 ,PUT0L  ,PVT0L,&
                  &PUT15  ,PVT15  ,PTT15  ,PSVD15 ,PSPT15,&
                  &PE3Y5  ,PERR5  ,PEGHL5 ,PEGHM5 ,PEWW5,&
                  &PVORT5 ,PDIVT5 ,PUT5L  ,PVT5L  )
#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMCT0   , ONLY : LMLTSK   ,LSLAG    ,LTWOTL   ,LMESSP   ,LNHDYN
USE YOMIOPNH , ONLY : LTRAJNH
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : SIDPHI   ,NLOSP    ,TDT      ,BETADT   ,VESL     ,XIDT
USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB
USE YOMSC2   , ONLY : NSLBCT   ,NDIST    ,NDIEND   ,NBFPSL2  ,&
            &NLATPBF  ,NLOCKSL2 ,NSLB2    ,NFLDSLB2 ,NSLB2EV
USE PTRSLB2  , ONLY : MSLB2PD1 ,MSLB2SP1

#ifdef DOC
!**** *GNHSIMTL* - Prepare the "Y" non linear term of D3 in elastic dyn.
!                  for the tangent linear model.

!     Purpose.
!     --------
!           The non-linear part of the total divergence D3 is
!           calculated and ready in the "Y" table for the next
!           iteration of the S.-I. solver for the tangent linear model.

!**   Interface.
!     ----------
!        *CALL* *GNHSIMTL(...)*

!        Explicit arguments :
!        --------------------
!        Input :

!        KLAT1     : first row of the packet
!        KLAT2     : last  row of the packet
!        KSTART    : start of work in message passing version
!        KPROF     : end   of work in message passing version
!        KSTGLO    : global offset used in message passing version
!        KSLB2     : number of packets in buffer PB2
!        PGM       : map factor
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
!        PSPT1     : surface pressure "guess"
!  trajectory
!        PSPT15    : surface pressure "guess"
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
!        PEWW      : stranger:weights to calcul half-level winds level 0
!  trajectory
!        PEWW5     : stranger:weights to calcul half-level winds level 0
!        POROGL    : x- component of orography 2. derivative
!        POROGM    : y- component of orography 2. derivative
!        PVORT0    : vorticity at time t
!  trajectory
!        PVORT5    : vorticity at time t
!        PDIVT0    : divergence at time t
!  trajectory
!        PDIVT5    : divergence at time t
!        PUT0L     : zonal wind deriv. at time t
!  trajectory
!        PUT5L     : zonal wind deriv. at time t
!        PVT0L     : meridional wind deriv. at time t
!  trajectory
!        PVT5L     : meridional wind deriv. at time t

!        Output:

!        PB2       : result combination: Y(1) + Y(9) - 2* Y(0)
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
!      Original : September 1998
!      C. Fischer 00-07-12 add kslb2 and make compliant with DM scanning
!     ----------------------------------------------------------------------
#endif

IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: MGETBUF



!     DUMMY INTEGER SCALARS
INTEGER_M :: KLAT1
INTEGER_M :: KLAT2
INTEGER_M :: KPROF
INTEGER_M :: KSTART
INTEGER_M :: KSTGLO
INTEGER_M :: KSLB2



REAL_B :: PGM   (NPROMA), POROG (NPROMA)
REAL_B :: POROGL(NPROMA), POROGM(NPROMA)
REAL_B :: PUT1  (NPROMA,  NFLEVG)
REAL_B :: PUT15 (NPROMA,  NFLEVG)
REAL_B :: PVT1  (NPROMA,  NFLEVG)
REAL_B :: PVT15 (NPROMA,  NFLEVG)
REAL_B :: PTT1  (NPROMA,  NFLEVG)
REAL_B :: PTT15 (NPROMA,  NFLEVG)
REAL_B :: PSVD1 (NPROMA,  NFLEVG)
REAL_B :: PSVD15(NPROMA,  NFLEVG)
REAL_B :: PSPT1 (NPROMA)
REAL_B :: PSPT15(NPROMA)
REAL_B :: PE3Y  (NPROMA,  NFLEVG)
REAL_B :: PE3Y5 (NPROMA,  NFLEVG)
REAL_B :: PERR  (NPROMA,  NFLEVG)
REAL_B :: PERR5 (NPROMA,  NFLEVG)
REAL_B :: PEGHL5(NPROMA,  NFLEVG)
REAL_B :: PEGHL (NPROMA,  NFLEVG)
REAL_B :: PEGHM5(NPROMA,  NFLEVG)
REAL_B :: PEGHM (NPROMA,  NFLEVG)
REAL_B :: PEWW  (NPROMA,  NFLEVG)
REAL_B :: PEWW5 (NPROMA,  NFLEVG)
REAL_B :: PB2   (NPROMA,  NFLDSLB2, KSLB2)
REAL_B :: POROGLL(NPROMA)
REAL_B :: POROGMM(NPROMA)
REAL_B :: POROGLM(NPROMA)
REAL_B :: PVORT0(NPROMA,NFLEVG)
REAL_B :: PVORT5(NPROMA,NFLEVG)
REAL_B :: PDIVT0(NPROMA,NFLEVG)
REAL_B :: PDIVT5(NPROMA,NFLEVG)
REAL_B :: PUT0L(NPROMA,NFLEVG)
REAL_B :: PUT5L(NPROMA,NFLEVG)
REAL_B :: PVT0L(NPROMA,NFLEVG)
REAL_B :: PVT5L(NPROMA,NFLEVG)
REAL_B :: ZRTR(NPROMA,NFLEVG)


!*     Pointer blocks.
!      ---------------
!* local arrays:

REAL_B :: ZLHU       (NPROMA,0:NFLEVG)
REAL_B :: ZLHU5      (NPROMA,0:NFLEVG)
REAL_B :: ZLHV       (NPROMA,0:NFLEVG)
REAL_B :: ZLHV5      (NPROMA,0:NFLEVG)
REAL_B :: ZGPHL      (NPROMA,0:NFLEVG),    ZGPHM  (NPROMA,0:NFLEVG)
REAL_B :: ZGPHL5     (NPROMA,0:NFLEVG),    ZGPHM5 (NPROMA,0:NFLEVG)
REAL_B :: ZPREH      (NPROMA,0:NFLEVG)
REAL_B :: ZPREH5     (NPROMA,0:NFLEVG)
REAL_B :: ZPREF      (NPROMA,  NFLEVG),    ZPHIF  (NPROMA,NFLEVG)
REAL_B :: ZPREF5     (NPROMA,  NFLEVG)
REAL_B :: ZLNPR      (NPROMA,  NFLEVG),    ZDELP  (NPROMA,NFLEVG)
REAL_B :: ZLNPR5     (NPROMA,  NFLEVG),    ZDELP5 (NPROMA,NFLEVG)
REAL_B :: ZALPH      (NPROMA,  NFLEVG),    ZRDELP (NPROMA,NFLEVG)
REAL_B :: ZALPH5     (NPROMA,  NFLEVG),    ZRDELP5(NPROMA,NFLEVG)
REAL_B :: ZRTGR      (NPROMA,  NFLEVG),    ZRPRE  (NPROMA,NFLEVG)
REAL_B :: ZRTGR5     (NPROMA,  NFLEVG),    ZRPRE5 (NPROMA,NFLEVG)
REAL_B :: ZRPP       (NPROMA,  NFLEVG),    ZPHI   (NPROMA,0:NFLEVG)
REAL_B :: ZRPP5      (NPROMA,  NFLEVG)
REAL_B :: ZYY        (NPROMA,  NFLEVG),    ZKAP   (NPROMA,NFLEVG)
REAL_B :: ZCP        (NPROMA,  NFLEVG),    ZR     (NPROMA,NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IB2, IEND, IITFIELDS, ILEV, IPCT, IST, IUSE, JLEV, JROF

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLNEWB

!     LOCAL REAL SCALARS
REAL_B :: ZBDT, ZDELF, ZDELF5, ZLVG1, ZLVG15



!     ------------------------------------------------------------------

!*       1.    Depth of work, semi-Lagrangian buffers.
!              -----------------------------------------
IPCT=NLATPBF(KLAT1)
IF(LMESSP) THEN
  IST=KSTART
  IEND=KPROF
ELSE
  IST =NDIST (KLAT1)
  IEND=NDIEND(KLAT2)
ENDIF
ZBDT = _HALF_ * TDT * BETADT
DO JROF=IST,IEND
  ZGPHL5(JROF,NFLEVG) = POROGL(JROF) * PGM(JROF)
  ZGPHL (JROF,NFLEVG) = _ZERO_
  ZGPHM5(JROF,NFLEVG) = POROGM(JROF) * PGM(JROF)
  ZGPHM (JROF,NFLEVG) = _ZERO_
ENDDO
IF (LMESSP) THEN
  IB2 = (KSTGLO-1)/NPROMA+1
ELSE
  IUSE=NSLBCT(6,IPCT)
  IB2 = MGETBUF(IPCT,IUSE,NBFPSL2,NSLB2,NLOCKSL2,NSLB2EV,LMLTSK,LLNEWB)
ENDIF
!     ------------------------------------------------------------------
!*          1.1   Read trajectory
!                 ---------------
IF (LNHDYN.AND.LTRAJNH) THEN
  IITFIELDS=13*NFLEVG+1
  CALL RDITTRAJM(NSTEP,IST,IEND,KSTGLO,IPCT,IITFIELDS,&
   &PUT15  ,PVT15  ,PTT15  ,PSVD15 ,PE3Y5,&
   &PERR5  ,PEGHL5 ,PEGHM5 ,PEWW5  ,&
   &PVORT5 ,PDIVT5 ,PUT5L  ,PVT5L  ,PSPT15)
ENDIF
!     ------------------------------------------------------------------
!*          2.    Compute pressures and half-level winds.
!                 ---------------------------------------
DO JLEV = 1, NFLEVG
  DO JROF = IST, IEND
    PUT15(JROF,JLEV) = PUT15(JROF,JLEV) * PGM(JROF)
    PUT1 (JROF,JLEV) = PUT1 (JROF,JLEV) * PGM(JROF)
    PVT15(JROF,JLEV) = PVT15(JROF,JLEV) * PGM(JROF)
    PVT1 (JROF,JLEV) = PVT1 (JROF,JLEV) * PGM(JROF)
    ZGPHL5(JROF,JLEV-1) = PEGHL5(JROF,JLEV)
    ZGPHL (JROF,JLEV-1) = PEGHL (JROF,JLEV)
    ZGPHM5(JROF,JLEV-1) = PEGHM5(JROF,JLEV)
    ZGPHM (JROF,JLEV-1) = PEGHM (JROF,JLEV)
  ENDDO
ENDDO

DO JROF = IST, IEND
  IF(NLOSP == 0) THEN
    ZPREH5(JROF ,NFLEVG)=EXP(PSPT15(JROF))
    ZPREH (JROF ,NFLEVG)=ZPREH5(JROF ,NFLEVG) * PSPT1 (JROF)
  ELSEIF(NLOSP == 1) THEN
    ZPREH5(JROF,NFLEVG)=PSPT15(JROF)
    ZPREH (JROF,NFLEVG)=PSPT1 (JROF)
  ENDIF
ENDDO
CALL GPPREH  (NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPREH5)
CALL GPPREHTL(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPREH )
CALL GPXYB  (NPROMA,IST,IEND,NFLEVG,VDELB,VC &
 &,ZPREH5,ZDELP5,ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5,ZRPRE5,ZRPP5 )
CALL GPXYBTL(NPROMA,IST,IEND,NFLEVG,VDELB,VC &
          &,ZPREH,ZDELP,ZRDELP,ZLNPR,ZALPH,ZRTGR,ZRPRE,ZRPP &
          &,ZPREH5,ZDELP5,ZRDELP5,ZLNPR5,ZRPRE5,ZRPP5)
CALL GPPREF  (NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH5,ZPREH5,ZPREF5)
CALL GPPREFTL(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH,ZPREH,ZPREF &
                                           &,ZALPH5,ZPREH5,ZPREF5)
CALL GPHLUVTL(NPROMA,IST,IEND,PUT15,PVT15,ZLHU5,ZLHV5,PEWW5 &
            &,POROGL,POROGM,POROGLL,POROGMM,POROGLM &
            &,PVORT5,PDIVT5,PUT5L,PVT5L &
            &,ZALPH5,PTT15,PERR5 &
            &,PUT1,PVT1,ZLHU,ZLHV,PEWW &
            &,PVORT0,PDIVT0,PUT0L,PVT0L &
            &,ZALPH,PTT1,PERR)

!*          3.    X- term and Y- term
!                 -------------------
DO JLEV=1,NFLEVG
  DO JROF=IST, IEND
    ZDELF5 = ZLNPR5(JROF,JLEV)*PTT15(JROF,JLEV)*PERR5(JROF,JLEV)
    ZDELF  =  ZLNPR5(JROF,JLEV)*PTT15(JROF,JLEV)*PERR (JROF,JLEV)&
     &+ ZLNPR5(JROF,JLEV)*PTT1 (JROF,JLEV)*PERR5(JROF,JLEV)&
     &+ ZLNPR (JROF,JLEV)*PTT15(JROF,JLEV)*PERR5(JROF,JLEV)
!* term X at time 1:

    ZLVG15= ((ZLHU5(JROF,JLEV)-PUT15(JROF,JLEV))*ZGPHL5(JROF,JLEV)&
     &+(ZLHV5(JROF,JLEV)-PVT15(JROF,JLEV))*ZGPHM5(JROF,JLEV)&
     &+(PUT15(JROF,JLEV)-ZLHU5(JROF,JLEV-1))*ZGPHL5(JROF,JLEV-1)&
     &+(PVT15(JROF,JLEV)-ZLHV5(JROF,JLEV-1))*ZGPHM5(JROF,JLEV-1)&
     &)/ZDELF5
    ZLVG1 = _ONE_/(ZDELF5)**2 * (&
     &(   ( ZLHU5(JROF,JLEV)-PUT15(JROF,JLEV  ) ) *ZGPHL (JROF,JLEV  )&
     &+( ZLHU (JROF,JLEV)-PUT1 (JROF,JLEV  ) ) *ZGPHL5(JROF,JLEV  )&
     &+( ZLHV5(JROF,JLEV)-PVT15(JROF,JLEV  ) ) *ZGPHM (JROF,JLEV  )&
     &+( ZLHV (JROF,JLEV)-PVT1 (JROF,JLEV  ) ) *ZGPHM5(JROF,JLEV  )&
     &+( PUT15(JROF,JLEV)-ZLHU5(JROF,JLEV-1) ) *ZGPHL (JROF,JLEV-1)&
     &+( PUT1 (JROF,JLEV)-ZLHU (JROF,JLEV-1) ) *ZGPHL5(JROF,JLEV-1)&
     &+( PVT15(JROF,JLEV)-ZLHV5(JROF,JLEV-1) ) *ZGPHM (JROF,JLEV-1)&
     &+( PVT1 (JROF,JLEV)-ZLHV (JROF,JLEV-1) ) *ZGPHM5(JROF,JLEV-1)&
     &) * ZDELF5 -&
     &( ( ZLHU5(JROF,JLEV)-PUT15(JROF,JLEV  ) ) *ZGPHL5(JROF,JLEV  )&
     &+( ZLHV5(JROF,JLEV)-PVT15(JROF,JLEV  ) ) *ZGPHM5(JROF,JLEV  )&
     &+( PUT15(JROF,JLEV)-ZLHU5(JROF,JLEV-1) ) *ZGPHL5(JROF,JLEV-1)&
     &+( PVT15(JROF,JLEV)-ZLHV5(JROF,JLEV-1) ) *ZGPHM5(JROF,JLEV-1) )&
     &* ZDELF              )
!* term Y at the time levels 1
    ZYY (JROF,JLEV) = SIDPHI(JLEV)/ZDELF5**2 *&
     &(ZDELF5*PSVD1(JROF,JLEV)-ZDELF*PSVD15(JROF,JLEV))&
     &- PSVD1(JROF,JLEV) + ZLVG1
!* Semi - implicit combination   Y(1) + Y(9) - 2* Y(0)
!  multiplied by 0.5 * beta * delta(t)
    ZYY (JROF,JLEV) = (ZYY (JROF,JLEV) - PE3Y (JROF,JLEV))*ZBDT
  ENDDO
ENDDO
!     ------------------------------------------------------------------
!*          4.    Copy result to PB2
!                 -------------------
DO JLEV = 1, NFLEVG
  ILEV = JLEV -1
  DO JROF = IST, IEND
    PB2(JROF,MSLB2PD1 + ILEV,IB2) = ZYY(JROF,JLEV)
  ENDDO
ENDDO

RETURN
END SUBROUTINE GNHSIMTL
