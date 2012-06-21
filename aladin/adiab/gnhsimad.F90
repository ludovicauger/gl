SUBROUTINE GNHSIMAD(KLAT1,KLAT2,KSTART,KPROF,KSTGLO,KSLB2,&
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
USE YOMLUN   , ONLY : NULOUT
USE YOMSC2   , ONLY : NSLBCT   ,NDIST    ,NDIEND   ,NBFPSL2  ,&
            &NLATPBF  ,NLOCKSL2 ,NSLB2    ,NFLDSLB2 ,NSLB2EV
USE PTRSLB2  , ONLY : MSLB2PD1 ,MSLB2SP1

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
!      Original : November 1998
!      Modified 99-12-27 by C. Fischer: add call to rdittrajm for nsiter>0
!      C. Fischer 00-07-12 add kslb2 and make compliant with DM scanning
!     ----------------------------------------------------------------------
#endif

!*     Pointer blocks.
!      ---------------


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: MDONEBUF
INTEGER_M, EXTERNAL :: MFINDBUF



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
INTEGER_M :: IB2, IDONE, IEND, IITFIELDS, ILEV, IPCT, IST, JGL, JLEV, JROF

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

!*          LOCATE SEMI-LAGRANGIAN BUFFERS

IF (LMESSP) THEN
  IB2 = (KSTGLO-1)/NPROMA+1
ELSE
  IB2 = MFINDBUF(IPCT,NBFPSL2,NSLB2)
ENDIF
IF(LSLAG) THEN
  WRITE(NULOUT,'(A)') ' ADJOINT OF SEMILAGRANGIAN NOT CODED'
  CALL ABOR1('GNHSIMAD')
ENDIF

!     ------------------------------------------------------------------
ZLHU   = _ZERO_
ZLHV   = _ZERO_
ZGPHL  = _ZERO_
ZGPHM  = _ZERO_
ZPREH  = _ZERO_
ZPREF  = _ZERO_
ZPHIF  = _ZERO_
ZLNPR  = _ZERO_
ZDELP  = _ZERO_
ZALPH  = _ZERO_
ZRDELP = _ZERO_
ZRTGR  = _ZERO_
ZRPRE  = _ZERO_
ZRPP   = _ZERO_
ZPHI   = _ZERO_
ZYY    = _ZERO_
ZKAP   = _ZERO_
ZCP    = _ZERO_
ZR     = _ZERO_
ZDELF  = _ZERO_
ZLVG1  = _ZERO_

DO JROF=IST,IEND
  ZGPHL5(JROF,NFLEVG) = POROGL(JROF) * PGM(JROF)
  ZGPHM5(JROF,NFLEVG) = POROGM(JROF) * PGM(JROF)
ENDDO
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

!*          2.    Compute pressures and half-level winds (trajectory).
!                 ----------------------------------------------------
DO JLEV = 1, NFLEVG
  DO JROF = IST, IEND
    PUT15(JROF,JLEV) = PUT15(JROF,JLEV) * PGM(JROF)
    PVT15(JROF,JLEV) = PVT15(JROF,JLEV) * PGM(JROF)
    ZGPHL5(JROF,JLEV-1) = PEGHL5(JROF,JLEV)
    ZGPHM5(JROF,JLEV-1) = PEGHM5(JROF,JLEV)
  ENDDO
ENDDO

DO JROF = IST, IEND
  IF(NLOSP == 0) THEN
    ZPREH5(JROF ,NFLEVG)=EXP(PSPT15(JROF))
  ELSEIF(NLOSP == 1) THEN
    ZPREH5(JROF,NFLEVG)=PSPT15(JROF)
  ENDIF
ENDDO
CALL GPPREH  (NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPREH5)
CALL GPXYB  (NPROMA,IST,IEND,NFLEVG,VDELB,VC &
 &,ZPREH5,ZDELP5,ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5,ZRPRE5,ZRPP5 )
CALL GPPREF  (NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH5,ZPREH5,ZPREF5)
CALL GPHLUV(NPROMA,IST,IEND,PUT15,PVT15,ZLHU5,ZLHV5,PEWW5 &
           &,POROGL,POROGM,POROGLL,POROGMM,POROGLM &
           &,PVORT5, PDIVT5,PUT5L,PVT5L &
           &,ZALPH5, PTT15, PERR5 )

!     ------------------------------------------------------------------
!*          4.    Copy result to PB2
!                 -------------------
DO JLEV = NFLEVG,1,-1
  ILEV = JLEV -1
  DO JROF = IEND,IST,-1
    ZYY(JROF,JLEV) = ZYY(JROF,JLEV) + PB2(JROF,MSLB2PD1+ILEV,IB2)
    PB2(JROF,MSLB2PD1 + ILEV,IB2) = _ZERO_
  ENDDO
ENDDO

!*          3.    X- term and Y- term
!                 -------------------
DO JLEV=NFLEVG,1,-1
  DO JROF=IEND,IST,-1
    ZDELF5 = ZLNPR5(JROF,JLEV)*PTT15(JROF,JLEV)*PERR5(JROF,JLEV)
    ZLVG15= ((ZLHU5(JROF,JLEV)-PUT15(JROF,JLEV))*ZGPHL5(JROF,JLEV)&
     &+(ZLHV5(JROF,JLEV)-PVT15(JROF,JLEV))*ZGPHM5(JROF,JLEV)&
     &+(PUT15(JROF,JLEV)-ZLHU5(JROF,JLEV-1))*ZGPHL5(JROF,JLEV-1)&
     &+(PVT15(JROF,JLEV)-ZLHV5(JROF,JLEV-1))*ZGPHM5(JROF,JLEV-1)&
     &)/ZDELF5

    PE3Y (JROF,JLEV)=PE3Y (JROF,JLEV)-ZBDT*ZYY (JROF,JLEV)
    ZYY (JROF,JLEV)=ZYY (JROF,JLEV)*ZBDT

    PSVD1(JROF,JLEV)=PSVD1(JROF,JLEV)+(SIDPHI(JLEV)/ZDELF5-_ONE_)*&
     &ZYY (JROF,JLEV)
    ZDELF=ZDELF-SIDPHI(JLEV)/ZDELF5**2 *PSVD15(JROF,JLEV)*ZYY (JROF,JLEV)
    ZLVG1=ZLVG1+ZYY (JROF,JLEV)
    ZYY (JROF,JLEV)=_ZERO_

    ZGPHL (JROF,JLEV  )=ZGPHL (JROF,JLEV  )+_ONE_/ZDELF5 *&
     &( ZLHU5(JROF,JLEV)-PUT15(JROF,JLEV  ) ) * ZLVG1
    ZLHU (JROF,JLEV)=ZLHU (JROF,JLEV)+_ONE_/ZDELF5 *&
     &ZGPHL5(JROF,JLEV  ) * ZLVG1
    PUT1 (JROF,JLEV  )=PUT1 (JROF,JLEV  )-_ONE_/ZDELF5 *&
     &(ZGPHL5(JROF,JLEV  ) - ZGPHL5(JROF,JLEV-1)) * ZLVG1
    ZGPHM (JROF,JLEV  )=ZGPHM (JROF,JLEV  )+_ONE_/ZDELF5 *&
     &( ZLHV5(JROF,JLEV)-PVT15(JROF,JLEV  ) ) * ZLVG1
    ZLHV (JROF,JLEV)=ZLHV (JROF,JLEV)+_ONE_/ZDELF5 *&
     &ZGPHM5(JROF,JLEV  ) * ZLVG1
    PVT1 (JROF,JLEV  )=PVT1 (JROF,JLEV  )-_ONE_/ZDELF5 *&
     &(ZGPHM5(JROF,JLEV  ) - ZGPHM5(JROF,JLEV-1)) * ZLVG1
    ZGPHL (JROF,JLEV-1)=ZGPHL (JROF,JLEV-1)+_ONE_/ZDELF5 *&
     &( PUT15(JROF,JLEV)-ZLHU5(JROF,JLEV-1) ) * ZLVG1
    ZLHU (JROF,JLEV-1)=ZLHU (JROF,JLEV-1)-_ONE_/ZDELF5 *&
     &ZGPHL5(JROF,JLEV-1) * ZLVG1
    ZGPHM (JROF,JLEV-1)=ZGPHM (JROF,JLEV-1)+_ONE_/ZDELF5 *&
     &( PVT15(JROF,JLEV)-ZLHV5(JROF,JLEV-1) ) * ZLVG1
    ZLHV (JROF,JLEV-1)=ZLHV (JROF,JLEV-1)-_ONE_/ZDELF5 *&
     &ZGPHM5(JROF,JLEV-1) * ZLVG1
    ZDELF=ZDELF-_ONE_/(ZDELF5)**2 *&
     &( ( ZLHU5(JROF,JLEV)-PUT15(JROF,JLEV  ) ) *ZGPHL5(JROF,JLEV  )&
     &+( ZLHV5(JROF,JLEV)-PVT15(JROF,JLEV  ) ) *ZGPHM5(JROF,JLEV  )&
     &+( PUT15(JROF,JLEV)-ZLHU5(JROF,JLEV-1) ) *ZGPHL5(JROF,JLEV-1)&
     &+( PVT15(JROF,JLEV)-ZLHV5(JROF,JLEV-1) ) *ZGPHM5(JROF,JLEV-1) )&
     &* ZLVG1
    ZLVG1=_ZERO_

    PERR (JROF,JLEV)=PERR (JROF,JLEV)+&
     &ZLNPR5(JROF,JLEV)*PTT15(JROF,JLEV)*ZDELF
    PTT1 (JROF,JLEV)=PTT1 (JROF,JLEV)+&
     &ZLNPR5(JROF,JLEV)*PERR5(JROF,JLEV)*ZDELF
    ZLNPR(JROF,JLEV)=ZLNPR(JROF,JLEV)+PTT15(JROF,JLEV)*PERR5(JROF,JLEV)*ZDELF
    ZDELF=_ZERO_
  ENDDO
ENDDO

!     ------------------------------------------------------------------
!*          2.    Compute pressures and half-level winds.
!                 ---------------------------------------
CALL GPHLUVAD(NPROMA,IST,IEND,PUT15,PVT15,ZLHU5,ZLHV5,PEWW5 &
            &,POROGL,POROGM,POROGLL,POROGMM,POROGLM &
            &,PVORT5,PDIVT5,PUT5L,PVT5L &
            &,ZALPH5,PTT15,PERR5 &
            &,PUT1,PVT1,ZLHU,ZLHV,PEWW &
            &,PVORT0,PDIVT0,PUT0L,PVT0L &
            &,ZALPH,PTT1,PERR)
CALL GPPREFAD(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH,ZPREH,ZPREF &
                                           &,ZALPH5,ZPREH5,ZPREF5)
CALL GPXYBAD(NPROMA,IST,IEND,NFLEVG,VDELB,VC &
          &,ZPREH,ZDELP,ZRDELP,ZLNPR,ZALPH,ZRTGR,ZRPRE,ZRPP &
          &,ZPREH5,ZDELP5,ZRDELP5,ZLNPR5,ZRPRE5,ZRPP5)
CALL GPPREHAD(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPREH )

DO JROF = IEND,IST,-1
  IF(NLOSP == 0) THEN
    PSPT1(JROF)=PSPT1(JROF)+ZPREH5(JROF,NFLEVG)*ZPREH(JROF,NFLEVG)
    ZPREH (JROF ,NFLEVG)=_ZERO_
  ELSEIF(NLOSP == 1) THEN
    PSPT1 (JROF)=PSPT1 (JROF)+ZPREH (JROF,NFLEVG)
    ZPREH (JROF,NFLEVG)=_ZERO_
  ENDIF
ENDDO

DO JLEV = NFLEVG,1,-1
  DO JROF = IEND,IST,-1
    PUT1 (JROF,JLEV) = PUT1 (JROF,JLEV) * PGM(JROF)
    PVT1 (JROF,JLEV) = PVT1 (JROF,JLEV) * PGM(JROF)
    PEGHL (JROF,JLEV)=PEGHL (JROF,JLEV)+ZGPHL (JROF,JLEV-1)
    ZGPHL (JROF,JLEV-1)=_ZERO_
    PEGHM (JROF,JLEV)=PEGHM (JROF,JLEV)+ZGPHM (JROF,JLEV-1)
    ZGPHM (JROF,JLEV-1)=_ZERO_
  ENDDO
ENDDO

!*         SIGNAL BUFFER HAS BEEN USED
IF(LSLAG) THEN
  WRITE(NULOUT,'(A)') ' WARNING ADJOINT NOT CODED FOR S.L.'
ELSE
  IF (.NOT.LMESSP) THEN
    DO JGL=KLAT1,KLAT2
      IPCT=NLATPBF(JGL)
      IDONE=MDONEBUF(IPCT,NBFPSL2,NSLB2,NLOCKSL2,NSLB2EV,LMLTSK)
    ENDDO
  ENDIF
ENDIF

RETURN
END SUBROUTINE GNHSIMAD
