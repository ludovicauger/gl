SUBROUTINE GNHSIM(KLAT1,KLAT2,KSTART,KPROF,KSTGLO,&
                  &PGM  ,POROG ,POROGL, POROGM,&
                  &POROGLL,POROGMM,POROGLM,&
                  &PUT1 ,PVT1  ,PTT1  ,&
                  &PQT1 ,PIT1  ,PLT1  ,&
                  &PSVD1,PSPT1 ,&
                  &PE3Y ,PERR ,PEGHL ,PEGHM ,PEWW ,&
                  &PB2,&
                  &PVORT0, PDIVT0,&
                  &PUT0L, PVT0L  )
#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMCT0   , ONLY : LMLTSK   ,LSLAG    ,LTWOTL   ,LMESSP   ,LNHDYN   ,LRUBC
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : SIDPHI   ,NLOSP    ,TDT      ,BETADT   ,VESL     ,XIDT
USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB
USE YOMSC2   , ONLY : NSLBCT   ,NDIST    ,NDIEND   ,NBFPSL2  ,&
            &NLATPBF  ,NLOCKSL2 ,NSLB2    ,NFLDSLB2 ,NSLB2EV  ,&
            &NCIST    ,NCIEND
USE PTRSLB2  , ONLY : MSLB2PD1 ,MSLB2SP1

#ifdef DOC
!**** *GNHSIM* - Prepare the "Y" non linear term of D3 in elastic dyn.

!     Purpose.
!     --------
!           The non-linear part of the total divergence D3 is
!           calculated and ready in the "Y" table for the next
!           iteration of the S.-I. solver.

!**   Interface.
!     ----------
!        *CALL* *GNHSIM(...)*

!        Explicit arguments :
!        --------------------
!        Input :

!        KLAT1     : first row of the packet
!        KLAT2     : last  row of the packet
!        KSTART    : start of work in message passing version
!        KPROF     : end   of work in message passing version
!        KSTGLO    : global offset used in message passing version
!        PGM       : map factor
!        POROGL    : x- component of orography gradient
!        POROGM    : y- component of orography gradient
!        PUT1      : x- component of wind "guess"
!        PVT1      : y- component of wind "guess"
!        PTT1      : temperature "guess"
!        PSVD1     : vertical divergence "guess"
!        PSPT1     : surface pressure "guess"
!        PE3Y      : stranger: "Y" (combined 2*Y(0) - Y(9))
!        PERR      : stranger: "reduced" gas constant level 0
!        PEGHL     : stranger:  half-level x- geopotential gradient level 0
!        PEGHM     : stranger:  half-level y- geopotential gradient level 0
!        PEWW      : stranger:  weights to calcul half-level winds  level 0
!        POROGL    : x- component of orography 2. derivative
!        POROGM    : y- component of orography 2. derivative
!        PVORT0    : vorticity at time t
!        PDIVT0    : divergence at time t
!        PUT0L     : zonal wind deriv. at time t
!        PVT0L     : meridional wind deriv. at time t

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
!        Radmila Bubnova    *CNRM/GMAP - stage *

!     Modifications.
!     --------------
!      Original : 95-02-23
!      Modified : 95-06-09  F90-LD
!      Modified : 96-04-25  by S. Issara (introducing lagged part GNHSIMLAG)
!      Modified : 97-05-27  by R. Bubnova: phasing to AL06
!      Modified : 98-05-22  by D. Cemas  (Lower BC)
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



REAL_B :: PGM   (NPROMA), POROG (NPROMA)
REAL_B :: POROGL(NPROMA), POROGM(NPROMA)
REAL_B :: PUT1  (NPROMA,  NFLEVG)
REAL_B :: PVT1  (NPROMA,  NFLEVG)
REAL_B :: PTT1  (NPROMA,  NFLEVG)
REAL_B :: PQT1  (NPROMA,  NFLEVG)
REAL_B :: PIT1  (NPROMA,  NFLEVG)
REAL_B :: PLT1  (NPROMA,  NFLEVG)
REAL_B :: PSVD1 (NPROMA,  NFLEVG)
REAL_B :: PSPT1 (NPROMA)
REAL_B :: PE3Y  (NPROMA,  NFLEVG)
REAL_B :: PERR  (NPROMA,  NFLEVG)
REAL_B :: PEGHL (NPROMA,  NFLEVG)
REAL_B :: PEGHM (NPROMA,  NFLEVG)
REAL_B :: PEWW  (NPROMA,  NFLEVG)
REAL_B :: PB2   (NPROMA,  NFLDSLB2, NSLB2)
REAL_B :: POROGLL(NPROMA)
REAL_B :: POROGMM(NPROMA)
REAL_B :: POROGLM(NPROMA)
REAL_B :: PVORT0(NPROMA,NFLEVG)
REAL_B :: PDIVT0(NPROMA,NFLEVG)
REAL_B :: PUT0L(NPROMA,NFLEVG)
REAL_B :: PVT0L(NPROMA,NFLEVG)
REAL_B :: ZRTR(NPROMA,NFLEVG)


!*     Pointer blocks.
!      ---------------
!* local arrays:

REAL_B :: ZLHU       (NPROMA,0:NFLEVG)
REAL_B :: ZLHV       (NPROMA,0:NFLEVG)
REAL_B :: ZGPHL      (NPROMA,0:NFLEVG),    ZGPHM  (NPROMA,0:NFLEVG)
REAL_B :: ZPREH      (NPROMA,0:NFLEVG)
REAL_B :: ZPREF      (NPROMA,  NFLEVG),    ZPHIF  (NPROMA,NFLEVG)
REAL_B :: ZLNPR      (NPROMA,  NFLEVG),    ZDELP  (NPROMA,NFLEVG)
REAL_B :: ZALPH      (NPROMA,  NFLEVG),    ZRDELP (NPROMA,NFLEVG)
REAL_B :: ZRTGR      (NPROMA,  NFLEVG),    ZRPRE  (NPROMA,NFLEVG)
REAL_B :: ZRPP       (NPROMA,  NFLEVG),    ZPHI   (NPROMA,0:NFLEVG)
REAL_B :: ZYY        (NPROMA,  NFLEVG),    ZKAP   (NPROMA,NFLEVG)
REAL_B :: ZCP        (NPROMA,  NFLEVG),    ZR     (NPROMA,NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IB2, IEND, ILEV, IPCT, IST, IUSE, JLEV, JROF

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLNEWB

!     LOCAL REAL SCALARS
REAL_B :: ZBDT, ZDELF, ZLVG1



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
if (LRUBC.AND..NOT.LMESSP) then
  IST=NCIST(KLAT1)
  IEND=NCIEND(KLAT2)
endif
ZBDT = _HALF_ * TDT * BETADT
IF(LSLAG) THEN
  IF(LTWOTL) THEN
    ZBDT = (_ONE_+VESL) * _HALF_ * TDT * (_ONE_+XIDT)
  ELSE
    ZBDT = (_ONE_+VESL) * _HALF_ * TDT * BETADT
  ENDIF
ENDIF
DO JROF=IST,IEND
  ZGPHL(JROF,NFLEVG) = POROGL(JROF) * PGM(JROF)
  ZGPHM(JROF,NFLEVG) = POROGM(JROF) * PGM(JROF)
ENDDO
IF (LMESSP) THEN
  IB2 = 1
ELSE
  IUSE=NSLBCT(6,IPCT)
  IB2 = MGETBUF(IPCT,IUSE,NBFPSL2,NSLB2,NLOCKSL2,NSLB2EV,LMLTSK,LLNEWB)
ENDIF
!     ------------------------------------------------------------------
!*          2.    Compute pressures and half-level winds.
!                 ---------------------------------------
IF (LNHDYN) THEN
  DO JLEV = 1, NFLEVG
    DO JROF = IST, IEND
      PUT1 (JROF,JLEV) = PUT1 (JROF,JLEV) * PGM(JROF)
      PVT1 (JROF,JLEV) = PVT1 (JROF,JLEV) * PGM(JROF)
      ZGPHL(JROF,JLEV-1) = PEGHL(JROF,JLEV)
      ZGPHM(JROF,JLEV-1) = PEGHM(JROF,JLEV)
    ENDDO
  ENDDO
  DO JROF = IST, IEND
    IF(NLOSP == 0) THEN
      ZPREH (JROF ,NFLEVG)=EXP(PSPT1(JROF))
    ELSEIF(NLOSP == 1) THEN
      ZPREH (JROF,NFLEVG)=PSPT1(JROF)
    ENDIF
  ENDDO
  CALL GPPREH(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPREH)
  CALL GPXYB(NPROMA,IST,IEND,NFLEVG,VDELB,VC &
   &,ZPREH,ZDELP,ZRDELP,ZLNPR,ZALPH,ZRTGR &
   &,ZRPRE,ZRPP &
   &)
  CALL GPPREF(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH,ZPREH,ZPREF)

  CALL GPHLUV(NPROMA,IST,IEND,PUT1,PVT1,ZLHU,ZLHV,PEWW &
   &,POROGL,POROGM &
   &,POROGLL,POROGMM,POROGLM &
   &,PVORT0, PDIVT0 &
   &,PUT0L, PVT0L &
   &,ZALPH, PTT1, PERR )
!*          3.    X- term and Y- term
!                 -------------------
  DO JLEV=1,NFLEVG
    DO JROF=IST, IEND
      ZDELF  = ZLNPR(JROF,JLEV)*PTT1(JROF,JLEV)*PERR(JROF,JLEV)
!* term X at time 1:
      ZLVG1 = ((ZLHU(JROF,JLEV)-PUT1(JROF,JLEV))*ZGPHL(JROF,JLEV)&
       &+(ZLHV(JROF,JLEV)-PVT1(JROF,JLEV))*ZGPHM(JROF,JLEV)&
       &+(PUT1(JROF,JLEV)-ZLHU(JROF,JLEV-1))*ZGPHL(JROF,JLEV-1)&
       &+(PVT1(JROF,JLEV)-ZLHV(JROF,JLEV-1))*ZGPHM(JROF,JLEV-1)&
       &)/ZDELF
!* term Y at the time levels 1
      ZYY(JROF,JLEV) = PSVD1(JROF,JLEV)*(SIDPHI(JLEV)/ZDELF - _ONE_)+ ZLVG1
!* Semi - implicit combination   Y(1) + Y(9) - 2* Y(0)
!  multiplied by 0.5 * beta * delta(t), decentralized
!  if semi-Lagrangian scheme
      IF(LSLAG) THEN
        ZYY (JROF,JLEV) = ZYY(JROF,JLEV) * ZBDT - PE3Y(JROF,JLEV)
      ELSE
        ZYY (JROF,JLEV) = (ZYY(JROF,JLEV) - PE3Y(JROF,JLEV))*ZBDT
      ENDIF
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

ELSE
!*          5.   Compute geopotential of top level

  DO JROF = IST, IEND

    IF(NLOSP == 0) THEN
      ZPREH (JROF ,NFLEVG)=EXP(PSPT1(JROF))
    ELSEIF(NLOSP == 1) THEN
      ZPREH (JROF,NFLEVG)=PSPT1(JROF)
    ENDIF
  ENDDO

  CALL GPPREH(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPREH)
  CALL GPXYB(NPROMA,IST,IEND,NFLEVG,VDELB,VC &
   &,ZPREH,ZDELP,ZRDELP,ZLNPR,ZALPH,ZRTGR &
   &,ZRPRE,ZRPP &
   &)
  CALL GPPREF(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH,ZPREH,ZPREF)

  CALL GPRCP(NPROMA,IST,IEND,NFLEVG,PQT1,PIT1,PLT1,ZCP,ZR,ZKAP)
  DO JROF=IST,IEND
    ZPHI(JROF,NFLEVG)=POROG(JROF)
  ENDDO
  CALL GPGEO(NPROMA,IST,IEND,NFLEVG,ZPHI,ZPHIF,PTT1,ZR,ZLNPR,ZALPH)
  DO JROF=IST,IEND
    PB2(JROF,MSLB2SP1       ,IB2) = ZPHI(JROF,0)
  ENDDO

ENDIF
RETURN
END SUBROUTINE GNHSIM
