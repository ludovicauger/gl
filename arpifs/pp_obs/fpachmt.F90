 SUBROUTINE FPACHMT(KPROMA,KSTART,KPROF,KFLEV,PFISO,PTT0,PQT0,PIT0,PLT0,PUT0,&
 &PVT0,PSPT0,PITM,PTS,PGZ0F,PGZ0H,PVEG0,PARG,PD2,PIVEG,PSAB,PSNS,PWS,PWSI,PHV,&
 &PQCLS,PRHCLS,PTCLS,PUCLS,PVCLS,PFCLS,PUGST,PVGST,PFGST,PRPCLS,CDLOCK)

#include "tsmbkind.h"

USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB
USE YOMCST   , ONLY : RG
USE YOMPHY   , ONLY : LSOLV    ,LSNV
USE YOMPHY2  , ONLY : HVCLS    ,HTCLS    ,LRAFTUR
USE YOMDPHY  , ONLY : NVCLIV

#ifdef DOC

!     PURPOSE.
!     --------
!        Full-POS interface to ACHMT, to compute pressure, humidity,
!        temperature and wind

!**   INTERFACE.
!     ----------
!       *CALL* *FPACHMT*

!        EXPLICIT ARGUMENTS
!        --------------------
!               INPUT :
!               ------
!        KPROMA    : horizontal dimension
!        KSTART    : start of work
!        KPROF     : depth of work
!        KFLEV     : numer of full levels
!        PFISO     : surface geopotential
!        PTT0      : temperature
!        PQT0      : specific moisture
!        PIT0      : ice
!        PLT0      : liquid water
!        PUT0      : geographical wind - U momentum
!        PVT0      : geographical wind - V momentum
!        PSPT0     : surface pressure
!        PITM      : land/sea mask
!        PTS       : surface temperature
!        PGZ0F     : gravity * roughness length
!        PGZ0H     : gravity * thermal roughness length
!        PVEG0     : fractional cover by vegetation
!        PARG      : silt percentage
!        PD2       : soil depth
!        PIVEG     : type of vegetation
!        PSAB      : sand percentage 
!        PSNS      : snow cover per unit surface
!        PWS       : surface water content
!        PWSI      : surface layer ice content
!        PHV       : resistance to evapotranspiration
!        CDLOCK    : control of the number of arguments

!               OUTPUT:
!               ------
!        PQCLS     : specific moisture at 2m
!        PRHCLS    : relative moisture at 2m
!        PTCLS     : temperature at 2m
!        PUCLS     : U-component of wind at 10m
!        PVCLS     : V-component of wind at 10m
!        PFCLS     : Wind velocity of wind at 10m
!        PUGST     : U-component of gusts
!        PVGST     : V-component of gusts
!        PFGST     : gusts
!        PRPCLS    : pressure

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE* & WITOLD OWCARZ

!     MODIFICATIONS.
!     --------------
!        ORIGINAL   : 2000-03-08 by Witold Owcarz
!      R. El Khatib : 2000-10-05 Wind velocity instead of pressure in output
!      R. El Khatib : 2001-01-05 Gusts
!      J.M. Piriou / J.F Geleyn  : 2001-08-23 New definition and use of the thermal mixing length.
!      M. Bellus    : 2003-04-24 Change of arguments in ACHMT calling
!                                + removing LSOLV and some cleaning
!	  M. Tudor  : 2003-10-21 Change args in ACHMT, reintroduce LSOLV
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

INTEGER_M    :: KPROMA, KPROF, KSTART, KFLEV
REAL_B       :: PTT0(KPROMA,KFLEV)
REAL_B       :: PQT0(KPROMA,KFLEV)
REAL_B       :: PIT0(KPROMA,KFLEV), PLT0(KPROMA,KFLEV)
REAL_B       :: PUT0(KPROMA,KFLEV), PVT0(KPROMA,KFLEV)
REAL_B       :: PFISO(KPROMA), PSPT0(KPROMA), PTS  (KPROMA)
REAL_B       :: PITM (KPROMA), PVEG0(KPROMA)
REAL_B       :: PSNS (KPROMA)
REAL_B       :: PWS  (KPROMA), PWSI (KPROMA), PHV  (KPROMA)
REAL_B       :: PGZ0F(KPROMA), PGZ0H(KPROMA), PIVEG(KPROMA)
REAL_B       :: PARG (KPROMA), PD2  (KPROMA), PSAB (KPROMA)
CHARACTER*7  :: CDLOCK
REAL_B       :: PUCLS(KPROMA), PVCLS (KPROMA), PTCLS(KPROMA)
REAL_B       :: PQCLS(KPROMA), PRHCLS(KPROMA), PFCLS(KPROMA)
REAL_B       :: PUGST(KPROMA), PVGST (KPROMA), PFGST(KPROMA)
REAL_B       :: PRPCLS(KPROMA)

REAL_B :: ZGZ0RLF(KPROMA), ZGZ0(KPROMA), ZGZ0H(KPROMA)
REAL_B :: ZCD(KPROMA), ZCDN(KPROMA), ZCH(KPROMA), ZCS(KPROMA)
REAL_B :: ZNEIJJ(KPROMA), ZVEG(KPROMA), ZRS(KPROMA), ZQS(KPROMA), ZQSATS(KPROMA)
REAL_B :: ZNBVNO(KPROMA,0:KFLEV)
REAL_B :: ZFPLSH(KPROMA,0:KFLEV), ZFPLCH(KPROMA,0:KFLEV)
REAL_B :: ZXDROV(KPROMA), ZXHROV(KPROMA)
REAL_B :: ZDPHIV(KPROMA), ZDPHIT(KPROMA)
REAL_B :: ZNEIJG(KPROMA), ZNEIJV(KPROMA), ZWFC(KPROMA)
REAL_B :: ZCDROV(KPROMA), ZCHROV(KPROMA), ZDQSTS(KPROMA), ZGWDCS(KPROMA)
REAL_B :: ZHQ(KPROMA),ZHU(KPROMA), ZSTAB(KPROMA)

REAL_B :: ZC1(KPROMA), ZC2(KPROMA), ZCT(KPROMA)
REAL_B :: ZWP(KPROMA), ZWPI(KPROMA), ZRHONS(KPROMA)
REAL_B :: ZWPMX(KPROMA), ZWSEQ(KPROMA), ZWSMX(KPROMA), ZWWILT(KPROMA)
REAL_B :: ZC3(KPROMA), ZCG(KPROMA), ZCN(KPROMA)

REAL_B :: ZR0   (KPROMA,KFLEV), ZCP0  (KPROMA,KFLEV)
REAL_B :: ZDELP (KPROMA,KFLEV)
REAL_B :: ZRDELP(KPROMA,KFLEV)
REAL_B :: ZLNPR (KPROMA,KFLEV)
REAL_B :: ZALPH (KPROMA,KFLEV)
REAL_B :: ZRTGR (KPROMA,KFLEV)
REAL_B :: ZRPRE (KPROMA,KFLEV)
REAL_B :: ZRPP  (KPROMA,KFLEV)
REAL_B :: ZKAP0 (KPROMA,KFLEV)
REAL_B :: ZGEOPH(KPROMA,0:KFLEV), ZGEOPF(KPROMA,KFLEV)
REAL_B :: ZPRESH(KPROMA,0:KFLEV), ZPRESF(KPROMA,KFLEV)

REAL_B :: ZCLPH(KPROMA)

INTEGER_M :: ICLPH(KPROMA)

LOGICAL :: LLCLS, LLHMT

!     ZPRESH, ZPRESF : HALF LEVEL, FULL LEVEL PRESSURES OF MODEL LEVELS
!     ZGEOPH, ZGEOPF : HALF LEVEL, FULL LEVEL GEOPOTENTIALS
!     ZPXP : HALF,FULL AND LN HALF,FULL LEVEL GEOPOTENTIALS
!     ZPXPD: 1./D(Z) AND 1./D(LN(Z))
!     ZPREHA, ZPREFU : HALF LEVEL, FULL LEVEL PRESSURES OF OUTPUT ETA SYSTEM

!-----------------------------------------------------------------------

!*       0.    RELIABITY OF INPUT ARGUMENTS
!              ----------------------------

IF (CDLOCK /= 'FPACHMT') THEN
  CALL ABOR1('FPACHMT : BAD NUMBER OF ARGUMENTS!')
ENDIF

IF (LSNV) THEN
  CALL ABOR1('FPACHMT : NOT READY FOR LSNV - ZNEIJG,ZNEIJV')
ENDIF

!*       1.    COMPUTATION OF Cp, R AND R/Cp FROM Q
!              ------------------------------------

CALL GPRCP(KPROMA,KSTART,KPROF,KFLEV,PQT0,PIT0,PLT0,ZCP0,ZR0,ZKAP0)


!*       2.    COMPUTATION OF MODEL LEVELS PRESSURES
!              -------------------------------------

ZPRESH(KSTART:KPROF,KFLEV)=PSPT0(KSTART:KPROF)
CALL GPPREH(KPROMA,KSTART,KPROF,KFLEV,VAH,VBH,ZPRESH)
CALL GPXYB(KPROMA,KSTART,KPROF,KFLEV,VDELB,VC,ZPRESH,ZDELP,&
   &ZRDELP,ZLNPR,ZALPH,ZRTGR,ZRPRE,ZRPP)
CALL GPPREF(KPROMA,KSTART,KPROF,KFLEV,VAH,VBH,ZALPH,ZPRESH,ZPRESF)


!*       3.    COMPUTATION OF MODEL LEVELS GEOPOTENTIALS
!              -----------------------------------------

ZGEOPH(KSTART:KPROF,KFLEV)=PFISO(KSTART:KPROF)
CALL GPGEO(KPROMA,KSTART,KPROF,KFLEV,ZGEOPH,ZGEOPF,PTT0,ZR0,ZLNPR,ZALPH)


!        4.    COMPUTATION OF T, Q, U AND V
!              ----------------------------

LLHMT=.TRUE.

IF (LSOLV) THEN
  CALL ACSOL (KSTART,KPROF,KPROMA,&
   &PARG,PD2,PGZ0F,ZGZ0RLF,PITM,PIVEG,&
   &ZRHONS,PSAB,PSNS,PTS,PVEG0,ZWP,ZWPI,PWS,PWSI,&
   &LLHMT,&
   &ZC1,ZC2,ZC3,ZCG,ZCN,ZCT,ZNEIJG,ZNEIJV,&
   &ZWFC,ZWPMX,ZWSEQ,ZWSMX,ZWWILT,'ACSOL  ')
ENDIF

ZDPHIV(KSTART:KPROF)=RG*HVCLS
ZDPHIT(KSTART:KPROF)=RG*HTCLS
LLCLS=.FALSE.
 
CALL ACHMT(KSTART,KPROF,KPROMA,1,KFLEV,NVCLIV,&
 &ZGEOPH,ZGEOPF,ZPRESH,ZPRESF,ZCP0,PQT0,ZR0,PTT0,PUT0,PVT0,&
 &ZFPLSH,ZFPLCH,ZDPHIT,ZDPHIV,PGZ0F, PGZ0H, ZGZ0RLF, PHV, PITM,&
 &ZNEIJG,ZNEIJV, PSNS, PTS, PVEG0, ZWFC, PWS, PWSI,&
 &LLCLS, LLHMT,&
 &ZNBVNO,&
 &ZCD, ZCDN, ZCDROV, ZCH, ZCHROV, ZCS, ZDQSTS, ZGWDCS,&
 &ZGZ0, ZGZ0H, ZHQ, ZHU, ZNEIJJ, PQCLS, ZQS, ZQSATS, PRHCLS,&
 &ZRS, ZSTAB, PTCLS, PUCLS, PVCLS, PRPCLS, ZVEG,&
 &ZXDROV, ZXHROV, PUGST, PVGST, 'ACHMT  ')

IF (.NOT.LRAFTUR) THEN 
  CALL ABOR1('FPACHMT:CALL TO ACCLPH BROKEN\MH')
 ! CALL ACCLPH (KSTART,KPROF,KPROMA,1,KFLEV,ZGEOPH,ZGEOPF,ZR0,PTT0,PUT0,PVT0,&
 !  &ZRS,PTS,ICLPH,ZCLPH,PUGST,PVGST,'ACCLPH ')
! else they are computed inside ACHMT
ENDIF

PFCLS(KSTART:KPROF)=SQRT((PUCLS(KSTART:KPROF)**2)+(PVCLS(KSTART:KPROF)**2))
PRHCLS(KSTART:KPROF)=MAX(_ZERO_,MIN(_ONE_,PRHCLS(KSTART:KPROF)))
PFGST(KSTART:KPROF)=SQRT((PUGST(KSTART:KPROF)**2)+(PVGST(KSTART:KPROF)**2))


!-------------------------------------------------------------------------
RETURN
END SUBROUTINE FPACHMT
