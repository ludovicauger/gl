SUBROUTINE PPOBSAC(KDLEN,KLEN,KDCOUNT,CDPAR,PINTH,KSET,KOBSTYPE,KCOUNT,&
                  &PZ0SC,PALTI,POROG,PRESH5,PRESF5,PGEOPH5,PGEOPF5,&
                  &PCP5,PRF5,PUF5,PVF5,PTF5,PQF5,&
                  &PTS5,PSST5,PWS5,PVEG5,PSN5,PSLM5,PZ05,&
                  &KDPP,PXPP)
!****-------------------------------------------------------------------
!****  PPOBSAC : CANARI SURFACE POST-PROCESSING
!****            FIND OUT AN EQUIVALENT MODEL PARAMETER FOR A GIVEN OBS
!****  called from SURFACEO
!****-------------------------------------------------------------------

!     WHERE KDLEN   : FIRST DIMENSION (OBSERVATIONS)
!           KLEN    : ACTUAL NUMBER OF OBSERVATIONS
!           KDCOUNT : SECOND DIMENSION (Data)
!           CDPAR   : PARAMETER FOR POST-PROCESSING
!           PINTH   : INTERPOLATION HEIGHT
!           KOBSTYPE: OBS. TYPE
!           KCOUNT  : COUNTER OF DATA PER OBS
!           PZ0SC   : ROUGHNESS LENGHT COMPUTED FROM SCAT WIND SPEED
!           PALTI   : OBS. OROGRAPHY
!           POROG   : MODEL OROGRAPHY
!           PRESH5  : HALF LEVEL PRESS. AT OBS. POINTS
!           PRESF5  : FULL LEVEL PRESS. AT OBS. POINTS
!           PGEOPH5 : HALF LEVEL GEOP. AT OBS. POINTS
!           PGEOPF5 : FULL LEVEL GEOP. AT OBS. POINTS
!           PCP5    : Cp
!           PRF5    : R
!           PUF5    : U VALUES (MODEL) AT OB. POINS
!           PVF5    : V VALUES (MODEL) AT OB. POINS
!           PTF5    : T VALUES (MODEL) AT OB. POINS
!           PQF5    : Q VALUES (MODEL) AT OB. POINS
!           PTS5    : SURFACE TEMPERATURE
!           PSST5   : SURFACE TEMPERATURE OVER SEA (duplicated obs)
!           PWS5    : SOIL WETNESS
!           PVEG5   : VEGETATION
!           PSN5    : SNOW DEPTH
!           PSLM5   : SEE/LAND MASK
!           PZ05    : ROUGHNESS LENGTH
!           KDPP    : Number of fields, dimension of PXPP.
!           PXPP    : POST-PROCESSED VALUES

!**   EXTERNALS : ACHMT  ACSOLW
!     ---------

!     MODIFIED
!     --------
!     L. Isaksen   96-02-20 : NFLEV --> NFLEVG
!     E. Andersson 97-11-14 : GOM-variables more flexible
!     E. Andersson 98-06-11 : Pass dimension as argument
!     V. Lorant    98-08-05 : ZPCLS in ACHMT call
!     D. Giard     99-03-15 : ACSOLW called instead of ACSOL
!     D. Puech     99-06-30 : Add KCOUNT and init for NSCATT
!     F. Bouyssel  98-11-25 : Simplified ro run with PREINTS
!     P. Moll      99-08-03 : implementation in cy21t1  
!     P. Moll      99/10/15 : Put Apache and ACHMT in cy22 (for MF)
!     R. El Khatib 00-08-21 : Turbulent gusts out of ACHMT
!     F. Taillefer 00/10/20 : Land/sea mask for surface obs rejection
!     R. El Khatib 01-08-07 : Pruning options
!     J.M. Piriou / J.F Geleyn  01-08-23 : New definition and use of the thermal mixing length.
!     M. Bellus  2003-04-24 : Change of arguments in ACHMT calling
!                             + removing LSOLV and some cleaning
!     M. Tudor   2003-10-21 : Change args in ACHMT, reintroduce LSOLV
!****-------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LCANARI
USE YOMCST   , ONLY : RG
USE YOMSTA   , ONLY : RDTDZ1
USE YOMMVO   , ONLY : LGOMU    ,LGOMV    ,LGOMT    ,LGOMQ    ,&
                     &LGSMU    ,LGSMV    ,LGSMT    ,LGSMQ
USE YOMOBS   , ONLY : LSLREJ
USE YOMANCS  , ONLY : RMDI
USE YOMOBSET , ONLY : MTYPOB   ,MLNSET
USE YOMCTOBS , ONLY : ECLSMA   ,ECVEGE   ,ECARG    ,ECSAB    ,ECHV     ,&
                     &ECZ0H    ,ECEMIS
USE YOMGEM   , ONLY : VC       ,VDELB
USE YOMPHY1  , ONLY : EWFC     ,GWFC
USE YOMPHY2  , ONLY : HTCLS    ,HVCLS
USE YOMPHY   , ONLY : LSOLV    ,LFGEL
USE YOMDPHY  , ONLY : NVCLIV
USE YOMCOCTP , ONLY : NSYNOP   ,NSATEM   ,NSCATT
USE YOMDB


IMPLICIT NONE

CHARACTER*(*)  CDPAR

INTEGER_M, INTENT(IN) ::KDLEN,KOBSTYPE,KDCOUNT,KDPP,KLEN,KSET
INTEGER_M, INTENT(IN), DIMENSION(KDLEN) :: KCOUNT
REAL_B, INTENT(OUT), DIMENSION(KDLEN,KDCOUNT,KDPP) :: PXPP

REAL_B :: PZ0SC(KDLEN)
REAL_B :: PALTI(KDLEN),                 POROG(KDLEN)
REAL_B :: PRESH5(KDLEN,0:NFLEVG),       PRESF5(KDLEN,NFLEVG)
REAL_B :: PGEOPH5(KDLEN,0:NFLEVG),      PGEOPF5(KDLEN,NFLEVG)
REAL_B :: PCP5(KDLEN,NFLEVG),           PRF5(KDLEN,NFLEVG)
REAL_B :: PUF5(KDLEN,0:NFLEVG),         PVF5(KDLEN,0:NFLEVG)
REAL_B :: PTF5(KDLEN,0:NFLEVG),         PQF5(KDLEN,0:NFLEVG)
REAL_B :: PTS5(KDLEN),                  PWS5(KDLEN)
REAL_B :: PVEG5(KDLEN),                 PSN5(KDLEN)
REAL_B :: PSLM5(KDLEN),                 PZ05(KDLEN)
REAL_B :: PSST5(KDLEN)

REAL_B :: ZDPHIT(KDLEN),                ZDPHIV(KDLEN)
REAL_B :: ZARG(KDLEN),                  ZHV(KDLEN)
REAL_B :: ZZ0H(KDLEN),                  ZWFC(KDLEN)
REAL_B :: ZGZ0R(KDLEN),                 ZNEIJG(KDLEN)
REAL_B :: ZNEIJV(KDLEN)
REAL_B :: ZNBVNO(KDLEN,0:NFLEVG)       
REAL_B :: ZFPLSH(KDLEN,0:NFLEVG),       ZFPLCH(KDLEN,0:NFLEVG)
REAL_B :: ZCD(KDLEN),                   ZCDN(KDLEN)
REAL_B :: ZCDROV(KDLEN),                ZCH(KDLEN)
REAL_B :: ZCHROV(KDLEN),                ZCPS(KDLEN)
REAL_B :: ZDQSTS(KDLEN),                ZGWDCS(KDLEN)
REAL_B :: ZGZ0(KDLEN),                  ZHQ(KDLEN)
REAL_B :: ZGZ0H(KDLEN)
REAL_B :: ZHU(KDLEN),                   ZNEIJ(KDLEN)
REAL_B :: ZQCLS(KDLEN),                 ZQS(KDLEN)
REAL_B :: ZQSATS(KDLEN),                ZRHCLS(KDLEN)
REAL_B :: ZRS(KDLEN),                   ZSTAB(KDLEN)
REAL_B :: ZTCLS(KDLEN),                 ZUCLS(KDLEN)
REAL_B :: ZVCLS(KDLEN),                 ZVEG(KDLEN)
REAL_B :: ZXDROV(KDLEN),                ZXHROV(KDLEN)
REAL_B :: ZURAF(KDLEN),                 ZVRAF(KDLEN)
REAL_B :: ZPCLS(KDLEN),                 ZWSI(KDLEN)
REAL_B :: PINTH(KDLEN)
REAL_B :: ZRHMAX,ZRHMIN,ZINCR(KDLEN),ZREJ(KDLEN),ZZARG,ZEPS,ZS1,ZS2
INTEGER_M :: JROF,IABNOB,IMXCNT,JC,ILEN
LOGICAL LLDCLS,LLDHMT

#include "openmp_obs.h"

!**---------------------------------------------------------------------
!**  1.  PREPARATION DU CALCUL DES PARAMETRES AUX HAUTEURS METEOS.
!**      --------------------------------------------------------

ILEN=KLEN
IMXCNT = MAXVAL(KCOUNT(1:ILEN))
IF(IMXCNT == 0) RETURN

IF (CDPAR == 'U10') THEN
  IF(KOBSTYPE.NE.NSATEM .AND. KOBSTYPE.NE.NSCATT .AND. .NOT.(LGOMU.AND.LGOMV))&
      &CALL ABOR1('ERROR PPOBSAC: U10 REQUIRES LGOMU AND LGOMV')
  IF(KOBSTYPE == NSATEM .AND. .NOT.(LGSMU.AND.LGSMV))&
      &CALL ABOR1('ERROR PPOBSAC: U10 REQUIRES LGSMU AND LGSMV')
ELSEIF (CDPAR == 'T2') THEN
  IF(KOBSTYPE.NE.NSATEM .AND. KOBSTYPE.NE.NSCATT .AND. .NOT.(LGOMT.AND.LGOMQ))&
      &CALL ABOR1('ERROR PPOBSAC: T2 REQUIRES LGOMT AND LGOMQ')
  IF(KOBSTYPE == NSATEM .AND. .NOT.(LGSMT.AND.LGSMQ))&
      &CALL ABOR1('ERROR PPOBSAC: T2 REQUIRES LGSMT AND LGSMQ')
ELSEIF (CDPAR == 'H2') THEN
  IF(KOBSTYPE.NE.NSATEM .AND. KOBSTYPE.NE.NSCATT .AND. .NOT.LGOMQ)&
      &CALL ABOR1('ERROR PPOBSAC: H2 REQUIRES LGOMQ')
  IF(KOBSTYPE == NSATEM .AND. .NOT.LGSMQ)&
      &CALL ABOR1('ERROR PPOBSAC: H2 REQUIRES LGSMQ')
ELSEIF (CDPAR == 'TS') THEN
  IF(KOBSTYPE.NE.NSATEM .AND. KOBSTYPE.NE.NSCATT .AND. .NOT.(LGOMT.AND.LGOMQ))&
      &CALL ABOR1('ERROR PPOBSAC: TS REQUIRES LGOMT AND LGOMQ')
  IF(KOBSTYPE.EQ.NSATEM .AND. .NOT.(LGSMT.AND.LGSMQ))&
      &CALL ABOR1('ERROR PPOBSAC: TS REQUIRES LGSMT AND LGSMQ')
ELSE
  WRITE(NULOUT,'('' *** REQUESTED PARAMETER='',A)') CDPAR
  CALL ABOR1('ERROR PPOBSAC: REQUESTED PARAMETER')
ENDIF

!  REMPLISSAGE DES TABLEAUX LOCAUX.

ZDPHIT(1:ILEN) = RG*HTCLS
ZDPHIV(1:ILEN) = RG*HVCLS

IF(KOBSTYPE.EQ.NSYNOP)THEN
  DO JROF = 1 , ILEN
    ZDPHIV(JROF)=PINTH(JROF)
  ENDDO
ENDIF 

ZEPS=1.E-1
ZS1=0.5_JPRB
ZS2=1.5_JPRB

LLDCLS=.FALSE.
LLDHMT=.TRUE.

! Calculs preliminaires pour le schema sol-vegetation (WFC,HV)
IF ( LSOLV ) THEN
  DO JROF = 1 , ILEN
    IABNOB = MOBHDR(JROF,MDB_ABNOB_AT_INDEX)
    ZARG(JROF) = ECARG(IABNOB)
    ZHV(JROF)  = ECHV (IABNOB)
    IF ((NVCLIV >= 8).AND.LSOLV) ZZ0H(JROF) = ECZ0H(IABNOB)
    IF (LFGEL) ZWSI(JROF) = ECSAB(IABNOB)
    IF ( PSLM5(JROF) <= _HALF_ ) THEN
      ZWFC(JROF) = _ONE_
    ELSE
      ZZARG = MAX(ZEPS,ZARG(JROF))
      ZWFC(JROF) = GWFC*(ZZARG**EWFC)
    ENDIF
  ENDDO
ENDIF

! Prise en compte du masque terre/mer pour le rejet des T2m et des Hu2m des
! observations terrestres entourees par 4 points de mer et des Ts entourees de terre.
ZREJ(:)=_ZERO_
IF ( CDPAR == 'H2' .OR. CDPAR == 'T2' .OR. CDPAR == 'TS' ) THEN
  IF ( LCANARI .AND. LSLREJ ) THEN
    DO JROF = 1 , ILEN
      IABNOB = MOBHDR(JROF,MDB_ABNOB_AT_INDEX)
      ZREJ(JROF)=ECEMIS(IABNOB)*0.01_JPRB
    ENDDO
  ENDIF
ENDIF

!**---------------------------------------------------------------------
!**  - 2 - Appel pour le calcul des parametres aux hauteurs meteo.
!**        ------------------------------------------------------

CALL ACHMT(1,ILEN,KDLEN,0,NFLEVG,NVCLIV,&
          &PGEOPH5,PGEOPF5,PRESH5,PRESF5,PCP5,PQF5(1,1),PRF5,PTF5(1,1),&
          &PUF5(1,1),PVF5(1,1),ZFPLSH,ZFPLCH,ZDPHIT,ZDPHIV,PZ05,ZZ0H,ZGZ0R,&
          &ZHV,PSLM5,ZNEIJG,ZNEIJV,PSN5,PTS5,PVEG5,ZWFC,PWS5,ZWSI,&
          &LLDCLS,LLDHMT,&
          &ZNBVNO,ZCD,ZCDN,ZCDROV,ZCH,ZCHROV,ZCPS,ZDQSTS,ZGWDCS,&
          &ZGZ0,ZGZ0H,ZHQ,ZHU,ZNEIJ,ZQCLS,ZQS,ZQSATS,ZRHCLS,ZRS,&
          &ZSTAB,ZTCLS,ZUCLS,ZVCLS,ZPCLS,ZVEG,ZXDROV,ZXHROV,ZURAF,ZVRAF,&
          &'ACHMT  ')

!**---------------------------------------------------------------------
!**  - 3 - Stockage/initialisation des champs diagnostics
!**        necessaires a l'analyse.
!**        ----------------------------------------------

ZRHMAX=_ONE_
ZRHMIN=_ZERO_

IF (CDPAR == 'H2') THEN
  PXPP(1:ILEN,1,1) = MAX(ZRHMIN,MIN(ZRHMAX,ZRHCLS(1:ILEN)))
  DO JC = 2,IMXCNT
    WHERE(KCOUNT(1:ILEN) >= JC) PXPP(1:ILEN,JC,1)=PXPP(1:ILEN,1,1)
  ENDDO
  WHERE(ZREJ(1:ILEN) > ZS2) PXPP(1:ILEN,1,1)=RMDI
!--modif pour SCATT
ELSEIF (CDPAR == 'U10')     THEN
  PXPP(1:ILEN,1,1) = ZUCLS(1:ILEN)
  PXPP(1:ILEN,1,2) = ZVCLS(1:ILEN)
  DO JC = 2,IMXCNT
    WHERE(KCOUNT(1:ILEN) >= JC) PXPP(1:ILEN,JC,1)=PXPP(1:ILEN,1,1)
    WHERE(KCOUNT(1:ILEN) >= JC) PXPP(1:ILEN,JC,2)=PXPP(1:ILEN,1,2)
  ENDDO
ELSEIF (CDPAR == 'T2') THEN
  ZINCR(1:ILEN) = RDTDZ1*(POROG(1:ILEN)-PALTI(1:ILEN))/RG
  WHERE(ABS(PALTI(1:ILEN)) > 90000._JPRB) ZINCR(1:ILEN)=_ZERO_
  PXPP(1:ILEN,1,1) = ZTCLS(1:ILEN)-ZINCR(1:ILEN)
  DO JC = 2,IMXCNT
    WHERE(KCOUNT(1:ILEN) >= JC) PXPP(1:ILEN,JC,1)=PXPP(1:ILEN,1,1)
  ENDDO
  WHERE(ZREJ(1:ILEN) > ZS2) PXPP(1:ILEN,1,1)=RMDI
ELSEIF (CDPAR == 'TS') THEN
!  cas des SST : l'altitude de l'obs est consideree a 0 metre.
  ZINCR(1:ILEN)=RDTDZ1*POROG(1:ILEN)/RG
  PXPP(1:ILEN,1,1) = PSST5(1:ILEN)-ZINCR(1:ILEN)
  DO JC = 2,IMXCNT
    WHERE(KCOUNT(1:ILEN) >= JC) PXPP(1:ILEN,JC,1)=PXPP(1:ILEN,1,1)
  ENDDO
  WHERE(ZREJ(1:ILEN) > ZS1) PXPP(1:ILEN,1,1)=RMDI
ELSE
  WRITE(NULOUT,'('' *** ERROR IN PPOBSAC'')')
  WRITE(NULOUT,'('' *** REQUESTED PARAMETER='',A)') CDPAR
ENDIF

!**---------------------------------------------------------------------
RETURN
END SUBROUTINE PPOBSAC
