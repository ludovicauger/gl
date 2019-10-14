<<<<<<< HEAD
SUBROUTINE PPOBSAC(YDGP5,KDLEN,KLEN,KDCOUNT,CDPAR,PINTH,KOBSTYPE,KCOUNT,KFLEVG,&
 & PALTI,POROG,PRESH5,PRESF5,PGEOPH5,PGEOPF5,&
 & PCP5,PRF5,PUF5,PVF5,PTF5,PQF5,&
 & PTS5,PSST5,PWS5,PVEG5,PSN5,PSLM5,PZ05,&
 & KDPP,PXPP,PTCLS5,PHUCLS5,PUCLS5,PVCLS5,PNUCLS5,PNVCLS5)
=======
SUBROUTINE PPOBSAC(YDGP5,KDCOUNT,CDPAR,PINTH,KOBSTYPE,KCOUNT,&
 & PALTI,KDPP,PXPP,LLDIRCLSMOD)
>>>>>>> mf-CY46T1_bf.02
!****-------------------------------------------------------------------
!****  PPOBSAC : CANARI SURFACE POST-PROCESSING
!****            FIND OUT AN EQUIVALENT MODEL PARAMETER FOR A GIVEN OBS
!****  called from SURFACEO
!****-------------------------------------------------------------------

!     WHERE YDGP5   : MODEL VARIABLE AT OBS LOCATION
!           KDCOUNT : SECOND DIMENSION (Data)
!           CDPAR   : PARAMETER FOR POST-PROCESSING
!           PINTH   : INTERPOLATION HEIGHT
!           KOBSTYPE: OBS. TYPE
!           KCOUNT  : COUNTER OF DATA PER OBS
!           PALTI   : OBS. OROGRAPHY
<<<<<<< HEAD
!           POROG   : MODEL OROGRAPHY
!           PRESH5  : HALF LEVEL PRESS. AT OBS. POINTS
!           PRESF5  : FULL LEVEL PRESS. AT OBS. POINTS
!           PGEOPH5 : HALF LEVEL GEOP. AT OBS. POINTS
!           PGEOPF5 : FULL LEVEL GEOP. AT OBS. POINTS
!           PCP5    : Cp
!           PRF5    : R
!           PUF5    : U VALUES (MODEL) AT OB. POINTS
!           PVF5    : V VALUES (MODEL) AT OB. POINTS
!           PTF5    : T VALUES (MODEL) AT OB. POINTS
!           PQF5    : Q VALUES (MODEL) AT OB. POINTS
!           PTS5    : SURFACE TEMPERATURE
!           PSST5   : SURFACE TEMPERATURE OVER SEA (duplicated obs)
!           PWS5    : SOIL WETNESS
!           PVEG5   : VEGETATION
!           PSN5    : SNOW DEPTH
!           PSLM5   : SEE/LAND MASK
!           PZ05    : ROUGHNESS LENGTH
!           KDPP    : Number of fields, dimension of PXPP.
!           PXPP    : POST-PROCESSED VALUES
!           PTCLS5  : 2m Temperature
!           PHUCLS5 : 2m relative humidity
!           PUCLS5  : 10m U VALUES (MODEL) AT OB. POINTS
!           PVCLS5  : 10m V VALUES (MODEL) AT OB. POINTS
!           PNUCLS5 : 10m neutral U VALUES (MODEL) AT OB. POINTS
!           PNVCLS5 : 10m neutral V VALUES (MODEL) AT OB. POINTS
=======
!           KDPP    : Number of fields, dimension of PXPP.
!           PXPP    : POST-PROCESSED VALUES
>>>>>>> mf-CY46T1_bf.02
!

!**   EXTERNALS : ACHMT  ACSOLW
!     ---------

!     MODIFIED
!     --------
!     R. El Khatib 01-08-07 : Pruning options
!     J.M. Piriou / J.F Geleyn  01-08-23 : New definition and use of the thermal mixing length.
!     M. Bellus  2003-04-24 : Change of arguments in ACHMT calling
!                             + removing LSOLV and some cleaning
!     M. Tudor   2003-10-21 : Change args in ACHMT, reintroduce LSOLV
!     M.Hamrud      01-Jul-2006 Revised surface fields
!     A. Alias   2007-10-11 : Change args in ACHMT, PRTI is introduced
!     C. Payan   2008-11    : Neutral Wind
!     K. Yessad (Jul 2009)  : remove CDLOCK + some cleanings
!     J.Hague    21-Mar-11  : YDGOM Derived Type added
!     C. Soci    27-02-2012 : LCORGRADT option for T2m
!     A. Geer    26-Mar-12  : GOM modernisation
!     A. Geer    27-Jul-12  : Remove LSM rejection hack that hijacked VF_EMISF
!     T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!     A. Geer     12-Aug-2015 Pre-OOPS: - profile variables intent(inout) - Meteo-France to fix.
!                                       - Remove direct acces to GOM arrays
<<<<<<< HEAD
!     M. Derkova 13-04-16   : call ACTKECHMT instead of ACHMT if LCOEFKSURF (forgotten for ALARO-1)
=======
!     T. Montmerle  Aug 2018: Better use of objects in arguments
>>>>>>> mf-CY46T1_bf.02
!****-------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMCST   , ONLY : RG
USE YOMSTA   , ONLY : RDTDZ1
USE YOMOBS   , ONLY : LSCATT_NEUTRAL ,LCORGRADT
USE YOMPHY1  , ONLY : YRPHY1
USE YOMPHY2  , ONLY : YRPHY2
USE YOMPHY   , ONLY : YRPHY
USE YOMCOCTP , ONLY : NSYNOP, NSCATT
USE YOMDB
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS, IH

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(TYPE_GOM_PLUS), INTENT(IN)  :: YDGP5
INTEGER(KIND=JPIM),INTENT(IN)    :: KDCOUNT
CHARACTER(LEN=*)  ,INTENT(IN)    :: CDPAR 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PINTH(YDGP5%NDLEN) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KOBSTYPE 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCOUNT(YDGP5%NDLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALTI(YDGP5%NDLEN) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDPP
<<<<<<< HEAD
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXPP(KDLEN,KDCOUNT,KDPP) 
REAL(KIND=JPRB)   ,INTENT(IN) ,OPTIONAL :: PTCLS5(KDLEN)
REAL(KIND=JPRB)   ,INTENT(IN) ,OPTIONAL :: PHUCLS5(KDLEN)
REAL(KIND=JPRB)   ,INTENT(IN) ,OPTIONAL :: PUCLS5(KDLEN)
REAL(KIND=JPRB)   ,INTENT(IN) ,OPTIONAL :: PVCLS5(KDLEN)
REAL(KIND=JPRB)   ,INTENT(IN) ,OPTIONAL :: PNUCLS5(KDLEN)
REAL(KIND=JPRB)   ,INTENT(IN) ,OPTIONAL :: PNVCLS5(KDLEN)
!-----------------------------------------------------------------------
REAL(KIND=JPRB) :: ZDPHIT(KDLEN),                ZDPHIV(KDLEN)
REAL(KIND=JPRB) :: ZARG(KDLEN)
REAL(KIND=JPRB) :: ZWFC(KDLEN)
REAL(KIND=JPRB) :: ZGZ0R(KDLEN),                 ZNEIJG(KDLEN)
REAL(KIND=JPRB) :: ZNEIJV(KDLEN)
REAL(KIND=JPRB) :: ZNBVNO(KDLEN,0:KFLEVG)       
REAL(KIND=JPRB) :: ZMRIPP(KDLEN,0:KFLEVG)
REAL(KIND=JPRB) :: ZFPLSH(KDLEN,0:KFLEVG),       ZFPLCH(KDLEN,0:KFLEVG)
REAL(KIND=JPRB) :: ZCD(KDLEN),                   ZCDN(KDLEN)
REAL(KIND=JPRB) :: ZCDROV(KDLEN),                ZCH(KDLEN)
REAL(KIND=JPRB) :: ZCHROV(KDLEN),                ZCPS(KDLEN)
REAL(KIND=JPRB) :: ZDQSTS(KDLEN),                ZGWDCS(KDLEN)
REAL(KIND=JPRB) :: ZGZ0(KDLEN),                  ZHQ(KDLEN)
REAL(KIND=JPRB) :: ZGZ0H(KDLEN)
REAL(KIND=JPRB) :: ZHU(KDLEN),                   ZNEIJ(KDLEN)
REAL(KIND=JPRB) :: ZQCLS(KDLEN),                 ZQS(KDLEN)
REAL(KIND=JPRB) :: ZQSATS(KDLEN),                ZRHCLS(KDLEN)
REAL(KIND=JPRB) :: ZRS(KDLEN), ZRTI(KDLEN),      ZSTAB(KDLEN)
REAL(KIND=JPRB) :: ZTCLS(KDLEN),                 ZUCLS(KDLEN)
REAL(KIND=JPRB) :: ZVCLS(KDLEN),                 ZVEG(KDLEN)
REAL(KIND=JPRB) :: ZNUCLS(KDLEN),                ZNVCLS(KDLEN)
REAL(KIND=JPRB) :: ZXDROV(KDLEN),                ZXHROV(KDLEN)
REAL(KIND=JPRB) :: ZURAF(KDLEN),                 ZVRAF(KDLEN)
REAL(KIND=JPRB) :: ZPCLS(KDLEN)
REAL(KIND=JPRB) :: ZRHMAX,ZRHMIN,ZINCR(KDLEN),ZZARG,ZEPS
=======
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXPP(YDGP5%NDLEN,KDCOUNT,KDPP) 
LOGICAL           ,INTENT(IN)    :: LLDIRCLSMOD
!-----------------------------------------------------------------------
REAL(KIND=JPRB) :: ZDPHIT(YDGP5%NDLEN),                ZDPHIV(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZARG(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZWFC(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZGZ0R(YDGP5%NDLEN),                 ZNEIJG(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZNEIJV(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZNBVNO(YDGP5%NDLEN,0:YDGP5%NFLEVG)       
REAL(KIND=JPRB) :: ZMRIPP(YDGP5%NDLEN,0:YDGP5%NFLEVG)
REAL(KIND=JPRB) :: ZFPLSH(YDGP5%NDLEN,0:YDGP5%NFLEVG),       ZFPLCH(YDGP5%NDLEN,0:YDGP5%NFLEVG)
REAL(KIND=JPRB) :: ZCD(YDGP5%NDLEN),                   ZCDN(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZCDROV(YDGP5%NDLEN),                ZCH(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZCHROV(YDGP5%NDLEN),                ZCPS(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZDQSTS(YDGP5%NDLEN),                ZGWDCS(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZGZ0(YDGP5%NDLEN),                  ZHQ(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZGZ0H(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZHU(YDGP5%NDLEN),                   ZNEIJ(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZQCLS(YDGP5%NDLEN),                 ZQS(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZQSATS(YDGP5%NDLEN),                ZRHCLS(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZRS(YDGP5%NDLEN), ZRTI(YDGP5%NDLEN),      ZSTAB(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZTCLS(YDGP5%NDLEN),                 ZUCLS(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZVCLS(YDGP5%NDLEN),                 ZVEG(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZNUCLS(YDGP5%NDLEN),                ZNVCLS(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZXDROV(YDGP5%NDLEN),                ZXHROV(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZURAF(YDGP5%NDLEN),                 ZVRAF(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZPCLS(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZLSM(YDGP5%NDLEN), ZSNS(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZGZ0F(YDGP5%NDLEN), ZGZ0HF(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZRHMAX,ZRHMIN,ZINCR(YDGP5%NDLEN),ZZARG,ZEPS
>>>>>>> mf-CY46T1_bf.02
INTEGER(KIND=JPIM) :: JROF,IMXCNT,JC,ILEN
LOGICAL :: LLDCLS,LLDHMT,LLZ0H,LLDIRCLSMOD
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "abor1.intfb.h"
#include "achmt.intfb.h"
#include "actkehmt.intfb.h"
#include "chksurf.intfb.h"

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PPOBSAC',0,ZHOOK_HANDLE)
ASSOCIATE(EWFC=>YRPHY1%EWFC, GWFC=>YRPHY1%GWFC, &
 & HVCLS=>YRPHY2%HVCLS, HTCLS=>YRPHY2%HTCLS, &
 & LFGEL=>YRPHY%LFGEL, LSOLV=>YRPHY%LSOLV, LCOEFKSURF=>YRPHY%LCOEFKSURF)
!-----------------------------------------------------------------------

!**---------------------------------------------------------------------
!**  1.  PREPARATION DU CALCUL DES PARAMETRES AUX HAUTEURS METEOS.
!**      --------------------------------------------------------
ILEN=YDGP5%NDLEN
IMXCNT = MAXVAL(KCOUNT(1:ILEN))
IF(IMXCNT == 0 .AND. LHOOK) CALL DR_HOOK('PPOBSAC',1,ZHOOK_HANDLE)
IF(IMXCNT == 0) RETURN
ZNEIJV(:)=0.0_JPRB
ZNEIJG(:)=0.0_JPRB
ZGZ0R(:)=0.0_JPRB
ZFPLSH(:,:)=0.0_JPRB
ZFPLCH(:,:)=0.0_JPRB
ZLSM(:)=0.0_JPRB
ZSNS(:)=0.0_JPRB
ZGZ0F(:)=0.0_JPRB
ZGZ0HF(:)=0.0_JPRB

IF (CDPAR == 'U10' .OR. CDPAR == 'FFS' .OR. CDPAR == 'T2' .OR. CDPAR == 'H2' .OR. CDPAR == 'TS') THEN
  ! THESE ARE ACCEPTABLE PARAMETERS
ELSE
  WRITE(NULOUT,'('' *** REQUESTED PARAMETER='',A)') CDPAR
  CALL ABOR1('ERROR PPOBSAC: REQUESTED PARAMETER')
ENDIF

!**---------------------------------------------------------------------
!**  1.  RECUPERATION DES CHAMPS COUCHE LIMITE (SI SURFEX)
!**      -------------------------------------------------

<<<<<<< HEAD
! Controle presence arguments champs modeles
LLDIRCLSMOD = PRESENT(PTCLS5).AND.PRESENT(PHUCLS5) &
 & .AND.PRESENT(PUCLS5).AND.PRESENT(PVCLS5) &
 & .AND.PRESENT(PNUCLS5).AND.PRESENT(PNVCLS5)
!CP si YDGP5 passe en argument completement au lieu de champ par champ (cf
!ppnew/ppobsap new age), on testerait juste IF ASSOCIATED, eliminerait double
!appel ppobsac sous ldirclsmod (cas direct, avec/sans arg optionnels) et
!ldirclsmod dans obsop_conv

IF (LLDIRCLSMOD) THEN
  ZTCLS(1:ILEN)=PTCLS5(1:ILEN)
  ZRHCLS(1:ILEN)=PHUCLS5(1:ILEN)
  ZUCLS(1:ILEN)=PUCLS5(1:ILEN)
  ZVCLS(1:ILEN)=PVCLS5(1:ILEN)
  ZNUCLS(1:ILEN)=PNUCLS5(1:ILEN)
  ZNVCLS(1:ILEN)=PNVCLS5(1:ILEN)

ELSE
!**---------------------------------------------------------------------
!**  2.  CALCUL DES PARAMETRES AUX HAUTEURS METEOS.
!**      -----------------------------------------

  ZDPHIT(1:ILEN) = RG*HTCLS
  ZDPHIV(1:ILEN) = RG*HVCLS

  IF(KOBSTYPE == NSYNOP)THEN
    DO JROF = 1 , ILEN
      ZDPHIV(JROF)=PINTH(JROF)
    ENDDO
  ENDIF 

=======
IF (LLDIRCLSMOD) THEN
  ZTCLS(1:ILEN) = YDGP5%TCLS(1:ILEN,IH)
  ZRHCLS(1:ILEN)= YDGP5%HUCLS(1:ILEN,IH)
  ZUCLS(1:ILEN) = YDGP5%UCLS(1:ILEN,IH)
  ZVCLS(1:ILEN) = YDGP5%VCLS(1:ILEN,IH)
  ZNUCLS(1:ILEN)= YDGP5%NUCLS(1:ILEN,IH)
  ZNVCLS(1:ILEN)= YDGP5%NVCLS(1:ILEN,IH)
ELSE

!**---------------------------------------------------------------------
!**  2.  CALCUL DES PARAMETRES AUX HAUTEURS METEOS.
!**      -----------------------------------------

  ZDPHIT(1:ILEN) = RG*HTCLS
  ZDPHIV(1:ILEN) = RG*HVCLS

  IF(KOBSTYPE == NSYNOP)THEN
    DO JROF = 1 , ILEN
      ZDPHIV(JROF)=PINTH(JROF)
    ENDDO
  ENDIF 

>>>>>>> mf-CY46T1_bf.02
  ZEPS=1.E-1_JPRB

  LLDCLS=.FALSE.
  LLDHMT=.TRUE.

! Calculs preliminaires pour le schema sol-vegetation (WFC,HV)
  IF ( LSOLV ) THEN
    ZARG=YDGP5%ARG(:,IH)
    DO JROF = 1 , ILEN
<<<<<<< HEAD
      LLZ0H = YDGP5%Z0H(JROF,IH) /= GOM_MISSING_VALUE
      IF ( PSLM5(JROF) <= 0.5_JPRB ) THEN
=======
      LLZ0H = YDGP5%Z0H(JROF,IH) .NE. YDGP5%MISSING_VALUE
      IF ( YDGP5%LS(JROF,IH) <= 0.5_JPRB ) THEN
>>>>>>> mf-CY46T1_bf.02
        ZWFC(JROF) = 1.0_JPRB
      ELSE
        ZZARG = MAX(ZEPS,ZARG(JROF))
        ZWFC(JROF) = GWFC*(ZZARG**EWFC)
      ENDIF
    ENDDO
  ENDIF

!**---------------------------------------------------------------------
!**  - 2 - Appel pour le calcul des parametres aux hauteurs meteo.
!**        ------------------------------------------------------

  IF (LCOEFKSURF) THEN
<<<<<<< HEAD
    CALL ACTKEHMT(1,ILEN,KDLEN,KFLEVG,LLZ0H,&
    & PGEOPH5,PGEOPF5,PRESH5,PRESF5,PCP5,PQF5(1,1),PRF5,PTF5(1,1),&
    & PUF5(1,1),PVF5(1,1),ZFPLSH,ZFPLCH,ZDPHIT,ZDPHIV,PZ05,YDGP5%Z0H(:,IH),ZGZ0R,&
    & YDGP5%HV(:,IH),PSLM5,ZNEIJG,ZNEIJV,PSN5,PTS5,PVEG5,ZWFC,PWS5,YDGP5%WSI(:,IH),&
=======
    CALL ACTKEHMT(1,ILEN,YDGP5%NDLEN,YDGP5%NFLEVG,LLZ0H,&
    & YDGP5%GEOPH(:,:,IH),YDGP5%GEOPF(:,:,IH),YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),&
    & YDGP5%CP(:,:,IH),YDGP5%QF(:,:,IH),YDGP5%RF(:,:,IH),YDGP5%TF(:,:,IH),&
    & YDGP5%UF(:,:,IH),YDGP5%VF(:,:,IH),ZFPLSH,ZFPLCH,ZDPHIT,ZDPHIV,YDGP5%Z0(:,IH),&
    & YDGP5%Z0H(:,IH),ZGZ0R,YDGP5%HV(:,IH),YDGP5%LS(:,IH),ZNEIJG,ZNEIJV,YDGP5%SN(:,IH),&
    & YDGP5%TS(:,IH),YDGP5%VEG(:,IH),ZWFC,YDGP5%WS(:,IH),YDGP5%WSI(:,IH),&
>>>>>>> mf-CY46T1_bf.02
    & LLDCLS,LLDHMT,&
    & ZNBVNO,ZMRIPP,ZCD,ZCDN,ZCDROV,ZCH,ZCHROV,ZCPS,ZDQSTS,ZGWDCS,&
    & ZGZ0,ZGZ0H,ZHQ,ZHU,ZNEIJ,ZQCLS,ZQS,ZQSATS,ZRHCLS,ZRS,ZRTI,&
    & ZSTAB,ZTCLS,ZUCLS,ZVCLS,ZNUCLS,ZNVCLS,ZPCLS,ZVEG,ZXDROV,ZXHROV,ZURAF,ZVRAF)
  ELSE
<<<<<<< HEAD
    CALL ACHMT(1,ILEN,KDLEN,KFLEVG,LLZ0H,&
    & PGEOPH5,PGEOPF5,PRESH5,PRESF5,PCP5,PQF5(1,1),PRF5,PTF5(1,1),&
    & PUF5(1,1),PVF5(1,1),ZFPLSH,ZFPLCH,ZDPHIT,ZDPHIV,PZ05,YDGP5%Z0H(:,IH),ZGZ0R,&
    & YDGP5%HV(:,IH),PSLM5,ZNEIJG,ZNEIJV,PSN5,PTS5,PVEG5,ZWFC,PWS5,YDGP5%WSI(:,IH),&
=======
    CALL CHKSURF(1,ILEN,YDGP5,ZLSM,ZSNS,ZGZ0F,ZGZ0HF)
    CALL ACHMT(1,ILEN,YDGP5%NDLEN,YDGP5%NFLEVG,LLZ0H,&
    & YDGP5%GEOPH(:,:,IH),YDGP5%GEOPF(:,:,IH),YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),&
    & YDGP5%CP(:,:,IH),YDGP5%QF(:,:,IH),YDGP5%RF(:,:,IH),YDGP5%TF(:,:,IH),&
    & YDGP5%UF(:,:,IH),YDGP5%VF(:,:,IH),ZFPLSH,ZFPLCH,ZDPHIT,ZDPHIV,ZGZ0F,&
    & ZGZ0HF,ZGZ0R,YDGP5%HV(:,IH),ZLSM,ZNEIJG,ZNEIJV,ZSNS,YDGP5%TS(:,IH),&
    & YDGP5%VEG(:,IH),ZWFC,YDGP5%WS(:,IH),YDGP5%WSI(:,IH),&
>>>>>>> mf-CY46T1_bf.02
    & LLDCLS,LLDHMT,&
    & ZNBVNO,ZMRIPP,ZCD,ZCDN,ZCDROV,ZCH,ZCHROV,ZCPS,ZDQSTS,ZGWDCS,&
    & ZGZ0,ZGZ0H,ZHQ,ZHU,ZNEIJ,ZQCLS,ZQS,ZQSATS,ZRHCLS,ZRS,ZRTI,&
    & ZSTAB,ZTCLS,ZUCLS,ZVCLS,ZNUCLS,ZNVCLS,ZPCLS,ZVEG,ZXDROV,ZXHROV,ZURAF,ZVRAF)
  ENDIF
<<<<<<< HEAD
=======

>>>>>>> mf-CY46T1_bf.02
ENDIF

!**---------------------------------------------------------------------
!**  - 3 - Stockage/initialisation des champs diagnostics
!**        necessaires a l'analyse.
!**        ----------------------------------------------

ZRHMAX=1.0_JPRB
ZRHMIN=0.0_JPRB

IF (CDPAR == 'H2') THEN
  PXPP(1:ILEN,1,1) = MAX(ZRHMIN,MIN(ZRHMAX,ZRHCLS(1:ILEN)))
  DO JC = 2,IMXCNT
    WHERE(KCOUNT(1:ILEN) >= JC) PXPP(1:ILEN,JC,1)=PXPP(1:ILEN,1,1)
  ENDDO
ELSEIF (CDPAR == 'U10' .OR. CDPAR == 'FFS')     THEN
  IF(KOBSTYPE == NSCATT .AND. LSCATT_NEUTRAL) THEN
    PXPP(1:ILEN,1,1) = ZNUCLS(1:ILEN)
    PXPP(1:ILEN,1,2) = ZNVCLS(1:ILEN)
  ELSE
    PXPP(1:ILEN,1,1) = ZUCLS(1:ILEN)
    PXPP(1:ILEN,1,2) = ZVCLS(1:ILEN)
  ENDIF
  DO JC = 2,IMXCNT
    WHERE(KCOUNT(1:ILEN) >= JC) PXPP(1:ILEN,JC,1)=PXPP(1:ILEN,1,1)
    WHERE(KCOUNT(1:ILEN) >= JC) PXPP(1:ILEN,JC,2)=PXPP(1:ILEN,1,2)
  ENDDO
ELSEIF (CDPAR == 'T2') THEN
  IF (LCORGRADT) THEN
    ZINCR(1:ILEN) = RDTDZ1*(YDGP5%OROG(1:ILEN,IH)-PALTI(1:ILEN))/RG
    WHERE(ABS(PALTI(1:ILEN)) > 90000._JPRB) ZINCR(1:ILEN)=0.0_JPRB
    PXPP(1:ILEN,1,1) = ZTCLS(1:ILEN)-ZINCR(1:ILEN)
  ELSE
    PXPP(1:ILEN,1,1) = ZTCLS(1:ILEN)
  ENDIF
  DO JC = 2,IMXCNT
    WHERE(KCOUNT(1:ILEN) >= JC) PXPP(1:ILEN,JC,1)=PXPP(1:ILEN,1,1)
  ENDDO
ELSEIF (CDPAR == 'TS') THEN
!  cas des SST : l'altitude de l'obs est consideree a 0 metre.
  ZINCR(1:ILEN)=RDTDZ1*YDGP5%OROG(1:ILEN,IH)/RG
  PXPP(1:ILEN,1,1) = YDGP5%SST(1:ILEN,IH)-ZINCR(1:ILEN)
  DO JC = 2,IMXCNT
    WHERE(KCOUNT(1:ILEN) >= JC) PXPP(1:ILEN,JC,1)=PXPP(1:ILEN,1,1)
  ENDDO
ELSE
  WRITE(NULOUT,'('' *** ERROR IN PPOBSAC'')')
  WRITE(NULOUT,'('' *** REQUESTED PARAMETER='',A)') CDPAR
ENDIF

!**---------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('PPOBSAC',1,ZHOOK_HANDLE)

END SUBROUTINE PPOBSAC
