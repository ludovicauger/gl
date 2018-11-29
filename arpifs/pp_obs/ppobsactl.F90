SUBROUTINE PPOBSACTL(ROBHDR,YDGP5,KDCOUNT,CDPAR,PINTH,KOBSTYPE,KCOUNT,&
                   & YDGP_TL,KDPP,PXPP,PRH2M5)
!****-------------------------------------------------------------------
!****  PPOBSACTL : CANARI SURFACE POST-PROCESSING (TL)
!****-------------------------------------------------------------------
!***  PURPOSE : FIND OUT AN EQUIVALENT MODEL PARAMETER FOR A GIVEN OBSER
!***  -------

!     WHERE YDGP5   : MODEL VARIABLE AT OBS LOCATION
!           KDCOUNT : SECOND DIMENSION (Data)
!           CDPAR   : PARAMETER FOR POST-PROCESSING
!           PINTH   : INTERPOLATION HEIGHT
!           KOBSTYPE: OBS. TYPE
!           KCOUNT  : COUNTER OF DATA PER OBS
!           YDGP5%NFLEVG  : Number of model levels (NFLEVG)
!           PSN5    : SNOW DEPTH
!           KDPP    : Number of fields, dimension of PXPP.
!           PXPP    : POST-PROCESSED VALUES

!     PPOBSACTL CALLED FOR SYNOP AND DRIBU FROM SURFACEO

!**   METHOD : CALL TO AN APPROPRIATE POST-PROCESSING ROUTINE
!     ------
!**   EXTERNALS : ACHMTTL
!     ---------
!     AUTHOR.
!     -------
!      P.MOLL 08-92, DG 05/94
!      (Tangent linear version: F. Bouyssel 11-98)

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 01-08-07 Pruning options
!      M.Hamrud      01-Jul-2006 Revised surface fields
!      C. Payan   2008-11    : Neutral Wind
!      K. Yessad (Jul 2009): remove CDLOCK + some cleanings
!      J.Hague     21-Mar-11 : YDGOM Derived Type added
!      J Hague     02-May-12 : Updated for new_gom 
!      T. Montmerle  Aug 2018: Better use of objects in arguments
!                              and correct PRH2M5 dimension problem
!****-------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMCST   , ONLY : RG
USE YOMOBS   , ONLY : LSCATT_NEUTRAL
USE YOMPHY1  , ONLY : YRPHY1
USE YOMPHY2  , ONLY : YRPHY2
USE YOMPHY   , ONLY : YRPHY
USE YOMCOCTP , ONLY : NSYNOP   ,NSCATT
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS, IH
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(IFS_DBASE_VIEW), INTENT(INOUT) :: ROBHDR 
TYPE(TYPE_GOM_PLUS), INTENT(IN)  :: YDGP5 
TYPE(TYPE_GOM_PLUS), INTENT(IN)  :: YDGP_TL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDCOUNT
CHARACTER(LEN=3)  ,INTENT(IN)    :: CDPAR 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PINTH(YDGP5%NDLEN) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KOBSTYPE 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCOUNT(YDGP5%NDLEN) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDPP
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRH2M5(YDGP5%NDLEN,KDCOUNT,KDPP)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXPP(YDGP5%NDLEN,KDCOUNT,KDPP) 
!-----------------------------------------------------------------------
REAL(KIND=JPRB) :: ZDPHIT(YDGP5%NDLEN),                ZDPHIV(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZWFC(YDGP5%NDLEN),                  ZPCLS5(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZGZ0R(YDGP5%NDLEN),                 ZNEIJG5(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZNEIJV5(YDGP5%NDLEN)       
REAL(KIND=JPRB) :: ZNBVNO5(YDGP5%NDLEN,0:YDGP5%NFLEVG)       
REAL(KIND=JPRB) :: ZCD5(YDGP5%NDLEN),                  ZCDN5(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZCDROV5(YDGP5%NDLEN),               ZCH5(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZCHROV5(YDGP5%NDLEN),               ZCPS5(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZDQSTS5(YDGP5%NDLEN),               ZGWDCS5(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZGZ05(YDGP5%NDLEN),                 ZHQ5(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZHU5(YDGP5%NDLEN),                  ZNEIJ5(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZQCLS5(YDGP5%NDLEN),                ZQS5(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZQSATS5(YDGP5%NDLEN),               ZRHCLS5(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZRS5(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZTCLS5(YDGP5%NDLEN),                ZUCLS5(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZVCLS5(YDGP5%NDLEN),                ZVEG5(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZXDROV5(YDGP5%NDLEN),               ZXHROV5(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZHV(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZNEIJG(YDGP5%NDLEN),                ZNEIJV(YDGP5%NDLEN)       
REAL(KIND=JPRB) :: ZNBVNO(YDGP5%NDLEN,0:YDGP5%NFLEVG)       
REAL(KIND=JPRB) :: ZCD(YDGP5%NDLEN),                   ZCDN(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZCDROV(YDGP5%NDLEN),                ZCH(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZCHROV(YDGP5%NDLEN),                ZCPS(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZDQSTS(YDGP5%NDLEN),                ZGWDCS(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZGZ0(YDGP5%NDLEN),                  ZHQ(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZHU(YDGP5%NDLEN),                   ZNEIJ(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZQCLS(YDGP5%NDLEN),                 ZQS(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZQSATS(YDGP5%NDLEN),                ZRHCLS(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZRS(YDGP5%NDLEN),                   ZSTAB(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZTCLS(YDGP5%NDLEN),                 ZUCLS(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZVCLS(YDGP5%NDLEN),                 ZVEG(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZUCLN(YDGP5%NDLEN),                 ZVCLN(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZXDROV(YDGP5%NDLEN),                ZXHROV(YDGP5%NDLEN)
REAL(KIND=JPRB) :: ZPCLS(YDGP5%NDLEN),                 ZWSI(YDGP5%NDLEN)

REAL(KIND=JPRB) :: ZZARG,ZEPS

INTEGER(KIND=JPIM) :: ILEN,JROF,IPOSM,IMXCNT
REAL(KIND=JPRB) :: ZHUGE

LOGICAL :: LLDCLS,LLDHMT,LLDZ0H
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "achmttl.intfb.h"


!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PPOBSACTL',0,ZHOOK_HANDLE)
ASSOCIATE(EWFC=>YRPHY1%EWFC, GWFC=>YRPHY1%GWFC, &
 & HVCLS=>YRPHY2%HVCLS, HTCLS=>YRPHY2%HTCLS, &
 & LFGEL=>YRPHY%LFGEL, LSOLV=>YRPHY%LSOLV)
!-----------------------------------------------------------------------

!**---------------------------------------------------------------------
!**  1.  PREPARATION DU CALCUL DES PARAMETRES AUX HAUTEURS METEOS.
!**      --------------------------------------------------------

ZHUGE=-HUGE(ZHUGE)
ILEN=YDGP5%NDLEN
IMXCNT = MAXVAL(KCOUNT(1:ILEN))
IF(IMXCNT == 0 .AND. LHOOK) CALL DR_HOOK('PPOBSACTL',1,ZHOOK_HANDLE)
IF(IMXCNT == 0) RETURN
ZNEIJV5=0.0_JPRB
ZNEIJG5=0.0_JPRB

!  REMPLISSAGE DES TABLEAUX LOCAUX.

ZDPHIT(1:ILEN) = RG*HTCLS
ZDPHIV(1:ILEN) = RG*HVCLS

IF(KOBSTYPE == NSYNOP)THEN
  DO JROF = 1 , ILEN
    ZDPHIV(JROF)=PINTH(JROF)
  ENDDO
ENDIF

LLDCLS=.FALSE.
LLDHMT=.TRUE.
LLDZ0H= LSOLV

! Calculs preliminaires pour le schema sol-vegetation (WFC,HV)
IF ( LSOLV ) THEN
  DO JROF = 1 , ILEN
    IPOSM = ROBHDR%INDEX%MAPOMM(JROF)
    ZHV (JROF)  = 0.0_JPRB
    ZWSI(JROF) = 0.0_JPRB
    ZNEIJG(JROF) = 0.0_JPRB
    ZNEIJV(JROF) = 0.0_JPRB
    IF ( YDGP5%LS(JROF,IH) <= 0.5_JPRB ) THEN
      ZWFC(JROF) = 1.0_JPRB
    ELSE
      ZEPS=1.E-1_JPRB
      ZZARG = MAX(ZEPS,YDGP5%ARG(JROF,IH))
      ZWFC(JROF) = GWFC*(ZZARG**EWFC)
    ENDIF
  ENDDO
ENDIF

!**---------------------------------------------------------------------
!**  - 2 - Appel pour le calcul des parametres aux hauteurs meteo.
!**        ------------------------------------------------------

CALL ACHMTTL(1,ILEN,YDGP5%NDLEN,YDGP5%NFLEVG,&
 & YDGP5%GEOPH(:,:,IH),YDGP5%GEOPF(:,:,IH),YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),&
 & YDGP5%CP(:,:,IH),YDGP5%QF(:,:,IH),YDGP5%RF(:,:,IH),YDGP5%TF(:,:,IH),&
 & YDGP5%UF(:,:,IH),YDGP5%VF(:,:,IH),YDGP5%Z0(:,IH),YDGP5%HV(:,IH),&
 & ZNEIJG5,ZNEIJV5,YDGP5%SN(:,IH),YDGP5%TS(:,IH),YDGP5%WS(:,IH),YDGP5%WSI(:,IH),&
 & YDGP5%GEOPH(:,:,IH),YDGP_TL%GEOPF(:,:,IH),YDGP_TL%PRESH(:,:,IH),&
 & YDGP_TL%PRESF(:,:,IH),YDGP_TL%CP(:,:,IH),YDGP_TL%QF(:,:,IH),YDGP_TL%RF(:,:,IH),&
 & YDGP_TL%TF(:,:,IH),YDGP_TL%UF(:,:,IH),YDGP_TL%VF(:,:,IH),ZDPHIT,ZDPHIV,&
 & YDGP_TL%Z0(:,IH),YDGP5%Z0H(:,IH),ZGZ0R,ZHV,YDGP5%LS(:,IH),ZNEIJG,ZNEIJV,&
 & YDGP_TL%SN(:,IH),YDGP_TL%TS(:,IH),YDGP5%VEG(:,IH),ZWFC,YDGP_TL%WS(:,IH),ZWSI,&
 & LLDCLS,LLDHMT,LLDZ0H,&
 & ZNBVNO,ZCD,ZCDN,ZCDROV,ZCH,ZCHROV,ZCPS,ZDQSTS,ZGWDCS,&
 & ZGZ0,ZHQ,ZHU,ZNEIJ,ZQCLS,ZQS,ZQSATS,ZRHCLS,ZRS,&
 & ZSTAB,ZTCLS,ZUCLS,ZVCLS,ZUCLN,ZVCLN,ZPCLS,ZVEG,ZXDROV,ZXHROV,&
 & ZNBVNO5,ZCD5,ZCDN5,ZCDROV5,ZCH5,ZCHROV5,ZCPS5,ZDQSTS5,ZGWDCS5,&
 & ZGZ05,ZHQ5,ZHU5,ZNEIJ5,ZQCLS5,ZQS5,ZQSATS5,ZRHCLS5,ZRS5,&
 & ZTCLS5,ZUCLS5,ZVCLS5,ZPCLS5,ZVEG5,ZXDROV5,ZXHROV5)  

!**---------------------------------------------------------------------
!**  - 3 - Stockage/initialisation des champs diagnostics
!**        necessaires a l'analyse.
!**        ----------------------------------------------

DO JROF = 1 , ILEN

  IF (CDPAR == 'H2') THEN
    IF ((PRH2M5(JROF,1,1) <= 0.0_JPRB).OR.(PRH2M5(JROF,1,1) >= 1.0_JPRB)) THEN
      PXPP(JROF,1,1) = 0.0_JPRB
    ELSE
      PXPP(JROF,1,1) = ZRHCLS(JROF)
    ENDIF
  ELSEIF (CDPAR == 'U10')     THEN
    IF(KOBSTYPE == NSCATT .AND. LSCATT_NEUTRAL) THEN
      PXPP(JROF,1,1) = ZUCLN(JROF)
      PXPP(JROF,1,2) = ZVCLN(JROF)
    ELSE
      PXPP(JROF,1,1) = ZUCLS(JROF)
      PXPP(JROF,1,2) = ZVCLS(JROF)
    ENDIF
  ELSEIF (CDPAR == 'T2') THEN
    PXPP(JROF,1,1) = ZTCLS(JROF)
  ELSEIF (CDPAR == 'TS') THEN
    PXPP(JROF,1,1) = YDGP5%TS(JROF,IH)
  ELSE
    WRITE(NULOUT,'('' *** ERROR IN PPOBSACTL'')')
    WRITE(NULOUT,'('' *** REQUESTED PARAMETER='',A)') CDPAR
  ENDIF

ENDDO

!**---------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('PPOBSACTL',1,ZHOOK_HANDLE)


END SUBROUTINE PPOBSACTL
