      SUBROUTINE PPOBSAC(KDLEN,CDPAR,KSET,PALTI,POROG,
     &                   PRESH5,PRESF5,PUF5,PVF5,PTF5,PQF5,
     &                   PUPP,PVPP,PTPP,PHPP,PTSPP)
!****-------------------------------------------------------------------
!**** DK PPOBSAC : CANARI SURFACE POST-PROCESSING
!****    -------
!****  AUTHOR :      P.MOLL 08-92, DG 05/94
!****-------------------------------------------------------------------
!***  PURPOSE : FIND OUT AN EQUIVALENT MODEL PARAMETER FOR A GIVEN OBSER
!***  -------
!**   INTERFACE
!**   ---------
!**   CALL PPOBSAC(KDLEN,CDPAR,KSET,PALTI,POROG,
!**  I             PRESH5,PRESF5,PUF5,PVF5,PTF5,PQF5,
!**  O             PUPP,PVPP,PTPP,PHPP,PTSPP)

!     WHERE KDLEN   : FIRST DIMENSION
!           CDPAR   : PARAMETER FOR POST-PROCESSING
!           KSET    : OBS. SET NUMBER
!           PALTI   : OBS. ALTITUDE
!           POROG   : MODEL OROGRAPHY
!           PRESH5  : HALF LEVEL PRESSURES
!           PRESF5  : FULL LEVEL PRESSURES
!           PUF5    : U AT MODEL FULL LEVELS
!           PVF5    : V AT MODEL FULL LEVELS
!           PTF5    : T AT MODEL FULL LEVELS
!           PQF5    : Q AT MODEL FULL LEVELS
!           PUPP    : U (POST-PROCESSED)
!           PVPP    : V        "
!           PTPP    : T        "
!           PTSPP   : TS       "
!           PHPP    : RH       "  

!     PPOBSAC IS CALLED FOR SYNOP AND DRIBU FROM SURFACEO

!**   METHOD : CALL TO AN APPROPRIATE POST-PROCESSING ROUTINE
!     ------
!**   EXTERNALS : ACHMT  ACSOL
!     ---------
!     MODIFIED 
!     --------
!     L. Isaksen  96-02-20 : NFLEV --> NFLEVG
!     E.Andersson 97-11-14 : GOM-variables more flexible
!     E.Andersson 98-06-11 : Pass dimension as argument
!     V. Lorant  : 98-08-05  ZPCLS in ACHMT call
!****-------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEV    ,NFLEVG
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCST   , ONLY : RG
      USE YOMSTA   , ONLY : RDTDZ1
      USE YOMMVO   , ONLY : GOSTS    ,GOSWS    ,GOSSN    ,GOSZ0    ,
     &            LGOMU    ,LGOMV    ,LGOMT    ,LGOMQ    ,
     &            LGSMU    ,LGSMV    ,LGSMT    ,LGSMQ
      USE YOMOBA   , ONLY : MAPOMM
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MABNOB
      USE YOMCTOBS , ONLY : ECLSMA   ,ECVEGE   ,ECARG    ,ECSAB    ,
     &            ECHV     ,ECZ0H
      USE YOMGEM   , ONLY : VC       ,VDELB
      USE YOMPHY2  , ONLY : HTCLS    ,HVCLS
      USE YOMPHY   , ONLY : LSOLV
      USE YOMDPHY  , ONLY : NVCLIV
      USE YOMCMA   , ONLY : NMXNVO
      USE YOMCOCTP , ONLY : NSATEM

      IMPLICIT NONE

      CHARACTER*3  CDPAR

      INTEGER KDLEN,KSET
      REAL PRESH5  (KDLEN,0:NFLEVG ),PRESF5  (KDLEN,  NFLEVG )
      REAL PUF5    (KDLEN,0:NFLEVG ),PVF5    (KDLEN,0:NFLEVG )
      REAL PTF5    (KDLEN,0:NFLEVG ),PQF5    (KDLEN,0:NFLEVG )
      REAL PUPP    (KDLEN,  NMXNVO ),PVPP    (KDLEN,  NMXNVO )
      REAL PTPP    (KDLEN,  NMXNVO ),PHPP    (KDLEN,  NMXNVO )
      REAL PALTI   (KDLEN          ),POROG   (KDLEN          )
      REAL PTSPP   (KDLEN,  NMXNVO )

!     ZDELP   : DIFFERENCES DE PRESSIONS (NIVEAUX ENTIERS).
!     ZRDELP  : INVERSES DES QUANTITES PRECEDENTES.
!     ZLNPR   : LOGARITHMES DE RAPPORT DE PRESSIONS.
!     ZALPH   : COEFFICIENTS POUR L'HYDROSTATIQUE.
!     ZRTGR   : 
!     ZQI     : EAU GLACE.
!     ZQL     : EAU LIQUIDE.
!     ZES     : TENSION DE VAPEUR SATURANTE : inutile ici.
!     ZRH     : HUMIDITE RELATIVE : inutile ici.
!     ZZ0     : HAUTEUR DE RUGOSITE * G.
!     ZZ0H    : HAUTEUR DE RUGOSITE * G. pour l'enthalpie
!     ZITM    : INDICE TERRE-MER.
!     ZSNS    : HAUTEUR DE NEIGE.
!     ZTS     : TEMPERATURE DE SURFACE.
!     ZVEG    : FRACTION DE VEGETATION.
!     ZWS     : CONTENU EN EAU DU SOL.
!     ZR      : R(EAU).
!     ZCP     : CP(EAU).
!     ZKAP    : R(EAU)/CP(EAU).
!     ZPHIF   : GEOPOTENTIELS AUX NIVEAUX ENTIERS.
!     ZPHIH   : GEOPOTENTIELS AUX DEMI-NIVEAUX.
!     ZQCLS   : HUMIDITE SPECIFIQUE A 2M.
!     ZTCLS   : TEMPERATURE A 2M.
!     ZRHCLS  : HUMIDITE RELATIVE A 2M.
!     ZUCLS   : COMPOSANTE DU VENT EN X A 10M.
!     ZVCLS   : COMPOSANTE DU VENT EN Y A 10M.

      REAL ZDELP(KDLEN,NFLEVG),  ZRDELP(KDLEN,NFLEVG)
      REAL ZLNPR(KDLEN,NFLEVG),  ZALPH(KDLEN,NFLEVG)
      REAL ZRTGR(KDLEN,NFLEVG),  ZR(KDLEN,NFLEVG)
      REAL ZRPRES(KDLEN,NFLEVG), ZPRPP(KDLEN,NFLEVG)
      REAL ZCP(KDLEN,NFLEVG),    ZKAP(KDLEN,NFLEVG)
      REAL ZQI(KDLEN,NFLEVG),    ZQL(KDLEN,NFLEVG)
      REAL ZZ0(KDLEN),          ZZ0H(KDLEN) 
      REAL ZSNS(KDLEN),         ZWP(KDLEN)
      REAL ZWPI(KDLEN)
      REAL ZTS(KDLEN),          ZVEG(KDLEN)
      REAL ZWS(KDLEN),          ZITM(KDLEN)
      REAL ZPHIF(KDLEN,NFLEVG),  ZPHIH(KDLEN,0:NFLEVG)
      REAL ZQCLS(KDLEN),        ZTCLS(KDLEN)
      REAL ZUCLS(KDLEN),        ZVCLS(KDLEN)
      REAL ZWFC(KDLEN),         ZHV(KDLEN)
      REAL ZDPHIT(KDLEN),       ZDPHIV(KDLEN)
      REAL ZNBVNO(KDLEN,0:NFLEVG)
      REAL ZCD(KDLEN),          ZCDN(KDLEN)
      REAL ZCDROV(KDLEN),       ZCH(KDLEN)
      REAL ZCHROV(KDLEN),       ZCPS(KDLEN)
      REAL ZDQSTS(KDLEN),       ZGWDCS(KDLEN)
      REAL ZGZ0(KDLEN),         ZNEIJ(KDLEN)
      REAL ZHQ(KDLEN),          ZHU(KDLEN)
      REAL ZQS(KDLEN),          ZQSATS(KDLEN)
      REAL ZRHCLS(KDLEN),       ZRS(KDLEN)
      REAL ZSTAB(KDLEN)
      REAL ZXDROV(KDLEN),       ZXHROV(KDLEN)

      REAL ZARG  (KDLEN), ZSAB  (KDLEN)
      REAL ZC1   (KDLEN), ZC2   (KDLEN), ZC3   (KDLEN)
      REAL ZCG   (KDLEN), ZCN   (KDLEN), ZCT   (KDLEN)
      REAL ZD2   (KDLEN), ZGZ0F (KDLEN)
      REAL ZGZ0R (KDLEN), ZIVEG (KDLEN), ZRHONS(KDLEN)
      REAL ZNEIJG(KDLEN), ZNEIJV(KDLEN), ZWPMX (KDLEN)
      REAL ZWSEQ (KDLEN), ZWSMX (KDLEN), ZWWILT(KDLEN)

      REAL ZRHMAX,ZRHMIN,ZINCR,ZPCLS
      INTEGER IST,ILEN,IOBSTYPE,IPOSM,JROF,IABNOB
      LOGICAL LLDCLS,LLDHMT,LLDZ0H

!**---------------------------------------------------------------------
!**  1.  PREPARATION DU CALCUL DES PARAMETRES AUX HAUTEURS METEOS.
!**      --------------------------------------------------------
!**

      IST = 1
      ILEN = MLNSET(KSET)

      IOBSTYPE = MOD(MTYPOB(KSET),100)
      IF(IOBSTYPE.NE.NSATEM .AND.
     &   .NOT.(LGOMU.AND.LGOMV.AND.LGOMT.AND.LGOMQ))
     & CALL ABOR1('ERROR PPOBSAC: REQUIRES LGOMU/V/T/Q')
      IF(IOBSTYPE.EQ.NSATEM .AND.
     &   .NOT.(LGSMU.AND.LGSMV.AND.LGSMT.AND.LGSMQ))
     & CALL ABOR1('ERROR PPOBSAC: REQUIRES LGSMU/V/T/Q')

!  CALCUL DES QUANTITES AUXILIAIRES LIEES AUX PRESSIONS.

      CALL GPXYB(KDLEN,IST,ILEN,NFLEVG,VDELB,VC,PRESH5,ZDELP,ZRDELP,
     &           ZLNPR,ZALPH,ZRTGR,ZRPRES,ZPRPP)

!  REMPLISSAGE DES TABLEAUX LOCAUX.

      DO JROF = IST , ILEN
        IPOSM = MAPOMM(MABNOB(JROF,KSET))
        ZDPHIT(JROF) = RG*HTCLS
        ZDPHIV(JROF) = RG*HVCLS
        ZPHIH(JROF,NFLEVG) = 0.
        ZTS(JROF) = GOSTS(IPOSM)
        ZWS(JROF) = GOSWS(IPOSM)
        ZSNS(JROF)= GOSSN(IPOSM)
        ZZ0(JROF) = GOSZ0(IPOSM)
        ZVEG(JROF)= ECVEGE(IPOSM)
        ZITM(JROF)= ECLSMA(IPOSM)
      ENDDO

!  CALCUL DE R, CP ET KAPPA.

      CALL GPRCP (KDLEN,IST,ILEN,NFLEVG,PQF5(1,1),ZQI,ZQL,ZCP,ZR,ZKAP)

!  CALCUL DU GEOPOTENTIEL PAR RAPPORT A LA SURFACE A TOUS LES NIVEUAX

      CALL GPGEO (KDLEN,IST,ILEN,NFLEVG,ZPHIH,ZPHIF,
     &            PTF5(1,1),ZR,ZLNPR,ZALPH)

      LLDCLS=.FALSE.
      LLDHMT=.TRUE.
      LLDZ0H= LSOLV .AND. NVCLIV.GE.8

! Calculs preliminaires pour le schema sol-vegetation (WFC,HV)
      IF ( LSOLV ) THEN
        DO JROF = IST , ILEN
          IABNOB = MABNOB(JROF,KSET)
          ZARG(JROF) = ECARG(IABNOB)
          ZSAB(JROF) = ECSAB(IABNOB)
          ZHV(JROF)  = ECHV (IABNOB)
          IF (LLDZ0H) ZZ0H(JROF) = ECZ0H(IABNOB)
        ENDDO
        CALL ACSOL(IST,ILEN,KDLEN,
     &             ZARG,ZD2,ZGZ0F,ZGZ0R,ZITM,ZIVEG,
     &             ZRHONS,ZSAB,ZSNS,ZTS,ZVEG,ZWP,ZWPI,ZWS,
     &             LLDHMT,
     &             ZC1,ZC2,ZC3,ZCG,ZCN,ZCT,ZNEIJG,ZNEIJV,
     &             ZWFC,ZWPMX,ZWSEQ,ZWSMX,ZWWILT,'ACSOL  ')
      ENDIF

!**---------------------------------------------------------------------
!**  - 2 - Appel pour le calcul des parametres aux hauteurs meteo.
!**        ------------------------------------------------------
!**

      CALL ACHMT(IST,ILEN,KDLEN,0,NFLEV,
     &           ZPHIH,ZPHIF,PRESH5,PRESF5,ZCP,PQF5(1,1),ZR,PTF5(1,1),
     &           PUF5(1,1),PVF5(1,1),ZDPHIT,ZDPHIV,ZZ0,ZZ0H,ZGZ0R,
     &           ZHV,ZITM,ZNEIJG,ZNEIJV,ZSNS,ZTS,ZVEG,ZWFC,ZWS,
     &           LLDCLS,LLDHMT,LLDZ0H,
     &           ZNBVNO,ZCD,ZCDN,ZCDROV,ZCH,ZCHROV,ZCPS,ZDQSTS,ZGWDCS,
     &           ZGZ0,ZHQ,ZHU,ZNEIJ,ZQCLS,ZQS,ZQSATS,ZRHCLS,ZRS,
     &           ZSTAB,ZTCLS,ZUCLS,ZVCLS,ZPCLS,
     &           ZVEG,ZXDROV,ZXHROV,'ACHMT  ')

!**---------------------------------------------------------------------
!**  - 3 - Stockage/initialisation des champs diagnostics
!**        necessaires a l'analyse.
!**        ----------------------------------------------
!**

      ZRHMAX=1.
      ZRHMIN=0.

      DO JROF = IST , ILEN

        IF (CDPAR.EQ.'H2') THEN
          PHPP(JROF,1) = MAX(ZRHMIN,MIN(ZRHMAX,ZRHCLS(JROF)))
        ELSEIF (CDPAR.EQ.'U10')     THEN
          PUPP(JROF,1) = ZUCLS(JROF)
        ELSEIF (CDPAR.EQ.'V10') THEN
          PVPP(JROF,1) = ZVCLS(JROF)
        ELSEIF (CDPAR.EQ.'T2') THEN
          ZINCR = RDTDZ1*(POROG(JROF)/RG-PALTI(JROF))
          IF (ABS(PALTI(JROF)).GT.8807.) ZINCR=0.
          PTPP(JROF,1)=ZTCLS(JROF)-ZINCR
        ELSEIF (CDPAR.EQ.'TS') THEN
          ZINCR=RDTDZ1*(POROG(JROF)/RG-PALTI(JROF))
          IF (ABS(PALTI(JROF)).GT.8807.) ZINCR=0.
          PTSPP(JROF,1)=ZTS(JROF)-ZINCR
        ELSE
          WRITE(NULOUT,'('' *** ERROR IN PPOBSAC'')')
          WRITE(NULOUT,'('' *** REQUESTED PARAMETER='',A)') CDPAR
        ENDIF

      ENDDO

!**---------------------------------------------------------------------
      RETURN
      END SUBROUTINE PPOBSAC
