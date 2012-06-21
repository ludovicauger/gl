      SUBROUTINE PPOBSASTL(KDLEN,CDPAR,KSET,KCOUNT,PZ0SC,
     &                     PRESH,PRESF,PUF,PVF,PTF,PQF,
     &                     PCPTGZ,PCPTS,PAPHI,PES,
     &                     PRI,PBN,PBM,PBH,
     &                     PRH2M,PU10M,PV10M,PT2M,
     &                     PRESH5,PRESF5,PUF5,PVF5,PTF5,PQF5,
     &                     PCPTGZ5,PCPTS5,PAPHI5,PES5,
     &                     PRI5,PBN5,PBM5,PBH5,PRH2M5)

!**** PPOBSAS - POST-PROCESSING SURFACE VARIABLES

!     CARLA CARDINALI        ECMWF           92-18-03
!     (Tangent linear version: Mike Fisher *ECMWF*)

!     PURPOSE
!     -------

!        FIND OUT AN EQUIVALENT MODEL SURFACE PARAMETER FOR A GIVEN OBSERVED.

!**   INTERFACE
!     ---------

!     CALL PPOBSASTL(KDLEN,CDPAR,KSET,KCOUNT,PZ0SC,
!    I               PRESH,PRESF,PUF,PVF,PTF,PQF,
!    I               PCPTGZ,PCPTS,PAPHI,PES,
!    I               PRI,PBN,PBM,PBH,
!    O               PRH2M,PU10M,PV10M,PT2M,
!    R               PRESH5,PRESF5,PUF5,PVF5,PTF5,PQF5,
!    R               PCPTGZ5,PCPTS5,PAPHI5,PES5,
!    R               PRI5,PBN5,PBM5,PBH5)

!     WHERE KDLEN   : FIRST DIMENSION
!           CDPAR   : PARAMETER FOR POST-PROCESSING
!           KSET    : OBS. SET NUMBER
!           KCOUNT  : COUNTER OF DATA PER OBS
!           PZ0SC   : ROUGHNESS LENGHT COMPUTED FROM SCAT WIND SPEED
!           PRESH5  : HALF LEVEL PRESSURES
!           PRESF5  : FULL LEVEL PRESSURES
!           PUF5    : U AT MODEL FULL LEVELS
!           PVF5    : V AT MODEL FULL LEVELS
!           PTF5    : T AT MODEL FULL LEVELS
!           PQF5    : Q AT MODEL FULL LEVELS
!           PU10M   : U (POST-PROCESSED)
!           PV10M   : V        "
!           PT2M    : T        "
!           PRH2M   : RH       "
!           PCPTGZ5 : STATIC ENERGY (LOWER LEVEL)
!           PCPTS5  : STATIC ENERGY AT THE SURFACE
!           PAPHI5  : GEOPOTENTIAL MODEL LEVELS
!           PRI5    : RICHARDSON NO.
!           PBN5    : STABILITY FUNCTION (NEUTRAL)
!           PBM5      DRAG COEFFICIENT FOR MOMENTUM
!           PBH5      DRAG COEFFICIENT FOR HEAT

!        PPOBSASTL IS CALLED FROM SURFACTL

!**   METHOD
!     ------


!**   EXTERNALS
!     ---------
!          PPRH2M  : COMPUTE THE POST-PROCESSED 2M RELATIVE HUMIDITY
!          PPUV10M : COMPUTE THE POST-PROCESSED 10M U-WIND COMPONENT
!          PPUV10M : COMPUTE THE POST-PROCESSED 10M V-WIND COMPONENT
!          PPT2M   : COMPUTE THE POST-PROCESSED 2M TEMPERATURE

!**   MODIFICATIONS
!     -------------
!     E.Andersson 960201 : Incorporating Scat in SURFACEO
!     E.Andersson 971117 : GOM-variables more flexible
!     E.Andersson 980611 : Pass dimension as argument

!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET
      USE YOMLUN   , ONLY : NULERR
      USE YOMCMA   , ONLY : NMXNVO
      USE YOMSTA   , ONLY : STZ
      USE YOMMVO   , ONLY :
     &            LGOMU    ,LGOMV    ,LGOMT    ,LGOMQ    ,
     &            LGSMU    ,LGSMV    ,LGSMT    ,LGSMQ
      USE YOMCOCTP , ONLY : NSATEM   ,NSCATT

      IMPLICIT NONE
      CHARACTER*3 CDPAR
      INTEGER, INTENT(IN) ::
     &      KDLEN,KSET
      INTEGER, INTENT(IN), DIMENSION(KDLEN) ::
     &      KCOUNT
      REAL, INTENT(IN), DIMENSION(KDLEN,0:NFLEVG ) ::
     &      PRESH5,PUF5,PVF5,PTF5,PQF5
     &     ,PRESH
      REAL, INTENT(IN), DIMENSION(KDLEN,NFLEVG) ::
     &      PRESF5,PAPHI5
     &     ,PRESF ,PAPHI ,PUF ,PVF ,PTF ,PQF
      REAL, INTENT(IN), DIMENSION(KDLEN) ::
     &      PZ0SC,PCPTGZ5,PCPTS5,PRI5,PBN5,PBM5,PBH5
     &           ,PCPTGZ ,PCPTS ,PRI ,PBN ,PBM ,PBH
      REAL, INTENT(IN), DIMENSION(KDLEN,2) ::
     &      PES5
     &     ,PES
      REAL, INTENT(IN), DIMENSION(KDLEN,NMXNVO) ::
     &      PRH2M5
      REAL, INTENT(OUT), DIMENSION(KDLEN,NMXNVO) ::
     &      PRH2M,PU10M,PV10M,PT2M

      INTEGER ILEN,IMXCNT,IOBSTYPE,J
      REAL ZRHMAX,ZRHMIN,Z10,ZLLH,ZLOGC
      LOGICAL LLH2,LLU10,LLT2,LLAUV
!     ------------------------------------------------------------------
!*    1.  PREPARATION
!*    1.1 MAX. NO. OF DATA

      ILEN=MLNSET(KSET)
      IMXCNT = MAXVAL(KCOUNT(1:ILEN))
      IF(IMXCNT.EQ.0) GOTO 9
      IOBSTYPE = MOD(MTYPOB(KSET),100)

      LLH2= CDPAR.EQ.'H2'  .OR. CDPAR.EQ.'BG1'
      LLU10=CDPAR.EQ.'U10' .OR. CDPAR.EQ.'BG1'
      LLT2= CDPAR.EQ.'T2'  .OR. CDPAR.EQ.'BG1'
      LLAUV=CDPAR.EQ.'AUV'

      IF(.NOT.ANY((/LLH2,LLU10,LLT2,LLAUV/))) THEN
        WRITE(NULERR,'('' *** REQUESTED PARAMETER='',A)') CDPAR
        CALL ABOR1('ERROR PPOBSASTL: WRONG REQUESTED PARAMETER')
      ENDIF

!*    2.  2M RELATIVE HUMIDITY

      IF(LLH2) THEN
        IF(IOBSTYPE.NE.NSATEM .AND. .NOT.LGOMQ)
     &   CALL ABOR1('ERROR PPOBSASTL: H2 REQUIRES LGOMQ')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.LGSMQ)
     &   CALL ABOR1('ERROR PPOBSASTL: H2 REQUIRES LGSMQ')

        ZRHMAX=1.2
        ZRHMIN=-0.2
        CALL PPRH2MTL(KDLEN,1,ILEN,NFLEVG,ZRHMAX,ZRHMIN,
     &                PRESF5(1,NFLEVG),PQF5(1,NFLEVG),PTF5(1,NFLEVG),
     &                PRESF(1,NFLEVG),PQF(1,NFLEVG),PTF(1,NFLEVG),
     &                PRH2M5,PES5(1,2),
     &                PRH2M)
      ENDIF

!*    3.  10M U-V COMPONENTS

      IF(LLU10) THEN
        IF(IOBSTYPE.NE.NSATEM .AND. .NOT.(LGOMU.AND.LGOMV))
     &   CALL ABOR1('ERROR PPOBSASTL: U10 REQUIRES LGOMU AND LGOMV')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.(LGSMU.AND.LGSMV))
     &   CALL ABOR1('ERROR PPOBSASTL: U10 REQUIRES LGSMU AND LGSMV')

        CALL PPUV10MTL(KDLEN,1,ILEN,NFLEVG,
     &                 PUF5(1,NFLEVG),PVF5(1,NFLEVG),PAPHI5(1,NFLEVG),
     &                 PUF(1,NFLEVG),PVF(1,NFLEVG),PAPHI(1,NFLEVG),
     &                 PRI5,PBN5,PBM5,
     &                 PBN,PBM,
     &                 PU10M,PV10M)
      ENDIF

!*    4.  2M TEMPERATURE

      IF(LLT2) THEN
        IF(IOBSTYPE.NE.NSATEM .AND. .NOT.(LGOMT.AND.LGOMQ))
     &   CALL ABOR1('ERROR PPOBSASTL: T2 REQUIRES LGOMT AND LGOMQ')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.(LGSMT.AND.LGSMQ))
     &   CALL ABOR1('ERROR PPOBSASTL: T2 REQUIRES LGSMT AND LGSMQ')

        CALL PPT2MTL(KDLEN,1,ILEN,NFLEVG,
     &               PQF5(1,NFLEVG),PAPHI5(1,NFLEVG),
     &               PQF(1,NFLEVG),PAPHI(1,NFLEVG),
     &               PCPTGZ5,PCPTS5,
     &               PCPTGZ,PCPTS,
     &               PRI5,PBN5,PBH5,
     &               PBN,PBH,
     &               PT2M)
      ENDIF

!*    5.  AMBIGUOUS SCAT WINDS - TL LOGARITMIC CORRECTION
!*        ZLLH=ICAO height of lowest model level. Truncated
!         in order to have agreement with earlier code (=32m)

      IF(LLAUV) THEN
        IF(IOBSTYPE.NE.NSCATT)
     &   CALL ABOR1('ERROR PPOBSASTL: AUV REQUIRES NSCATT')

        Z10=10.
        ZLLH=REAL(INT(STZ(NFLEVG)))
        DO J=1,ILEN
          ZLOGC=LOG(Z10/PZ0SC(J)) / LOG(ZLLH/PZ0SC(J))
          PU10M(J,1)=ZLOGC*PUF(J,NFLEVG)
          PV10M(J,1)=ZLOGC*PVF(J,NFLEVG)
        ENDDO
      ENDIF

!     9.  RETURN

 9    CONTINUE
      RETURN
      END SUBROUTINE PPOBSASTL
