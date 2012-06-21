      SUBROUTINE PPOBSASAD(KDLEN,CDPAR,KSET,KCOUNT,PZ0SC,
     &                     PRESH,PRESF,PUF,PVF,PTF,PQF,
     &                     PCPTGZ,PCPTS,PAPHI,PBN,PBH,PBM,
     &                     PU10M,PV10M,PT2M,PRH2M,
     &                     PRESH5,PRESF5,PUF5,PVF5,PTF5,PQF5,
     &                     PAPHI5,PCPTGZ5,PCPTS5,PRH2M5,PES5,
     &                     PRI5,PBN5,PBH5,PBM5)

!**** PPOBSASAD - ADJOINT OF POST-PROCESSING

!     CARLA CARDINALI          ECMWF           92-18-03

!     PURPOSE
!     -------

!        FIND OUT A GRADIENT WITH RESPECT TO POST-PROCESSED VALUES.

!**   INTERFACE
!     ---------

!     CALL PPOBSASAD(KDLEN,CDPAR,KSET,KCOUNT,PZ0SC,
!    O               PRESH,PRESF,PUF,PVF,PTF,PQF,
!    O               PCPTGZ,PCPTS,
!    I               PU10M,PV10M,PT2M,PRH2M,
!    R               PRESH5,PRESF5,PUF5,PVF5,PTF5,PQF5,
!    R               PAPHI5,PCPTGZ5,PCPTS5,
!    R               PRI5,PBN5,PBH5,PBM5)
!     WHERE KDLEN   : FIRST DIMENSION
!           CDPAR   : POST-PROCESSING PARAMETER
!           KSET    : OBS. SET NUMBER
!           KCOUNT  : COUNTER OF DATA PER OBS
!           PZ0SC   : ROUGHNESS LENGHT COMPUTED FROM SCAT WIND SPEED
!           PRESH   : GRAD. WITH RESPECT TO HALF LEVELS
!           PRESF   : GRAD. WITH RESPECT TO FULL LEVELS
!           PUF     : GRAD. WITH RESPECT TO U (MODEL VALUES)
!           PVF     :            "          V       "
!           PTF     :            "          T       "
!           PQF     :            "          Q       "
!           PU10M    :            "          U (POST-PROCESSED)
!           PV10M    :            "          V        "
!           PT2M    :            "          T        "
!           PRH2M    :            "          RH       "
!           PRESH5  : HALF LEVEL PRESSURES
!           PRESF5  : FULL LEVEL PRESSURES
!           PUF5    : U AT MODEL FULL LEVELS
!           PVF5    : V AT MODEL FULL LEVELS
!           PTF5    : T AT MODEL FULL LEVELS
!           PQF5    : Q AT MODEL FULL LEVELS
!           PAPHI5  : GEOPOTENTIAL MODEL LEVELS
!           PCPTGZ5 : STATIC ENERGY (LOWER LEVEL)
!           PCPTS5  : STATIC ENERGY AT THE SURFACE
!           PRI5    : RICHARDSON NO.
!           PBN5    : STABILITY FUNCTION (NEUTRAL CASE)
!           PBH5    : DRAG COEFFICIENT FOR MOMENTUM
!           PBM5    : DRAG COEFFICIENT FOR HEATH

!        PPOBSASAD IS CALLED FROM SURFACAD


!**   METHOD
!     ------

!**   EXTERNALS
!     ---------

!        PPT2MAD    -      "     PPT2M
!        PPUV10MAD  - ADJOINT OF PPUV10M
!        PPUV10MAD  - ADJOINT OF PPUV10M
!        PPRH2MAD   -      "     PPRH2M

!**   MODIFICATIONS
!     -------------
!     L. Isaksen      96-02-20 : NFLEV --> NFLEVG
!     Erik Andersson  97-11-17 : GOM-variables more flexible
!     Erik Andersson  98-06-11 : Pass dimension as argument

!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET
      USE YOMLUN   , ONLY : NULERR
      USE YOMCMA   , ONLY : NMXNVO
      USE YOMSTA   , ONLY : STZ
      USE YOMMVO   , ONLY :
     &            LGOMU    ,LGOMV    ,LGOMT    ,LGOMQ    ,
     &            LGSMU    ,LGSMV    ,LGSMT    ,LGSMQ
      USE YOMCOCTP , ONLY : NSATEM    ,NSCATT

      IMPLICIT NONE
      CHARACTER*3 CDPAR
      INTEGER, INTENT(IN) ::
     &      KDLEN,KSET
      INTEGER, INTENT(IN), DIMENSION(KDLEN) ::
     &      KCOUNT
      REAL, INTENT(IN), DIMENSION(KDLEN,0:NFLEVG ) ::
     &      PRESH5,PUF5,PVF5,PTF5,PQF5
      REAL, INTENT(IN), DIMENSION(KDLEN,NFLEVG) ::
     &      PRESF5,PAPHI5,PRH2M5
      REAL, INTENT(IN), DIMENSION(KDLEN) ::
     &      PZ0SC,PCPTGZ5,PCPTS5,PRI5,PBN5,PBM5,PBH5
      REAL, INTENT(IN), DIMENSION(KDLEN,2) ::
     &      PES5
      REAL, INTENT(INOUT), DIMENSION(KDLEN,NMXNVO) ::
     &      PRH2M,PU10M,PV10M,PT2M
      REAL, INTENT(INOUT), DIMENSION(KDLEN,0:NFLEVG ) ::
     &      PRESH
      REAL, INTENT(INOUT), DIMENSION(KDLEN,NFLEVG) ::
     &      PRESF ,PAPHI ,PUF ,PVF ,PTF ,PQF
      REAL, INTENT(INOUT), DIMENSION(KDLEN) ::
     &      PCPTGZ ,PCPTS ,PBN ,PBM ,PBH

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
        CALL ABOR1('ERROR PPOBSASAD: WRONG REQUESTED PARAMETER')
      ENDIF

!*    5.  AMBIGUOUS SCAT WINDS LOGARITMIC CORRECTION
!*       ZLLH=ICAO height of lowest model level. Truncated
!        in order to have agreement with earlier code (=32m)

      IF(LLAUV) THEN
        IF(IOBSTYPE.NE.NSCATT)
     &   CALL ABOR1('ERROR PPOBSASAD: AUV REQUIRES NSCATT')
        Z10=10.
        ZLLH=REAL(INT(STZ(NFLEVG)))
        DO J=1,ILEN
          ZLOGC=LOG(Z10/PZ0SC(J)) / LOG(ZLLH/PZ0SC(J))
          PUF(J,NFLEVG)=PUF(J,NFLEVG)+ZLOGC*PU10M(J,1)
          PVF(J,NFLEVG)=PVF(J,NFLEVG)+ZLOGC*PV10M(J,1)
        ENDDO
      ENDIF

!*    4.  ADJOINT OF 2 METER TEMPERATURE

      IF(LLT2) THEN
        IF(IOBSTYPE.NE.NSATEM .AND. .NOT.(LGOMT.AND.LGOMQ))
     &   CALL ABOR1('ERROR PPOBSASAD: T2 REQUIRES LGOMT AND LGOMQ')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.(LGSMT.AND.LGSMQ))
     &   CALL ABOR1('ERROR PPOBSASAD: T2 REQUIRES LGSMT AND LGSMQ')

        CALL PPT2MAD(KDLEN,1,ILEN,NFLEVG,
     &               PQF5(1,NFLEVG),PAPHI5(1,NFLEVG),
     &               PQF(1,NFLEVG),PAPHI(1,NFLEVG),
     &               PCPTGZ5,PCPTS5,
     &               PCPTGZ,PCPTS,
     &               PRI5,PBN5,PBH5,
     &               PBN,PBH,
     &               PT2M)
      ENDIF

!*    3.  ADJOINT OF 10 METER U-V COMPONENTS

      IF(LLU10) THEN
        IF(IOBSTYPE.NE.NSATEM .AND. .NOT.(LGOMU.AND.LGOMV))
     &   CALL ABOR1('ERROR PPOBSASAD: U10 REQUIRES LGOMU AND LGOMV')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.(LGSMU.AND.LGSMV))
     &   CALL ABOR1('ERROR PPOBSASAD: U10 REQUIRES LGSMU AND LGSMV')

        CALL PPUV10MAD(KDLEN,1,ILEN,NFLEVG,
     &                 PUF5(1,NFLEVG),PVF5(1,NFLEVG),PAPHI5(1,NFLEVG),
     &                 PUF(1,NFLEVG),PVF(1,NFLEVG),PAPHI(1,NFLEVG),
     &                 PRI5,PBN5,PBM5,
     &                 PBN,PBM,
     &                 PU10M,PV10M)
      ENDIF

!*    2.  ADJOINT OF 2 METER RELATIVITY HUMIDITY

      IF(LLH2) THEN
        IF(IOBSTYPE.NE.NSATEM .AND. .NOT.LGOMQ)
     &   CALL ABOR1('ERROR PPOBSASAD: H2 REQUIRES LGOMQ')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.LGSMQ)
     &   CALL ABOR1('ERROR PPOBSASAD: H2 REQUIRES LGSMQ')

        ZRHMAX=1.2
        ZRHMIN=-0.2
        CALL PPRH2MAD(KDLEN,1,ILEN,NFLEVG,ZRHMAX,ZRHMIN,
     &              PRESF5(1,NFLEVG),PQF5(1,NFLEVG),PTF5(1,NFLEVG),
     &              PRESF(1,NFLEVG),PQF(1,NFLEVG),PTF(1,NFLEVG),
     &              PRH2M5(1,NFLEVG),PES5(1,2),
     &              PRH2M)
      ENDIF

!     9.  RETURN

 9    CONTINUE
      RETURN
      END SUBROUTINE PPOBSASAD
