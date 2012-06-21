      SUBROUTINE PPOBSAS(CDPAR,KSET,KCOUNT,PZ0SC,
     &                  PRESH5,PRESF5,PUF5,PVF5,PTF5,PQF5,
     &                  PCPTGZ5,PCPTS5,PAPHI5,PES5,
     &                  PRI5,PBN5,PBM5,PBH5,
     &                  PRH2M,PU10M,PV10M,PT2M)

!**** PPOBSAS - POST-PROCESSING SURFACE VARIABLES

!     CARLA CARDINALI        ECMWF           92-18-03

!     PURPOSE
!     -------

!        FIND OUT AN EQUIVALENT MODEL PARAMETER FOR A GIVEN OBSERVED.

!**   INTERFACE
!     ---------

!     CALL PPOBSAS(CDPAR,KSET,KCOUNT,PZ0SC,
!    I             PRESH5,PRESF5,PUF5,PVF5,PTF5,PQF5,
!    I             PCPTGZ5,PCPTS5,PAPHI5,PES5,
!    I             PRI5,PBN5,PBM5,PBH5,
!    O             PRH2M,PU10M,PV10M,PT2M)

!     WHERE CDPAR   : PARAMETER FOR POST-PROCESSING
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

!        PPOBSAS IS CALLED FROM SURFACEO/TL/AD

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
!     E.Andersson 961015 : Add KCOUNT, useful in screening .OR. Scat
!     E.Andersson 971117 : GOM-variables more flexible

!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG
      USE YOMDIMO  , ONLY : NMXLEN
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET
      USE YOMLUN   , ONLY : NULERR
      USE YOMCMA   , ONLY : NMXNVO
      USE YOMSTA   , ONLY : STZ
      USE YOMMVO   , ONLY : LGOMU    ,LGOMV    ,LGOMT    ,LGOMQ    ,
     &            LGSMU    ,LGSMV    ,LGSMT    ,LGSMQ
      USE YOMCOCTP , ONLY : NSATEM    ,NSCATT

      IMPLICIT LOGICAL(L)
      CHARACTER*3 CDPAR
      INTEGER
     & KCOUNT  (NMXLEN           )
      REAL
     & PZ0SC   (NMXLEN           )
     & ,PRESH5  (NMXLEN,0:NFLEVG  ),PRESF5  (NMXLEN,  NFLEVG  )
     & ,PUF5    (NMXLEN,0:NFLEVG  ),PVF5    (NMXLEN,0:NFLEVG  )
     & ,PTF5    (NMXLEN,0:NFLEVG  ),PQF5    (NMXLEN,0:NFLEVG  )
     & ,PCPTGZ5 (NMXLEN           ),PRH2M   (NMXLEN,NMXNVO    )
     & ,PCPTS5  (NMXLEN           ),PU10M   (NMXLEN,NMXNVO    )
     & ,PAPHI5  (NMXLEN,  NFLEVG  ),PV10M   (NMXLEN,NMXNVO    )
     & ,PRI5    (NMXLEN           ),PT2M    (NMXLEN,NMXNVO    )
     & ,PBN5    (NMXLEN           )
     & ,PBM5    (NMXLEN           ),PBH5    (NMXLEN           )
     & ,PES5    (NMXLEN,2         )
!     ------------------------------------------------------------------

!*       1.       POST-PROCESSING
!                 ---------------
      ILEN=MLNSET(KSET)
      IMXCNT = MAXVAL(KCOUNT(1:ILEN))
      IF(IMXCNT.EQ.0) GOTO 2
      IOBSTYPE = MOD(MTYPOB(KSET),100)

!*          1.1   2M RELATIVE HUMIDITY

      IF(CDPAR.EQ.'H2')     THEN
        IF(IOBSTYPE.NE.NSATEM .AND. .NOT.LGOMQ)
     &   CALL ABOR1('ERROR PPOBSAS: H2 REQUIRES LGOMQ')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.LGSMQ)
     &   CALL ABOR1('ERROR PPOBSAS: H2 REQUIRES LGSMQ')

        ZRHMAX=1.2
        ZRHMIN=-0.2
        CALL PPRH2M(
     &              NMXLEN,1,ILEN,NFLEVG,ZRHMAX,ZRHMIN,
     &              PRESF5(1,NFLEVG),PQF5(1,NFLEVG),PTF5(1,NFLEVG),
     &              PES5(1,2),
     &              PRH2M)
        DO JOBS=1,ILEN
          IF(KCOUNT(JOBS).GT.1) THEN
            DO J=2,KCOUNT(JOBS)
              PRH2M(JOBS,J)=PRH2M(JOBS,1)
            ENDDO
          ENDIF
        ENDDO

!*          1.2  10M U-V COMPONENTS

      ELSEIF(CDPAR.EQ.'U10')     THEN
        IF(IOBSTYPE.NE.NSATEM .AND. .NOT.(LGOMU.AND.LGOMV))
     &   CALL ABOR1('ERROR PPOBSAS: U10 REQUIRES LGOMU AND LGOMV')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.(LGSMU.AND.LGSMV))
     &   CALL ABOR1('ERROR PPOBSAS: U10 REQUIRES LGSMU AND LGSMV')

        CALL PPUV10M(
     &               NMXLEN,1,ILEN,NFLEVG,
     &               PUF5(1,NFLEVG),PVF5(1,NFLEVG),PAPHI5(1,NFLEVG),
     &               PRI5,PBN5,PBM5,
     &               PU10M,PV10M)
        DO JOBS=1,ILEN
          IF(KCOUNT(JOBS).GT.1) THEN
            DO J=2,KCOUNT(JOBS)
              PU10M(JOBS,J)=PU10M(JOBS,1)
              PV10M(JOBS,J)=PV10M(JOBS,1)
            ENDDO
          ENDIF
        ENDDO

!*          1.4  2M TEMPERATURE

      ELSEIF(CDPAR.EQ.'T2')     THEN
        IF(IOBSTYPE.NE.NSATEM .AND. .NOT.(LGOMT.AND.LGOMQ))
     &   CALL ABOR1('ERROR PPOBSAS: T2 REQUIRES LGOMT AND LGOMQ')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.(LGSMT.AND.LGSMQ))
     &   CALL ABOR1('ERROR PPOBSAS: T2 REQUIRES LGSMT AND LGSMQ')

        CALL PPT2M(
     &             NMXLEN,1,ILEN,NFLEVG,
     &             PQF5(1,NFLEVG),PAPHI5(1,NFLEVG),
     &             PCPTGZ5,PCPTS5,
     &             PRI5,PBN5,PBH5,
     &             PT2M)
        DO JOBS=1,ILEN
          IF(KCOUNT(JOBS).GT.1) THEN
            DO J=2,KCOUNT(JOBS)
              PT2M(JOBS,J)=PT2M(JOBS,1)
            ENDDO
          ENDIF
        ENDDO

!*          1.5  AMBIGUOUS SCAT WINDS LOGARITMIC CORRECTION
!*               ZLLH=ICAO height of lowest model level. Truncated
!                in order to have agreement with earlier code (=32m)

      ELSEIF(CDPAR.EQ.'AUV') THEN
        IF(IOBSTYPE.NE.NSCATT)
     &   CALL ABOR1('ERROR PPOBSAS: AUV REQUIRES NSCATT')

        Z10=10.
        ZLLH=INT(STZ(NFLEVG))
        DO JOBS=1,ILEN
          ZLOGC=LOG(Z10/PZ0SC(JOBS)) / LOG(ZLLH/PZ0SC(JOBS))
          PU10M(JOBS,1)=ZLOGC*PUF5(JOBS,NFLEVG)
          PV10M(JOBS,1)=ZLOGC*PVF5(JOBS,NFLEVG)
          IF(KCOUNT(JOBS).EQ.2) THEN
            PU10M(JOBS,2)=PU10M(JOBS,1)
            PV10M(JOBS,2)=PV10M(JOBS,1)
          ENDIF
        ENDDO
        DO JOBS=1,ILEN
          IF(KCOUNT(JOBS).GT.2) THEN
            DO J=2,KCOUNT(JOBS)
              PU10M(JOBS,J)=PU10M(JOBS,1)
              PV10M(JOBS,J)=PV10M(JOBS,1)
            ENDDO
          ENDIF
        ENDDO

!*          1.6  UNKNOWN PARAMETER

      ELSE
        WRITE(NULERR,'('' *** REQUESTED PARAMETER='',A)') CDPAR
        CALL ABOR1('ERROR PPOBSAS: REQUESTED PARAMETER')
      ENDIF
!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------
 2    CONTINUE
      RETURN
      END SUBROUTINE PPOBSAS
