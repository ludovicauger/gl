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

!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG
      USE YOMDIMO  , ONLY : NMXLEN
      USE YOMOBSET , ONLY : MLNSET
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCMA   , ONLY : NMXNVO
      USE YOMSTA   , ONLY : STZ

      IMPLICIT LOGICAL(L)
      CHARACTER
     & CDPAR*(*)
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
      IN=MLNSET(KSET)

!*          1.1   2M RELATIVE HUMIDITY

      IF(CDPAR.EQ.'H2')     THEN
        ZRHMAX=1.2
        ZRHMIN=-0.2
        CALL PPRH2M(
     &              NMXLEN,1,IN,NFLEVG,ZRHMAX,ZRHMIN,
     &              PRESF5(1,NFLEVG),PQF5(1,NFLEVG),PTF5(1,NFLEVG),
     &              PES5(1,2),
     &              PRH2M)
        DO JOBS=1,IN
          IF(KCOUNT(JOBS).GT.1) THEN
            DO J=2,KCOUNT(JOBS)
              PRH2M(JOBS,J)=PRH2M(JOBS,1)
            ENDDO
          ENDIF
        ENDDO

!*          1.2  10M U-V COMPONENTS

      ELSEIF(CDPAR.EQ.'U10')     THEN
        CALL PPUV10M(
     &               NMXLEN,1,IN,NFLEVG,
     &               PUF5(1,NFLEVG),PVF5(1,NFLEVG),PAPHI5(1,NFLEVG),
     &               PRI5,PBN5,PBM5,
     &               PU10M,PV10M)
        DO JOBS=1,IN
          IF(KCOUNT(JOBS).GT.1) THEN
            DO J=2,KCOUNT(JOBS)
              PU10M(JOBS,J)=PU10M(JOBS,1)
              PV10M(JOBS,J)=PV10M(JOBS,1)
            ENDDO
          ENDIF
        ENDDO

!*          1.4  2M TEMPERATURE

      ELSEIF(CDPAR.EQ.'T2')     THEN
        CALL PPT2M(
     &             NMXLEN,1,IN,NFLEVG,
     &             PQF5(1,NFLEVG),PAPHI5(1,NFLEVG),
     &             PCPTGZ5,PCPTS5,
     &             PRI5,PBN5,PBH5,
     &             PT2M)
        DO JOBS=1,IN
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
        Z10=10.
        ZLLH=INT(STZ(NFLEVG))
        DO JOBS=1,IN
          ZLOGC=LOG(Z10/PZ0SC(JOBS)) / LOG(ZLLH/PZ0SC(JOBS))
          PU10M(JOBS,1)=ZLOGC*PUF5(JOBS,NFLEVG)
          PV10M(JOBS,1)=ZLOGC*PVF5(JOBS,NFLEVG)
          IF(KCOUNT(JOBS).EQ.2) THEN
            PU10M(JOBS,2)=PU10M(JOBS,1)
            PV10M(JOBS,2)=PV10M(JOBS,1)
          ENDIF
        ENDDO
        DO JOBS=1,IN
          IF(KCOUNT(JOBS).GT.2) THEN
            DO J=2,KCOUNT(JOBS)
              PU10M(JOBS,J)=PU10M(JOBS,1)
              PV10M(JOBS,J)=PV10M(JOBS,1)
            ENDDO
          ENDIF
        ENDDO

!*          2.   UNKNOWN PARAMETER

      ELSE
        WRITE(NULOUT,'('' *** ERROR IN PPOBSA'')')
        WRITE(NULOUT,'('' *** REQUESTED PARAMETER='',A)') CDPAR
        CALL ENDRUN
      ENDIF
!*
!     ------------------------------------------------------------------

!        3.       RETURN
!                 ------

      RETURN
      END SUBROUTINE PPOBSAS
