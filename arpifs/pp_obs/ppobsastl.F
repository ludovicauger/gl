      SUBROUTINE PPOBSASTL (CDPAR,KSET,KCOUNT,PZ0SC,
     &                      PRESH,PRESF,PUF,PVF,PTF,PQF,
     &                      PCPTGZ,PCPTS,PAPHI,PES,
     &                      PRI,PBN,PBM,PBH,
     &                      PRH2M,PU10M,PV10M,PT2M,
     &                      PRESH5,PRESF5,PUF5,PVF5,PTF5,PQF5,
     &                      PCPTGZ5,PCPTS5,PAPHI5,PES5,
     &                      PRI5,PBN5,PBM5,PBH5,PRH2M5)

!**** PPOBSAS - POST-PROCESSING SURFACE VARIABLES

!     CARLA CARDINALI        ECMWF           92-18-03
!     (Tangent linear version: Mike Fisher *ECMWF*)

!     PURPOSE
!     -------

!        FIND OUT AN EQUIVALENT MODEL PARAMETER FOR A GIVEN OBSERVED.

!**   INTERFACE
!     ---------

!     SUBROUTINE PPOBSASTL (CDPAR,KSET,KCOUNT,PZ0SC,
!    I                      PRESH,PRESF,PUF,PVF,PTF,PQF,
!    I                      PCPTGZ,PCPTS,PAPHI,PES,
!    I                      PRI,PBN,PBM,PBH,
!    O                      PRH2M,PU10M,PV10M,PT2M,
!    R                      PRESH5,PRESF5,PUF5,PVF5,PTF5,PQF5,
!    R                      PCPTGZ5,PCPTS5,PAPHI5,PES5,
!    R                      PRI5,PBN5,PBM5,PBH5)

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

!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG
      USE YOMDIMO  , ONLY : NMXLEN
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET
      USE YOMLUN   , ONLY : NULERR
      USE YOMCMA   , ONLY : NMXNVO
      USE YOMSTA   , ONLY : STZ
      USE YOMMVO   , ONLY :
     &            LGOMU    ,LGOMV    ,LGOMT    ,LGOMQ    ,
     &            LGSMU    ,LGSMV    ,LGSMT    ,LGSMQ
      USE YOMCOCTP , ONLY : NSATEM   ,NSCATT

      IMPLICIT LOGICAL(L)
      CHARACTER*3 CDPAR
      INTEGER KCOUNT(NMXLEN)
      REAL
     & PZ0SC   (NMXLEN           )
     & ,PRESH5  (NMXLEN,0:NFLEVG  ),PRESF5  (NMXLEN,  NFLEVG  )
     & ,PUF5    (NMXLEN,0:NFLEVG  ),PVF5    (NMXLEN,0:NFLEVG  )
     & ,PTF5    (NMXLEN,0:NFLEVG  ),PQF5    (NMXLEN,0:NFLEVG  )
     & ,PCPTGZ5 (NMXLEN           ),PRH2M5  (NMXLEN,NMXNVO    )
     & ,PCPTS5  (NMXLEN           )
     & ,PAPHI5  (NMXLEN,  NFLEVG  )
     & ,PRI5    (NMXLEN           )
     & ,PBN5    (NMXLEN           )
     & ,PBM5    (NMXLEN           ),PBH5    (NMXLEN           )
     & ,PES5    (NMXLEN,2         )
      REAL
     & PRESH  (NMXLEN,0:NFLEVG  ),PRESF  (NMXLEN,  NFLEVG  )
     & ,PUF    (NMXLEN,  NFLEVG  ),PVF    (NMXLEN,  NFLEVG  )
     & ,PTF    (NMXLEN,  NFLEVG  ),PQF    (NMXLEN,  NFLEVG  )
     & ,PCPTGZ (NMXLEN           ),PRH2M  (NMXLEN,NMXNVO    )
     & ,PCPTS  (NMXLEN           ),PU10M   (NMXLEN,NMXNVO   )
     & ,PAPHI  (NMXLEN,  NFLEVG  ),PV10M   (NMXLEN,NMXNVO   )
     & ,PRI    (NMXLEN           ),PT2M    (NMXLEN,NMXNVO   )
     & ,PBN    (NMXLEN           )
     & ,PBM    (NMXLEN           ),PBH    (NMXLEN           )
     & ,PES    (NMXLEN,2         )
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
     &   CALL ABOR1('ERROR PPOBSASTL: H2 REQUIRES LGOMQ')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.LGSMQ)
     &   CALL ABOR1('ERROR PPOBSASTL: H2 REQUIRES LGSMQ')

        ZRHMAX=1.2
        ZRHMIN=-0.2
        CALL PPRH2MTL (
     &   NMXLEN,1,ILEN,NFLEVG,ZRHMAX,ZRHMIN,
     &   PRESF5(1,NFLEVG),PQF5(1,NFLEVG),PTF5(1,NFLEVG),
     &   PRESF(1,NFLEVG),PQF(1,NFLEVG),PTF(1,NFLEVG),
     &   PRH2M5,PES5(1,2),
     &   PRH2M)

!*          1.2  10M U-V COMPONENTS

      ELSEIF(CDPAR.EQ.'U10')     THEN
        IF(IOBSTYPE.NE.NSATEM .AND. .NOT.(LGOMU.AND.LGOMV))
     &   CALL ABOR1('ERROR PPOBSASTL: U10 REQUIRES LGOMU AND LGOMV')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.(LGSMU.AND.LGSMV))
     &   CALL ABOR1('ERROR PPOBSASTL: U10 REQUIRES LGSMU AND LGSMV')

        CALL PPUV10MTL (
     &   NMXLEN,1,ILEN,NFLEVG,
     &   PUF5(1,NFLEVG),PVF5(1,NFLEVG),PAPHI5(1,NFLEVG),
     &   PUF(1,NFLEVG),PVF(1,NFLEVG),PAPHI(1,NFLEVG),
     &   PRI5,PBN5,PBM5,
     &   PBN,PBM,
     &   PU10M,PV10M)

!*          1.4  2M TEMPERATURE

      ELSEIF(CDPAR.EQ.'T2')     THEN
        IF(IOBSTYPE.NE.NSATEM .AND. .NOT.(LGOMT.AND.LGOMQ))
     &   CALL ABOR1('ERROR PPOBSASTL: T2 REQUIRES LGOMT AND LGOMQ')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.(LGSMT.AND.LGSMQ))
     &   CALL ABOR1('ERROR PPOBSASTL: T2 REQUIRES LGSMT AND LGSMQ')

        CALL PPT2MTL (
     &   NMXLEN,1,ILEN,NFLEVG,
     &   PQF5(1,NFLEVG),PAPHI5(1,NFLEVG),
     &   PQF(1,NFLEVG),PAPHI(1,NFLEVG),
     &   PCPTGZ5,PCPTS5,
     &   PCPTGZ,PCPTS,
     &   PRI5,PBN5,PBH5,
     &   PBN,PBH,
     &   PT2M)

!*          1.5  AMBIGUOUS SCAT WINDS - TL LOGARITMIC CORRECTION
!*               ZLLH=ICAO height of lowest model level. Truncated
!                in order to have agreement with earlier code (=32m)

      ELSEIF(CDPAR.EQ.'AUV') THEN
        IF(IOBSTYPE.NE.NSCATT)
     &   CALL ABOR1('ERROR PPOBSASTL: AUV REQUIRES NSCATT')

        Z10=10.
        ZLLH=REAL(INT(STZ(NFLEVG)))
        DO J=1,ILEN
          ZLOGC=LOG(Z10/PZ0SC(J)) / LOG(ZLLH/PZ0SC(J))
          PU10M(J,1)=ZLOGC*PUF(J,NFLEVG)
          PV10M(J,1)=ZLOGC*PVF(J,NFLEVG)
        ENDDO

!*          1.6  UNKNOWN PARAMETER

      ELSE
        WRITE(NULERR,'('' *** REQUESTED PARAMETER='',A)') CDPAR
        CALL ABOR1('ERROR PPOBSASTL: REQUESTED PARAMETER')
      ENDIF
!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------
 2    CONTINUE
      RETURN
      END SUBROUTINE PPOBSASTL
