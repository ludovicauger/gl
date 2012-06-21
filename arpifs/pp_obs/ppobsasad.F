      SUBROUTINE PPOBSASAD(CDPAR,KSET,KCOUNT,PZ0SC,
     &                    PRESH,PRESF,PUF,PVF,PTF,PQF,
     &                    PCPTGZ,PCPTS,PAPHI,PBN,PBH,PBM,
     &                    PUPP,PVPP,PTPP,PHPP,
     &                    PRESH5,PRESF5,PUF5,PVF5,PTF5,PQF5,
     &                    PAPHI5,PCPTGZ5,PCPTS5,PRH25,PES5,
     &                    PRI5,PBN5,PBH5,PBM5)

!**** PPOBSASAD - ADJOINT OF POST-PROCESSING

!     CARLA CARDINALI          ECMWF           92-18-03

!     PURPOSE
!     -------

!        FIND OUT A GRADIENT WITH RESPECT TO POST-PROCESSED VALUES.

!**   INTERFACE
!     ---------

!     CALL PPOBSASAD(CDPAR,KSET,KCOUNT,PZ0SC,
!    O               PRESH,PRESF,PUF,PVF,PTF,PQF,
!    O               PCPTGZ,PCPTS,
!    I               PUPP,PVPP,PTPP,PHPP,
!    R               PRESH5,PRESF5,PUF5,PVF5,PTF5,PQF5,
!    R               PAPHI5,PCPTGZ5,PCPTS5,
!    R               PRI5,PBN5,PBH5,PBM5)
!     WHERE CDPAR   : POST-PROCESSING PARAMETER
!           KSET    : OBS. SET NUMBER
!           KCOUNT  : COUNTER OF DATA PER OBS
!           PZ0SC   : ROUGHNESS LENGHT COMPUTED FROM SCAT WIND SPEED
!           PRESH   : GRAD. WITH RESPECT TO HALF LEVELS
!           PRESF   : GRAD. WITH RESPECT TO FULL LEVELS
!           PUF     : GRAD. WITH RESPECT TO U (MODEL VALUES)
!           PVF     :            "          V       "
!           PTF     :            "          T       "
!           PQF     :            "          Q       "
!           PUPP    :            "          U (POST-PROCESSED)
!           PVPP    :            "          V        "
!           PTPP    :            "          T        "
!           PHPP    :            "          RH       "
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
      USE YOMCOCTP , ONLY : NSATEM    ,NSCATT

      IMPLICIT LOGICAL(L)
      CHARACTER*3 CDPAR
      INTEGER KCOUNT(NMXLEN)
      REAL
     & PZ0SC   (NMXLEN           )
     & ,PRESH5  (NMXLEN,0:NFLEVG  ),PRESF5  (NMXLEN,  NFLEVG  )
     & ,PUF5    (NMXLEN,0:NFLEVG  ),PVF5    (NMXLEN,0:NFLEVG  )
     & ,PTF5    (NMXLEN,0:NFLEVG  ),PQF5    (NMXLEN,0:NFLEVG  )
     & ,PAPHI5  (NMXLEN,NFLEVG    )
     & ,PCPTGZ5 (NMXLEN           ),PCPTS5  (NMXLEN           )
     & ,PRI5    (NMXLEN           ),PBM5    (NMXLEN           )
     & ,PBN5    (NMXLEN           ),PBH5    (NMXLEN           )
     & ,PRH25   (NMXLEN,NFLEVG    ),PES5    (NMXLEN,2         )
      REAL
     & PRESH   (NMXLEN,0:NFLEVG  ),PRESF   (NMXLEN,  NFLEVG  )
     & ,PUF     (NMXLEN,  NFLEVG  ),PVF     (NMXLEN,  NFLEVG  )
     & ,PTF     (NMXLEN,  NFLEVG  ),PQF     (NMXLEN,  NFLEVG  )
     & ,PUPP    (NMXLEN,  NMXNVO  ),PVPP    (NMXLEN,  NMXNVO  )
     & ,PTPP    (NMXLEN,  NMXNVO  ),PHPP    (NMXLEN,  NMXNVO  )
     & ,PCPTGZ  (NMXLEN           ),PCPTS   (NMXLEN           )
     & ,PAPHI   (NMXLEN,NFLEVG    )
     & ,PBN     (NMXLEN           ),PBH     (NMXLEN           )
     & ,PBM     (NMXLEN           )
!*
      ILEN=MLNSET(KSET)
      IMXCNT = MAXVAL(KCOUNT(1:ILEN))
      IF(IMXCNT.EQ.0) GOTO 2
      IOBSTYPE = MOD(MTYPOB(KSET),100)
!     ------------------------------------------------------------------

!*          1.5  AMBIGUOUS SCAT WINDS LOGARITMIC CORRECTION
!*               ZLLH=ICAO height of lowest model level. Truncated
!                in order to have agreement with earlier code (=32m)

      IF(CDPAR.EQ.'AUV') THEN
        IF(IOBSTYPE.NE.NSCATT)
     &   CALL ABOR1('ERROR PPOBSASAD: AUV REQUIRES NSCATT')
        Z10=10.
        ZLLH=REAL(INT(STZ(NFLEVG)))
        DO J=1,ILEN
          ZLOGC=LOG(Z10/PZ0SC(J)) / LOG(ZLLH/PZ0SC(J))
          PUF(J,NFLEVG)=PUF(J,NFLEVG)+ZLOGC*PUPP(J,1)
          PVF(J,NFLEVG)=PVF(J,NFLEVG)+ZLOGC*PVPP(J,1)
        ENDDO

!*          1.4 ADJOINT OF 2 METER TEMPERATURE

      ELSEIF(CDPAR.EQ.'T2') THEN
        IF(IOBSTYPE.NE.NSATEM .AND. .NOT.(LGOMT.AND.LGOMQ))
     &   CALL ABOR1('ERROR PPOBSASAD: T2 REQUIRES LGOMT AND LGOMQ')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.(LGSMT.AND.LGSMQ))
     &   CALL ABOR1('ERROR PPOBSASAD: T2 REQUIRES LGSMT AND LGSMQ')

        CALL PPT2MAD(
     &                 NMXLEN,1,ILEN,NFLEVG,
     &                 PQF5(1,NFLEVG),PAPHI5(1,NFLEVG),
     &                 PQF(1,NFLEVG),PAPHI(1,NFLEVG),
     &                 PCPTGZ5,PCPTS5,
     &                 PCPTGZ,PCPTS,
     &                 PRI5,PBN5,PBH5,
     &                 PBN,PBH,
     &                 PTPP)

!*          1.2 ADJOINT OF 10 METER U-V COMPONENTS

      ELSEIF(CDPAR.EQ.'U10') THEN
        IF(IOBSTYPE.NE.NSATEM .AND. .NOT.(LGOMU.AND.LGOMV))
     &   CALL ABOR1('ERROR PPOBSASAD: U10 REQUIRES LGOMU AND LGOMV')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.(LGSMU.AND.LGSMV))
     &   CALL ABOR1('ERROR PPOBSASAD: U10 REQUIRES LGSMU AND LGSMV')

        CALL PPUV10MAD(
     &                 NMXLEN,1,ILEN,NFLEVG,
     &                 PUF5(1,NFLEVG),PVF5(1,NFLEVG),PAPHI5(1,NFLEVG),
     &                 PUF(1,NFLEVG),PVF(1,NFLEVG),PAPHI(1,NFLEVG),
     &                 PRI5,PBN5,PBM5,
     &                 PBN,PBM,
     &                 PUPP,PVPP)

!*          1.1 ADJOINT OF 2 METER RELATIVITY HUMIDITY

      ELSEIF(CDPAR.EQ.'H2')     THEN
        IF(IOBSTYPE.NE.NSATEM .AND. .NOT.LGOMQ)
     &   CALL ABOR1('ERROR PPOBSASAD: H2 REQUIRES LGOMQ')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.LGSMQ)
     &   CALL ABOR1('ERROR PPOBSASAD: H2 REQUIRES LGSMQ')

        ZRHMAX=1.2
        ZRHMIN=-0.2
        CALL PPRH2MAD(NMXLEN,1,ILEN,NFLEVG,ZRHMAX,ZRHMIN,
     &              PRESF5(1,NFLEVG),PQF5(1,NFLEVG),PTF5(1,NFLEVG),
     &              PRESF(1,NFLEVG),PQF(1,NFLEVG),PTF(1,NFLEVG),
     &              PRH25(1,NFLEVG),PES5(1,2),
     &              PHPP)

!*          1.7   UNKNOWN PARAMETER

      ELSE
        WRITE(NULERR,'('' *** REQUESTED PARAMETER='',A)') CDPAR
        CALL ABOR1('ERROR PPOBSASAD: REQUESTED PARAMETER')
      ENDIF
!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------
 2    CONTINUE
      RETURN
      END SUBROUTINE PPOBSASAD
