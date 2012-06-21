      SUBROUTINE PPOBSASAD(CDPAR,KSET,PZ0SC,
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

!     CALL PPOBSASAD(CDPAR,KSET,PZ0SC,
!    O               PRESH,PRESF,PUF,PVF,PTF,PQF,
!    O               PCPTGZ,PCPTS,
!    I               PUPP,PVPP,PTPP,PHPP,
!    R               PRESH5,PRESF5,PUF5,PVF5,PTF5,PQF5,
!    R               PAPHI5,PCPTGZ5,PCPTS5,
!    R               PRI5,PBN5,PBH5,PBM5)
!     WHERE CDPAR   : POST-PROCESSING PARAMETER
!           KSET    : OBS. SET NUMBER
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
!        L. Isaksen : 96-02-20  NFLEV --> NFLEVG


!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG
      USE YOMDIMO  , ONLY : NMXLEN
      USE YOMCST   , ONLY : R
      USE YOMOBSET , ONLY : MLNSET
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCMA   , ONLY : NMXNVO
      USE YOMSTA   , ONLY : STZ

      IMPLICIT LOGICAL(L)
      CHARACTER
     & CDPAR*(*)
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
      IN=MLNSET(KSET)
!     ------------------------------------------------------------------

!*          1.5  AMBIGUOUS SCAT WINDS LOGARITMIC CORRECTION
!*               ZLLH=ICAO height of lowest model level. Truncated
!                in order to have agreement with earlier code (=32m)

      IF(CDPAR.EQ.'AUV') THEN
        Z10=10.
        ZLLH=REAL(INT(STZ(NFLEVG)))
        DO J=1,IN
          ZLOGC=LOG(Z10/PZ0SC(J)) / LOG(ZLLH/PZ0SC(J))
          PUF(J,NFLEVG)=PUF(J,NFLEVG)+ZLOGC*PUPP(J,1)
          PVF(J,NFLEVG)=PVF(J,NFLEVG)+ZLOGC*PVPP(J,1)
        ENDDO

!*          1.4 ADJOINT OF 2 METER TEMPERATURE

      ELSEIF(CDPAR.EQ.'T2') THEN
        CALL PPT2MAD(
     &                 NMXLEN,1,IN,NFLEVG,
     &                 PQF5(1,NFLEVG),PAPHI5(1,NFLEVG),
     &                 PQF(1,NFLEVG),PAPHI(1,NFLEVG),
     &                 PCPTGZ5,PCPTS5,
     &                 PCPTGZ,PCPTS,
     &                 PRI5,PBN5,PBH5,
     &                 PBN,PBH,
     &                 PTPP)

!*          1.2 ADJOINT OF 10 METER U-V COMPONENTS

      ELSEIF(CDPAR.EQ.'U10') THEN
        CALL PPUV10MAD(
     &                 NMXLEN,1,IN,NFLEVG,
     &                 PUF5(1,NFLEVG),PVF5(1,NFLEVG),PAPHI5(1,NFLEVG),
     &                 PUF(1,NFLEVG),PVF(1,NFLEVG),PAPHI(1,NFLEVG),
     &                 PRI5,PBN5,PBM5,
     &                 PBN,PBM,
     &                 PUPP,PVPP)

!*          1.1 ADJOINT OF 2 METER RELATIVITY HUMIDITY

      ELSEIF(CDPAR.EQ.'H2')     THEN
        ZRHMAX=1.2
        ZRHMIN=-0.2
        CALL PPRH2MAD(NMXLEN,1,IN,NFLEVG,ZRHMAX,ZRHMIN,
     &              PRESF5(1,NFLEVG),PQF5(1,NFLEVG),PTF5(1,NFLEVG),
     &              PRESF(1,NFLEVG),PQF(1,NFLEVG),PTF(1,NFLEVG),
     &              PRH25(1,NFLEVG),PES5(1,2),
     &              PHPP)

!*          1.7   UNKNOWN PARAMETER

      ELSE
        WRITE(NULOUT,'('' *** ERROR IN PPOBSAAD'')')
        WRITE(NULOUT,'('' *** REQUESTED PARAMETER='',A)') CDPAR
        CALL ENDRUN
      ENDIF
!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------

      RETURN
      END SUBROUTINE PPOBSASAD


