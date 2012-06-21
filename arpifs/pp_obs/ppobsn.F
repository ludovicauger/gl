      SUBROUTINE PPOBSN(CDPAR,KSET,PALTI,POROG,
     &                  PRESH5,PRESF5,PUF5,PVF5,PTF5,PQF5,
     &                  PUPP,PVPP,PTPP,PHPP,PTSPP)
!****-------------------------------------------------------------------
!**** DK PPOBSN : CANARI SURFACE POST-PROCESSING FOR SNOW 
!****    ------
!****  AUTHOR :      B. URBAN 97-02-20
!****-------------------------------------------------------------------
!***  PURPOSE : FIND OUT AN EQUIVALENT MODEL PARAMETER FOR A GIVEN OBSER
!***  -------
!**   INTERFACE
!**   ---------
!**   CALL PPOBSN(CDPAR,KSET,PALTI,POROG,
!**  s            PRESH5,PRESF5,PUF5,PVF5,PTF5,PQF5,
!**  s            PUPP,PVPP,PTPP,PHPP,PTSPP)

!     WHERE CDPAR   : PARAMETER FOR POST-PROCESSING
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
!           PHPP    : for snow height, snow
!                     precipitation and rain precipitation

!     PPOBSN IS CALLED FOR SYNOP FROM SURFACEO

!**   METHOD :  TAKES INTO ACCOUNT THE DIFFERENCE BETWEEN REAL SURFACE
!     ------    AND MODEL SURFACE

!**   EXTERNALS : NONE
!     ---------
!     MODIFIED :
!     --------
!****-------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG
      USE YOMDIMO  , ONLY : NMXLEN
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCST   , ONLY : RG       ,R        ,RD       ,RTT
      USE YOMSTA   , ONLY : RDTDZ1
      USE YOMMVO   , ONLY : GOSSN
      USE YOMOBA   , ONLY : MAPOMM
      USE YOMOBSET , ONLY : MLNSET   ,MABNOB
      USE YOMCTOBS , ONLY : ECPRWA   ,ECPRSN   ,ECCLITS  ,ECCLISN
      USE YOMDYN   , ONLY : NLOSP
      USE YOMCMA   , ONLY : NMXNVO
      USE QACLIM   , ONLY : LCLIM

      IMPLICIT LOGICAL (L)


      CHARACTER  CDPAR*(*)

      REAL PRESH5  (NMXLEN,0:NFLEVG ),PRESF5  (NMXLEN,  NFLEVG )
      REAL PUF5    (NMXLEN,0:NFLEVG ),PVF5    (NMXLEN,0:NFLEVG )
      REAL PTF5    (NMXLEN,0:NFLEVG ),PQF5    (NMXLEN,0:NFLEVG )
      REAL PUPP    (NMXLEN,  NMXNVO ),PVPP    (NMXLEN,  NMXNVO )
      REAL PTPP    (NMXLEN,  NMXNVO ),PHPP    (NMXLEN,  NMXNVO )
      REAL PALTI   (NMXLEN          ),POROG   (NMXLEN          )
      REAL PTSPP   (NMXLEN,  NMXNVO )

!     ZSNS    : HAUTEUR DE NEIGE.
!     ZRRRR   : PRECIPITATIONS LIQUIDES
!     ZRRSN   : PRECIPITATIONS NEIGEUSES
!     ZCCLITS : CLIMATOLOGIE DE TEMPERATURE DE SURFACE
!     ZCCLISN : CLIMATOLOGIE DE NEIGE

      REAL ZSNS(NMXLEN)
      REAL ZRRSN(NMXLEN),        ZRRRR(NMXLEN)
      REAL ZCCLITS(NMXLEN),      ZCCLISN(NMXLEN)

!**---------------------------------------------------------------------
!**  1.  REMPLISSAGE DES TABLEAUX LOCAUX
!**      -------------------------------
!**

      IST = 1
      IEND = MLNSET(KSET)
      DO JROF = IST , IEND
        IABNOB = MABNOB(JROF,KSET)
        IPOSM = MAPOMM(IABNOB)
        ZSNS(JROF)= GOSSN(IPOSM)
        ZRRRR(JROF) = ECPRWA(IABNOB)
        ZRRSN(JROF) = ECPRSN(IABNOB)
        ZCCLITS(JROF) = ECCLITS(IABNOB)
        ZCCLISN(JROF) = ECCLISN(IABNOB)
      ENDDO

!**---------------------------------------------------------------------
!**  - 2 - ANALYSE PROPREMENT DITE.
!**        -----------------------
!**

      DO JROF = IST , IEND

        IF (CDPAR.EQ.'SN')     THEN
          IF (LCLIM) THEN

!  Calcul gradient de temperature pres de la surface
!  On suppose que le modele a bien 3 niveaux au moins...

            ZDTDP = (PTF5(JROF,NFLEVG) - PTF5(JROF,NFLEVG-2))
     &       / (PRESF5(JROF,NFLEVG) - PRESF5(JROF,NFLEVG-2))
            IF (NLOSP.EQ.0) THEN
              ZDTDZ = -ZDTDP*RG/RD/PTF5(JROF,NFLEVG-1)
            ELSE
              ZDTDZ = -ZDTDP*PRESF5(JROF,NFLEVG-1)*RG/RD/
     &         PTF5(JROF,NFLEVG-1)
            ENDIF

!  Calcul temperature a l'altitude obs

            ZTOBS = PTF5(JROF,NFLEVG)
     &       + ZDTDZ*(PALTI(JROF)-POROG(JROF)/RG)

!  On calcule ici la valeur climatologique de la hauteur de neige au
!  point d'observation. 
            ZTCLIMA = ZCCLITS(JROF)
     &       + RDTDZ1*(PALTI(JROF)-POROG(JROF)/RG)

            PHPP(JROF,1) = 0.5 * MAX(0., RTT + 3.0 - ZTCLIMA)
     &       + (ZSNS(JROF) - ZCCLISN(JROF)) *
     &       MAX(0., RTT + 3.0 - ZTOBS) / 3.0
          ELSE
            PHPP(JROF,1) = ZSNS(JROF)
          ENDIF
        ELSEIF (CDPAR.EQ.'RR')     THEN

!  ZRRRR est le flux de precipitations non-neigeuses cumulees sur la meme
!  duree que l'observation

          PHPP(JROF,1) = ZRRRR(JROF)

        ELSEIF (CDPAR.EQ.'R*')     THEN

!  ZRRSN est le flux de precipitations neigeuses cumulees sur la meme
!  duree que l'observation

          PHPP(JROF,1) = ZRRSN(JROF)
        ELSE
          WRITE(NULOUT,'('' *** ERROR IN PPOBSN'')')
          WRITE(NULOUT,'('' *** REQUESTED PARAMETER='',A)') CDPAR
        ENDIF

      ENDDO

!**---------------------------------------------------------------------
      RETURN
      END SUBROUTINE PPOBSN
