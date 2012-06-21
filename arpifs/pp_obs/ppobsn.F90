SUBROUTINE PPOBSN(KDLEN,CDPAR,KSET,PALTI,POROG,&
                  &PRESH5,PRESF5,PUF5,PVF5,PTF5,PQF5,&
                  &PUPP,PVPP,PTPP,PHPP,PTSPP)
!****-------------------------------------------------------------------
!****   PPOBSN : CANARI SURFACE POST-PROCESSING FOR SNOW
!****   ------
!****   AUTHOR :      B. URBAN 97-02-20
!****-------------------------------------------------------------------
!***  PURPOSE : FIND OUT AN EQUIVALENT MODEL PARAMETER FOR A GIVEN OBSER
!***  -------
!**   INTERFACE
!**   ---------
!**   CALL PPOBSN(KDLEN,CDPAR,KSET,PALTI,POROG,
!**  &            PRESH5,PRESF5,PUF5,PVF5,PTF5,PQF5,
!**  &            PUPP,PVPP,PTPP,PHPP,PTSPP)

!     WHERE KDLEN  : FIRST DIMENSION OF THE MODEL ARRAYS
!           CDPAR  : PARAMETER FOR POST-PROCESSING
!           KSET   : OBS. SET NUMBER
!           PALTI  : OBS. ALTITUDE
!           POROG  : MODEL OROGRAPHY
!           PRESH5 : HALF LEVEL PRESSURES
!           PRESF5 : FULL LEVEL PRESSURES
!           PUF5   : U AT MODEL FULL LEVELS
!           PVF5   : V AT MODEL FULL LEVELS
!           PTF5   : T AT MODEL FULL LEVELS
!           PQF5   : Q AT MODEL FULL LEVELS
!           PUPP   : U (POST-PROCESSED)
!           PVPP   : V        "
!           PTPP   : T        "
!           PTSPP  : TS       "
!           PHPP   : for snow height, snow
!                    precipitation and rain precipitation

!     PPOBSN IS CALLED FOR SYNOP FROM SURFACEO

!**   METHOD :  TAKES INTO ACCOUNT THE DIFFERENCE BETWEEN REAL SURFACE
!     ------    AND MODEL SURFACE

!**   EXTERNALS : NONE
!     ---------
!     MODIFIED :
!     --------
!****-------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG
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


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDLEN
INTEGER_M :: KSET




CHARACTER*3 CDPAR

REAL_B :: PRESH5  (KDLEN,0:NFLEVG ),PRESF5  (KDLEN,  NFLEVG )
REAL_B :: PUF5    (KDLEN,0:NFLEVG ),PVF5    (KDLEN,0:NFLEVG )
REAL_B :: PTF5    (KDLEN,0:NFLEVG ),PQF5    (KDLEN,0:NFLEVG )
REAL_B :: PUPP    (KDLEN,  NMXNVO ),PVPP    (KDLEN,  NMXNVO )
REAL_B :: PTPP    (KDLEN,  NMXNVO ),PHPP    (KDLEN,  NMXNVO )
REAL_B :: PALTI   (KDLEN          ),POROG   (KDLEN          )
REAL_B :: PTSPP   (KDLEN,  NMXNVO )

!     ZSNS    : HAUTEUR DE NEIGE.
!     ZRRRR   : PRECIPITATIONS LIQUIDES
!     ZRRSN   : PRECIPITATIONS NEIGEUSES
!     ZCCLITS : CLIMATOLOGIE DE TEMPERATURE DE SURFACE
!     ZCCLISN : CLIMATOLOGIE DE NEIGE

REAL_B :: ZSNS(KDLEN)
REAL_B :: ZRRSN(KDLEN),        ZRRRR(KDLEN)
REAL_B :: ZCCLITS(KDLEN),      ZCCLISN(KDLEN)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IABNOB, ILEN, IPOSM, IST, JROF

!     LOCAL REAL SCALARS
REAL_B :: ZDTDP, ZDTDZ, ZTCLIMA, ZTOBS


!**---------------------------------------------------------------------
!**  1.  REMPLISSAGE DES TABLEAUX LOCAUX
!**      -------------------------------

IST = 1
ILEN = MLNSET(KSET)
DO JROF = IST , ILEN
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

DO JROF = IST , ILEN

  IF (CDPAR == 'SN')     THEN
    IF (LCLIM) THEN

!  Calcul gradient de temperature pres de la surface
!  On suppose que le modele a bien 3 niveaux au moins...

      ZDTDP = (PTF5(JROF,NFLEVG) - PTF5(JROF,NFLEVG-2))&
       &/ (PRESF5(JROF,NFLEVG) - PRESF5(JROF,NFLEVG-2))
      IF (NLOSP == 0) THEN
        ZDTDZ = -ZDTDP*RG/RD/PTF5(JROF,NFLEVG-1)
      ELSE
        ZDTDZ = -ZDTDP*PRESF5(JROF,NFLEVG-1)*RG/RD/PTF5(JROF,NFLEVG-1)
      ENDIF

!  Calcul temperature a l'altitude obs

      ZTOBS = PTF5(JROF,NFLEVG)+ ZDTDZ*(PALTI(JROF)-POROG(JROF)/RG)

!  On calcule ici la valeur climatologique de la hauteur de neige au
!  point d'observation.
      ZTCLIMA = ZCCLITS(JROF)+ RDTDZ1*(PALTI(JROF)-POROG(JROF)/RG)

      PHPP(JROF,1) = _HALF_ * MAX(_ZERO_, RTT + 3.0_JPRB - ZTCLIMA)&
       &+ (ZSNS(JROF) - ZCCLISN(JROF)) *&
       &MAX(_ZERO_, RTT + 3.0_JPRB - ZTOBS) / 3.0_JPRB
    ELSE
      PHPP(JROF,1) = ZSNS(JROF)
    ENDIF
  ELSEIF (CDPAR == 'RR')     THEN

!  ZRRRR est le flux de precipitations non-neigeuses cumulees sur la meme
!  duree que l'observation

    PHPP(JROF,1) = ZRRRR(JROF)

  ELSEIF (CDPAR == 'R*')     THEN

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
