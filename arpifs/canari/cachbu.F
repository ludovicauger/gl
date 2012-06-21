      SUBROUTINE CACHBU( PLAT , PLON , PDIST , KNUMB , KLNBB )
!****--------------------------------------------------------------------------
!****  DK CACHBU : Calcul des numeros des boites contenues dans un
!****     ------   cercle de rayon PDIST, centre en PLAT et PLON.
!****
!****   Auteur :      VC 08/92
!****--------------------------------------------------------------------------
!*** Arguments d'entree :
!*** ------------------
!***   PLAT   : latitude du point en radians
!***   PLON   : longitude du point en radians
!***   PDIST  : rayon du cercle centre en PLAT et PLON
!***
!*** Arguments de sortie :
!*** -------------------
!***   KNUMB  : numeros des boites selectionnees
!***   KLNBB  : nombre effectif de boites selectionnees
!***
!*** Sous-programme amont : CASGRA
!*** --------------------
!*** Sous-programmes aval :
!*** --------------------
!*** COMMON utilises : YOMCST - QACTES - QAPABO - QALOLA - QADITS
!*** ---------------
!*** Algorithme :
!*** ----------
!***---------------------------------------------------------------------------


      USE YOMCST   , ONLY : RPI      ,RA
      USE QAPABO   , ONLY : JPBNLA   ,JPBNLO   ,JPBNBT   ,JPBNBU
      USE QALOLA   , ONLY : RLAB     ,RLOB


      INTEGER KLNBB
      REAL    PLAT, PLON, PDIST
      INTEGER KNUMB(JPBNBT)

      INTEGER ILA, ILO, ILAD, ILAF, ILOD, ILOF
      REAL    ZDLAT, ZDLON, ZDISLA, ZLABO, ZDISLO, ZLOBO, ZDLALO
      INTEGER JBO, JLA, JLO

#include "qadits.h"

!**----------------------------------------------------------------------------
!**  - 1 - Determination des boites distantes de moins de PDIST de (PLAT,PLON)
!**        -------------------------------------------------------------------
!**

      ZDLAT  = REAL(JPBNLA) / RPI
      ZDLON  = REAL(JPBNLO) / RPI * 0.5
      ZDISLA = PDIST / RA
      ILA    = JPBNLA/2 - NINT((PLAT         ) * ZDLAT - 0.5)
      ILO    = 1 + NINT(PLON * ZDLON - 0.5)
      ILAD   = JPBNLA/2 - NINT((PLAT + ZDISLA) * ZDLAT - 0.5)
      ILAF   = JPBNLA/2 - NINT((PLAT - ZDISLA) * ZDLAT - 0.5)

! si on va au dessus d'un pole ...

      IF (ILAD .LE. 1) THEN
        KLNBB = 1 + (1-ILAD) * JPBNLO
        DO JBO = 1 , KLNBB
          KNUMB(JBO) = JBO
        ENDDO
        ILAD = 2 + (1-ILAD)
      ELSEIF (ILAF .GE. JPBNLA) THEN
        KLNBB = 1 + (ILAF-JPBNLA) * JPBNLO
        DO JBO = 1 , KLNBB
          KNUMB(JBO) = JPBNBU - JBO
        ENDDO
        ILAF = JPBNLA - 1 - (ILAF-JPBNLA)
      ELSE
        KLNBB = 0
      ENDIF

! maintenant on travaille par latitudes non polaires [2,JPBNLA-1]

      DO JLA = ILAD , ILAF

! prise du coin le plus pres de (PLAT,PLON) en latitude

        IF (JLA .LT. ILA) THEN
          ZLABO = RLAB(JLA+1)
        ELSEIF (JLA .GT. ILA) THEN
          ZLABO = RLAB(JLA)
        ELSE
          ZLABO = PLAT
        ENDIF

! calcul des limites en longitudes

        ZDISLO = ZDISLA / COS(ZLABO)
        ILOD   = 1 + NINT((PLON - ZDISLO) * ZDLON - 0.5)
        ILOF   = 1 + NINT((PLON + ZDISLO) * ZDLON - 0.5)

! on boucle sur les longitudes

        DO JLO = ILOD , ILOF

! rectification au franchissement de Greenwich

          IF (JLO .LT. 1) THEN
            IKLO = JLO + JPBNLO
          ELSEIF (JLO .GT. JPBNLO) THEN
            IKLO = JLO - JPBNLO
          ELSE
            IKLO = JLO
          ENDIF

! prise du coin le plus pres de (PLAT,PLON) en longitude

          IF (JLO .LT. ILO) THEN
            ZLOBO = RLOB(IKLO+1)
          ELSEIF (JLO .GT. ILO) THEN
            ZLOBO = RLOB(IKLO)
          ELSE
            ZLOBO = PLON
          ENDIF

! calcul de la distance entre (PLAT,PLON) et le coin le plus proche

          ZDLALO = CADIT2( PLAT , PLON , ZLABO , ZLOBO )
          IF ( ZDLALO .LE. PDIST**2 ) THEN
            KLNBB        = KLNBB + 1
            KNUMB(KLNBB) = 1 + (JLA-2) * JPBNLO + IKLO
          ENDIF
        ENDDO
      ENDDO

!**----------------------------------------------------------------------------
      RETURN
      END SUBROUTINE CACHBU
