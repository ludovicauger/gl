      SUBROUTINE CABIYO
!--------------------------------------------------------------------
!  DK CABIYO : Initialisation des ecart-types d'erreurs 
!     ------   d'observation

!   Auteur :      Ph.Caille 04/90, V.Casse 04/94, 11/95
!--------------------------------------------------------------------

      USE YOMCT0   , ONLY : NCONF
      USE QAPASS   , ONLY : JPNVS
      USE QAREF    , ONLY : REF_STAT
      USE QAETEO   , ONLY : ECTERO   ,ETEOST   ,ETEOHU
      USE YOMCST   , ONLY : RG
      USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,
     &            NTEMP    ,NPILOT

#ifdef DOC
!  But : initialisation des tableaux contenant les ecart-types
!  ---   d'erreurs d'observation pour chaque type et sous-types
!        de messages, cela pour le geopotentiel, la temperature,
!        le vent, l'humidite relative et les epaisseurs de couche.

!   Tableau generique             : ECTERO( ww , xx , yy , zz )

!     avec  ww : type d'observation ( NSYNOP, NAIREP, etc... )
!           xx : sous-type d'observation ( SYNOP, SYNOP de montagne
!                creation sol, etc... )
!           yy : parametre mesure (le 05.03.91 vaut 4,
!                                  modifie le 27.04.94, vaut 5)
!                   1  geopotentiel        en J/kg
!                   2  temperature         en degres
!                   3  vent                en m/s
!                   4  humidite relative   de 0 a 1
!                   5  SST (temperature de surface de la mer)   en degres
!           zz : nombre de niveaux pression standard pour lesquels
!                les ecart-types d'erreur d'obs. sont disponibles.
!   Precisions :
!   ----------
!   type      code           sous-types
!   d'obs.     BDM
!  ----------------------------------------------------------------
!   NSYNOP
!     xx = 2  1  SYNOP et SYNOR
!             2  SHIP
!     yy -->  Z - T - u/v - Hu - SST   (1-2-3-4-5)
!  ----------------------------------------------------------------
!   NAIREP
!     xx = 1  1  AIREP, AMDAR et ACAR
!     yy -->  u/v   (3)
!  ----------------------------------------------------------------
!   NSATOB
!     xx = 6  1  satellite de la CEE (METEOSAT)
!             2  satellite des Etats-Unis d'Amerique (GOES)
!             3  satellite japonais
!             4  satellite indien
!             5  autres satellites geostationnaire
!     yy -->  u/v   (3)
!  ----------------------------------------------------------------
!   NDRIBU
!     xx = 1  1  BUOY, BATHY et TESAC 
!     yy -->  Z - T - u/v - SST   (1-2-3-5)
!  ----------------------------------------------------------------
!   NTEMP
!     xx = 1  1  tout TEMP 
!     yy -->  Z - T - u/v - Hu   (1-2-3-4)
!  ----------------------------------------------------------------
!   NPILOT
!     xx = 1  1  tout PILOT 
!     yy -->  u/v   (3)
!  ----------------------------------------------------------------
!   NSATEM
!                93   SATEM 500 km
!               110   tous satellites haute resolution
!               111   SATEM 250 km
!               112   SATEM 120 km
!  ----------------------------------------------------------------
!   NPAOB
!     aucune initialisation
!  ----------------------------------------------------------------
!   NSCATT
!     aucune initialisation
!  ----------------------------------------------------------------
!   NRAWRA
!     aucune initialisation
!  ----------------------------------------------------------------
!  Sequence d'appel     : CALL CABIYO
!  ----------------
!  Sous-programme amont : CAMELO
!  --------------------
!  COMMON utilises      : QAPASS - QAREF  - QAETEO  -
!  ---------------        YOMLUN - YOMCST - PARDIMO - YOMOCTP
!--------------------------------------------------------------------
#endif


      REAL  ZCOEF(5), ZEPST

#include "qastat.h"

!--------------------------------------------------------------------
!  - 1 -  Initialisation par defaut
!         -------------------------


      ECTERO = 9999.99
      ETEOST = 9999.99

!--------------------------------------------------------------------
!  - 2 -  Alimentation tableau ECTERO
!         ---------------------------


!  1 = geopotentiel
!  2 = temperature
!  3 = composante du vent
!  4 = humidite relative
!  5 = SST

!  SYNOP
!  -----
      ECTERO(NSYNOP,1,1,1) = 8.0 * RG
      ECTERO(NSYNOP,1,2,1) = 1.4
      ECTERO(NSYNOP,1,3,1) = 2.0
      ECTERO(NSYNOP,1,4,1) = 0.10
      ECTERO(NSYNOP,1,5,1) = 1.5

!  SHIP
!  ----
      ECTERO(NSYNOP,2,1,1) = 8.0 * RG
      ECTERO(NSYNOP,2,2,1) = 1.4
      ECTERO(NSYNOP,2,3,1) = 3.0
      ECTERO(NSYNOP,2,4,1) = 0.10
      ECTERO(NSYNOP,2,5,1) = 1.5

!  DRIBU
!  -----
      ECTERO(NDRIBU,1,1,1) = 8.0 * RG
      ECTERO(NDRIBU,1,2,1) = 1.4
      ECTERO(NDRIBU,1,3,1) = 3.0
      ECTERO(NDRIBU,1,5,1) = 1.5

!  1 METEOSAT
!  2 GOES
!  3 satellite japonais
!  4 satellite indien
!  5 autre

      ZCOEF(1) = 1.1
      ZCOEF(2) = 1.1
      ZCOEF(3) = 1.3
      ZCOEF(4) = 1.4
      ZCOEF(5) = 1.5

      DO J1 = 1 , JPNVS
        ECTERO(NAIREP,1,3,J1) =  REF_STAT(J1,4)
        ECTERO(NAIREP,1,2,J1) =  REF_STAT(J1,3)
        DO JI=1,5
          ECTERO(NSATOB,JI,3,J1) = REF_STAT(J1,4) * ZCOEF(JI)
        ENDDO
        ECTERO(NTEMP,1,1,J1) = REF_STAT(J1,2)
        ECTERO(NTEMP,1,2,J1) = REF_STAT(J1,3)
        ECTERO(NTEMP,1,3,J1) = REF_STAT(J1,4)
        ECTERO(NTEMP,1,4,J1) = 0.14
        ECTERO(NPILOT,1,3,J1) = REF_STAT(J1,4)
      ENDDO

!--------------------------------------------------------------------
!  - 3 -  Alimentation tableaux ETEOST et ETEOHU
!         --------------------------------------


      ZEPST = 1.5
      IJ    = 0

      DO JB = 1 , JPNVS-1
        DO JH = JB+1 , JPNVS
          IJ = IJ + 1
          ETEOST(IJ) = ZEPST * FSIGDZ(REF_STAT(JB,2),REF_STAT(JH,2),
     &       LOG(REF_STAT(JB,1)),LOG(REF_STAT(JH,1)),REF_STAT(JH,5))
        ENDDO
      ENDDO

      ETEOHU(1) = 0.20
      ETEOHU(2) = 0.17
      ETEOHU(3) = 0.14

      IF (NCONF.EQ.131) THEN
        ETEOST(1) = 63. * RG
        ETEOST(2) = 38. * RG
        ETEOST(3) = 36. * RG
        ETEOST(4) = 53. * RG
        ETEOST(5) = 25. * RG
        ETEOST(6) = 17. * RG
        ETEOST(7) = 27. * RG
      ENDIF

!-----------------------------------------------------------------------
      RETURN
      END SUBROUTINE CABIYO
