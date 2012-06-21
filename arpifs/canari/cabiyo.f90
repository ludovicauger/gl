      SUBROUTINE CABIYO
!--------------------------------------------------------------------
!  DK CABIYO : Initialisation des ecart-types d'erreurs 
!     ------   d'observation

!   Auteur :      Ph.   Caille  04/90, V.Casse 04/94, 11/95
!   Modif  :      J.-N. Thepaut 10/97, recalibrage des sigma o.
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

! AIREP
! ----

!           Vent

      ECTERO(NAIREP,1,3,1)=2.5
      ECTERO(NAIREP,1,3,2)=2.5
      ECTERO(NAIREP,1,3,3)=2.5
      ECTERO(NAIREP,1,3,4)=2.6
      ECTERO(NAIREP,1,3,5)=2.7
      ECTERO(NAIREP,1,3,6)=2.8
      ECTERO(NAIREP,1,3,7)=3.2
      ECTERO(NAIREP,1,3,8)=3.4
      ECTERO(NAIREP,1,3,9)=3.8
      ECTERO(NAIREP,1,3,10)=4.0
      ECTERO(NAIREP,1,3,11)=4.1
      ECTERO(NAIREP,1,3,12)=4.2
      ECTERO(NAIREP,1,3,13)=4.2
      ECTERO(NAIREP,1,3,14)=4.2
      ECTERO(NAIREP,1,3,15)=4.2
      ECTERO(NAIREP,1,3,16)=4.3
      ECTERO(NAIREP,1,3,17)=4.6
      ECTERO(NAIREP,1,3,18)=4.8
      ECTERO(NAIREP,1,3,19)=5.0

!           temperature

      ECTERO(NAIREP,1,2,1)=1.90
      ECTERO(NAIREP,1,2,2)=1.80
      ECTERO(NAIREP,1,2,3)=1.70
      ECTERO(NAIREP,1,2,4)=1.60
      ECTERO(NAIREP,1,2,5)=1.50
      ECTERO(NAIREP,1,2,6)=1.40
      ECTERO(NAIREP,1,2,7)=1.40
      ECTERO(NAIREP,1,2,8)=1.40
      ECTERO(NAIREP,1,2,9)=1.40
      ECTERO(NAIREP,1,2,10)=1.50
      ECTERO(NAIREP,1,2,11)=1.60
      ECTERO(NAIREP,1,2,12)=1.70
      ECTERO(NAIREP,1,2,13)=1.80
      ECTERO(NAIREP,1,2,14)=1.90
      ECTERO(NAIREP,1,2,15)=2.00
      ECTERO(NAIREP,1,2,16)=2.10
      ECTERO(NAIREP,1,2,17)=2.20
      ECTERO(NAIREP,1,2,18)=2.30
      ECTERO(NAIREP,1,2,19)=2.40

! TEMP
! ----

!           Vent


      ECTERO(NTEMP,1,3,1)=2.3
      ECTERO(NTEMP,1,3,2)=2.3
      ECTERO(NTEMP,1,3,3)=2.3
      ECTERO(NTEMP,1,3,4)=2.4
      ECTERO(NTEMP,1,3,5)=2.5
      ECTERO(NTEMP,1,3,6)=2.5
      ECTERO(NTEMP,1,3,7)=2.8
      ECTERO(NTEMP,1,3,8)=3.0
      ECTERO(NTEMP,1,3,9)=3.3
      ECTERO(NTEMP,1,3,10)=3.6
      ECTERO(NTEMP,1,3,11)=3.7
      ECTERO(NTEMP,1,3,12)=3.8
      ECTERO(NTEMP,1,3,13)=3.8
      ECTERO(NTEMP,1,3,14)=3.8
      ECTERO(NTEMP,1,3,15)=3.8
      ECTERO(NTEMP,1,3,16)=3.9
      ECTERO(NTEMP,1,3,17)=4.1
      ECTERO(NTEMP,1,3,18)=4.3
      ECTERO(NTEMP,1,3,19)=4.5

!          Temperature

      ECTERO(NTEMP,1,2,1)=1.7
      ECTERO(NTEMP,1,2,2)=1.6
      ECTERO(NTEMP,1,2,3)=1.5
      ECTERO(NTEMP,1,2,4)=1.4
      ECTERO(NTEMP,1,2,5)=1.4
      ECTERO(NTEMP,1,2,6)=1.3
      ECTERO(NTEMP,1,2,7)=1.3
      ECTERO(NTEMP,1,2,8)=1.3
      ECTERO(NTEMP,1,2,9)=1.3
      ECTERO(NTEMP,1,2,10)=1.4
      ECTERO(NTEMP,1,2,11)=1.5
      ECTERO(NTEMP,1,2,12)=1.5
      ECTERO(NTEMP,1,2,13)=1.6
      ECTERO(NTEMP,1,2,14)=1.6
      ECTERO(NTEMP,1,2,15)=1.6
      ECTERO(NTEMP,1,2,16)=1.7
      ECTERO(NTEMP,1,2,17)=1.8
      ECTERO(NTEMP,1,2,18)=1.9
      ECTERO(NTEMP,1,2,19)=2.0

!         Geopotentiel

      ECTERO(NTEMP,1,1,1)=8.0 * RG
      ECTERO(NTEMP,1,1,2)=8.2 * RG
      ECTERO(NTEMP,1,1,3)=8.6 * RG
      ECTERO(NTEMP,1,1,4)=9.0 * RG
      ECTERO(NTEMP,1,1,5)=9.4 * RG
      ECTERO(NTEMP,1,1,6)=9.9 * RG
      ECTERO(NTEMP,1,1,7)=11.4 * RG
      ECTERO(NTEMP,1,1,8)=12.7 * RG
      ECTERO(NTEMP,1,1,9)=14.0 * RG
      ECTERO(NTEMP,1,1,10)=16.0 * RG
      ECTERO(NTEMP,1,1,11)=15.7 * RG
      ECTERO(NTEMP,1,1,12)=17.2 * RG
      ECTERO(NTEMP,1,1,13)=20.1 * RG
      ECTERO(NTEMP,1,1,14)=22.0 * RG
      ECTERO(NTEMP,1,1,15)=24.4 * RG
      ECTERO(NTEMP,1,1,16)=27.0 * RG
      ECTERO(NTEMP,1,1,17)=30.0 * RG
      ECTERO(NTEMP,1,1,18)=31.5 * RG
      ECTERO(NTEMP,1,1,19)=36.0 * RG

      DO J1 = 1 , JPNVS
        DO JI=1,5
          ECTERO(NSATOB,JI,3,J1) = REF_STAT(J1,4) * ZCOEF(JI)
        ENDDO
        ECTERO(NTEMP,1,4,J1) = 0.12
        ECTERO(NPILOT,1,3,J1) = ECTERO(NTEMP,1,3,J1)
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

      ETEOST(1) = 69. * RG
      ETEOST(2) = 32. * RG
      ETEOST(3) = 40. * RG
      ETEOST(4) = 49. * RG
      ETEOST(5) = 23. * RG
      ETEOST(6) = 16. * RG
      ETEOST(7) = 18. * RG

!-----------------------------------------------------------------------
      RETURN
      END SUBROUTINE CABIYO
