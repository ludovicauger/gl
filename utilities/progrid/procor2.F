      SUBROUTINE PROCOR2(CDNOMA,KDATE,CDOMT,CDPREF,CDSUFF,KNIV,       
     &   KSEC1,KFCC,KHCTPI,KTUNIT)
!
!    CE SOUS PROGRAMME  RENVOIE LES CODES CHAMPS GRIB CORRESPONDANT ET
!                          LE PREFIXE ET SUFFIXE D ARPEGE
!
!       BUT :
!       -----
!
!       TROUVER LES CODES GRIB  CORRESPONDANTS AU CODE FULLPOS
!
!       EN ENTREE : CDNOMA
!                   KDATE LA DATE ET ECHEANCES LUES a cause de TMIN/TMAX
!                   CDOMT LE DOMAINE
!                   KHCTPI le decalage pour CTPINI
!       EN SORTIE : CDPREF ET CDSUFF KSEC1
!                       et KFCC nombre de bits compactage
!
!       METHODE :
!       ---------
!         BESTIALE !!!
!                   Mais autrement il fallait passer par un tableau
!                      d ou les problemes d'ajout de nouveaux champs
!                      et d'indicage , de longueur du tableaux
!                      avec les if et elseif les modifs
!                      se font tres vite ...
!
!       AUTEUR :
!       ----------
!      Jean-marc AUDOIN ( CNRM/GMAP/EXT)
!
!       MODIFICATION
!
!       JM AUDOIN le 24/01/96 flux cumul et ref table 128 supprimee
!                             rajouts des niveaux isentrope et iso pv
!                             et de Tempe_potent et pot_vorticit
!                  le 3/04/97 modif code iso pv et  pot_vorticit
!    31/12/97 modif cod niv isentro ( 29/12/97 recommendation J clochard)
!     9/02/98  modif SURF.RESERV.EAU et PROF .GLACE
!     15/3/99  modif SURF.RESERV.GLACE
!     29/3/99  modif SURF.RAYT.LUNE.DE
!     22/09/99 modif rajout HUMI.SPECIFI niveau isobare
!     20/10/99 modif sur TEMPE.POTE niveau isobar
!                et rajout 2 niveaux isobare 700 500
!     14/02/2000 rajout du champ SURF.CAPE
!     10/04/2000 remodif sur les champs SURF.CAPE et RAFALES ET CLPGEOP0.
!      03/08/2000  remodif RAFALES, CLP et ajout
!                 niveau p et h non standards
!      20/10/2000 (re)entree de SURFTOT.WAT.VAPO
!      16/01/2001 rajout de champs niveau S
!      06/02/2001 changement de l'indice grib pour la neige
!      26/09/2001 mise a zero de ksec1(19)
!      22/01/2002 rajout 3 niveaux standard P et autres champs Fonction courant
!               potentiel de vitesse P50000SURFMOCON,SURFCAPE.POS.F04
!                    attention ces champs sont pour aladin trihoraire
!      01/02/2002 modif du nb de bits de gribage pour Vitesse verticale
!                                      tension,tourbillon et pression hauteur
!                                      ne sert que pour information
!      12/02/2002 modif mise a zero de ksec1(19) pour le passer a pochec
!                                 programme pour echeance min et max des temperatures
!      25/12/2002 ajout champs niveaux modeles et changement table 128 pour des flux
!      10/03/2003 07/04/03 ajout des champs iso zero -10 et iso T'W
!      09/12/2003 23/04/04 ajout des champs fausses images temperature de brillance
!      07/06/2004  ajout des champs chimie  Mocage
!      10/06/2004   ajout champs niveaux V
!      29/06/2004 re ajout des champs chimie  Mocage
!      08/03/2005 re ajout champ mocage, surfmocon et cloudy
!      23/03/2005 modif champ mocage
!      13/05/2005  modif mocage + pluie (recherche)
!      18/01/2006  modif rayonnement ciel clair lien avec Cobel
!      30/01/2006  decalage pour CTPINI
!      16/02/2006  rajout MOCAGE indice uv
!      23/08/2006  rectification erreur MOcage sur TCCH4
!      12/10/2006   rectification pour cobel (inversion)
!      26/01/2007 rajout champs arome ( flux,refectivite,eau nuage..)
!      06/08/2007 rajout champ mocage ( dust  sec humide)
!      30/01/2008 rajout grele stress (AROME test numero Modele),Humidite (niveau modele)
!      13/02/2008 rajout nouvelle cape et niveau d equilibre (surf)
!      13/06/2008 rajout champ image satellitaire simulees
!      01/09/2008 rajout niveaux hauteurs
!      01/10/2009 changement num grib pour la CAPE SURFCAPE.MOD.XFU(154)
!      23/06/2010 entree de RAD_LIQUI,RAD_SOLID_WATER, CLOUD_FRACTI TKE niveau V
!      10/08/2010 entree nouveaux iso zero  prefixe KB/KT
!      04/10/2010 rajout des champs mocage DYNSAL,BLACKC,PMANTH etc
!      02/02/2011  rajout SURF DIAGHAIL diagnostic de grele
!      21/04/2011  Rajout modele AROME Reunion  attention stress TENS.TURB ZO et ME
!      12/09/2014  VG: Ajout des ISP geostationnaires Meteosat-7, MTSAT-2, GOES-
!      23/03/2015 GCO: prise compte champ 2D QNH* et champs 3D en niveau de vol
!------------------------------------------------------------------------------
!
        USE PARKIND1  ,ONLY : JPIM     ,JPRB
!
        IMPLICIT NONE
!
        CHARACTER(LEN=*) :: CDNOMA
        CHARACTER(LEN=*) :: CDPREF
        CHARACTER(LEN=*) :: CDSUFF
        CHARACTER(LEN=*) :: CDOMT
        INTEGER(KIND=JPIM) :: KHCTPI
        INTEGER(KIND=JPIM) :: KTUNIT
        INTEGER(KIND=JPIM),DIMENSION(22)  :: KDATE
!
        INTEGER(KIND=JPIM),DIMENSION(37) :: KSEC1
!           parameter for GRIB code section 1
        INTEGER(KIND=JPIM) :: KFCC
!                     nombre de bits de compactage
        INTEGER(KIND=JPIM) :: KNIV
!                                    nombre de niveau
        INTEGER(KIND=JPIM),PARAMETER :: JPNZP=25
        INTEGER(KIND=JPIM),PARAMETER :: JPNZH=12
!             nombre des niveaux pression hauteur
!
        INTEGER(KIND=JPIM),DIMENSION(JPNZP) ::  INIVP =                 &
     &      (/100000, 95000, 92500, 90000, 85000                        &
     &               , 80000,70000, 60000, 50000                        &
     &               , 40000, 30000, 25000, 20000                       &
     &              , 15000, 10000,  7000,  5000                        &
     &            , 3000 , 2000 ,1000, 700, 500                         &
     &            , 300  , 200  ,100 /)
!
        INTEGER(KIND=JPIM),DIMENSION(JPNZH) ::  INIVH=                  &
     &     (/   20,   50,  100,  250,  500,  750, 1000                  &
     &             , 1250, 1500,2000,2500,3000 /)
!

        INTEGER(KIND=JPIM) :: ICO,JJ,INIVC
!
!       0./ INITIALISATION
!
        KNIV=1
!         numero de version du code (table 2)
        KSEC1(1)=1
!          indicateur d'erreur
        KSEC1(6)=-999
!          ca c'est pour faire joli
        KSEC1(7)=1
        KSEC1(8)=0
        KSEC1(9)=0
!
        KFCC=12
!
!           pour le reste  des dates  car probleme des tmin/tmax
!
        DO  ICO=1,10
        KSEC1(ICO+10)= KDATE(ICO+1)
        ENDDO

        IF (KTUNIT == 1) THEN ! heures
        ELSEIF (KTUNIT == 13) THEN ! Quart d'heure
          KSEC1(15)=13
          KSEC1(16)=NINT (REAL (KDATE(15))/(15. * 60.))
          KSEC1(17)=NINT (REAL (KDATE(17))/(15. * 60.))
        ELSE
          WRITE (*, *) " KTUNIT = ", KTUNIT, " invalide "
          STOP 1
        ENDIF
!
!        pour corriger valeur interne des fichiers FA
        IF(KDATE(9).EQ.10) KSEC1(18)=0
!
!       1./ ON TRAITE D ABORD LES CHAMPS MONO NIVEAU
!
        IF(CDNOMA(1:4).EQ.'PROF') THEN
!
!
!       1.1/ CHAMPS PROFOND
!
        CDPREF=CDNOMA(1:4)
        CDSUFF=CDNOMA(5:)
!
          IF(CDSUFF.EQ.'TEMPERATURE') THEN
!                             Temperature profonde
           KSEC1(6)=11
           KSEC1(7)=111
           KSEC1(8)=10
           KSEC1(9)=0
           KFCC=12
          ELSEIF(CDSUFF.EQ.'RESERV.EAU') THEN
!                               Contenu en eau liquide profonde
           KSEC1(6)=153
           KSEC1(7)=112
           KSEC1(8)=0
           KSEC1(9)=250
           KFCC=16
          ELSEIF(CDSUFF.EQ.'RESERV.GLACE') THEN
!                               Contenu en glace profonde
           KSEC1(6)=152
           KSEC1(7)=112
           KSEC1(8)=0
           KSEC1(9)=250
           KFCC=16
          ELSE
!                           Champs non reference
          WRITE(*,*)' Champs sans reference grib ', CDNOMA
            KSEC1(6)=-999
          ENDIF
!
        ELSEIF(CDNOMA(1:4).EQ.'SURF') THEN
!
!       1.2/ CHAMPS DE SURFACE
!
        CDPREF=CDNOMA(1:4)
        CDSUFF=CDNOMA(5:)
        KSEC1(7)=1
        KSEC1(8)=0
        KSEC1(9)=0
!
          IF(CDSUFF.EQ.'RESERV.NEIGE') THEN
!                               Contenu en neige superficielle
             KSEC1(6)=65
!
             KSEC1(7)=1
             KSEC1(8)=0
             KFCC=16
          ELSEIF(CDSUFF.EQ.'RESERV.EAU') THEN
!                            Contenu en eau liquide superficielle
             KSEC1(6)=153
!                           avant 86    111 10  0
             KSEC1(7)=112
             KSEC1(8)=0
             KSEC1(9)=1
             KFCC=16
          ELSEIF(CDSUFF.EQ.'RESERV.GLACE') THEN
!                               Contenu en glace en surface
             KSEC1(6)=152
             KSEC1(7)=112
             KSEC1(8)=0
             KSEC1(9)=1
             KFCC=16
          ELSEIF(CDSUFF.EQ.'GEOPOTENTIEL') THEN
!                               GEOPOTENTIEL
             KSEC1(6)=8
             KSEC1(7)=1
             KFCC=24
          ELSEIF(CDSUFF.EQ.'IND.TERREMER') THEN
!                                INDICE_TERREMER
             KSEC1(6)=81
             KSEC1(7)=1
             KFCC=1
          ELSEIF(CDSUFF.EQ.'Z0.FOIS.G') THEN
!                                RUGOSITE
             KSEC1(6)=83
             KSEC1(7)=1
             KFCC=24
          ELSEIF(CDSUFF.EQ.'ALBEDO') THEN
!                                ALBEDO
             KSEC1(6)=84
             KSEC1(7)=1
             KFCC=12
          ELSEIF(CDSUFF.EQ.'PROP.VEGETAT') THEN
!                                VEGETATION
             KSEC1(6)=87
             KSEC1(7)=1
             KFCC=12
          ELSEIF(CDSUFF.EQ.'TEMPERATURE') THEN
!                               Temperature de surface
              KSEC1(6)=11
              KFCC=12
          ELSEIF(CDSUFF.EQ.'PRESSION') THEN
!                               Pression Sol
              KSEC1(6)=1
              KFCC=16
          ELSEIF(CDSUFF.EQ.'HUMI.RELATIV') THEN
!                                 Humidite relative
           KSEC1(6)=52
           KSEC1(8)=0
           KFCC=12
           ELSEIF(CDSUFF.EQ.'HUMI.SPECIFI') THEN
!                                 Humidite specifique
           KSEC1(6)=51
           KSEC1(8)=0
           KFCC=12

          ELSEIF(CDSUFF.EQ.'ISOT0.MALTIT') THEN
!                   Altitude en m Isotherme a zero celcius
                KSEC1(1)=128
                KSEC1(6)=8
                KSEC1(7)=115
                KSEC1(8)=27315
                KFCC=16
          ELSEIF(CDSUFF.EQ.'ISOTM10.MALT') THEN
!                   Altitude en m Isotherme a -10 celcius
                KSEC1(1)=128
                KSEC1(6)=8
                KSEC1(7)=115
                KSEC1(8)=26315
                KFCC=16
          ELSEIF(CDSUFF.EQ.'ISOTPW0.MALT') THEN
!                   Altitude en m T'W a zero celcius
                KSEC1(1)=128
                KSEC1(6)=8
                KSEC1(7)=20
                KSEC1(8)=27315
                KFCC=16
          ELSEIF(CDSUFF.EQ.'ISOTPW1.MALT') THEN
!                   Altitude en m T'W a one celcius
                KSEC1(1)=128
                KSEC1(6)=8
                KSEC1(7)=20
                KSEC1(8)=27315
                KFCC=16
          ELSEIF(CDSUFF.EQ.'TOT.WAT.VAPO') THEN
!    contenu integre en vapeur d'eau  instantane  kg/m**2 Vapeur
              KSEC1(6)=167
              KFCC=12
          ELSEIF(CDSUFF.EQ.'TOT.WAT.PREC') THEN
!             contenu integre en eau precipitable instantane  kg/m**2
!             Vapeur  
              KSEC1(6)=136
              KSEC1(1)=128
              KFCC=12
          ELSEIF(CDSUFF.EQ.'REFLECT.MAX ') THEN
!              bBz reflectivite max 
               KSEC1(6)=217
               KSEC1(1)=159
               KFCC=16
          ELSEIF(CDSUFF.EQ.'PREC.EAU.CON')THEN
!                               Precipitation eau convective
               KSEC1(6)=63
               KFCC=16
!              champs cumule depuis le depart ....
               KSEC1(18)=4
               KSEC1(17)=KSEC1(16)
               KSEC1(16)=KHCTPI
          ELSEIF(CDSUFF.EQ.'PREC.NEI.CON')THEN
!                               Precipitation neige convective
               KSEC1(6)=78
               KFCC=16
!              champs cumule depuis le depart ....
               KSEC1(18)=4
               KSEC1(17)=KSEC1(16)
               KSEC1(16)=KHCTPI
          ELSEIF(CDSUFF.EQ.'PREC.EAU.GEC')THEN
!                               Precipitation eau Grande echelle
               KSEC1(6)=62
               KFCC=16
!              champs cumule depuis le depart ....
               KSEC1(18)=4
               KSEC1(17)=KSEC1(16)
               KSEC1(16)=KHCTPI
          ELSEIF(CDSUFF.EQ.'PREC.NEI.GEC')THEN
!                               Precipitation neige Grande echelle
               KSEC1(6)=79
               KFCC=16
!              champs cumule depuis le depart ....
               KSEC1(18)=4
               KSEC1(17)=KSEC1(16)
               KSEC1(16)=KHCTPI
          ELSEIF(CDSUFF.EQ.'NEBUL.TOTALE') THEN
!                               Nebulosite totale
                 KSEC1(6)=71
                 KFCC=8
          ELSEIF(CDSUFF.EQ.'NEBUL.CONVEC') THEN
!                               Nebulosite convective
                 KSEC1(6)=72
                 KFCC=8
          ELSEIF(CDSUFF.EQ.'NEBUL.HAUTE') THEN
!                               Nebulosite haute
                 KSEC1(6)=75
                 KFCC=8
          ELSEIF(CDSUFF.EQ.'NEBUL.MOYENN') THEN
!                               Nebulosite moyenne
                 KSEC1(6)=74
                 KFCC=8
          ELSEIF(CDSUFF.EQ.'NEBUL.BASSE') THEN
!                               Nebulosite Basse
                 KSEC1(6)=73
                 KFCC=8
          ELSEIF(CDSUFF.EQ.'CAPE.MOD.XFU') THEN
!               Energie potentielle instantane convective anciennement 160--> 154
                KSEC1(1)=159
                KSEC1(6)=154
                 KFCC=16
          ELSEIF(CDSUFF.EQ.'CAPE.POS.F00') THEN
!           Energie potentielle instantane convective Aladin trihoraire et AROME
                 KSEC1(6)=160
                 KFCC=16
          ELSEIF(CDSUFF.EQ.'CAPE.POS.F04') THEN
!       Energie potentielle convective CAPE_MAXBC Unite: J/Kg
                 KSEC1(1)=159
                 KSEC1(6)=154
                 KFCC=16
          ELSEIF(CDSUFF.EQ.'EQUILIBRLEV') THEN
!         Champ du niveau d equilibre unite  mgp
                 KSEC1(1)=159
                 KSEC1(6)=155
                 KFCC=16
          ELSEIF(CDSUFF.EQ.'FLU.RAY.SOLA') THEN
!                               Rayonnement solaire au sol
                 KSEC1(6)=111
                 KSEC1(1)=128
                 KFCC=16
!              champs cumule depuis le depart ....
                 KSEC1(18)=4
                 KSEC1(17)=KSEC1(16)
                 KSEC1(16)=KHCTPI
          ELSEIF(CDSUFF.EQ.'FLU.RAY.THER') THEN
!                               Rayonnement thermique au sol
                 KSEC1(6)=112
                 KSEC1(1)=128
                 KFCC=16
!              champs cumule depuis le depart ....
                 KSEC1(18)=4
                 KSEC1(17)=KSEC1(16)
                 KSEC1(16)=KHCTPI
          ELSEIF(CDSUFF.EQ.'RAYT SOL CL') THEN
!                       Rayonnement solaire net au sol ciel clair
                 KSEC1(6)=168
                 KSEC1(1)=128
                 KFCC=16
!              champs cumule depuis le depart ....
                 KSEC1(18)=4
                 KSEC1(17)=KSEC1(16)
                 KSEC1(16)=KHCTPI
          ELSEIF(CDSUFF.EQ.'RAYT THER CL') THEN
!                         Rayonnement thermique net au sol ciel clair
                 KSEC1(6)=169
                 KSEC1(1)=128
                 KFCC=16
!              champs cumule depuis le depart ....
                 KSEC1(18)=4
                 KSEC1(17)=KSEC1(16)
                 KSEC1(16)=KHCTPI
          ELSEIF(CDSUFF.EQ.'RAYT DIR SUR') THEN
!                         Rayonnement solaire direct descendant
                 KSEC1(6)=137
                 KSEC1(1)=128
                 KFCC=16
!              champs cumule depuis le depart ....
                 KSEC1(18)=4
                 KSEC1(17)=KSEC1(16)
                 KSEC1(16)=KHCTPI
          ELSEIF(CDSUFF.EQ.'RAYT.LUNE.DE') THEN
!                               Rayonnement lunaire descendant  au sol
                 KSEC1(6)=158
                 KFCC=16
!              champs cumule depuis le depart ....
                 KSEC1(18)=4
                 KSEC1(17)=KSEC1(16)
                 KSEC1(16)=KHCTPI
          ELSEIF(CDSUFF.EQ.'ETA.GEOPOTEN') THEN
!                               Ecart type d analyse pour Geopotentiel de surf
                 KSEC1(6)=128
                 KFCC=16
          ELSEIF(CDSUFF.EQ.'ETP.GEOPOTEN') THEN
!                               Ecart type de prevision pour Geopotentielde surf
                 KSEC1(6)=129
                 KFCC=16
          ELSEIF(CDSUFF.EQ.'FLU.CHA.SENS') THEN
!                               Flux de chaleur sensible
                 KSEC1(6)=122
                 KSEC1(1)=128
                 KFCC=16
!              champs cumule depuis le depart ....
                 KSEC1(18)=4
                 KSEC1(17)=KSEC1(16)
                 KSEC1(16)=KHCTPI
          ELSEIF(CDSUFF.EQ.'FLU.LAT.MEVA') THEN
!                               Flux de chaleur latente d evaporation
                 KSEC1(6)=9999121
                 KSEC1(1)=128
                 KFCC=16
!              champs cumule depuis le depart ....
                 KSEC1(18)=4
                 KSEC1(17)=KSEC1(16)
                 KSEC1(16)=KHCTPI
          ELSEIF(CDSUFF.EQ.'FLU.LAT.MSUB') THEN
!                               Flux de chaleurlatente de sublimation
                 KSEC1(6)=9999121
                 KSEC1(1)=128
                 KFCC=16
!              champs cumule depuis le depart ....
                 KSEC1(18)=4
                 KSEC1(17)=KSEC1(16)
                 KSEC1(16)=KHCTPI
          ELSEIF(CDSUFF.EQ.'FLU.MEVAP.EA') THEN
!                               Flux d evaporation regroupement
                 KSEC1(6)=9999057
                 KFCC=16
!              champs cumule depuis le depart ....
                 KSEC1(18)=4
                 KSEC1(17)=KSEC1(16)
                 KSEC1(16)=KHCTPI
          ELSEIF(CDSUFF.EQ.'FLU.MSUBL.NE') THEN
!                               Flux de sublimation regroupement
                 KSEC1(6)=9999057
                 KFCC=16
!              champs cumule depuis le depart ....
                 KSEC1(18)=4
                 KSEC1(17)=KSEC1(16)
                 KSEC1(16)=KHCTPI
          ELSEIF(CDSUFF.EQ.'TENS.DMOG.ZO') THEN
!                               tension DMOG ZONAL regroupementt
                 KSEC1(6)=9999130
                 KFCC=16
!              champs cumule depuis le depart ....
                 KSEC1(18)=4
                 KSEC1(17)=KSEC1(16)
                 KSEC1(16)=KHCTPI
          ELSEIF(CDSUFF.EQ.'TENS.TURB.ZO') THEN
!                               tension TURB ZONAL regroupement
                 KSEC1(6)=9999130
                 IF(KSEC1(3).EQ.204.OR.KSEC1(3).EQ.209.OR.              &
     &              KSEC1(3).EQ.190.OR.                                 &
     &              KSEC1(3).EQ.210.OR.KSEC1(3).EQ.213) KSEC1(6)=130
!                              pas de regroupement pour AROME
                 KFCC=16
!              champs cumule depuis le depart ....
                 KSEC1(18)=4
                 KSEC1(17)=KSEC1(16)
                 KSEC1(16)=KHCTPI
          ELSEIF(CDSUFF.EQ.'TENS.DMOG.ME') THEN
!                               tension DMOG MERIDIEN regroupement
                 KSEC1(6)=9999131
                 KFCC=16
!              champs cumule depuis le depart ....
                 KSEC1(18)=4
                 KSEC1(17)=KSEC1(16)
                 KSEC1(16)=KHCTPI
          ELSEIF(CDSUFF.EQ.'TENS.TURB.ME') THEN
!                               tension TURB MERIDIEN regroupement
                 KSEC1(6)=9999131
                 IF(KSEC1(3).EQ.204.OR.KSEC1(3).EQ.209.OR.              &
     &              KSEC1(3).EQ.190.OR.                                 &
     &              KSEC1(3).EQ.210.OR.KSEC1(3).EQ.213) KSEC1(6)=131
!                              pas de regroupement pour AROME
                 KFCC=16
!              champs cumule depuis le depart ....
                 KSEC1(18)=4
                 KSEC1(17)=KSEC1(16)
                 KSEC1(16)=KHCTPI
          ELSEIF(CDSUFF.EQ.'WIND_VELOC') THEN
!                        Vitesse du vent ( experience)
          KSEC1(6)=32
          KFCC=24
          ELSEIF(CDSUFF.EQ.'TCO3'.OR.CDSUFF.EQ.'O3_TOT') THEN
!         Rapport de melange volumique  d'Ozone integre sur verticale
          KSEC1(1)=1
          KSEC1(6)= 10
          KFCC=12
          ELSEIF(CDSUFF.EQ.'TCNOX') THEN
!         Rapport  melange volumique  de oxyde d'azote integre sur verticale
          KSEC1(1)=159
          KSEC1(6)= 22
          KFCC=12
          ELSEIF(CDSUFF.EQ.'TCCO') THEN
!         Rapport melange volumique Monoxyde de carbone integre verticale
          KSEC1(1)=159
          KSEC1(6)= 24
          KFCC=12
          ELSEIF(CDSUFF.EQ.'TCCH4'.OR.CDSUFF.EQ.'TCPAN') THEN
!         Rapport de melange volumique  de PeroxyAcetyl Nitrate sur verticale
!    suite a une erreur en Amont pour eviter les ruptures de cycle
!                     mais ce doit vraiment etre du PAN !!!!
          KSEC1(1)=159
          KSEC1(6)= 21
          KFCC=12
          ELSEIF(CDSUFF.EQ.'TC_DUST') THEN
!         masse de poussieres desertiques integree sur la verticale
          KSEC1(1)=159
          KSEC1(6)= 94
          KFCC=12
          ELSEIF(CDSUFF.EQ.'OD_DUST') THEN
!         epaisseur optique a 400 nm des poussieres desertiques
          KSEC1(1)=159
          KSEC1(6)= 95
          KFCC=12
          ELSEIF(CDSUFF.EQ.'DSEC_DUST') THEN
!     flux massique horaire de depot sec des poussieres desertiques
          KSEC1(1)=159
          KSEC1(6)= 96
          KFCC=12
          ELSEIF(CDSUFF.EQ.'DHUM_DUST') THEN
!     flux massique horaire de depot humide de poussieres desertiques
          KSEC1(1)=159
          KSEC1(6)= 97
          KFCC=12
          ELSEIF(CDSUFF.EQ.'DSEDI_DUST') THEN
!     flux massique horaire de depot de poussieres desertiques par sedimentaion
          KSEC1(1)=159
          KSEC1(6)= 98
          KFCC=12
          ELSEIF(CDSUFF.EQ.'EMISS_DUST') THEN
!     flux massique horaire d' emission de poussieres desertiques
          KSEC1(1)=159
          KSEC1(6)= 99
          KFCC=12
          ELSEIF(CDSUFF.EQ.'ANAMOCON') THEN
!         Diagnostic instantane de convergence d humidite
          KSEC1(6)=166
          KFCC=16
          ELSEIF(CDSUFF.EQ.'RAYT SOLA DE')THEN
!           Version descendante du flux net de radiation solaire
               KSEC1(6)=105
               KSEC1(1)=149
               KFCC=16
!              champs cumule depuis le depart ....
               KSEC1(18)=4
               KSEC1(17)=KSEC1(16)
               KSEC1(16)=KHCTPI
          ELSEIF(CDSUFF.EQ.'RAYT THER DE')THEN
!           Version descendante du flux net de radiation thermique
               KSEC1(6)=104
               KSEC1(1)=149
               KFCC=16
!              champs cumule depuis le depart ....
               KSEC1(18)=4
               KSEC1(17)=KSEC1(16)
               KSEC1(16)=KHCTPI
          ELSEIF(CDSUFF.EQ.'ACCPLUIE')THEN
!           quantite totale de precipitation liquide
               KSEC1(6)=150
               KSEC1(1)=2
               KFCC=16
!              champs cumule depuis le depart ....
               KSEC1(18)=4
               KSEC1(17)=KSEC1(16)
               KSEC1(16)=KHCTPI
          ELSEIF(CDSUFF.EQ.'INSPLUIE')THEN
!           quantite totale de precipitation liquide
               KSEC1(6)=150
               KSEC1(1)=2
               KFCC=16
!              instantanee
          ELSEIF(CDSUFF.EQ.'ACCNEIGE')THEN
!           quantite totale de precipitation neigeuse
               KSEC1(6)=99
               KFCC=16
!              champs cumule depuis le depart ....
               KSEC1(18)=4
               KSEC1(17)=KSEC1(16)
               KSEC1(16)=KHCTPI
          ELSEIF(CDSUFF.EQ.'INSNEIGE')THEN
!           quantite totale de precipitation neigeuse
               KSEC1(6)=99
               KFCC=16
!                 instantanee
          ELSEIF(CDSUFF.EQ.'ACCGRAUPEL')THEN
!           quantite totale de precipitation sous forme Graupel (neige roulee)
               KSEC1(6)=29
               KSEC1(1)=159
               KFCC=16
!              champs cumule depuis le depart ....
               KSEC1(18)=4
               KSEC1(17)=KSEC1(16)
               KSEC1(16)=KHCTPI
          ELSEIF(CDSUFF.EQ.'INSGRAUPEL')THEN
!           quantite totale de precipitation sous forme Graupel (neige roulee)
               KSEC1(6)=29
               KSEC1(1)=159
!             instantanee
          ELSEIF(CDSUFF.EQ.'ACCGRELE')THEN
!           quantite totale de precipitation sous forme GRELE
               KSEC1(6)=30
               KSEC1(1)=159
               KFCC=16
!              champs cumule depuis le depart ....
               KSEC1(18)=4
               KSEC1(17)=KSEC1(16)
               KSEC1(16)=KHCTPI
          ELSEIF(CDSUFF.EQ.'INSGRELE')THEN
!           quantite totale de precipitation sous forme GRELE
               KSEC1(6)=30
               KSEC1(1)=159
               KFCC=16
!    instantanee
         ELSEIF(CDSUFF.EQ.'DIAGHAIL') THEN
!      diagnostic de grele  kg/m2  ,  val max sur la derniere heure en fait
               KSEC1(6)=248
               KSEC1(1)=159
               KFCC=16
          ELSEIF(CDSUFF.EQ.'VERT.VELOC')THEN
!           Vitesse verticale en m s-1
               KSEC1(6)=40
               KFCC=16
        ELSEIF(CDSUFF.EQ.'TC_BLACKC') THEN
!    masse   d aerosols carbones integree sur la verticale . unite : 10-6 kg.m-2
          KSEC1(1)=159
          KSEC1(6)= 196
          KFCC=12
       ELSEIF(CDSUFF.EQ.'EMISS_BLACKC') THEN
!    flux massique horaire d emissions des aerosols carbones . unite : 10-6 kg.m-2.h-1
          KSEC1(1)=159
          KSEC1(6)= 200
          KFCC=12
       ELSEIF(CDSUFF.EQ.'DHUM_BLACKC') THEN
!    flux massique horaire de depot humide des aerosols carbones . unite : 10-6 kg.m-2.h-1
          KSEC1(1)=159
          KSEC1(6)= 198
          KFCC=12
       ELSEIF(CDSUFF.EQ.'DSEC_BLACKC') THEN
!    flux massique horaire de depot sec des aerosols carbones . unite : 10-6 kg.m-2.h-1
          KSEC1(1)=159
          KSEC1(6)= 197
          KFCC=12
       ELSEIF(CDSUFF.EQ.'DSEDI_BLACKC') THEN
!   flux massique horaire de depot des aerosols carbones par sedimentation . unite : 10-6 kg.m-2.h-1
          KSEC1(1)=159
          KSEC1(6)= 199
          KFCC=12
       ELSEIF(CDSUFF.EQ.'TC_DYNSAL') THEN
!    masse d aerosols marins integree sur la verticale . unite : 10-6 kg.m-2
          KSEC1(1)=159
          KSEC1(6)= 190
          KFCC=12
       ELSEIF(CDSUFF.EQ.'EMISS_DYNSAL') THEN
!  flux massique horaire d emissions des aerosols marins . unite : 10-6 kg.m-2.h-1
          KSEC1(1)=159
          KSEC1(6)= 194
          KFCC=12
       ELSEIF(CDSUFF.EQ.'DHUM_DYNSAL') THEN
!  flux massique horaire de depot humide des aerosols marins . unite : 10-6 kg.m-2.h-1
          KSEC1(1)=159
          KSEC1(6)= 192
          KFCC=12
          KFCC=12
       ELSEIF(CDSUFF.EQ.'DSEC_DYNSAL') THEN
!  flux massique horaire de depot sec des aerosols marins. unite : 10-6 kg.m-2.h-1
          KSEC1(1)=159
          KSEC1(6)= 191
          KFCC=12
       ELSEIF(CDSUFF.EQ.'DSEDI_DYNSAL') THEN
!  flux massique horaire de depot des aerosols marins par sedimentation . unite : 10-6 kg.m-2.h-1
          KSEC1(1)=159
          KSEC1(6)= 193
          KFCC=12
          KFCC=12
       ELSEIF(CDSUFF.EQ.'TC_PMANTH') THEN
!  masse d aerosols carbones anthropiques integree sur la verticale . unite : 10-6 kg.m-2
          KSEC1(1)=159
          KSEC1(6)= 202
          KFCC=12
       ELSEIF(CDSUFF.EQ.'EMISS_BLACKC') THEN
!    flux massique horaire d emissions des aerosols carbones . unite : 10-6 kg.m-2.h-1
          KSEC1(1)=159
          KSEC1(6)= 200
          KFCC=12
       ELSEIF(CDSUFF.EQ.'DHUM_BLACKC') THEN
!    flux massique horaire de depot humide des aerosols carbones . unite : 10-6 kg.m-2.h-1
          KSEC1(1)=159
          KSEC1(6)= 198
          KFCC=12
       ELSEIF(CDSUFF.EQ.'DSEC_BLACKC') THEN
!    flux massique horaire de depot sec des aerosols carbones . unite : 10-6 kg.m-2.h-1
          KSEC1(1)=159
          KSEC1(6)= 197
          KFCC=12
       ELSEIF(CDSUFF.EQ.'DSEDI_BLACKC') THEN
!   flux massique horaire de depot des aerosols carbones par sedimentation . unite : 10-6 kg.m-2.h-1
          KSEC1(1)=159
          KSEC1(6)= 199
          KFCC=12
       ELSEIF(CDSUFF.EQ.'TC_DYNSAL') THEN
!   masse db
        ELSEIF(CDSUFF.EQ.'TC_BLACKC') THEN
!    masse dberosols carbones anthropiques integree sur la verticale . unite : 10-6 kg.m-2
          KSEC1(1)=159
          KSEC1(6)= 202
          KFCC=12
       ELSEIF(CDSUFF.EQ.'EMISS_PMANTH') THEN
!   flux massique horaire d emissions des aerosols carbones anthropiques . unite : 10-6 kg.m-2.h-1
          KSEC1(1)=159
          KSEC1(6)= 206
          KFCC=12
       ELSEIF(CDSUFF.EQ.'DHUM_PMANTH') THEN
!   flux massique horaire de depot humide des aerosols carbones anthropiques . unite : 10-6 kg.m-2.h-1
          KSEC1(1)=159
          KSEC1(6)= 204
          KFCC=12
       ELSEIF(CDSUFF.EQ.'DSEC_PMANTH') THEN
!  flux massique horaire de depot sec des aerosols carbones anthropiques . unite : 10-6 kg.m-2.h-1
          KSEC1(1)=159
          KSEC1(6)= 203
          KFCC=12
       ELSEIF(CDSUFF.EQ.'DSEDI_PMANTH') THEN
!  flux massique horaire de depot des aerosols carbones anthropiques par sedimentation . unite : 10-6 kg.m-2.h-1
          KSEC1(1)=159
          KSEC1(6)= 205
          KFCC=12
       ELSEIF(CDSUFF.EQ.'TC_PM25') THEN
!  masse de PM2.5 integree sur la verticale . unite : 10-6 kg.m-2
          KSEC1(1)=159
          KSEC1(6)= 208
          KFCC=12
       ELSEIF(CDSUFF.EQ.'TC_PM10') THEN
!  masse de PM10 integree sur la verticale . unite : 10-6 kg.m-2
          KSEC1(1)=159
          KSEC1(6)= 210
          KFCC=12
          ELSE
!                               Autres
          WRITE(*,*)' Champs sans reference grib ', CDNOMA
                 KSEC1(6)=-999
          ENDIF
!
        ELSEIF(CDNOMA(1:4).EQ.'SOMM') THEN
!
!       1.3/ CHAMPS DE SOMMET
!
        CDPREF=CDNOMA(1:4)
        CDSUFF=CDNOMA(5:)
        KSEC1(7)=8
        KSEC1(8)=0
        KSEC1(9)=0
!
          IF(CDSUFF.EQ.'FLU.RAY.SOLA') THEN
!                               Rayonnement solaire au sommet
                 KSEC1(6)=113
                 KSEC1(1)=128
                 KFCC=16
!              champs cumule depuis le depart ....
                 KSEC1(18)=4
                 KSEC1(17)=KSEC1(16)
                 KSEC1(16)=KHCTPI
          ELSEIF(CDSUFF.EQ.'FLU.RAY.THER') THEN
!                               Rayonnement thermique au sommet
                 KSEC1(6)=114
                 KSEC1(1)=128
                 KFCC=16
!              champs cumule depuis le depart ....
                 KSEC1(18)=4
                 KSEC1(17)=KSEC1(16)
                 KSEC1(16)=KHCTPI
          ELSEIF(CDSUFF.EQ.'TB_OZ_CLEAR') THEN
!  Temperature de brillance  de l'atmosphere dans le canal ozone ciel clair
                  KSEC1(6)=170
                  KFCC=12
          ELSEIF(CDSUFF.EQ.'TB_OZ_CLOUDY') THEN
!  Temperature de brillance  de l'atmosphere dans le canal ozone avec nuages
                  KSEC1(6)=171
                  KFCC=12
          ELSEIF(CDSUFF.EQ.'TB_IR_CLEAR') THEN
!Temperature de brillance de l'atmosphere dans le canal infra rouge  ciel clair
                  KSEC1(6)=172
                  KFCC=12
          ELSEIF(CDSUFF.EQ.'TB_IR_CLOUDY') THEN
!Temperature de brillance de l'atmosphere dans le canal infra rouge avec nuages
                  KSEC1(6)=173
                  KFCC=12
          ELSEIF(CDSUFF.EQ.'TB_WV_CLEAR') THEN
!Temperature de brillance de l'atmosphere dans le canal vapeur d'eau ciel clair
                  KSEC1(6)=174
                  KFCC=12
          ELSEIF(CDSUFF.EQ.'TB_WV_CLOUDY') THEN
!Temperature de brillance de l'atmosphere dans le canal vapeur d'eau avec nuages
                  KSEC1(6)=175
                  KFCC=12
          ELSE
!
                 KSEC1(6)=-999
          ENDIF
        ELSEIF(CDNOMA(1:3).EQ.'CLS') THEN
!
!       1.4/ CHAMPS COUCHE LIMITE DE SURFACE
!
        CDPREF=CDNOMA(1:3)
        CDSUFF=CDNOMA(4:)
        KSEC1(7)=105
        KSEC1(9)=0
!
          IF(CDSUFF.EQ.'TEMPERATURE') THEN
!                               Temperature a 2m
          KSEC1(6)=11
          KSEC1(8)=2
          KFCC=12
          ELSEIF(CDSUFF.EQ.'VENT.ZONAL') THEN
!                               Vent U a 10 m
          KSEC1(6)=33
          KSEC1(8)=10
          KFCC=12
          ELSEIF(CDSUFF.EQ.'VENT.MERIDIEN') THEN
!                               Vent V a 10m
          KSEC1(6)=34
          KSEC1(8)=10
          KFCC=12
          ELSEIF(CDSUFF.EQ.'U.RAF.MOD.XFU') THEN
!                               Vent en rafale U
          KSEC1(6)=163
!          attention au niveau 10m
          KSEC1(8)=10
          KFCC=12
          ELSEIF(CDSUFF.EQ.'V.RAF.MOD.XFU') THEN
!                               Vent en rafale V
          KSEC1(6)=164
!         attention au niveau  10 m
          KSEC1(8)=10
          KFCC=12
          ELSEIF(CDSUFF.EQ.'MINI.TEMPERAT') THEN
!                               Temperature mini
          KSEC1(6)=16
          KSEC1(8)=2
          KFCC=12
          CALL POCHEC(CDOMT,KSEC1,KHCTPI)
          ELSEIF(CDSUFF.EQ.'MAXI.TEMPERAT')  THEN
!                                Temperature maxi
          KSEC1(6)=15
          KSEC1(8)=2
          KFCC=12
          CALL POCHEC(CDOMT,KSEC1,KHCTPI)
          ELSEIF(CDSUFF.EQ.'HUMI.RELATIVE') THEN
!                                 Humidite relative
           KSEC1(6)=52
           KSEC1(8)=2
           KFCC=12
          ELSEIF(CDSUFF.EQ.'HUMI.SPECIFIQ') THEN
!                                 Humidite specifique
           KSEC1(6)=51
           KSEC1(8)=2
           KFCC=12
          ELSE
!                               Autres  Arret pour l instant
            WRITE(*,*)' Champs sans reference grib ', CDNOMA
            KSEC1(6)=-999
          ENDIF
!
        ELSEIF(CDNOMA(1:3).EQ.'MSL') THEN
!
!       1.5 / CHAMPS  TOUT SEUL :> pmer
        CDPREF=CDNOMA(1:3)
        CDSUFF=CDNOMA(4:)
!
         IF(CDSUFF.EQ.'PRESSURE') THEN
         KSEC1(6)=2
         KSEC1(7)=102
         KSEC1(8)=0
         KSEC1(9)=0
         KFCC=12
         ELSEIF(CDSUFF.EQ.'_NHPRESSURE') THEN
         KSEC1(6)=2
         KSEC1(7)=102
         KSEC1(8)=0
         KSEC1(9)=0
         KFCC=12
         ELSE
!                       Autres
         KSEC1(6)=-999
         ENDIF
        ELSEIF(CDNOMA(1:3).EQ.'CLP') THEN
!
!       1.6 / CHAMPS  coucle limite planetaire
        CDPREF=CDNOMA(1:3)
        CDSUFF=CDNOMA(4:)
!
         IF(CDSUFF.EQ.'GEOPO.MOD.XFU'                                   &
     &   .OR.CDSUFF.EQ.'MHAUT.MOD.XFU') THEN
!             hauteur couche limite
         KSEC1(6)=165
         KSEC1(7)=1
         KFCC=16
         ELSEIF(CDSUFF.EQ.'MOCON.MOD.XFU') THEN
!             Diagnostic instantane de convergence d'humidite
         KSEC1(6)=166
         KSEC1(7)=1
         KFCC=16
         ELSE
!                       Autres
         WRITE(*,*)' Champs sans reference grib ', CDNOMA
         KSEC1(6)=-999
         ENDIF
!
        ELSEIF(CDNOMA(1:4).EQ.'ICAO') THEN
!
!       1.7/ CHAMPS AU NIVEAU DE ICAO (JOKE)
!
        CDPREF=CDNOMA(1:4)
        CDSUFF=CDNOMA(5:)
        KSEC1(7)=7
        KSEC1(8)=0
        KSEC1(9)=0
!
          IF(CDSUFF.EQ.'TROP.PRESSUR') THEN
!                               Pression au niveau de la tropopause
           KSEC1(6)=1
           KFCC=16
          ELSEIF(CDSUFF.EQ.'TROP.TEMPERA') THEN
!                               Temperature au niveau de la tropopause
           KSEC1(6)=11
           KFCC=12
          ELSE
!                       Autres
          KSEC1(6)=-999
          ENDIF
!
        ELSEIF(CDNOMA(1:3).EQ.'JET') THEN
!
!       1.8/ CHAMPS AU NIVEAU DU JET
!
        CDPREF=CDNOMA(1:3)
        CDSUFF=CDNOMA(4:)
        KSEC1(7)=6
        KSEC1(8)=0
        KSEC1(9)=0
!
          IF(CDSUFF.EQ.'PRESSURE') THEN
!                       Pression au niveau du jet
           KSEC1(6)=1
           KFCC=16
          ELSEIF(CDSUFF.EQ.'VENT_ZONAL') THEN
!                               Vent U au niveau du jet
           KSEC1(6)=33
           KFCC=12
          ELSEIF(CDSUFF.EQ.'VENT_MERIDIEN') THEN
!                       Vent V au niveau du jet
           KSEC1(6)=34
           KFCC=12
          ELSE
!               Autres
          KSEC1(6)=-999
          ENDIF


        ELSEIF(CDNOMA(1:3).EQ.'QNH') THEN
!
!	1.9/ CHAMPS AU NIVEAU DU CALAGE DE  L 'ALTIMETRE 
!
        CDPREF=CDNOMA(1:3)
        CDSUFF=CDNOMA(4:)
        KSEC1(1)=3
        KSEC1(7)=102
        KSEC1(8)=0
        KSEC1(9)=0
!
        IF(CDSUFF.EQ.'PRESSURE') THEN
!      			Pression au niveau du calage de l altimetre 
           KSEC1(6)=129
           KFCC=16
          ELSE
!               Autres
          KSEC1(6)=-999
          ENDIF
!
!      2.0/ CHAMPS SUR NIVEAUX
!
!
        ELSEIF(CDNOMA(1:1).EQ.'P') THEN
!
!      2.1/  CHAMP SUR UN NIVEAU ISOBARE
!
        CDPREF=CDNOMA(1:1)
        READ(UNIT=CDNOMA(2:),FMT='(I5.5)',ERR=300) KNIV
!       CAS 100 000 a regler
        IF(KNIV.EQ.0) KNIV=100000
!
          DO JJ=1,JPNZP
             IF(KNIV.EQ.INIVP(JJ)) THEN
             GO TO 212
             ENDIF
          ENDDO
          WRITE(*,*) 'attention NIVEAU NON STANDARD'
212       CONTINUE
          CDSUFF=CDNOMA(7:)//'  '
          KSEC1(7)=100
          KSEC1(8)= KNIV/100
          KSEC1(9)=0
!
          IF(CDSUFF.EQ.'GEOPOTENTI') THEN
!                       geopotentiel
          KSEC1(6)=6
          KFCC=16
          ELSEIF(CDSUFF.EQ.'TEMPERATUR') THEN
!                       temperature
          KSEC1(6)=11
          KFCC=12
          ELSEIF(CDSUFF.EQ.'HUMI_RELAT') THEN
!                       humidite relative
          KSEC1(6)=52
          KFCC=12
          ELSEIF(CDSUFF.EQ.'HUMI.SPECI') THEN
!                                 Humidite specifique
           KSEC1(6)=51
           KFCC=12
          ELSEIF(CDSUFF.EQ.'VENT_ZONAL') THEN
!                       Vent V
          KSEC1(6)=33
          KFCC=12
          ELSEIF(CDSUFF.EQ.'VENT_MERID') THEN
!                               Vent U
          KSEC1(6)=34
          KFCC=12
          ELSEIF(CDSUFF.EQ.'VITESSE_VE') THEN
!                               Vitesse Verticale
          KSEC1(6)=39
          KFCC=16
          ELSEIF(CDSUFF.EQ.'THETA_PRIM') THEN
!                               THETA PRIM
          KSEC1(6)=14
          KFCC=12
          ELSEIF(CDSUFF.EQ.'TEMPE_POTE') THEN
!                               temperature potentielle
          KSEC1(6)=13
          KFCC=12
          ELSEIF(CDSUFF.EQ.'ABS_VORTIC') THEN
!                               Tourbillon absolu (bdap)
          KSEC1(6)=41
          KFCC=16
          ELSEIF(CDSUFF.EQ.'POT_VORTIC') THEN
!                               Tourbillon potentielle (bdap)
          KSEC1(6)=4
!                      ancien code 149
          KFCC=16
          ELSEIF(CDSUFF.EQ.'DIVERGENCE') THEN
!                               Divergence
          KSEC1(6)=44
          KFCC=16
          ELSEIF(CDSUFF.EQ.'VORTICITY') THEN
!                       Tourbillon (experience)
          KSEC1(6)=43
          KFCC=16
          ELSEIF(CDSUFF.EQ.'FONC.COURA') THEN
!                       fonction de courant (experience)
          KSEC1(6)=35
          KFCC=24
          ELSEIF(CDSUFF.EQ.'POT.VITESS') THEN
!                        potentiel de vitesse( experience)
          KSEC1(6)=36
          KFCC=24
          ELSEIF(CDSUFF.EQ.'SURFMOCON') THEN
!             Diagnostic instantane de convergence d'humidite
!                attention considere comme SOL d ou (7) et (8)
         KSEC1(6)=166
         KSEC1(7)=1
         KSEC1(8)=0
         KFCC=16
          ELSEIF(CDSUFF.EQ.'WIND_VELOC') THEN
!                        Vitesse du vent ( experience)
          KSEC1(6)=32
          KFCC=24
!
          ELSEIF(CDSUFF.EQ.'O3') THEN
!             Rapport de melange volumique  d'Ozone
          KSEC1(1)=159
          KSEC1(6)= 1
          KFCC=12
          ELSEIF(CDSUFF.EQ.'NO2') THEN
!             Rapport de melange volumique  de Dioxyde d'azote
          KSEC1(1)=159
          KSEC1(6)= 2
          KFCC=12
          ELSEIF(CDSUFF.EQ.'NO') THEN
!             Rapport de melange volumique  de monoxide d'azote
          KSEC1(1)=159
          KSEC1(6)= 3
          KFCC=12
          ELSEIF(CDSUFF.EQ.'PAN') THEN
!             Rapport de melange volumique  de PeroxyAcetyl Nitrate
          KSEC1(1)=159
          KSEC1(6)= 4
          KFCC=12
          ELSEIF(CDSUFF.EQ.'HNO3') THEN
!             Rapport de melange volumique  d Acide nitrique
          KSEC1(1)=159
          KSEC1(6)= 5
          KFCC=12
          ELSEIF(CDSUFF.EQ.'SO2') THEN
!             Rapport de melange volumique  de Dioxyde de soufre
          KSEC1(1)=159
          KSEC1(6)= 6
          KFCC=12
          ELSEIF(CDSUFF.EQ.'CO') THEN
!             Rapport de melange volumique  de Monoxyde de carbone
          KSEC1(1)=159
          KSEC1(6)= 7
          KFCC=12
         ELSEIF(CDSUFF.EQ.'CH4') THEN
!             Rapport de melange volumique  de Methane
          KSEC1(1)=159
          KSEC1(6)= 8
          KFCC=12
         ELSEIF(CDSUFF.EQ.'C2H6') THEN
!             Rapport de melange volumique  d'Ethane
          KSEC1(1)=159
          KSEC1(6)= 9
          KFCC=12
         ELSEIF(CDSUFF.EQ.'NC4H10') THEN
!             Rapport de melange volumique  de  n-Butane
          KSEC1(1)=159
          KSEC1(6)= 10
          KFCC=12
         ELSEIF(CDSUFF.EQ.'C2H4') THEN
!             Rapport de melange volumique  d'Ethene
          KSEC1(1)=159
          KSEC1(6)= 11
          KFCC=12
         ELSEIF(CDSUFF.EQ.'C3H6') THEN
!             Rapport de melange volumique  de Propene
          KSEC1(1)=159
          KSEC1(6)= 12
          KFCC=12
        ELSEIF(CDSUFF.EQ.'OXYL') THEN
!             Rapport de melange volumique  d'Ortho-xylene
          KSEC1(1)=159
          KSEC1(6)= 13
          KFCC=12
        ELSEIF(CDSUFF.EQ.'C5H8') THEN
!             Rapport de melange volumique  d'Isoprene
          KSEC1(1)=159
          KSEC1(6)= 14
          KFCC=12
        ELSEIF(CDSUFF.EQ.'APINEN') THEN
!             Rapport de melange volumique  d'Alpha-pinene
          KSEC1(1)=159
          KSEC1(6)= 15
          KFCC=12
        ELSEIF(CDSUFF.EQ.'HCHO') THEN
!             Rapport de melange volumique  de  Formaldehyde
          KSEC1(1)=159
          KSEC1(6)= 16
          KFCC=12
        ELSEIF(CDSUFF.EQ.'CH3CHO') THEN
!             Rapport de melange volumique  d'Acetaldehyde
          KSEC1(1)=159
          KSEC1(6)= 17
          KFCC=12
       ELSEIF(CDSUFF.EQ.'GLYOX') THEN
!             Rapport de melange volumique  de Glyoxal
          KSEC1(1)=159
          KSEC1(6)= 18
          KFCC=12
       ELSEIF(CDSUFF.EQ.'MGLYOX') THEN
!             Rapport de melange volumique  de Methyl glyoxal
          KSEC1(1)=159
          KSEC1(6)= 19
          KFCC=12
       ELSEIF(CDSUFF.EQ.'CH3COE') THEN
!             Rapport de melange volumique  de Methyl ethyl cetone
          KSEC1(1)=159
          KSEC1(6)= 20
          KFCC=12
       ELSEIF(CDSUFF.EQ.'MAX_O3') THEN
!                     max quotidien ozone
          KSEC1(1)=159
          KSEC1(6)= 23
          KFCC=12
       ELSEIF(CDSUFF.EQ.'MAX_NO') THEN
!                     max quotidien  Monoxide d'azote
          KSEC1(1)=159
          KSEC1(6)= 25
          KFCC=12
       ELSEIF(CDSUFF.EQ.'MAX_NO2') THEN
!                     max quotidien  dioxide d'azote
          KSEC1(1)=159
          KSEC1(6)= 26
          KFCC=12
       ELSEIF(CDSUFF.EQ.'MAX_IUVCC') THEN
!                     max quotidien  indice UV ciel clair
          KSEC1(1)=159
          KSEC1(6)= 27
          KFCC=12
       ELSEIF(CDSUFF.EQ.'MAX_IUVCN') THEN
!                     max quotidien  indice UV ciel nuageux
          KSEC1(1)=159
          KSEC1(6)= 28
          KFCC=12
          ELSEIF(CDSUFF.EQ.'VERT.VELOC')THEN
!           Vitesse verticale en m s-1
               KSEC1(6)=40
               KFCC=16
          ELSEIF(CDSUFF.EQ.'SIM_REFLEC')THEN
!           bBz reflectivite  
               KSEC1(6)=31
               KSEC1(1)=159
               KFCC=16
          ELSEIF(CDSUFF.EQ.'SIM_REFLEC.MAX')THEN
!           bBz reflectivite
               KSEC1(6)=217
               KSEC1(1)=159
               KFCC=16
          ELSEIF(CDSUFF.EQ.'CLOUD_WATE'.OR.CDSUFF.EQ.'RAD_LIQUID')THEN
!          Contenu en eau nuage
               KSEC1(6)=32
               KSEC1(1)=159
               KFCC=16
          ELSEIF(CDSUFF.EQ.'RAIN')THEN
!          Contenu en eau de pluie du nuage
               KSEC1(6)=33
               KSEC1(1)=159
               KFCC=16
         ELSEIF(CDSUFF.EQ.'ICE_CRYSTA'.OR.CDSUFF.EQ.'RAD_SOLID_')THEN
!          Contenu en eau sous forme de glace du nuage
               KSEC1(6)=247
               KSEC1(1)=128
               KFCC=16
          ELSEIF(CDSUFF.EQ.'SNOW')THEN
!          Contenu en eau sous forme de neige  du nuage
               KSEC1(6)=34
               KSEC1(1)=159
               KFCC=16
          ELSEIF(CDSUFF.EQ.'GRAUPEL')THEN
!          Contenu en eau sous forme de graupel  du nuage
               KSEC1(6)=35
               KSEC1(1)=159
               KFCC=16
          ELSEIF(CDSUFF.EQ.'CLOUD_FRAC')THEN
!          fraction de nuage contenu dans la maille
               KSEC1(6)=36
               KSEC1(1)=159
               KFCC=16
          ELSEIF(CDSUFF.EQ.'TKE')THEN
!          energie cinetique turbulente
               KSEC1(6)=37
               KSEC1(1)=159
               KFCC=16
          ELSEIF(CDSUFF.EQ.'THETA_VIRT')THEN
!          Temperature potentielle virtuelle
               KSEC1(6)=38
               KSEC1(1)=159
               KFCC=16
          ELSEIF(CDSUFF.EQ.'DUST')THEN
!         concentration massique de poussieres desertique
               KSEC1(6)=93
               KSEC1(1)=159
               KFCC=12
          ELSEIF(CDSUFF.EQ.'HAIL') THEN
!         grele
               KSEC1(6)=100
               KSEC1(1)=159
               KFCC=12
        ELSEIF(CDSUFF.EQ.'BLACKC') THEN
!       concentration massique d aerosols carbones . unite : 10-6 kg.m-3
          KSEC1(1)=159
          KSEC1(6)= 195
          KFCC=12
        ELSEIF(CDSUFF.EQ.'DYNSAL') THEN
!       concentration massique d aerosols marins . unite : 10-6 kg.m-3
          KSEC1(1)=159
          KSEC1(6)= 189
          KFCC=12
        ELSEIF(CDSUFF.EQ.'PMANTH') THEN
!      concentration massique d aerosols carbones anthropiques . unite : 10-6 kg.m-3
          KSEC1(1)=159
          KSEC1(6)= 201
          KFCC=12
        ELSEIF(CDSUFF.EQ.'PM25') THEN
!      concentration massique de PM2.5 . unite : 10-6 kg.m-3
          KSEC1(1)=159
          KSEC1(6)= 207
          KFCC=12
        ELSEIF(CDSUFF.EQ.'PM10') THEN
!      concentration massique de PM10 . unite : 10-6 kg.m-3
          KSEC1(1)=159
          KSEC1(6)= 209
          KFCC=12
        ELSEIF(CDSUFF.EQ.'EDR') THEN
!      Eddy Dissipation Rate . unite : m^2.s-3  
          KSEC1(1)=128
          KSEC1(6)= 135
          KFCC=12
        ELSEIF(CDSUFF.EQ.'HUMID_DENS') THEN
!      densite de l'air  . unite :  kg.m-3 
          KSEC1(1)=1
          KSEC1(6)= 89
          KFCC=12
          ELSE
!                       Autres
          KSEC1(6)=-999
          ENDIF
!
        ELSEIF(CDNOMA(1:1).EQ.'H') THEN
!
!      2.2/ CHAMP SUR NIVEAU HAUTEUR
!
        CDPREF=CDNOMA(1:1)
        CDSUFF=CDNOMA(2:)
        READ(UNIT=CDNOMA(2:),FMT='(I5.5)',ERR=300) KNIV
        CDSUFF=CDNOMA(7:)//'  '
!
          DO JJ=1,JPNZH
             IF(KNIV.EQ.INIVH(JJ)) THEN
             GO TO 221
             ENDIF
          ENDDO
          WRITE(*,*) 'attention NIVEAU NON STANDARD'
221       CONTINUE
!
          KSEC1(7)=105
          KSEC1(8)=KNIV
          KSEC1(9)=0
          IF(CDSUFF.EQ.'PRESSURE') THEN
!                       pressure
          KSEC1(6)=1
          KFCC=16
          ELSEIF(CDSUFF.EQ.'TEMPERATUR') THEN
!                       temperature
          KSEC1(6)=11
          KFCC=12
          ELSEIF(CDSUFF.EQ.'HUMI_RELAT') THEN
!                       humidite relative
          KSEC1(6)=52
          KFCC=12
          ELSEIF(CDSUFF.EQ.'HUMI.SPECI') THEN
!                                 Humidite specifique
           KSEC1(6)=51
           KFCC=12
          ELSEIF(CDSUFF.EQ.'VENT_ZONAL') THEN
!                       Vent V
          KSEC1(6)=33
          KFCC=12
          ELSEIF(CDSUFF.EQ.'VENT_MERID') THEN
!                               Vent U
          KSEC1(6)=34
          KFCC=12
          ELSEIF(CDSUFF.EQ.'THETA_PRIM') THEN
!                               THETA PRIM
          KSEC1(6)=14
          KFCC=12
          ELSEIF(CDSUFF.EQ.'TEMPE_POTE') THEN
!                               temperature potentielle
          KSEC1(6)=13
          KFCC=12
          ELSEIF(CDSUFF.EQ.'ABS_VORTIC') THEN
!               Tourbillon absolu (bdap)
          KSEC1(6)=41
          KFCC=16
          ELSEIF(CDSUFF.EQ.'POT_VORTIC') THEN
!                               Tourbillon potentielle (bdap)
          KSEC1(6)=4
!                               ancien code 149
          KFCC=16
          ELSEIF(CDSUFF.EQ.'DIVERGENCE') THEN
!                                       Divergence
          KSEC1(6)=44
          KFCC=16
          ELSEIF(CDSUFF.EQ.'VORTICITY') THEN
!                               Tourbillon (experience)
          KSEC1(6)=43
          KFCC=16
          ELSEIF(CDSUFF.EQ.'FONC.COURA') THEN
!                       fonction de courant (experience)
          KSEC1(6)=35
          KFCC=24
          ELSEIF(CDSUFF.EQ.'POT.VITESS') THEN
!                        potentiel de vitesse (experience)
          KSEC1(6)=36
          KFCC=24
          ELSEIF(CDSUFF.EQ.'WIND_VELOC') THEN
!                        Vitesse du vent ( experience)
          KSEC1(6)=32
          KFCC=24
          ELSEIF(CDSUFF.EQ.'O3') THEN
!             Rapport de melange volumique  d'Ozone
          KSEC1(1)=159
          KSEC1(6)= 1
          KFCC=12
          ELSEIF(CDSUFF.EQ.'NO2') THEN
!             Rapport de melange volumique  de Dioxyde d'azote
          KSEC1(1)=159
          KSEC1(6)= 2
          KFCC=12
          ELSEIF(CDSUFF.EQ.'NO') THEN
!             Rapport de melange volumique  de monoxide d'azote
          KSEC1(1)=159
          KSEC1(6)= 3
          KFCC=12
          ELSEIF(CDSUFF.EQ.'PAN') THEN
!             Rapport de melange volumique  de PeroxyAcetyl Nitrate
          KSEC1(1)=159
          KSEC1(6)= 4
          KFCC=12
          ELSEIF(CDSUFF.EQ.'HNO3') THEN
!             Rapport de melange volumique  d Acide nitrique
          KSEC1(1)=159
          KSEC1(6)= 5
          KFCC=12
          ELSEIF(CDSUFF.EQ.'SO2') THEN
!             Rapport de melange volumique  de Dioxyde de soufre
          KSEC1(1)=159
          KSEC1(6)= 6
          KFCC=12
          ELSEIF(CDSUFF.EQ.'CO') THEN
!             Rapport de melange volumique  de Monoxyde de carbone
          KSEC1(1)=159
          KSEC1(6)= 7
          KFCC=12
         ELSEIF(CDSUFF.EQ.'CH4') THEN
!             Rapport de melange volumique  de Methane
          KSEC1(1)=159
          KSEC1(6)= 8
          KFCC=12
         ELSEIF(CDSUFF.EQ.'C2H6') THEN
!             Rapport de melange volumique  d'Ethane
          KSEC1(1)=159
          KSEC1(6)= 9
          KFCC=12
         ELSEIF(CDSUFF.EQ.'NC4H10') THEN
!             Rapport de melange volumique  de  n-Butane
          KSEC1(1)=159
          KSEC1(6)= 10
          KFCC=12
         ELSEIF(CDSUFF.EQ.'C2H4') THEN
!             Rapport de melange volumique  d'Ethene
          KSEC1(1)=159
          KSEC1(6)= 11
          KFCC=12
         ELSEIF(CDSUFF.EQ.'C3H6') THEN
!             Rapport de melange volumique  de Propene
          KSEC1(1)=159
          KSEC1(6)= 12
          KFCC=12
        ELSEIF(CDSUFF.EQ.'OXYL') THEN
!             Rapport de melange volumique  d'Ortho-xylene
          KSEC1(1)=159
          KSEC1(6)= 13
          KFCC=12
        ELSEIF(CDSUFF.EQ.'C5H8') THEN
!             Rapport de melange volumique  d'Isoprene
          KSEC1(1)=159
          KSEC1(6)= 14
          KFCC=12
        ELSEIF(CDSUFF.EQ.'APINEN') THEN
!             Rapport de melange volumique  d'Alpha-pinene
          KSEC1(1)=159
          KSEC1(6)= 15
          KFCC=12
        ELSEIF(CDSUFF.EQ.'HCHO') THEN
!             Rapport de melange volumique  de  Formaldehyde
          KSEC1(1)=159
          KSEC1(6)= 16
          KFCC=12
        ELSEIF(CDSUFF.EQ.'CH3CHO') THEN
!             Rapport de melange volumique  d'Acetaldehyde
          KSEC1(1)=159
          KSEC1(6)= 17
          KFCC=12
       ELSEIF(CDSUFF.EQ.'GLYOX') THEN
!             Rapport de melange volumique  de Glyoxal
          KSEC1(1)=159
          KSEC1(6)= 18
          KFCC=12
       ELSEIF(CDSUFF.EQ.'MGLYOX') THEN
!             Rapport de melange volumique  de Methyl glyoxal
          KSEC1(1)=159
          KSEC1(6)= 19
          KFCC=12
       ELSEIF(CDSUFF.EQ.'CH3COE') THEN
!             Rapport de melange volumique  de Methyl ethyl cetone
          KSEC1(1)=159
          KSEC1(6)= 20
          KFCC=12
       ELSEIF(CDSUFF.EQ.'MAX_O3') THEN
!                     max quotidien ozone
          KSEC1(1)=159
          KSEC1(6)= 23
          KFCC=12
       ELSEIF(CDSUFF.EQ.'MAX_NO') THEN
!                     max quotidien  Monoxide d'azote
          KSEC1(1)=159
          KSEC1(6)= 25
          KFCC=12
       ELSEIF(CDSUFF.EQ.'MAX_NO2') THEN
!                     max quotidien  dioxide d'azote
          KSEC1(1)=159
          KSEC1(6)= 26
          KFCC=12
       ELSEIF(CDSUFF.EQ.'MAX_IUVCC') THEN
!                     max quotidien  indice UV ciel clair
          KSEC1(1)=159
          KSEC1(6)= 27
          KFCC=12
       ELSEIF(CDSUFF.EQ.'MAX_IUVCN') THEN
!                     max quotidien  indice UV ciel nuageux
          KSEC1(1)=159
          KSEC1(6)= 28
          KFCC=12
          ELSEIF(CDSUFF.EQ.'VERT.VELOC')THEN
!           Vitesse verticale en m s-1
               KSEC1(6)=40
               KFCC=16
          ELSEIF(CDSUFF.EQ.'SIM_REFLEC')THEN
!           bBz reflectivite
               KSEC1(6)=31
               KSEC1(1)=159
               KFCC=16
          ELSEIF(CDSUFF.EQ.'CLOUD_WATE'.OR.CDSUFF.EQ.'RAD_LIQUID')THEN
!          Contenu en eau nuage
               KSEC1(6)=32
               KSEC1(1)=159
               KFCC=16
          ELSEIF(CDSUFF.EQ.'RAIN')THEN
!          Contenu en eau de pluie du nuage
               KSEC1(6)=33
               KSEC1(1)=159
               KFCC=16
         ELSEIF(CDSUFF.EQ.'ICE_CRYSTA'.OR.CDSUFF.EQ.'RAD_SOLID_')THEN
!          Contenu en eau sous forme de glace du nuage
               KSEC1(6)=247
               KSEC1(1)=128
               KFCC=16
          ELSEIF(CDSUFF.EQ.'SNOW')THEN
!          Contenu en eau sous forme de neige  du nuage
               KSEC1(6)=34
               KSEC1(1)=159
               KFCC=16
          ELSEIF(CDSUFF.EQ.'GRAUPEL')THEN
!          Contenu en eau sous forme de graupel  du nuage
               KSEC1(6)=35
               KSEC1(1)=159
               KFCC=16
          ELSEIF(CDSUFF.EQ.'CLOUD_FRAC')THEN
!          fraction de nuage contenu dans la maille
               KSEC1(6)=36
               KSEC1(1)=159
               KFCC=16
          ELSEIF(CDSUFF.EQ.'TKE')THEN
!          energie cinetique turbulente
               KSEC1(6)=37
               KSEC1(1)=159
               KFCC=16
          ELSEIF(CDSUFF.EQ.'THETA_VIRT')THEN
!          Temperature potentielle virtuelle
               KSEC1(6)=38
               KSEC1(1)=159
               KFCC=16
          ELSEIF(CDSUFF.EQ.'DUST')THEN
!         concentration massique de poussieres desertique
               KSEC1(6)=93
               KSEC1(1)=159
               KFCC=12
          ELSEIF(CDSUFF.EQ.'HAIL') THEN
!         grele
               KSEC1(6)=100
               KSEC1(1)=159
               KFCC=12
        ELSEIF(CDSUFF.EQ.'BLACKC') THEN
!       concentration massique d aerosols carbones . unite : 10-6 kg.m-3
          KSEC1(1)=159
          KSEC1(6)= 195
          KFCC=12
        ELSEIF(CDSUFF.EQ.'DYNSAL') THEN
!       concentration massique d aerosols marins . unite : 10-6 kg.m-3
          KSEC1(1)=159
          KSEC1(6)= 189
          KFCC=12
        ELSEIF(CDSUFF.EQ.'PMANTH') THEN
!      concentration massique d aerosols carbones anthropiques . unite : 10-6 kg.m-3
          KSEC1(1)=159
          KSEC1(6)= 201
          KFCC=12
        ELSEIF(CDSUFF.EQ.'PM25') THEN
!      concentration massique de PM2.5 . unite : 10-6 kg.m-3
          KSEC1(1)=159
          KSEC1(6)= 207
          KFCC=12
        ELSEIF(CDSUFF.EQ.'PM10') THEN
!      concentration massique de PM10 . unite : 10-6 kg.m-3
          KSEC1(1)=159
          KSEC1(6)= 209
          KFCC=12

          ELSE
!                       Autres
          WRITE(*,*)' Champs sans reference grib ', CDNOMA
          KSEC1(6)=-999
          ENDIF
!
        ELSEIF(CDNOMA(1:1).EQ.'V') THEN
!
!      2.3/  CHAMP SUR UN NIVEAU ISO PV tourbillon potentiel
!         niveau :    unite SI  K m2 s-1 kg-1
!         mais l'unite retenu est le 10 eme de( PVU ou UTP 10-6 SI)
!
        CDPREF=CDNOMA(1:1)
        READ(UNIT=CDNOMA(2:),FMT='(I3.3)',ERR=300) KNIV
!
          CDSUFF=CDNOMA(5:)//'    '
          KSEC1(7)=117
!                           ancien code 160
          KSEC1(8)= KNIV*100
!                        anciennement   en PVU = kniv/10
!                        maintenant   milli PVU
          KSEC1(9)=0
!
          IF(CDSUFF.EQ.'GEOPOTENTIEL') THEN
!                       geopotentiel
          KSEC1(6)=6
          KFCC=16
          ELSEIF(CDSUFF.EQ.'TEMPERATURE') THEN
!                       temperature
          KSEC1(6)=11
          KFCC=12
          ELSEIF(CDSUFF.EQ.'PRESSURE') THEN
!                       pressure
          KSEC1(6)=1
          KFCC=16
          ELSEIF(CDSUFF.EQ.'HUMI_RELAT') THEN
!                       humidite relative
          KSEC1(6)=52
          KFCC=12
          ELSEIF(CDSUFF.EQ.'HUMI_RELATIV') THEN
!                       humidite relative
          KSEC1(6)=52
                KFCC=12
          ELSEIF(CDSUFF.EQ.'HUMI.SPECI') THEN
!                                 Humidite specifique
           KSEC1(6)=51
           KFCC=12
          ELSEIF(CDSUFF.EQ.'VENT_ZONAL') THEN
!                       Vent V
          KSEC1(6)=33
          KFCC=12
          ELSEIF(CDSUFF.EQ.'VENT_MERIDIE') THEN
!                               Vent U
          KSEC1(6)=34
          KFCC=12
          ELSEIF(CDSUFF.EQ.'VITESSE_VE') THEN
!                               Vitesse Verticale
          KSEC1(6)=39
          KFCC=16
          ELSEIF(CDSUFF.EQ.'VITESSE_VERT') THEN
!                               Vitesse Verticale
          KSEC1(6)=39
                KFCC=16
          ELSEIF(CDSUFF.EQ.'TEMPE_POTENT') THEN
!                               temperature potentielle
          KSEC1(6)=13
          KFCC=12
          ELSEIF(CDSUFF.EQ.'ABS_VORTICIT') THEN
!                               Tourbillon absolu
          KSEC1(6)=41
          KFCC=16
          ELSEIF(CDSUFF.EQ.'DIVERGENCE') THEN
!                               Divergence
          KSEC1(6)=44
          KFCC=16
         ELSEIF(CDSUFF.EQ.'THETA_PRIM_W') THEN
!                               THETA PRIM
          KSEC1(6)=14
          KFCC=12
          ELSEIF(CDSUFF.EQ.'WIND_VELOC') THEN
!                        Vitesse du vent ( experience)
          KSEC1(6)=32
          KFCC=24
          ELSEIF(CDSUFF.EQ.'TKE')THEN
!          energie cinetique turbulente
               KSEC1(6)=37
               KSEC1(1)=159
               KFCC=16
          ELSEIF(CDSUFF.EQ.'CLOUD_FRACTI')THEN
!          fraction de nuage contenu dans la maille
               KSEC1(6)=36
               KSEC1(1)=159
               KFCC=16
        ELSEIF(CDSUFF.EQ.'CLOUD_WATER'.OR.CDSUFF.EQ.'RAD_LIQUID_W')THEN
!          Contenu en eau nuage
               KSEC1(6)=32
               KSEC1(1)=159
               KFCC=16
        ELSEIF(CDSUFF.EQ.'ICE_CRYSTAL'.OR.CDSUFF.EQ.'RAD_SOLID_WA')THEN
!          Contenu en eau sous forme de glace du nuage
               KSEC1(6)=247
               KSEC1(1)=128
               KFCC=16

          ELSE
!                       Autres
          WRITE(*,*)' Champs sans reference grib ', CDNOMA
          KSEC1(6)=-999
          ENDIF
!
        ELSEIF(CDNOMA(1:1).EQ.'T') THEN
!
!      2.4/  CHAMP SUR UN NIVEAU ISENTROPE temperature potentielle
!
        CDPREF=CDNOMA(1:1)
        READ(UNIT=CDNOMA(2:),FMT='(I3.3)',ERR=300) KNIV
          CDSUFF=CDNOMA(5:)//'    '
          KSEC1(7)=107
!                          107 dans la version operationnelle ?
          KSEC1(8)= KNIV
          KSEC1(9)=0
!
          IF(CDSUFF.EQ.'GEOPOTENTIEL') THEN
!                       geopotentiel
          KSEC1(6)=6
          KFCC=16
          ELSEIF(CDSUFF.EQ.'TEMPERATURE') THEN
!                       temperature
          KSEC1(6)=11
          KFCC=12
          ELSEIF(CDSUFF.EQ.'PRESSURE') THEN
!                       pressure
          KSEC1(6)=1
          KFCC=16
          ELSEIF(CDSUFF.EQ.'HUMI_RELAT') THEN
!                       humidite relative
          KSEC1(6)=52
          KFCC=12
          ELSEIF(CDSUFF.EQ.'HUMI.SPECIFI') THEN
!                                 Humidite specifique
           KSEC1(6)=51
           KFCC=12
          ELSEIF(CDSUFF.EQ.'VENT_ZONAL') THEN
!                       Vent V
          KSEC1(6)=33
          KFCC=12
          ELSEIF(CDSUFF.EQ.'VENT_MERIDIE') THEN
!                               Vent U
          KSEC1(6)=34
          KFCC=12
          ELSEIF(CDSUFF.EQ.'VITESSE_VE') THEN
!                               Vitesse Verticale
          KSEC1(6)=39
          KFCC=16
          ELSEIF(CDSUFF.EQ.'ABS_VORTIC') THEN
!                               Tourbillon absolu
          KSEC1(6)=41
          KFCC=16
          ELSEIF(CDSUFF.EQ.'POT_VORTICIT') THEN
!                               Tourbillon potentiel
           KSEC1(6)=4
!                        ancienne valeur 149
          KFCC=16
          ELSEIF(CDSUFF.EQ.'DIVERGENCE') THEN
!                               Divergence
          KSEC1(6)=44
          KFCC=16
          ELSE
!                       Autres
          WRITE(*,*)' Champs sans reference grib ', CDNOMA
          KSEC1(6)=-999
          ENDIF
!
        ELSEIF(CDNOMA(1:1).EQ.'S') THEN
!
!      2.5/  CHAMP SPECTRAUX ou NIVEAU MODELE
!
         IF(CDNOMA(2:).EQ.'PECSURFGEOPOTEN ') THEN
!               SPECTRAL   RELIEF     GEOPOTENTIEL
             CDPREF=CDNOMA(1:4)
             CDSUFF=CDNOMA(5:)
             KSEC1(7)=109
             KSEC1(6)=8
             KSEC1(8)=1
             KFCC=24
          ELSE
          CDPREF=CDNOMA(1:1)
          READ(UNIT=CDNOMA(2:),FMT='(I3.3)',ERR=300) KNIV
!
          CDSUFF=CDNOMA(5:)//'    '
          KSEC1(7)=109
          KSEC1(8)= KNIV

!
          IF(CDSUFF.EQ.'FONC.COURANT') THEN
!                       fonction de courant
          KSEC1(6)=35
          KFCC=24
          ELSEIF(CDSUFF.EQ.'POT.VITESSE') THEN
          KSEC1(6)=36
          KFCC=24
          ELSEIF(CDSUFF.EQ.'PRESSURE') THEN
!                       pressure
          KSEC1(6)=1
          KFCC=16
          ELSEIF(CDSUFF.EQ.'GEOPOTENTIEL') THEN
!                               GEOPOTENTIEL
          KSEC1(6)=8
          KFCC=24
          ELSEIF(CDSUFF.EQ.'TEMPERATURE') THEN
!                       temperature
          KSEC1(6)=11
          KFCC=12
          ELSEIF(CDSUFF.EQ.'HUMI.SPECIFI') THEN
!                                 Humidite specifique
           KSEC1(6)=51
           KFCC=12
          ELSEIF(CDSUFF.EQ.'HUMI_RELATIV') THEN
!                       humidite relative
          KSEC1(6)=52
          KFCC=12

          ELSEIF(CDSUFF.EQ.'VENT_ZONAL') THEN
!                       Vent V
          KSEC1(6)=33
          KFCC=12
          ELSEIF(CDSUFF.EQ.'VENT_MERIDIE') THEN
!                               Vent U
          KSEC1(6)=34
          KFCC=12
          ELSEIF(CDSUFF.EQ.'VITESSE_VERT') THEN
!                               Vitesse Verticale
          KSEC1(6)=39
                KFCC=16
          ELSEIF(CDSUFF.EQ.'VORTICITY') THEN
!                               Tourbillon
          KSEC1(6)=43
          KFCC=16
          ELSEIF(CDSUFF.EQ.'DIVERGENCE') THEN
!                               Divergence
          KSEC1(6)=44
          KFCC=16

          ELSEIF(CDSUFF.EQ.'O3') THEN
!               Rapport de melange volumique  d'Ozone
          KSEC1(1)=159
          KSEC1(6)= 1
          KFCC=12
          ELSEIF(CDSUFF.EQ.'NO2') THEN
!               Rapport de melange volumique  de Dioxyde d'azote
          KSEC1(1)=159
          KSEC1(6)= 2
          KFCC=12
          ELSEIF(CDSUFF.EQ.'NO') THEN
!               Rapport de melange volumique  de monoxide d'azote
          KSEC1(1)=159
          KSEC1(6)= 3
          KFCC=12
          ELSEIF(CDSUFF.EQ.'PAN') THEN
!               Rapport de melange volumique  de PeroxyAcetyl Nitrate
          KSEC1(1)=159
          KSEC1(6)= 4
          KFCC=12
          ELSEIF(CDSUFF.EQ.'HNO3') THEN
!               Rapport de melange volumique  d Acide nitrique
          KSEC1(1)=159
          KSEC1(6)= 5
          KFCC=12
          ELSEIF(CDSUFF.EQ.'SO2') THEN
!               Rapport de melange volumique  de Dioxyde de soufre
          KSEC1(1)=159
          KSEC1(6)= 6
          KFCC=12
          ELSEIF(CDSUFF.EQ.'CO') THEN
!               Rapport de melange volumique  de Monoxyde de carbone
          KSEC1(1)=159
          KSEC1(6)= 7
          KFCC=12
         ELSEIF(CDSUFF.EQ.'CH4') THEN
!               Rapport de melange volumique  de Methane
          KSEC1(1)=159
          KSEC1(6)= 8
          KFCC=12
         ELSEIF(CDSUFF.EQ.'C2H6') THEN
!               Rapport de melange volumique  d'Ethane
          KSEC1(1)=159
          KSEC1(6)= 9
          KFCC=12
         ELSEIF(CDSUFF.EQ.'NC4H10') THEN
!               Rapport de melange volumique  de        n-Butane
          KSEC1(1)=159
          KSEC1(6)= 10
          KFCC=12
         ELSEIF(CDSUFF.EQ.'C2H4') THEN
!               Rapport de melange volumique  d'Ethene
          KSEC1(1)=159
          KSEC1(6)= 11
          KFCC=12
         ELSEIF(CDSUFF.EQ.'C3H6') THEN
!               Rapport de melange volumique  de Propene
          KSEC1(1)=159
          KSEC1(6)= 12
          KFCC=12
         ELSEIF(CDSUFF.EQ.'OXYL') THEN
!               Rapport de melange volumique  d'Ortho-xylene
          KSEC1(1)=159
          KSEC1(6)= 13
          KFCC=12
         ELSEIF(CDSUFF.EQ.'C5H8') THEN
!               Rapport de melange volumique  d'Isoprene
          KSEC1(1)=159
          KSEC1(6)= 14
          KFCC=12
         ELSEIF(CDSUFF.EQ.'APINEN') THEN
!               Rapport de melange volumique  d'Alpha-pinene
          KSEC1(1)=159
          KSEC1(6)= 15
          KFCC=12
         ELSEIF(CDSUFF.EQ.'HCHO') THEN
!               Rapport de melange volumique  de        Formaldehyde
          KSEC1(1)=159
          KSEC1(6)= 16
          KFCC=12
         ELSEIF(CDSUFF.EQ.'CH3CHO') THEN
!               Rapport de melange volumique  d'Acetaldehyde
          KSEC1(1)=159
          KSEC1(6)= 17
          KFCC=12
         ELSEIF(CDSUFF.EQ.'GLYOX') THEN
!               Rapport de melange volumique  de Glyoxal
          KSEC1(1)=159
          KSEC1(6)= 18
          KFCC=12
         ELSEIF(CDSUFF.EQ.'MGLYOX') THEN
!               Rapport de melange volumique  de Methyl glyoxal
          KSEC1(1)=159
          KSEC1(6)= 19
          KFCC=12
         ELSEIF(CDSUFF.EQ.'CH3COE') THEN
!               Rapport de melange volumique  de Methyl ethyl cetone
          KSEC1(1)=159
          KSEC1(6)= 20
          KFCC=12
          ELSEIF(CDSUFF.EQ.'PLUIE STRATI')THEN
!                               Precipitation  Strati
           KSEC1(6)=62
           KSEC1(7)=1
           KSEC1(8)=0
           KSEC1(9)=0
           KFCC=16

          ELSEIF(CDSUFF.EQ.'PLUIE CONVEC')THEN
!                               Precipitation eau convective
           KSEC1(6)=63
           KSEC1(7)=1
           KSEC1(8)=0
           KSEC1(9)=0
           KFCC=16
          ELSEIF(CDSUFF.EQ.'VERT.VELOC')THEN
!           Vitesse verticale en m s-1
               KSEC1(6)=40
               KFCC=16
          ELSEIF(CDSUFF.EQ.'SIM_REFLEC')THEN
!           bBz reflectivite
               KSEC1(6)=31
               KSEC1(1)=159
               KFCC=16
          ELSEIF(CDSUFF.EQ.'CLOUD_WATE'.OR.CDSUFF.EQ.'RAD_LIQUID')THEN
!          Contenu en eau nuage
               KSEC1(6)=32
               KSEC1(1)=159
               KFCC=16
          ELSEIF(CDSUFF.EQ.'RAIN')THEN
!          Contenu en eau de pluie du nuage
               KSEC1(6)=33
               KSEC1(1)=159
               KFCC=16
          ELSEIF(CDSUFF.EQ.'ICE_CRYSTA'.OR.CDSUFF.EQ.'RAD_SOLID_')THEN
!          Contenu en eau sous forme de glace du nuage
               KSEC1(6)=247
               KSEC1(1)=128
               KFCC=16
          ELSEIF(CDSUFF.EQ.'SNOW')THEN
!          Contenu en eau sous forme de neige  du nuage
               KSEC1(6)=34
               KSEC1(1)=159
               KFCC=16
          ELSEIF(CDSUFF.EQ.'GRAUPEL')THEN
!          Contenu en eau sous forme de graupel  du nuage
               KSEC1(6)=35
               KSEC1(1)=159
               KFCC=16
          ELSEIF(CDSUFF.EQ.'CLOUD_FRAC')THEN
!          fraction de nuage contenu dans la maille
               KSEC1(6)=36
               KSEC1(1)=159
               KFCC=16
          ELSEIF(CDSUFF.EQ.'TKE')THEN
!          energie cinetique turbulente
               KSEC1(6)=37
               KSEC1(1)=159
               KFCC=16
          ELSEIF(CDSUFF.EQ.'THETA_VIRT')THEN
!          Temperature potentielle virtuelle
               KSEC1(6)=38
               KSEC1(1)=159
               KFCC=16
          ELSEIF(CDSUFF.EQ.'HAIL') THEN
!         grele
               KSEC1(6)=100
               KSEC1(1)=159
               KFCC=12
          ELSE
!        Autres champs non referencee
         WRITE(*,*)' Champs sans reference grib ', CDNOMA
         CDPREF=CDNOMA(1:4)
         CDSUFF=CDNOMA(4:)
         KSEC1(6)=-999
           ENDIF
          ENDIF

         ELSEIF(CDNOMA(1:1).EQ.'C') THEN
!
!     3.1/  CHAMP CANAL Satellite   AROME
!
          CDPREF=CDNOMA(1:4)
          READ(UNIT=CDNOMA(2:),FMT='(I3.3)',ERR=300) INIVC
          CDSUFF=CDNOMA(5:)//'    '
!   attention  5 est un  _

          KSEC1(1)=129
          KSEC1(8)=0
          KSEC1(9)=0
          KFCC=12
          KNIV=0

          IF(CDSUFF.EQ.'_METEOSAT_07') THEN
          KSEC1(6)=1
!   on considere que c'est une temperature 
          KSEC1(7)=100
!     theoriquement identifiant de satellite
!     INIVC canal du satellite 
          SELECT CASE(INIVC)
            CASE (1) ; KSEC1(8)=64
            CASE (2) ; KSEC1(8)=115
!        autre satellite possible rentree ici 
          END SELECT
         ELSE IF(CDSUFF.EQ.'_METEOSAT_09') THEN
          KSEC1(6)=1
!   on considere que c'est une temperature
          KSEC1(7)=100
!     theoriquement identifiant de satellite
!     INIVC canal du satellite
          SELECT CASE(INIVC)
            CASE (1) ; KSEC1(8)=39
            CASE (2) ; KSEC1(8)=62
            CASE (3) ; KSEC1(8)=73
            CASE (4) ; KSEC1(8)=87
            CASE (5) ; KSEC1(8)=97
            CASE (6) ; KSEC1(8)=108
            CASE (7) ; KSEC1(8)=120
            CASE (8) ; KSEC1(8)=134
!        autre satellite possible rentree ici
          END SELECT
         ELSE IF(CDSUFF.EQ.'_GOES_11_IMA') THEN
          KSEC1(6)=1
!   on considere que c'est une temperature 
          KSEC1(7)=100
!     theoriquement identifiant de satellite
!     INIVC canal du satellite 
          SELECT CASE(INIVC)
            CASE (1) ; KSEC1(8)=39
            CASE (2) ; KSEC1(8)=67
            CASE (3) ; KSEC1(8)=107
            CASE (4) ; KSEC1(8)=110
          END SELECT
         ELSE IF(CDSUFF.EQ.'_GOES_12_IMA') THEN
          KSEC1(6)=1
!   on considere que c'est une temperature 
          KSEC1(7)=100
!     theoriquement identifiant de satellite
!     INIVC canal du satellite 
          SELECT CASE(INIVC)
            CASE (1) ; KSEC1(8)=39
            CASE (2) ; KSEC1(8)=67
            CASE (3) ; KSEC1(8)=107
            CASE (4) ; KSEC1(8)=110
          END SELECT
         ELSE IF(CDSUFF.EQ.'_MTSAT_01_IM') THEN
          KSEC1(6)=1
!   on considere que c'est une temperature 
          KSEC1(7)=100
!     theoriquement identifiant de satellite
!     INIVC canal du satellite 
!     les canaux sont inverses sur MTSAT2
          SELECT CASE(INIVC)
            CASE (4) ; KSEC1(8)=39
            CASE (3) ; KSEC1(8)=67
            CASE (2) ; KSEC1(8)=107
            CASE (1) ; KSEC1(8)=110
          END SELECT
         ELSE
!        Autres champs non referencee
         KSEC1(6)=-999
          ENDIF

         ELSEIF(CDNOMA(1:1).EQ.'K') THEN
!
!     4.1/  CHAMP SUR NIVEAU  K
!

          IF(CDNOMA(2:2).EQ.'B'.OR.CDNOMA(2:2).EQ.'T') THEN
          CDPREF=CDNOMA(1:2)

          READ(UNIT=CDNOMA(3:),FMT='(I3.3)',ERR=300) INIVC
          KNIV=INIVC
          CDSUFF=CDNOMA(6:)//'   '
!      iso zero calcule de bas en haut ou de haut en bas

          KSEC1(1)=128
          KSEC1(8)=INIVC*100 + 15
!      de facon a avoir 27315 ou 26315

          KSEC1(9)=0

          IF(CDSUFF.EQ.'ISOT_PRESS') THEN
!                      pression
          KSEC1(1)=254
! ------------------------ a preciser  la table :juste pour experience
          KSEC1(6)=1
          KSEC1(7)=115
          KFCC=16
          ELSEIF(CDSUFF.EQ.'ISOT_ALTIT') THEN
!        Altitude en m Isotherme a zero celcius ou -10
!  attention pas de difference entre les calculs par le haut par le bas
         KSEC1(1)=128
         KSEC1(6)=8
         KSEC1(7)=115
         KFCC=16
         ELSE
!        Autres champs non referencee  en KB KT
         KSEC1(6)=-999
          ENDIF
!
         ENDIF

         ELSEIF(CDNOMA(1:1).EQ.'F') THEN
!
!      5/ CHAMP SUR NIVEAU  F AMSL altitude above mean sea level 
!
        CDPREF=CDNOMA(1:1)
        CDSUFF=CDNOMA(2:)
        READ(UNIT=CDNOMA(2:),FMT='(I4.4)',ERR=300) KNIV
        CDSUFF=CDNOMA(6:)//'  '
!
          KSEC1(1)=1
!                    niveau  
          KSEC1(7)=103
          KSEC1(8)=KNIV
          KSEC1(9)=0
          IF(CDSUFF.EQ.'PRESSURE') THEN
!      			pressure
          KSEC1(6)=1
          KFCC=16
          ELSEIF(CDSUFF.EQ.'TEMPERATURE') THEN
!      			temperature
          KSEC1(6)=11
          KFCC=12
          ELSEIF(CDSUFF.EQ.'HUMI_RELATI') THEN
!      			humidite relative
          KSEC1(6)=52
          KFCC=12
          ELSEIF(CDSUFF.EQ.'HUMI.SPECIF') THEN
!				  Humidite specifique
           KSEC1(6)=51
           KFCC=12                                     
          ELSEIF(CDSUFF.EQ.'VENT_ZONAL') THEN
!      			Vent V
          KSEC1(6)=33
          KFCC=12
          ELSEIF(CDSUFF.EQ.'VENT_MERIDI') THEN
! 				Vent U
          KSEC1(6)=34
         ELSEIF(CDSUFF.EQ.'HUMID_DENSI') THEN
!                densite de l'air  . unite :  kg.m-3 

          KSEC1(6)= 89
          KFCC=12
         ELSE
!        Autres champs non referencee  en F 
          KSEC1(6)=-999
         ENDIF
!
!        EXOTISME !!!!
!
!
         ELSEIF(CDNOMA(1:3).EQ.'INT') THEN
         CDPREF=CDNOMA(1:3)
         CDSUFF=CDNOMA(4:)
           IF(CDSUFF.EQ.'SURFGEOPOTENT') THEN

!                          RELIEF     GEOPOTENTIEL
             KSEC1(6)=8
             KSEC1(7)=1
             KSEC1(8)=0
             KFCC=16
           ENDIF
!

          ELSE
!
!        Autres champs non referencee
!
         WRITE(*,*)' Champs sans reference grib ', CDNOMA
        CDPREF=CDNOMA(1:4)
        CDSUFF=CDNOMA(4:)
        KSEC1(6)=-999
!
        ENDIF
!
!------- valeur de l'echeance precedente ( prob marine)
!         mise a zero mais necessaire pour pochec
        KSEC1(19)=0
!
        RETURN
!
300     CONTINUE
        KSEC1(6)=-999
        RETURN
        ENDSUBROUTINE PROCOR2
