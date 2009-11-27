MODULE DOMAIN_MOD
  !
  !Version 2008.0710 JD Gril
  !
#include "mykind.h"
  !
  ! Usage : subdo [(namelist|File) [namelist]]
  !
  USE PARKIND1, ONLY : JPIM, JPRB
  USE CONSTANTES_STANDART, ONLY : FPI
  USE NEW_TYPES, ONLY : DELTA
  USE EGGPACK, ONLY : NBPTS, PARAM_PROJ, XY, REF_DATAS, LATLON_TO_XY, XY_TO_LATLON, XY_NEW_TO_STD_ORIGIN, XY_STD_TO_NEW_ORIGIN
  USE EGGANGLES, ONLY : LOLA, ANGLE_DOMAIN, LOLAR, LOLAD

  IMPLICIT NONE

  INTERFACE LIMIT
     MODULE PROCEDURE LIMIT_NBP, LIMIT_PDL 
  END INTERFACE

CONTAINS 
  FUNCTION CLOSER_FROM_SWNE(SW,NE,P_PJ,CDR,NBPR,RDEL,NBP) RESULT (CCD)
    ! Usage : donne le centre d'un domaine de taille NBP defini par ses coins
    ! par rapport a une grille definie par (P_PJ,CDR,NBPR,RDEL)
    ! NB : si NBP n'est pas fourni alors le point est le plus proche d'un point
    ! de la grille
    TYPE(LOLA)                                               :: CCD    
    TYPE(PARAM_PROJ), INTENT(IN)                             :: P_PJ
    TYPE(LOLA), INTENT(IN)                                   :: SW,NE,CDR
    TYPE(DELTA), INTENT(IN)                                  :: RDEL
    TYPE(NBPTS), INTENT(IN),OPTIONAL                         :: NBP
    TYPE(NBPTS), INTENT(IN)                                  :: NBPR 
    TYPE(NBPTS)                                    :: TNBP

    IF (PRESENT(NBP)) THEN
       TNBP = NBP
    ELSE
       TNBP%ONX = 1
       TNBP%ONY = 1
    ENDIF 
    CCD = CLOSER(SWNE_TO_CENTER(SW,NE,P_PJ),P_PJ,CDR,NBPR,RDEL,TNBP)
  END FUNCTION CLOSER_FROM_SWNE

  FUNCTION SWNE_TO_CENTER(SW,NE,P_PJ) RESULT (CCD)
    ! Usage : donne le centre d'une aire definie par ses coins dans une projection P_PJ
    TYPE(LOLA)                                               :: CCD    
    TYPE(PARAM_PROJ), INTENT(IN)                             :: P_PJ
    TYPE(LOLA), INTENT(IN)                                   :: SW,NE
    TYPE (XY)                                      :: XY_SW,XY_NE,XY_CCD
    REAL(KIND=JPRB)                                :: TPI

    TPI      = FPI()    
    XY_SW    = LATLON_TO_XY(ANGLE_DOMAIN(LOLAR(SW),TPI,'-+','R'),P_PJ,TPI)
    XY_NE    = LATLON_TO_XY(ANGLE_DOMAIN(LOLAR(NE),TPI,'-+','R'),P_PJ,TPI)
    XY_CCD%X = (XY_SW%X+XY_NE%X)/2.0
    XY_CCD%Y = (XY_SW%Y+XY_NE%Y)/2.0
    CCD      = ANGLE_DOMAIN(LOLAD(XY_TO_LATLON(XY_CCD,P_PJ,TPI)),TPI,'-+','D') 
  END FUNCTION SWNE_TO_CENTER

  FUNCTION LIMIT_NBP(P_NBP,P_CEN,P_PDL,CEN,PDL,P_PJ) result (R_NBP)
    TYPE(LOLA), INTENT(IN)                                   :: P_CEN, CEN
    TYPE(DELTA), INTENT(IN)                                  :: P_PDL, PDL
    TYPE(NBPTS), INTENT(IN)                                  :: P_NBP
    TYPE(PARAM_PROJ), INTENT(IN)                             :: P_PJ       
    TYPE(NBPTS)                                              :: R_NBP
    TYPE (XY)                                      :: XY_CEN,XY_P_CEN
    REAL(KIND=JPRB)                                :: TPI
    ! Usage : fonction donnant le nombre de points max d'un sous-domaine (CEN,PDL,P_PJ) 
    ! d'un domaine (P_NBP,P_CEN,P_PDL,P_PJ)
    TPI       = FPI()
    ! Travaillons sur une grille reguliere
    XY_CEN    = LATLON_TO_XY(ANGLE_DOMAIN(LOLAR(CEN),TPI,'-+','R'),P_PJ,TPI)
    XY_P_CEN  = LATLON_TO_XY(ANGLE_DOMAIN(LOLAR(P_CEN),TPI,'-+','R'),P_PJ,TPI)
    R_NBP%ONX = INT((((((P_NBP%ONX-1)*(P_PDL%ONX/2.0))-ABS(XY_CEN%X-XY_P_CEN%X))*2.0)/PDL%ONX)+1)
    R_NBP%ONY = INT((((((P_NBP%ONY-1)*(P_PDL%ONY/2.0))-ABS(XY_CEN%Y-XY_P_CEN%Y))*2.0)/PDL%ONY)+1)   
  END FUNCTION LIMIT_NBP

  FUNCTION LIMIT_PDL(P_NBP,P_CEN,P_PDL,CEN,NBP,P_PJ) result (R_PDL)
    TYPE(LOLA), INTENT(IN)                                   :: P_CEN, CEN
    TYPE(DELTA), INTENT(IN)                                  :: P_PDL
    TYPE(NBPTS), INTENT(IN)                                  :: P_NBP, NBP
    TYPE(PARAM_PROJ), INTENT(IN)                             :: P_PJ       
    TYPE(DELTA)                                              :: R_PDL
    TYPE (XY)                                      :: XY_CEN,XY_P_CEN
    REAL(KIND=JPRB)                                :: TPI
    ! Usage : fonction donnant la resol max d'un sous-domaine (CEN,NBP,P_PJ) 
    ! d'un domaine (P_NBP,P_CEN,P_NBP,P_PJ)
    TPI       = FPI()
    ! Travaillons sur une grille reguliere
    XY_CEN    = LATLON_TO_XY(ANGLE_DOMAIN(LOLAR(CEN),TPI,'-+','R'),P_PJ,TPI)
    XY_P_CEN  = LATLON_TO_XY(ANGLE_DOMAIN(LOLAR(P_CEN),TPI,'-+','R'),P_PJ,TPI)
    R_PDL%ONX = ((((P_NBP%ONX-1)*(P_PDL%ONX/2.0))-ABS(XY_CEN%X-XY_P_CEN%X))*2.0)/(NBP%ONX-1)
    R_PDL%ONY = ((((P_NBP%ONY-1)*(P_PDL%ONY/2.0))-ABS(XY_CEN%Y-XY_P_CEN%Y))*2.0)/(NBP%ONY-1)   
  END FUNCTION LIMIT_PDL

  FUNCTION CLOSER(CD,P_PJ,CDR,NBPR,RDEL,NBP) RESULT (CCD)
    ! Usage : Cette fonction sert a definir le centre CCD d'un domaine (de taille NBP) de meme grille
    ! qu'un domaine deja defini (P_PJ,CDR,RDEL,NBPR) a partir d'une position souhaitee CD.
    ! la definition du centre souhaite depend de la position de celui-ci sur la grille ou "1/2" grille
    ! ainsi que de celle du centre de reference : soit sur la grille (nombre de point impair) ou "1/2" grille
    ! (nombre de point pair). Ceci entraine la necessite de NBPR,NBP : nombre de point de grille de reference
    ! et nombre de point souhaite. En effet le couple (CDR,NBPR) permet de definir un point de reference
    ! sur la grille, par ex : si NBPR est pair alors CDR est sur la demi grille et on prend comme reference
    ! (CDR - (Resolution/2)).
    ! NB : Pour determiner un point CCD sur une grille (P_PJ,CDR,RDEL,NBPR) le plus proche d'une valeur
    ! souhaitee CD il faut specifier NBP%ONX=NBP%ONY=1 (domaine souhaite reduit a un point : son centre
    ! est sur la grille car nombre de point impair) ou l'omettre.
    ! definition de la grille : CDR,RDEL
    ! definition de la projection : P_PJ
    ! point souhaite : CD
    ! point atteint : CCD

    TYPE(LOLA)                                               :: CCD    
    TYPE(PARAM_PROJ), INTENT(IN)                             :: P_PJ
    TYPE(LOLA), INTENT(IN)                                   :: CD,CDR
    TYPE(DELTA), INTENT(IN)                                  :: RDEL
    TYPE(NBPTS), INTENT(IN),OPTIONAL                         :: NBP
    TYPE(NBPTS), INTENT(IN)                                  :: NBPR
    TYPE (XY)                                      :: XY_CD,XY_CCD
    TYPE(DELTA)                                    :: EDEL
    REAL(KIND=JPRB)                                :: TPI
    TYPE(NBPTS)                                    :: TNBP

    TPI = FPI()
    IF (PRESENT(NBP)) THEN
       TNBP = NBP
    ELSE
       TNBP%ONX = 1
       TNBP%ONY = 1
    ENDIF
    ! Travaillons sur une grille reguliere
    XY_CD    = LATLON_TO_XY(ANGLE_DOMAIN(LOLAR(CD),TPI,'-+','R'),P_PJ,TPI)
    ! le point XY_CDR est sur la grille ou 1/2 grille , faisons en l'origine du referentiel
    ! pour calculer (NINT) le point de grille XY_CCD le plus proche de XY_CD
    print *,"S",XY_CD
    ! choisissons CDR comme nouvelle origine
    XY_CD    = XY_STD_TO_NEW_ORIGIN(ANGLE_DOMAIN(CDR,TPI,'-+','D'),XY_CD,P_PJ,TPI)
    ! PB de la parite des points de grille / centre necessitant ou non
    ! un shift (EDELX) d'une demi maille avant choix du point le plus proche suivit ou non
    ! par un anti-shift de meme valeur 
    ! ----------------------------
    ! |   \NBPR|        |        |
    ! |    \   |  Pair  | Impair |
    ! | NBP \  |        |        |
    ! |--------|--------|--------|
    ! | Pair   |   0    | -Res/2 |
    ! |--------|--------|--------|
    ! | Impair | -Res/2 |   0    |
    ! ----------------------------
    print *,"C",XY_CD
    ! calcul du shift
    EDEL%ONX=(RDEL%ONX/2.0)*MOD(MOD(TNBP%ONX,2)+MOD(NBPR%ONX,2),2)
    EDEL%ONY=(RDEL%ONY/2.0)*MOD(MOD(TNBP%ONY,2)+MOD(NBPR%ONY,2),2)
    print *,EDEL,RDEL  
    ! point le plus proche et anti-shift
    XY_CCD%X = (NINT((XY_CD%X-EDEL%ONX)/RDEL%ONX)*RDEL%ONX)+EDEL%ONX
    XY_CCD%Y = (NINT((XY_CD%Y-EDEL%ONY)/RDEL%ONY)*RDEL%ONY)+EDEL%ONY
    print *,"C",XY_CCD
    ! Revenons en origine Std
    XY_CCD   = XY_NEW_TO_STD_ORIGIN(ANGLE_DOMAIN(CDR,TPI,'-+','D'),XY_CCD,P_PJ,TPI)
    print *,"S",XY_CCD
    ! Revenons en LatLon
    CCD      = ANGLE_DOMAIN(LOLAD(XY_TO_LATLON(XY_CCD,P_PJ,TPI)),TPI,'-+','D') 
  END FUNCTION CLOSER
END MODULE DOMAIN_MOD

