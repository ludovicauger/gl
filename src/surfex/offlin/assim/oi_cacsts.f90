!****---------------------------------------------------------------------------
!****   CACSTS : INITIALISE LES CHAMPS DE SURFACE
!****   ------
!****  Auteurs :   CB 01/91, BU 05/92, VC 05/93, DG 03/94, PA 09/95, DG 05/96
!****      Mod : E. Bazile 01/97 Soustraction du biais moyen de temperature
!****                            et/ou d'humidite pour les increments utilises
!****                            pour l'analyse de l'eau du sol
!****      Mod : D. Giard  03/99 ACSOL -> ACSOLW
!****            E. Bazile , F. Bouyssel : Remplacement du logique LLLACW par
!****                une fonction continue ZDACW (LSOLV).
!****      Mod : F. Taillefer 09/02 : mise a jour constantes surface selon SST
!****      Mod : F. Bouyssel 02/04 : Seuil utilisant l'angle zenithal solaire
!****      Mod : E. Bazile 01/2007 : Parametre pour la correction PSNS et WPI
!        M.Hamrud      01-Jul-2006  Revised surface fields
!        A.Trojakova   27-Jun-2007 bugfixing ZV10M (surface pointers)
!****---------------------------------------------------------------------------

SUBROUTINE OI_CACSTS(KNBPT,PT2INC,PH2INC,                 &
& IDAT,NSSSSS,                                           &
& PTP,PWP,PTL,                                           &
& PSNS,                                                  &
& PTS,PWS,                                               &
& PTCLS,PHCLS,PUCLS,PVCLS,PSSTC,PWPINC1,PWPINC2,PWPINC3, &
& PT2MBIAS,PH2MBIAS,                                     &
& PRRCL,PRRSL,PRRCN,PRRSN,PATMNEB,PEVAP,PEVAPTR,         &
& PITM,PVEG,PALBF,PEMISF,PZ0F,                           &      
& PIVEG,PARG,PD2,PSAB,PLAI,PRSMIN,PZ0H,                  &
& PTSC,PTPC,PWSC,PWPC,PSNC,                              &                                               
& PGELAT,PGELAM,PGEMU)

!****---------------------------------------------------------------------------
!**  BUT : INITIALISE LES CHAMPS DE SURFACE PROGNOSTIQUES
!**  ---
!**  SEQUENCE D'APPEL :
!**  ----------------
!**        CALL CACSTS(....)

!**  ARGUMENTS D'ENTREE :
!**  ------------------        
!**                               
!**        - EXPLICITE - 
!**                      KNBPT  : nombre reel de points traites
!**                      PT2INC : increment d'analyse de T2m
!**                      PH2INC : increment d'analyse de Hu2m
!**                      PSP_SB,PSP_SG,PSP_RR,PSD_VF,PSD_VV,PSD_VX,PSP_CI,PSP_X2    : 
!**                      buffer des champs pdg de l'analyse
!**                      PGELAM, PGELAT, PGEMU : coordonnees geographiques

!**  ARGUMENTS DE SORTIE : 
!**  -------------------
!**  EXTERNES : CAVEGI (FCTVEG) - ACSOLW - TSL
!**  --------

!**  ALGORITHME : - INITIALISE LA TEMPERATURE DE SURFACE.
!**  ----------   - INITIALISE LA TEMPERATURE PROFONDE.
!**               - INITIALISE LE RESERVOIR DE SURFACE.
!**               - INITIALISE LE RESERVOIR PROFOND.
!**               - CORRIGE LA QUANTITE DE NEIGE.
!***-----------------------------------------------------------------

IMPLICIT NONE
 
INTEGER,INTENT(IN)    :: KNBPT, IDAT, NSSSSS
INTEGER :: IDJ, IH, JROF
INTEGER :: NECHGU, NTVGLA
INTEGER :: MINDJ, NNEBUL, NNEIGT, NNEIGW, NR_SM_WP
INTEGER :: J, NSEAICE, NLISSEW

REAL   ,INTENT(IN)    :: PT2INC(KNBPT) 
REAL   ,INTENT(IN)    :: PH2INC(KNBPT) 
REAL   ,INTENT(INOUT) :: PTP(KNBPT)
REAL   ,INTENT(INOUT) :: PWP(KNBPT)
REAL   ,INTENT(INOUT) :: PTL(KNBPT)
REAL   ,INTENT(INOUT) :: PSNS(KNBPT)
REAL   ,INTENT(INOUT) :: PTS(KNBPT)
REAL   ,INTENT(INOUT) :: PWS(KNBPT)
REAL   ,INTENT(INOUT) :: PTCLS(KNBPT) 
REAL   ,INTENT(INOUT) :: PHCLS(KNBPT) 
REAL   ,INTENT(INOUT) :: PUCLS(KNBPT)
REAL   ,INTENT(INOUT) :: PVCLS(KNBPT)
REAL   ,INTENT(INOUT) :: PSSTC(KNBPT)
REAL   ,INTENT(INOUT) :: PWPINC1(KNBPT)
REAL   ,INTENT(INOUT) :: PWPINC2(KNBPT)
REAL   ,INTENT(INOUT) :: PWPINC3(KNBPT)
REAL   ,INTENT(INOUT) :: PT2MBIAS(KNBPT)
REAL   ,INTENT(INOUT) :: PH2MBIAS(KNBPT)
REAL   ,INTENT(IN)    :: PRRCL(KNBPT)
REAL   ,INTENT(IN)    :: PRRSL(KNBPT)
REAL   ,INTENT(IN)    :: PRRCN(KNBPT)
REAL   ,INTENT(IN)    :: PRRSN(KNBPT)
REAL   ,INTENT(IN)    :: PATMNEB(KNBPT)
REAL   ,INTENT(IN)    :: PEVAP(KNBPT)
REAL   ,INTENT(IN)    :: PEVAPTR(KNBPT)
REAL   ,INTENT(INOUT) :: PITM(KNBPT) 
REAL   ,INTENT(INOUT) :: PVEG(KNBPT) 
REAL   ,INTENT(INOUT) :: PALBF(KNBPT)
REAL   ,INTENT(INOUT) :: PEMISF(KNBPT)
REAL   ,INTENT(INOUT) :: PZ0F(KNBPT)
REAL   ,INTENT(INOUT) :: PIVEG(KNBPT)
REAL   ,INTENT(INOUT) :: PARG(KNBPT)
REAL   ,INTENT(INOUT) :: PD2(KNBPT)
REAL   ,INTENT(INOUT) :: PSAB(KNBPT) 
REAL   ,INTENT(INOUT) :: PLAI(KNBPT)
REAL   ,INTENT(INOUT) :: PRSMIN(KNBPT)
REAL   ,INTENT(INOUT) :: PZ0H(KNBPT)
REAL   ,INTENT(IN)    :: PTSC(KNBPT)
REAL   ,INTENT(IN)    :: PTPC(KNBPT)
REAL   ,INTENT(IN)    :: PWSC(KNBPT)
REAL   ,INTENT(IN)    :: PWPC(KNBPT)
REAL   ,INTENT(IN)    :: PSNC(KNBPT) 
REAL   ,INTENT(IN)    :: PGELAT(KNBPT) 
REAL   ,INTENT(IN)    :: PGELAM(KNBPT) 
REAL   ,INTENT(IN)    :: PGEMU(KNBPT)

REAL  :: VGAT1(24),VGAT2(24),VGAT3(24)
REAL  :: VGBT1(24),VGBT2(24),VGBT3(24)
REAL  :: VGCT1(24),VGCT2(24)
REAL  :: VGAH1(24),VGAH2(24),VGAH3(24)
REAL  :: VGBH1(24),VGBH2(24),VGBH3(24)
REAL  :: VGCH1(24),VGCH2(24)
REAL  :: SIGT2MP(24),SIGHP2(24)
REAL  :: SIGHP1,SIGT2MR,SIGH2MR

REAL  :: SIGH2MP
REAL  :: VGST,VGSH,VGPT1,VGPH1,VGPT2,VGPH2,G1,G2,G3,G4

REAL :: ZITS(KNBPT), ZITP(KNBPT), ZIWS(KNBPT), ZIWP(KNBPT)
REAL :: ZIVEG(KNBPT), ZWFC(KNBPT), ZWWILT(KNBPT)
REAL :: ZWSMX(KNBPT), ZWPMX(KNBPT), ZWPI(KNBPT), ZWSAT(KNBPT)
REAL :: ZISN(KNBPT)

REAL    :: GCONV,RD1,RTINER,WCRIN,WPMX,WSMX,TMERGL,RZHZ0G
REAL    :: SODELX(0:9)
REAL    :: RCLIMCA, RCLISST, RSNSA, RSNSB, RWPIA, RWPIB
REAL    :: SALBB, SALBM, SEMIB, SEMIM, SZZ0B
REAL    :: ANEBUL, RCLIMN, RCLIMTP, RCLIMTS, RCLIMV, RCLIMWP
REAL    :: RCLIMWS, SCOEFH, SCOEFT, SEVAP, SICE, SIGH2MO
REAL    :: SIGT2MO, SNEIGT, SNEIGW, SPRECIP, SWFC, V10MX
REAL    :: RA_SM_WP, SMU0

REAL    :: RPI, RTT, RG, ADWR

REAL    :: ZCLIM, ZCLIMCA, ZCOEF, ZCWPH, ZCWPT, ZCWSH,&
 & ZCWST, ZDW, ZECHGU, ZEPS, ZEPW, ZEVAP, ZGEL, &
 & ZH2D, ZHEFF, ZHSA, ZHSP, ZLAISRS, ZMSN, ZNEIG, &
 & ZPDN, ZPDS, ZPDT, ZPRECIP, ZSNA, ZSNC, ZT2D, &
 & ZTEFF, ZTINER, ZTPC, ZTSC, ZV10M, ZVEG, ZWP, &
 & ZWPA, ZWPC, ZWPD, ZWPD1, ZWPD2, ZWPDX, ZWPMIN, &
 & ZWPR, ZWSA, ZWSC, ZWSD, ZWSD1, ZWSD2, ZWSMSPI, &
 & ZWSR, ZZH, ZZT, ZDACW, ZMU0, ZMU0M, ZPDM, ZPDV

LOGICAL :: LHUMID, LIMVEG, LISSEW, L_SM_WP, LSGOBS
LOGICAL :: LLDHMT, LFGEL, LCLIM

REAL :: ZZVEG

!**-----------------------------------------------------------------------
!**  - 1 - Initialisations, diagnostics.
!**        ----------------------------

!*   1.1  Constantes
!
! NECHGU : ECHEANCE DU GUESS EN HEURES (0 A 30).
NECHGU=6

! DEFINE FUNDAMENTAL CONSTANTS, GEOIDE, THERMODYNAMIC CONSTANTS, TRANSITION OF PHASE

RPI=2.0*ASIN(1.0)
RTT=273.16     
RG=9.80665

!LFGEL   : CLE D'APPEL DU GEL DE L'EAU DU SOL AVEC ISBA (LSOLV)
!        : KEY FOR SOIL FREEZING WITH ISBA (LSOLV)
!          ( ACSOL, ACDROV)
LFGEL=.TRUE.
LCLIM=.TRUE.

!  Characteristics of ice and sea 
!SODELX(0:9): DISCRETISATION VERTICALE DU SOL (MAXI 10 COUCHES)
!           : SOIL VERTICAL DISCRETIZATION (MAX 10 LAYERS)
!GCONV      : FACTEUR DE CHANGEMENT D'UNITE (MASSE VOL. DE L'EAU LIQUIDE)
!RD1        : EPAISSEUR DU RESERVOIR SUPERFICIEL.
!           : UPPER RESERVOIR DEPTH.
!RTINER     : RAPPORT DES INERTIES THERMIQUES PROFONDEUR/SURFACE.
!           : RATIO OF THE DEEP/SURFACE THERMAL INERTIAS.
!WCRIN      : QUANTITE CRITIQUE POUR LA NEIGE MI-COUVRANTE.
!           : CRITICAL TRANSITION VALUE FOR SNOW DEPTH (HALF-COVER).
!WPMX       : VALEUR MAXIMUN POUR LE CONTENU EN EAU EN PROFONDEUR.
!               : MAXIMUM VALUE FOR DEEP SOIL WATER CONTENT.
!WSMX       : VALEUR MAXIMUN POUR LE CONTENU EN EAU DE SURFACE.
!           : MAXIMUM VALUE FOR SURFACE SOIL WATER CONTENT.
!NTVGLA     : INDICE DE VEGETATION SUR GLACE.
!TMERGL     : TEMPERATURE DE FONTE DE LA GLACE DE MER.
!           : MELTING TEMPERATURE OF FLOATING ICE.
!RZHZ0G     : RAPPORT LONGUEUR DE RUGOSITE THERMIQUE SUR LONGUEUR
!             RUGOSITE DYNAMIQUE DE LA BANQUISE


SODELX(0)=1.0/SQRT(1.0+2.0*RPI)
DO J=1,9
  SODELX(J)=SODELX(J-1)*2.0*RPI
ENDDO
GCONV=1.E3
RD1=1.E-2
RTINER=5.
WCRIN=10.
WPMX=100.
WSMX=20.
NTVGLA=2
TMERGL=271.23 
RZHZ0G=1.0

!nactex, canali
!  RCLIMCA : coef. de rappel vers la climatologie des champs de surface
!  RCLISST : coef. de rappel vers la climatologie de SST
!  NSEAICE : utilsation limite glace SSM/I (et nb de jours de retard possible)
!  RSNSA   : Coefficient pour l'analyse de neige
!  RSNSB   : Coefficient pour l'analyse de neige
!  RWPIA   : Coefficient pour l'analyse de l'eau gelee
!  RWPIB   : Coefficient pour l'analyse de l'eau gelee
!RCLIMCA=0.045
RCLIMCA = 0.
!RCLISST=0.05 ! as in the original cacsts
RCLISST = 0.05
NSEAICE = 0
RWPIA = 0.025
RWPIB = 2.  
RSNSA = 0.025
RSNSB = 1.0 

!yomcli
!  SALBN,SALBX,SALBM,SALBG,SALBB,SALBD : albedo
!  SEMIN,SEMIX,SEMIM,SEMIG,SEMIB,SEMID : emissivity
!  (minimum,maximum,sea,ice,sea ice,desert)
!  SZZ0N,SZZ0M,SZZ0B,SZZ0U,SZZ0D : roughness length
!  (minimum,sea,sea-ice,urban areas,desert)

SALBM = 0.07
SALBB = 0.65
SEMIM = 0.96
SEMIB = 0.97
SZZ0B = 0.001

! NACVEG, QACVEG
!****--------------------------------------------------------------------------
!****   QACVEG : Contient les variables controlant l'analyse de
!****   ------   surface associee a ISBA

! coefficients definissant la dependance des coefficients d'interpolation
! optimale de l'analyse d'humidite par rapport aux caracteristiques de surface,
! pour une heure donnee de la journee de reference (1<=i<=24)
! vg= indice de vegetation   h=indice foliaire/resistance stomatique minimale
! ws/T2m  : (1-vg)*(aT1+aT2*vg+aT3*vg**2) *(wfc-wwilt)/dwr
! ws/Hu2m : (1-vg)*(aH1+aH2*vg+aH3*vg**2) *(wfc-wwilt)/dwr
! wp/T2m  : [(1-vg)*(bT1+bT2*vg+bT3*vg**2)+h*vg*(cT1+cT2*vg)] *(wfc-wwilt)/dwr
! wp/Hu2m : [(1-vg)*(bT1+bH2*vg+bH3*vg**2)+h*vg*(cH1+cH2*vg)] *(wfc-wwilt)/dwr
! VGAT1 , VGAT2 , VGAT3
! VGAH1 , VGAH2 , VGAH3
! VGBT1 , VGBT2 , VGBT3 , VGCT1 , VGCT2
! VGBH1 , VGBH2 , VGBH3 , VGCH1 , VGCH2

! ecarts-type d'erreurs de "prevision",
! pour une heure donnee de la journee de reference (1<=i<=24)
! T2m  -> SIGT2MP
! Hu2m -> sigH2mp= SIGHP1+SIGHP2*vg  depend des caracteristiques de surface

! ecarts-type d'erreurs d'observation et texture de reference
! T2m  -> SIGT2MR
! Hu2m -> SIGH2MR
! ADWR -> (wfc-wwilt) (ref)

! ecarts-type d'erreurs d'observation
! T2m  -> SIGT2MO
! Hu2m -> SIGH2MO
! LSGOBS : activee si l'une des valeurs ci-dessus differe de la reference

! seuils sur la force du vent a 10m , la duree du jour , les precipitations,
! ws/wfc, evaporation en (mm/jour), presence de glace
!   V10MX , MINDJ , SPRECIP , SWFC  , SEVAP , SICE , SMU0

! cles et coefficients de reglage
!     LIMVEG : activation de la limitation a wp > veg*wwilt
!     LHUMID : activation de la clef LIMVEG  ou du seuil SWFC limitee
!     LISSEW : activation du lissage des increments de wp (si NLISSEW=3)
!     NLISSEW: nombre de reseaux anterieurs utilisables pour le lissage
!     ANEBUL , NNEBUL : dependance par rapport a la nebulosite
!     SNEIGT , NNEIGT : dependance par rapport a la neige (T)
!     SNEIGW , NNEIGW : dependance par rapport a la neige (w)
! coefficients pour le retrait du biais de T2m et Hu2m
!     SCOEFT , SCOEFH : =0. pas de retrait / =1. increment mis a zero

! champs d'increments pour le lissage (transfert dans GPPBUF de RINCW)
!     RINCW(jrof,j)  j=1/2/3 pour reseau courant - 06h/12h/18h
!     CINCW(j) : nom des champs d'increments dans les fichiers ARPEGE

! biais moyen
!     RBIAT(jrof) : biais moyen de temperature }  tableaux supprimes et mis dans
!     RBIAH(jrof) : biais moyen d'humidite     }   GPPBUF (adresse: MCANRI0)

! reglage du rappel clim
!     RCLIMTS : coef. multiplicateur de RCLIMCA pour Ts
!     RCLIMTP : coef. multiplicateur de RCLIMCA pour Tp
!     RCLIMWS : coef. multiplicateur de RCLIMCA pour Ws
!     RCLIMWP : coef. multiplicateur de RCLIMCA pour Wp
!     RCLIMN  : impact de la fraction de neige
!     RCLIMV  : coef. multiplicateur sur desert pour Ws, Wp

!NACVEG

!***
!*** conditions d'analyse
!***  LIMVEG  : si wp >= veg*wwilt
!***  MINDJ   : duree du jour minimale (heure)
!***  V10MX   : seuil sur le module du vent (analyse) a 10m
!***  SPRECIP : seuil sur les precipitations (prevues) en mm
!***  SEVAP   : seuil l'evaporation inst. en (mm/jour)
!***  SICE    : seuil sur la quantite totale de glace (Kg/m2)
!***  SMU0    : seuil utilisant l'angle zenithal solaire
!***  SWFC    : seuil sur ws/wfc (pas d'analyse de ws si ws > SWFC*wfc)
!*** ponderations
!***  LHUMID  : humidification seulement si wp < veg*wwilt
!***          : assechement seulement si ws > SWFC*wfc (pour ws)
!***  LISSEW  : lissage des increments de wp (moyenne glissante sur 24h)
!***  SIGT2MO : ecart-type d'erreur "d'observation" sur T2m
!***  SIGH2MO : ecart-type d'erreur "d'observation" sur Hu2m
!***  ANEBUL  : reduction maximale par la nebulosite
!***  NNEBUL  : puissance de la nebulosite prise en compte
!***            nebulosite moyenne neb <--> poids 1-ANEBUL*neb**NNEBUL
!***  SNEIGT  : seuil sur la fraction de la maille recouverte de neige (T)
!***  NNEIGT  : coefficient de ponderation (T)
!***  SNEIGW  : seuil sur la fraction de la maille recouverte de neige (w)
!***  NNEIGW  : coefficient de ponderation (w)
!*** retrait du biais sur T2m et Hu2m
!***  SCOEFT  : coefficient pour le retrait du biais de temperature
!***  SCOEFH  : coefficient pour le retrait du biais d'humidite
!***            =0 pas de retrait. =1 increment mis a zero
!*** reglage du rappel clim
!***  RCLIMTS : coef. multiplicateur de RCLIMCA pour Ts
!***  RCLIMTP : coef. multiplicateur de RCLIMCA pour Tp
!***  RCLIMWS : coef. multiplicateur de RCLIMCA pour Ws
!***  RCLIMWP : coef. multiplicateur de RCLIMCA pour Wp
!***  RCLIMN  : impact de la fraction de neige
!***  RCLIMV  : coef. multiplicateur sur desert pour Ws, Wp
!*** lissage spatial du SWI et modification de Wp a partir du SWI lisse
!***  L_SM_WP : lissage spatial du SWI (Soil Wetness Index) et modif Wp
!***  NR_SM_WP: nombre d'appel de la routine de lissage spatial du SWI
!***  RA_SM_WP: distance caracteristique du lissage spatial (en metres)
!***
!***---------------------------------------------------------------------

ANEBUL=0.75
LHUMID=.TRUE.
LIMVEG=.TRUE.
LISSEW=.FALSE.
MINDJ=6
NNEBUL=1
NNEIGT=0
NNEIGW=1
RCLIMN=0.
RCLIMTP=0.
RCLIMTS=0.
RCLIMV=1.
RCLIMWP=0.1
RCLIMWS=0.
SCOEFH=0.
SCOEFT=0.
SEVAP=0.
SICE=5
SIGH2MO=.1 !observation error for HU2m
SIGT2MO=1.0 ! observation error for T2m
SNEIGT=1.
SNEIGW=0.
SPRECIP=.3
SWFC=1.0
V10MX=10.
L_SM_WP=.FALSE.
NR_SM_WP=1
RA_SM_WP=5000.0
SMU0=7.

!
! PARAMETERS TO SWITCH ON CASMSWI - SPATIAL SMOOTHING OF SWI (SOIL WETNESS INDEX)
! THEN CHANGING OF Wp ( TOTAL SOIL WATER CONTENT) IN CANARI OI. 
! CASMSWI IS CALLED BY CANARI
!L_SM_WP=.TRUE.
!NR_SM_WP=1
!RA_SM_WP=5000.0
!

ZEPS   = 1.E-13
ZEPW   = 1.E-3
ZECHGU = REAL(NECHGU) * 3600.

!**  1. Initialisation des polynomes bruts et des champs de reference.    
!
CALL  OI_CAVEGI(VGAT1,VGAT2,VGAT3,VGBT1,VGBT2,VGBT3,VGCT1,VGCT2,&
& VGAH1,VGAH2,VGAH3,VGBH1,VGBH2,VGBH3,VGCH1,VGCH2,      &
& SIGHP1,SIGT2MR,SIGH2MR,SIGT2MO,SIGH2MO,SIGT2MP,SIGHP2,&
& LSGOBS,NLISSEW,ADWR)
!
!
!*    Seuil d'evaporation min. pour analyse de W (SEVAP en mm/jour)

ZEVAP  = -SEVAP / 86400.

!*   1.2  Initialisation des variables intermediaires
!

DO JROF = 1 , KNBPT
  ZIVEG(JROF) = ANINT(PIVEG(JROF))
  IF (LFGEL) THEN
    ZWPI(JROF) = PTL(JROF)
  ELSE
    ZWPI (JROF) = 0.0
  ENDIF
ENDDO
LLDHMT = .FALSE.
 
!
CALL OI_ACSOLW (1,KNBPT,&
& PARG,PD2,PITM,ZIVEG,PSAB, &
& LLDHMT, &
& ZWFC, ZWPMX, ZWSAT, ZWSMX, ZWWILT)
  
!**---------------------------------------------------------------------
!**  - 2 - Calcul des champs analyses.

DO JROF = 1 , KNBPT

! stockage des champs prevus

    ZITS(JROF) = PTS(JROF)
    ZITP(JROF) = PTP(JROF)
    ZIWS(JROF) = PWS(JROF)
    ZIWP(JROF) = PWP(JROF)
    ZVEG       = PVEG(JROF)
    ZISN(JROF) = PSNS(JROF)
    ZNEIG      = MAX(0.0,PSNS(JROF)/(PSNS(JROF)+WCRIN))

!
! analyse de surface ou rappel vers la climatologie, sur terre

    IF (PITM(JROF) > 0.5.AND.(RCLIMCA >= 0.0)) THEN

! analyse de surface


!*   2.O  Initialisations pour l'analyse de surface

! conditions locales d'analyse effective des champs de surface
! calcul du temps solaire local utile
!
        ZV10M=SQRT(PUCLS(JROF)**2+PVCLS(JROF)**2)
        ZPRECIP = MAX(0.,PRRCL(JROF))+ MAX(0.,PRRSL(JROF)) &
         & + MAX(0.,PRRCN(JROF))+ MAX(0.,PRRSN(JROF)) 

        CALL OI_TSL(IDAT,NSSSSS,PGELAT(JROF),PGELAM(JROF),ZMU0,ZMU0M,IH)
        ZMU0 = ZMU0M
        IDJ = 12 ! day duration
!
        ZDACW = MIN(1.0,MAX(0.0,ABS(REAL(NINT(ZIVEG(JROF))-NTVGLA))))&
         & * MIN(1.0,MAX(0.0,REAL(IH)))&
         & * MIN(1.0,MAX(0.0,REAL(IDJ)/REAL(MINDJ)))&
         & * MIN(1.0,MAX(0.0,1.0-ZV10M/(V10MX+ZEPS)))&
         & * MIN(1.0,MAX(0.0,1.0-ZPRECIP/(SPRECIP+ZEPS)))&
         & * MIN(1.0,MAX(0.0,1.0-ZWPI(JROF)/SICE))
!
! coefficients : dependance par rapport a l'angle zenithal solaire

        IF ( SMU0 > ZEPS ) THEN
          ZPDM=0.5*(1.0+TANH(SMU0*(ZMU0-0.5)))
        ELSE
          ZPDM=1.0
        ENDIF
        ZDACW = ZDACW * ZPDM
!
! coefficients : dependance par rapport a l'evaporation de surface

        IF ( SEVAP > ZEPS ) THEN
          ZPDV=MIN(1.0,MAX(0.0,PEVAP(JROF)/ZEVAP))
        ELSE
          ZPDV=1.0
        ENDIF
        ZDACW = ZDACW * ZPDV

! coefficients :   dependance par rapport a la nebulosite

        IF ( ANEBUL > ZEPS ) THEN
          ZPDN=1.0-ANEBUL*(PATMNEB(JROF)/ZECHGU)**NNEBUL
        ELSE
          ZPDN=1.0
        ENDIF
        ZDACW = ZDACW * ZPDN

! increments de temperature et d'humidite relative a 2m utiles

        ZT2D = PT2INC(JROF)
        ZH2D = PH2INC(JROF)

!*   2.1  Analyse de temperature


! report de l'increment de temperature a 2m sur Ts et Tp avec amortissement
!

        ZTINER = SODELX(1)/SODELX(0)
        IF (NNEIGT <= 0.OR. ZNEIG < ZEPS) THEN
          ZPDT= 1.0
        ELSEIF (SNEIGT < ZEPS) THEN
          ZPDT= 0.0
        ELSE
          ZPDT= (1.0- MIN(ZNEIG,SNEIGT)/SNEIGT)**NNEIGT
        ENDIF

        PTS(JROF) =  PTS(JROF)  + ZT2D*ZPDT
        PTP(JROF) =  PTP(JROF)  + ZT2D*ZPDT/ZTINER

!*   2.2  Analyse d'humidite par interpolation optimale pour ISBA


! coefficients : dependance principale par rapport a la vegetation
!
!  fctveg.h 
!****-------------------------------------------------------------------


        CALL OI_FCTVEG(IH,ZVEG,&
        & VGAT1,VGAT2,VGAT3,VGBT1,VGBT2,VGBT3,VGCT1,VGCT2,&  
        & VGAH1,VGAH2,VGAH3,VGBH1,VGBH2,VGBH3,VGCH1,VGCH2,&
        & SIGHP1,SIGT2MR,SIGH2MR,SIGT2MO,SIGH2MO,SIGT2MP,SIGHP2,&
        & G1,G2,G3,G4,&
        & VGST,VGSH,VGPT1,VGPH1,VGPT2,VGPH2)
!
        ZLAISRS = PLAI(JROF)/MAX(1.0,PRSMIN(JROF))
        ZCWST = VGST
        ZCWSH = VGSH
        ZCWPT = VGPT1 + ZLAISRS*VGPT2
        ZCWPH = VGPH1 + ZLAISRS*VGPH2

! coefficients : dependance par rapport a la texture

        ZDW = (ZWFC(JROF)-ZWWILT(JROF))/ADWR

! coefficients : dependance par rapport aux erreurs d'observation
! nb - in our case LSGOBS=.F.

        IF ( LSGOBS ) THEN
          ZZT = G1 / G2
          ZZH = G3 / G4 
        ELSE
          ZZT = 1.0
          ZZH = 1.0
        ENDIF

! coefficients : dependance par rapport a la couverture neigeuse

        IF (NNEIGW <= 0.OR. ZNEIG < ZEPS) THEN
          ZPDS= 1.0
        ELSEIF (SNEIGW < ZEPS) THEN
          ZPDS= 0.0
        ELSE
          ZPDS= (1.0- MIN(ZNEIG,SNEIGW)/SNEIGW)**NNEIGW
        ENDIF
        ZDACW = ZDACW * ZPDS

! calcul des increments bruts pour ws=Ws/ds/ro, wp=Wp/dp/ro
! coefficients finaux
 
        ZCWST = ZCWST * ZDW * ZZT * ZDACW
        ZCWSH = ZCWSH * ZDW * ZZH * ZDACW
        ZCWPT = ZCWPT * ZDW * ZZT * ZDACW
        ZCWPH = ZCWPH * ZDW * ZZH * ZDACW

! limitation eventuelle des increments de T2m et H2m
! limitation de la valeur absolue des increments

        IF (SIGT2MO < 0.0) ZT2D=MAX(SIGT2MO,MIN(-SIGT2MO,ZT2D))
        IF (SIGH2MO < 0.0) ZH2D=MAX(SIGH2MO,MIN(-SIGH2MO,ZH2D))

! retrait du biais moyen
! soustraction du biais moyen si SCOEF(T/H) <> 1

        PT2MBIAS(JROF)= &
         & PT2MBIAS(JROF)*(1.0-SCOEFT)+ZT2D*SCOEFT  
        PH2MBIAS(JROF)= &
         & PH2MBIAS(JROF)*(1.0-SCOEFH)+ZH2D*SCOEFH  
        ZTEFF = ZT2D - PT2MBIAS(JROF)
        ZHEFF = ZH2D - PH2MBIAS(JROF)

! si le biais courant est inferieur au biais moyen on le met a zero
!                IF (ABS(ZT2D).LT.ABS(PSP_CI(JROF,YSP_CI%YCI(12)%MP0)) ZTEFF = 0.
!                IF (ABS(ZH2D).LT.ABS(PSP_CI(JROF,YSP_CI%YCI(13)%MP0)) ZHEFF = 0.
! si le biais courant est inferieur au biais effectif on le garde

        IF ( (SCOEFT /= 0.0) .OR. (SCOEFH /= 0.0) ) THEN
          IF (ABS(ZT2D) < ABS(ZTEFF)) ZTEFF = ZT2D
          IF (ABS(ZH2D) < ABS(ZHEFF)) ZHEFF = ZH2D
          ZT2D = ZTEFF
          ZH2D = ZHEFF
        ENDIF

! increments bruts

        ZWSD = ZCWST*ZT2D + ZCWSH*ZH2D
        ZWPD = ZCWPT*ZT2D + ZCWPH*ZH2D

! limitations sur les corrections
! pas d'analyse de ws si pas d'evaporation sur sol nu

        IF (PEVAP(JROF)-PEVAPTR(JROF) >= 0.0)THEN
          ZWSD = 0.0
        ENDIF

        ZZVEG = ZVEG
!===============================================================
! Lower limit for Wp set to  Wwilt instead of veg*Wwilt
!===============================================================
        ZZVEG = 1.0
!===============================================================

! analyse de wp limitee pour assurer veg*wwilt <= wp <= SWFC*wfc

        IF ( LIMVEG ) THEN

          ZWPR = ZIWP(JROF)/(PD2(JROF)*GCONV)
          IF ( ZWPR > ZWFC(JROF)*SWFC ) THEN
            IF ( LHUMID ) THEN
              ZWPD = MIN(0.0,ZWPD)
            ELSE
              ZWPD = 0.0
            ENDIF
          ELSEIF ( ZWPR < ZWWILT(JROF)*ZZVEG ) THEN
            IF ( LHUMID ) THEN
              ZWPD = MAX(0.0,ZWPD)
            ELSE
              ZWPD = 0.0
            ENDIF
          ELSE
            ZWPD1 = ZWWILT(JROF)*ZZVEG -ZWPR
            ZWPD2 = ZWFC(JROF)*SWFC   -ZWPR
            ZWPD = MAX(ZWPD1,MIN(ZWPD2,ZWPD))
          ENDIF

! analyse de ws limitee pour assurer veg*wwilt <= ws <= SWFC*wfc

          ZWSR = ZIWS(JROF)/(RD1*GCONV)
          IF ( ZWSR > ZWFC(JROF)*SWFC ) THEN
            IF ( LHUMID ) THEN
              ZWSD = MIN(0.0,ZWSD)
            ELSE
              ZWSD = 0.0
            ENDIF
          ELSEIF ( ZWSR < ZWWILT(JROF)*ZVEG) THEN
            IF (LHUMID) THEN
              ZWSD = MAX(0.0,ZWSD)
            ELSE
              ZWSD = 0.0
            ENDIF
          ELSE
            ZWSD1 = ZWWILT(JROF)*ZVEG -ZWSR
            ZWSD2 = ZWFC(JROF)*SWFC   -ZWSR
            ZWSD = MAX(ZWSD1,MIN(ZWSD2,ZWSD))
          ENDIF
        ENDIF

! lissage des increments d'analyse de wp

        IF ( LISSEW ) THEN
          ZWPDX = ZWPD
          IF ( NLISSEW >= 3 ) THEN
            ZWPD =.25*(PWPINC3(JROF)+PWPINC2(JROF)+&
             & PWPINC1(JROF)+ZWPDX)  
          ELSE
            ZWPD = 0.0
          ENDIF
          IF ( NLISSEW >= 2 ) THEN
            PWPINC3(JROF)=PWPINC2(JROF)
          ENDIF
          IF ( NLISSEW >= 1 ) THEN
            PWPINC2(JROF)=PWPINC1(JROF)
          ENDIF
          PWPINC1(JROF)=ZWPDX
        ENDIF

! report des increments sur Ws, Wp

        ZWSA = PWS(JROF) + ZWSD*RD1*GCONV
        ZWPA = PWP(JROF) + ZWPD*PD2(JROF)*GCONV
        PWS(JROF) = MAX(0.0,MIN(ZWSMX(JROF),ZWSA))

! contenu en eau total minimum

        ZWPMIN = MAX(PWS(JROF),ZEPW*PD2(JROF)*GCONV)
        PWP(JROF) = MAX(ZWPMIN,MIN(ZWPMX(JROF),ZWPA))


!*   2.4  Rappel vers la climatologie


! mise a jour des champs climatologiques

        IF ( .NOT. LCLIM ) THEN
          ZTSC = ZITS(JROF)
          ZTPC = ZITP(JROF)
          ZWSC = ZIWS(JROF)
          ZWPC = ZIWP(JROF)
          ZSNC = PSNS(JROF)
        ELSE
          ZTSC = PTSC(JROF)
          ZTPC = PTPC(JROF)
          ZWSC = PWSC(JROF) * ZWSMX(JROF)
          ZWPC = PWPC(JROF) * ZWPMX(JROF)
          ZSNC = PSNC(JROF)
        ENDIF

        ZCLIM = RCLIMCA /(1.0+RCLIMN*ZNEIG)

! Rappel de Ts
        ZCLIMCA = RCLIMTS * ZCLIM
        PTS(JROF) = (1.0-ZCLIMCA)*PTS(JROF)+    ZCLIMCA  *ZTSC
! Rappel de Tp
        ZCLIMCA = RCLIMTP * RCLIMCA
        PTP(JROF) = (1.0-ZCLIMCA)*PTP(JROF)+    ZCLIMCA  *ZTPC
! Rappel de Ws
        ZCLIMCA = RCLIMWS * ZCLIM
        ZCLIMCA = ZCLIMCA* ZVEG + MIN(1.0,RCLIMV*ZCLIMCA)* (1.0-ZVEG)
        PWS(JROF) = (1.0-ZCLIMCA)*PWS(JROF)+    ZCLIMCA  *ZWSC
! Rappel de Wp
        ZCLIMCA = RCLIMWP * ZCLIM
        ZCLIMCA = ZCLIMCA* ZVEG + MIN(1.0,RCLIMV*ZCLIMCA)* (1.0-ZVEG)
        IF ( LFGEL ) THEN
          ZWP = PWP(JROF)
          ZGEL = ZWPI(JROF) / MAX(ZWP+ZWPI(JROF),ZEPS)
          ZWPC = ZWPC * (1.0 - MAX(0.0,MIN(1.0,ZGEL)))
          ZWPC = MAX(ZWPMIN,ZWPC)
        ENDIF
        PWP(JROF) = (1.0-ZCLIMCA)*PWP(JROF) + ZCLIMCA  *ZWPC

! rappel de Sn avec correction eventuelle pour fonte

        ZSNA = (1.0-RCLIMCA)*PSNS(JROF)+RCLIMCA*ZSNC
        ZCOEF= RSNSA/21600. * ZECHGU
        ZMSN = MAX (0.0, ZCOEF*(PTCLS(JROF)-RTT))**RSNSB
        PSNS(JROF) = MAX (ZSNA-ZMSN ,0.0)

        IF (LFGEL) THEN
          ZCOEF= RWPIA/21600. * ZECHGU
          ZMSN = MAX (0.0, ZCOEF*(PTCLS(JROF)-RTT))**RWPIB
          PTL(JROF)=MAX (ZWPI(JROF)-ZMSN ,0.0)
          PWP(JROF)=PWP(JROF)-PTL(JROF)+ZWPI(JROF)
        ENDIF

!*   2.5  Rappel de SST, sur mer

  ELSEIF ( PITM(JROF) <= 0.5 .AND. &
     & RCLISST /= 0.0          .AND. LCLIM ) THEN  
    PTS(JROF) = (1.0-RCLISST)*PTS(JROF) &
     & +        RCLISST *PSSTC(JROF)  
    PTP(JROF) = PTS(JROF)
  ENDIF

!*   2.6  Mise a jour des constantes de surface sur mer,
!*        en fonction de la banquise

  IF ( PITM(JROF) <= 0.5 ) THEN
    IF ( PTS(JROF) <= TMERGL ) THEN
      PALBF(JROF)   = SALBB
      PEMISF(JROF)  = SEMIB
      PZ0F(JROF)    = SZZ0B*RG
      PZ0H(JROF)    = RZHZ0G*SZZ0B*RG
    ELSE
      PALBF(JROF)   = SALBM
      PEMISF(JROF)  = SEMIM
    ENDIF
  ENDIF

ENDDO
!
!**---------------------------------------------------------------------
END SUBROUTINE OI_CACSTS
