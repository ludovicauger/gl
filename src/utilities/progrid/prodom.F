	SUBROUTINE PRODOM(KNLATI,KNXLON,PGEOM4,PGEOM5,PGEOM6,PGEOM7,
     &                     PLONW,PLATS,PLONE,PLATN,CDOMT,LLBAVE)
!
!       CETTE SUBROUTINE A PARTIR DES DONNEES LUES SUR LES ENTETES FA
!       DETERMINE LE DOMAINE LAT/LON REFERENCEE POUR DIAPASON/BDAP
!
!
!       EN ENTREE
!                KNLATI nombre de latitudes
!                KNXLON nombre de longitudes
!                PGEOM4...6 les latitudes longitudes du domaines en RADIAN
!                LLBAVE version bavarde
!
!       EN SORTIE
!                PLONW  longitude ouest
!                PLATS  latitude sud
!                PLONE  longitude est
!                PLATN  latitude sud
!                CDOMT  nom du domaine traite
!                LLBAVE en sortie =.TRUE. si probleme
!
!      AUTEUR : JM AUDOIN CNRM/GMAP/COOPE
!
!      MODIFICATION : JMA 1/02/96
!                       ajout du domaine France01 pour Aladin
!                      JMA 7/6/96
!                        ajout des deux domaines LACE
!                      JMA 29/5/97
!                         ajout du domaine FRANP01 (france-portugal)
!                         
!                      JMA 14/1/98 
!                      JMA 11/9/98 nouveau domaine FRANX01
!                      JMA 12/11/98 nouveaux domaines REUNION05 ET OCINDIEN15
!                                et modification longueur char et nb domaines 
!                      JMA 8/11/99 nouveau domaine WMED025
!                             et modification nb domaines
!                      JMA 17/10/02 nouveau domaine GLOB05
!                             et modification nombre de domaines
!                      JMA 8/06/2004 nouveaux domaines pour Mocage
!                      JMA 15/06/2004  dom ATOUR05
!                      JMA 08/07/2004  chgt domaines pour Mocage
!                      JMA 11/04/2005  chgt domaines pour Mocage
!                      GCO 09/11/2005  dom ATOURX05
!                      JMA 06/08/2007 chgt domaine GLOB22 pour Mocage
!                      JMA 08/11/2007 modif bug bizarre
!                      JMA 13/08/2008  ajout FRANXL0025
!                      GCO 16/11/2009  dom EURAT01
! -----------------------------------------------------------------------------
!
        IMPLICIT NONE
        INTEGER ::  KNLATI 
        INTEGER ::  KNXLON 
        REAL    ::  PGEOM4,PGEOM5,PGEOM6,PGEOM7
        LOGICAL ::  LLBAVE 
	REAL    ::  PLONW,PLATS,PLONE,PLATN
	CHARACTER (LEN=12) :: CDOMT
!
        INTEGER ::  KULOUT=6
	INTEGER ::  JD	, JDTROUVE
	REAL    ::  ZPI
!		
	INTEGER,PARAMETER ::  JPDOM=32
	INTEGER,PARAMETER ::  JELIM=31
!                              NOMBRE DE DOMAINES POSSIBLES et actuels
!
!      CARACTERISTIQUES DES DOMAINES REFERENCES
!
!       			nom des domaines

	CHARACTER (LEN=12),DIMENSION (JPDOM) :: CDOM = (/  
     &	"HENORD      ","HESUDA      ","HESUDC      ","FRANCE      ",
     &  "ZONCOT      ","EURSUD      ","EUREST      ","GLOB15      ",
     &  "EURAT5      ","GRID25      ","ATOUR10     ","EUROC25     ",
     &  "GLOB25      ","FRANCE01    ","LACE040     ","LACE015     ",
     &  "FRANP01     ","FRANX01     ","REUNION05   ","OCINDIEN15  ",
     &  "KOSOVO125   ","WMED025     ","GLOB05      ","GLOB44      ", 
     &  "EMEP05      ","FRAN01      ","ATOUR05     ","ATOURX05    ",
     &  "GLOB22      ","FRANXL0025  ","EURAT01     ","------------"/) 
!      			        nombre de latitudes des domaines	
       INTEGER,DIMENSION (JPDOM) :: KLAT = ( / 
     &    60   ,   30   ,   60   ,   61  ,
     &    81   ,   41   ,   39   ,  121  ,
     &   105   ,   21   ,   81   ,  105  ,
     &    73   ,  171   ,   55   ,  145  ,
     &   201   ,  221   ,   61   ,   67  ,
     &    81   ,   73   ,  361   ,   46  ,
     &    57   ,  111   ,  241   ,  181  ,
     &    91   ,  421   ,  521   , 9999/)
!      			               nombre de longitudes des domaines     
	INTEGER,DIMENSION (JPDOM) :: KLON = ( /
     & 	  180 ,   90   ,  180   ,   61  , 
     &     81 ,   54   ,   73   ,  240  ,
     &    149 ,   41   ,  166   ,  129  ,
     &    144 ,  231   ,   79   ,  209  ,
     &    251 ,  281   ,  141   ,   89  , 
     &    105 ,  193   ,  720   ,   90  ,
     &     81 ,  151   ,  401   ,  401  ,
     &    180 ,  661   ,  741   , 9999/)
!      			                      latitude nord des domaines    
        REAL,DIMENSION (JPDOM)    :: PRLATN = ( /
     &   89.25 ,  -1.5  , -0.75  ,  53.25 ,
     &   63.75 ,  48.25 , 60.25  ,  90.0  ,
     &   72.0  ,  75.0  , 80.0   ,  61.0  , 
     &   90.0  ,  55.0  , 56.4   ,  56.4  ,
     &   55.0  ,  57.0  , -5.0   ,  33.0  ,
     &   48.0  ,  48.0  , 90.0   ,  90.0  ,
     &   62.0  ,  52.0  , 80.0   ,  80.0  ,
     &   90.0  ,  51.5  , 72.0   , 999.9/)
!      			                      latitude sud  des domaines
	REAL,DIMENSION (JPDOM)    :: PRLATS = (/
     &    0.75 ,  -88.5  ,  -89.25 ,  38.25 ,
     &   33.75 ,   28.25 ,   41.25 , -90.0  ,
     &   20.0  ,   25.0  ,    0.0  ,  35.0  , 
     &  -90.0  ,   38.0  ,   34.8  ,  34.8  ,
     &   35.0  ,   35.0  ,  -35.0  , -66.0  , 
     &   38.0  ,   30.0  ,  -90.0  , -90.0  ,
     &   34.0  ,   41.0  ,  -40.0  , -10.0  ,
     &  -90.0  ,   41.0  ,   20.0  , 999.9/) 
!      		 	                  longitude Ouest  des domaines
        REAL,DIMENSION (JPDOM)    :: PRLONW = (/
     &    0.0  ,    0.0   ,     0.0   ,  -8.0  ,
     &  -20.0  ,  -11.330 ,   -18.670 ,   0.0  ,
     &  -32.0  ,  -50.0   ,  -100.0   , -15.0  , 
     &    0.0  ,   -9.00  ,     1.2   ,   1.2  , 
     &  -11.0  ,  -11.0   ,    30.0   ,   0.0  ,
     &   12.0  ,   -6.0   ,     0.0   ,   0.0  ,
     &  -12.0  ,   -5.0   ,   -100.0  ,-100.0  ,
     &    0.0  ,   -6.0   ,    -32.0  , 999.9/)
!      			                      longitude Est des domaines	
        REAL,DIMENSION (JPDOM)    :: PRLONE = (/
     &	358.0  ,  356.0  , 358.0   ,  12.0  ,
     &   20.0  ,   24.0  ,  29.330 , 358.5  ,
     &   42.0  ,   50.0  ,  65.0   ,  17.0  ,
     &  357.5  ,   14.0  ,  32.4   ,  32.4  ,
     &   14.0  ,   17.0  , 100.0   , 132.0  , 
     &   25.0  ,   42.0  , 359.5   , 356.0  ,
     &   28.0  ,   10.0  , 100.0   , 100.0  ,
     &  358.0  ,   10.5  ,  42.0   , 999.9/)
!     
!         1.0 initialisation du domaine 
!
        CDOMT='BIZARRE     '
!              ------------
!         2.0 conversion en degres pour faire joli
!
        ZPI=2.*ASIN(1.)
        PLONW=PGEOM4*180./ZPI
!                          ceci est une peTite verrue de plus
        IF(PLONW.GT.180.) PLONW=PLONW -360.0
	PLATS=PGEOM5*180./ZPI
        PLONE=PGEOM6*180./ZPI
        IF((PLONE-360.0.GT.PLONW).AND.PLONE.GT.180.) 
     &                                 PLONE=PLONE-360.0
!    Ouest a l ouest  l  est a l est 
        PLATN=PGEOM7*180./ZPI
!
!       3.0 Recherche des coordonnees pour donner le domaine
!           ce qui permet de faire une verification
!
!
        JDTROUVE=999
        DO JD=1,JELIM
	IF(KNLATI.EQ.KLAT(JD).AND.KNXLON.EQ.KLON(JD)
     &    .AND.(PLATN.GE.PRLATN(JD)-1.E-12   
     &	  .AND.PLATN.LE.PRLATN(JD)+ 1.E-12)
     &    .AND.(PLATS.GE.PRLATS(JD)-1.E-12
     &    .AND.PLATS.LE.PRLATS(JD)+ 1.E-12)) THEN
!                      Domaine trouve JD le numero en cours
          JDTROUVE=JD
          ENDIF
!
        ENDDO
!
         IF (JDTROUVE.NE.999) THEN
!                                     on met les vrais valeurs
            PLATN=PRLATN(JDTROUVE)
            PLATS=PRLATS(JDTROUVE)
            PLONE=PRLONE(JDTROUVE)
            PLONW=PRLONW(JDTROUVE)
            CDOMT=CDOM(JDTROUVE)
	 ELSE    
           WRITE(KULOUT,*) ' DOMAINE NON REFERENCE POUR BDAP '
!                           ON PEUT CONTINUER  SI ON VEUT ?????
!-------------------------- DANS CE CAS ON FORCE A ETRE BAVARD
          LLBAVE=.TRUE.
	 ENDIF
!
!
       WRITE(KULOUT,*) ' NOM DU DOMAINE ',CDOMT
       WRITE(KULOUT,*) ' NOMBRE DE LATITUDE ',KNLATI
       WRITE(KULOUT,*) ' NOMBRE DE LONGITUDE ',KNXLON
       WRITE(KULOUT,*) ' LATITUDE NORD  ',PLATN, ' LATITUDE SUD ',PLATS
       WRITE(KULOUT,*) ' LONGITUDE OUEST ',PLONW,' LONGITUDE EST ',PLONE
!
       RETURN

       END
