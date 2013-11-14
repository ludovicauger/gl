      SUBROUTINE PRODOM(KNLATI,KNXLON,PGEOM4,PGEOM5,PGEOM6,PGEOM7,      &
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
        REAL(KIND=8) :: PGEOM4,PGEOM5,PGEOM6,PGEOM7
        LOGICAL ::  LLBAVE
        REAL(KIND=8) :: PLONW,PLATS,PLONE,PLATN
        CHARACTER (LEN=12) :: CDOMT
!
        INTEGER ::  KULOUT=6
        INTEGER ::  JD    , JDTROUVE
        REAL(KIND=8) :: ZPI
!
        INTEGER,PARAMETER ::  JPDOM=32
        INTEGER,PARAMETER ::  JELIM=31
!                              NOMBRE DE DOMAINES POSSIBLES et actuels
!
!      CARACTERISTIQUES DES DOMAINES REFERENCES
!
!                               nom des domaines

      CHARACTER (LEN=12),DIMENSION (JPDOM) :: CDOM = (/                 &
     &  "HENORD      ","HESUDA      ","HESUDC      ","FRANCE      ",    &
     &  "ZONCOT      ","EURSUD      ","EUREST      ","GLOB15      ",    &
     &  "EURAT5      ","GRID25      ","ATOUR10     ","EUROC25     ",    &
     &  "GLOB25      ","FRANCE01    ","LACE040     ","LACE015     ",    &
     &  "FRANP01     ","FRANX01     ","REUNION05   ","OCINDIEN15  ",    &
     &  "KOSOVO125   ","WMED025     ","GLOB05      ","GLOB44      ",    &
     &  "EMEP05      ","FRAN01      ","ATOUR05     ","ATOURX05    ",    &
     &  "GLOB22      ","FRANXL0025  ","EURAT01     ","------------"/)
!                               nombre de latitudes des domaines
       INTEGER,DIMENSION (JPDOM) :: KLAT = (/                           &
     &    60   ,   30   ,   60   ,   61  ,                              &
     &    81   ,   41   ,   39   ,  121  ,                              &
     &   105   ,   21   ,   81   ,  105  ,                              &
     &    73   ,  171   ,   55   ,  145  ,                              &
     &   201   ,  221   ,   61   ,   67  ,                              &
     &    81   ,   73   ,  361   ,   46  ,                              &
     &    57   ,  111   ,  241   ,  181  ,                              &
     &    91   ,  421   ,  521   , 9999/)
!                                      nombre de longitudes des domaines
      INTEGER,DIMENSION (JPDOM) :: KLON = (/                            &
     &    180 ,   90   ,  180   ,   61  ,                               &
     &     81 ,   54   ,   73   ,  240  ,                               &
     &    149 ,   41   ,  166   ,  129  ,                               &
     &    144 ,  231   ,   79   ,  209  ,                               &
     &    251 ,  281   ,  141   ,   89  ,                               &
     &    105 ,  193   ,  720   ,   90  ,                               &
     &     81 ,  151   ,  401   ,  401  ,                               &
     &    180 ,  661   ,  741   , 9999/)
!                                             latitude nord des domaines
      REAL(KIND=8),DIMENSION (JPDOM) :: PRLATN = (/                     &
     &   89.25_8 ,  -1.5_8  , -0.75_8  ,  53.25_8 ,                     &
     &   63.75_8 ,  48.25_8 , 60.25_8  ,  90.0_8  ,                     &
     &   72.0_8  ,  75.0_8  , 80.0_8   ,  61.0_8  ,                     &
     &   90.0_8  ,  55.0_8  , 56.4_8   ,  56.4_8  ,                     &
     &   55.0_8  ,  57.0_8  , -5.0_8   ,  33.0_8  ,                     &
     &   48.0_8  ,  48.0_8  , 90.0_8   ,  90.0_8  ,                     &
     &   62.0_8  ,  52.0_8  , 80.0_8   ,  80.0_8  ,                     &
     &   90.0_8  ,  51.5_8  , 72.0_8   , 999.9_8/)
!                                             latitude sud  des domaines
      REAL(KIND=8),DIMENSION (JPDOM) :: PRLATS = (/                     &
     &    0.75_8 ,  -88.5_8  ,  -89.25_8 ,  38.25_8 ,                   &
     &   33.75_8 ,   28.25_8 ,   41.25_8 , -90.0_8  ,                   &
     &   20.0_8  ,   25.0_8  ,    0.0_8  ,  35.0_8  ,                   &
     &  -90.0_8  ,   38.0_8  ,   34.8_8  ,  34.8_8  ,                   &
     &   35.0_8  ,   35.0_8  ,  -35.0_8  , -66.0_8  ,                   &
     &   38.0_8  ,   30.0_8  ,  -90.0_8  , -90.0_8  ,                   &
     &   34.0_8  ,   41.0_8  ,  -40.0_8  , -10.0_8  ,                   &
     &  -90.0_8  ,   41.0_8  ,   20.0_8  , 999.9_8/)
!                                         longitude Ouest  des domaines
      REAL(KIND=8),DIMENSION (JPDOM) :: PRLONW = (/                     &
     &    0.0_8  ,    0.0_8   ,     0.0 _8  ,  -8.0_8  ,                &
     &  -20.0_8  ,  -11.330_8 ,   -18.670_8 ,   0.0_8  ,                &
     &  -32.0_8  ,  -50.0_8   ,  -100.0_8   , -15.0_8  ,                &
     &    0.0_8  ,   -9.00_8  ,     1.2_8   ,   1.2_8  ,                &
     &  -11.0_8  ,  -11.0_8   ,    30.0_8   ,   0.0_8  ,                &
     &   12.0_8  ,   -6.0_8   ,     0.0_8   ,   0.0_8  ,                &
     &  -12.0_8  ,   -5.0_8   ,   -100.0_8  ,-100.0_8  ,                &
     &    0.0_8  ,   -6.0_8   ,    -32.0_8  , 999.9_8/)
!                                             longitude Est des domaines
      REAL(KIND=8),DIMENSION (JPDOM) :: PRLONE = (/                     &
     &  358.0_8  ,  356.0_8  , 358.0_8   ,  12.0_8  ,                   &
     &   20.0_8  ,   24.0_8  ,  29.330_8 , 358.5_8  ,                   &
     &   42.0_8  ,   50.0_8  ,  65.0_8   ,  17.0_8  ,                   &
     &  357.5_8  ,   14.0_8  ,  32.4_8   ,  32.4_8  ,                   &
     &   14.0_8  ,   17.0_8  , 100.0_8   , 132.0_8  ,                   &
     &   25.0_8  ,   42.0_8  , 359.5_8   , 356.0_8  ,                   &
     &   28.0_8  ,   10.0_8  , 100.0_8   , 100.0_8  ,                   &
     &  358.0_8  ,   10.5_8  ,  42.0_8   , 999.9_8/)
!
!         1.0 initialisation du domaine
!
        CDOMT='BIZARRE     '
!              ------------
!         2.0 conversion en degres pour faire joli
!
        ZPI=2.0_8*ASIN(1.0_8)
        PLONW=PGEOM4*180.0_8/ZPI
!                          ceci est une peTite verrue de plus
        IF(PLONW.GT.180.0_8) PLONW=PLONW -360.0_8
        PLATS=PGEOM5*180.0_8/ZPI
        PLONE=PGEOM6*180.0_8/ZPI
        IF((PLONE-360.0_8.GT.PLONW).AND.PLONE.GT.180._8)                &
     &                                 PLONE=PLONE-360.0_8
!    Ouest a l ouest  l  est a l est
        PLATN=PGEOM7*180.0_8/ZPI
!
!       3.0 Recherche des coordonnees pour donner le domaine
!           ce qui permet de faire une verification
!
!
        JDTROUVE=999
        DO JD=1,JELIM
        IF(KNLATI.EQ.KLAT(JD).AND.KNXLON.EQ.KLON(JD)                    &
     &    .AND.(PLATN.GE.PRLATN(JD)-1.E-12_8                            &
     &    .AND.PLATN.LE.PRLATN(JD)+ 1.E-12_8)                           &
     &    .AND.(PLATS.GE.PRLATS(JD)-1.E-12_8                            &
     &    .AND.PLATS.LE.PRLATS(JD)+ 1.E-12_8)) THEN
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

       ENDSUBROUTINE PRODOM
