      SUBROUTINE PRODOM(KNLATI,KNXLON,PGEOM4,PGEOM5,PGEOM6,PGEOM7,      &
     &                  PLONW,PLATS,PLONE,PLATN,CDOMT,LLBAVE,LDLON360)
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
        USE PARKIND1  ,ONLY : JPIM     ,JPRB
!
        IMPLICIT NONE
        INTEGER(KIND=JPIM) :: KNLATI
        INTEGER(KIND=JPIM) :: KNXLON
        REAL(KIND=JPRB) :: PGEOM4
        REAL(KIND=JPRB) :: PGEOM5
        REAL(KIND=JPRB) :: PGEOM6
        REAL(KIND=JPRB) :: PGEOM7
        LOGICAL ::  LLBAVE, LDLON360
        REAL(KIND=JPRB) :: PLONW
        REAL(KIND=JPRB) :: PLATS
        REAL(KIND=JPRB) :: PLONE
        REAL(KIND=JPRB) :: PLATN
        CHARACTER (LEN=12) :: CDOMT
!
        INTEGER(KIND=JPIM) :: KULOUT=6
        INTEGER(KIND=JPIM) :: JD    , JDTROUVE
        REAL(KIND=JPRB) :: ZPI
!
        INTEGER(KIND=JPIM),PARAMETER ::  JPDOM=32
        INTEGER(KIND=JPIM),PARAMETER ::  JELIM=31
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
      INTEGER(KIND=JPIM),DIMENSION (JPDOM) :: KLAT = (/                 &
     &    60   ,   30   ,   60   ,   61  ,                              &
     &    81   ,   41   ,   39   ,  121  ,                              &
     &   105   ,   21   ,   81   ,  105  ,                              &
     &    73   ,  171   ,   55   ,  145  ,                              &
     &   201   ,  221   ,   61   ,   67  ,                              &
     &    81   ,   73   ,  361   ,   46  ,                              &
     &    57   ,  111   ,  241   ,  181  ,                              &
     &    91   ,  421   ,  521   , 9999/)
!                                      nombre de longitudes des domaines
      INTEGER(KIND=JPIM),DIMENSION (JPDOM) :: KLON = (/                 &
     &    180 ,   90   ,  180   ,   61  ,                               &
     &     81 ,   54   ,   73   ,  240  ,                               &
     &    149 ,   41   ,  166   ,  129  ,                               &
     &    144 ,  231   ,   79   ,  209  ,                               &
     &    251 ,  281   ,  141   ,   89  ,                               &
     &    105 ,  193   ,  720   ,   90  ,                               &
     &     81 ,  151   ,  401   ,  401  ,                               &
     &    180 ,  661   ,  741   , 9999/)
!                                             latitude nord des domaines
      REAL(KIND=JPRB),DIMENSION (JPDOM) :: PRLATN = (/                  &
     &   89.25_JPRB ,  -1.5_JPRB  , -0.75_JPRB  ,  53.25_JPRB ,         &
     &   63.75_JPRB ,  48.25_JPRB , 60.25_JPRB  ,  90.0_JPRB  ,         &
     &   72.0_JPRB  ,  75.0_JPRB  , 80.0_JPRB   ,  61.0_JPRB  ,         &
     &   90.0_JPRB  ,  55.0_JPRB  , 56.4_JPRB   ,  56.4_JPRB  ,         &
     &   55.0_JPRB  ,  57.0_JPRB  , -5.0_JPRB   ,  33.0_JPRB  ,         &
     &   48.0_JPRB  ,  48.0_JPRB  , 90.0_JPRB   ,  90.0_JPRB  ,         &
     &   62.0_JPRB  ,  52.0_JPRB  , 80.0_JPRB   ,  80.0_JPRB  ,         &
     &   90.0_JPRB  ,  51.5_JPRB  , 72.0_JPRB   , 999.9_JPRB/)
!                                             latitude sud  des domaines
      REAL(KIND=JPRB),DIMENSION (JPDOM) :: PRLATS = (/                  &
     &    0.75_JPRB ,  -88.5_JPRB  ,  -89.25_JPRB ,  38.25_JPRB ,       &
     &   33.75_JPRB ,   28.25_JPRB ,   41.25_JPRB , -90.0_JPRB  ,       &
     &   20.0_JPRB  ,   25.0_JPRB  ,    0.0_JPRB  ,  35.0_JPRB  ,       &
     &  -90.0_JPRB  ,   38.0_JPRB  ,   34.8_JPRB  ,  34.8_JPRB  ,       &
     &   35.0_JPRB  ,   35.0_JPRB  ,  -35.0_JPRB  , -66.0_JPRB  ,       &
     &   38.0_JPRB  ,   30.0_JPRB  ,  -90.0_JPRB  , -90.0_JPRB  ,       &
     &   34.0_JPRB  ,   41.0_JPRB  ,  -40.0_JPRB  , -10.0_JPRB  ,       &
     &  -90.0_JPRB  ,   41.0_JPRB  ,   20.0_JPRB  , 999.9_JPRB/)
!                                         longitude Ouest  des domaines
      REAL(KIND=JPRB),DIMENSION (JPDOM) :: PRLONW = (/                  &
     &    0.0_JPRB  ,    0.0_JPRB   ,     0.0 _JPRB  ,  -8.0_JPRB  ,    &
     &  -20.0_JPRB  ,  -11.330_JPRB ,   -18.670_JPRB ,   0.0_JPRB  ,    &
     &  -32.0_JPRB  ,  -50.0_JPRB   ,  -100.0_JPRB   , -15.0_JPRB  ,    &
     &    0.0_JPRB  ,   -9.00_JPRB  ,     1.2_JPRB   ,   1.2_JPRB  ,    &
     &  -11.0_JPRB  ,  -11.0_JPRB   ,    30.0_JPRB   ,   0.0_JPRB  ,    &
     &   12.0_JPRB  ,   -6.0_JPRB   ,     0.0_JPRB   ,   0.0_JPRB  ,    &
     &  -12.0_JPRB  ,   -5.0_JPRB   ,   -100.0_JPRB  ,-100.0_JPRB  ,    &
     &    0.0_JPRB  ,   -6.0_JPRB   ,    -32.0_JPRB  , 999.9_JPRB/)
!                                             longitude Est des domaines
      REAL(KIND=JPRB),DIMENSION (JPDOM) :: PRLONE = (/                  &
     &  358.0_JPRB  ,  356.0_JPRB  , 358.0_JPRB   ,  12.0_JPRB  ,       &
     &   20.0_JPRB  ,   24.0_JPRB  ,  29.330_JPRB , 358.5_JPRB  ,       &
     &   42.0_JPRB  ,   50.0_JPRB  ,  65.0_JPRB   ,  17.0_JPRB  ,       &
     &  357.5_JPRB  ,   14.0_JPRB  ,  32.4_JPRB   ,  32.4_JPRB  ,       &
     &   14.0_JPRB  ,   17.0_JPRB  , 100.0_JPRB   , 132.0_JPRB  ,       &
     &   25.0_JPRB  ,   42.0_JPRB  , 359.5_JPRB   , 356.0_JPRB  ,       &
     &   28.0_JPRB  ,   10.0_JPRB  , 100.0_JPRB   , 100.0_JPRB  ,       &
     &  358.0_JPRB  ,   10.5_JPRB  ,  42.0_JPRB   , 999.9_JPRB/)
!
!         1.0 initialisation du domaine
!
        CDOMT='BIZARRE     '
!              ------------
!         2.0 conversion en degres pour faire joli
!
        ZPI=2.0_JPRB*ASIN(1.0_JPRB)
        PLONW=PGEOM4*180.0_JPRB/ZPI
!                          ceci est une peTite verrue de plus
        IF(PLONW.GT.180.0_JPRB) PLONW=PLONW -360.0_JPRB
        PLATS=PGEOM5*180.0_JPRB/ZPI
        PLONE=PGEOM6*180.0_JPRB/ZPI
        IF((PLONE-360.0_JPRB.GT.PLONW).AND.PLONE.GT.180._JPRB)          &
     &                                 PLONE=PLONE-360.0_JPRB
!    Ouest a l ouest  l  est a l est
        PLATN=PGEOM7*180.0_JPRB/ZPI
!
!       3.0 Recherche des coordonnees pour donner le domaine
!           ce qui permet de faire une verification
!
!
        JDTROUVE=999
        DO JD=1,JELIM
        IF(KNLATI.EQ.KLAT(JD).AND.KNXLON.EQ.KLON(JD)                    &
     &    .AND.(PLATN.GE.PRLATN(JD)-1.E-12_JPRB                         &
     &    .AND.PLATN.LE.PRLATN(JD)+ 1.E-12_JPRB)                        &
     &    .AND.(PLATS.GE.PRLATS(JD)-1.E-12_JPRB                         &
     &    .AND.PLATS.LE.PRLATS(JD)+ 1.E-12_JPRB)) THEN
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

       IF (LDLON360) THEN
       PLONW = MODULO (PLONW, 360._8)
       PLONE = MODULO (PLONE, 360._8)
       ENDIF

       RETURN

       ENDSUBROUTINE PRODOM
