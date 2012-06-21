	SUBROUTINE PROLEC(KULA,KCHAAL,KNUL,KLON,KLAT,
     &                      KDATE,CDOMT,KCHALU,LLBAVE,
     &     KSEC1,KSEC2,KFCC)
!
!       BUT:
!       -----
!       ECRITURE ET LECTURE DES CHAMPS
!                EN ENTREE :
!    				KULA    UNITE DE LECTURE
!                               KCHAAL NOMBRE DE CHAMPS A LIRE
!                               KNUL    UNITE D'ECRITURE
!      			        KLAT    NOMBRE DE LATITUDE
!      			        KLON    NOMBRE DE LONGITUDE
!                               KDATE   DATE LUE
!                               CDOMT   NOM DOMAINE
!                               LLBAVE  VERSION BAVARDE OU NON
!                               KSEC1,KSEC2,KFCC
!
!               EN SORTIE :
!      			KCHALU NOMBRE DE CHAMPS LUS ET ECRITS
!       METHODE.
!       ---------
!                  LECTURE SEQUENTIELLE DES CHAMPS ET TEST SI LE CHAMP
!                  EST CONNU PAR UN CODE GRID
!
!        REFERENCE.
!       -----------
!
!        AUTEUR.
!        --------
!
!        Jean-Marc AUDOIN  CNRM/GMAP/EXT     20/09/95
!
!        MODIFICATIONS.
!        --------------
!
!---------------------------------------------------------------------------
!--
	IMPLICIT NONE
!
        INTEGER :: KULA
	INTEGER :: KCHAAL
	INTEGER :: KNUL
	INTEGER :: KLAT
	INTEGER :: KLON
	INTEGER , DIMENSION(11):: KDATE
	CHARACTER (LEN=8) :: CDOMT
	LOGICAL  :: LLBAVE 
	INTEGER :: KCHALU
!                nombre de champs	
       INTEGER,DIMENSION(37) :: KSEC1
!   	    parameter for GRIB code section 1
       INTEGER,DIMENSION(22) :: KSEC2
!      parameter for GRIB code section 2, section de description de la grille
!               ici ce sera une lat/lon
        REAL,DIMENSION(10)   :: PSEC2
!        	real parameter for GRIB section 2
        INTEGER,DIMENSION(2) ::  KSEC3
!         	parameter for grib section 3 bip map section
        REAL,DIMENSION(2)    :: PSEC3
!        	real parameter for GRIB section 3 missing data value
        INTEGER ::  KFCC
!        	Compactage KSEC4(2) parameter for GRIB data section 4
!	
        INTEGER :: KULOUT =6
	CHARACTER (LEN=16) :: CDNOMA
	CHARACTER (LEN=4)  :: CDPREF
	CHARACTER (LEN=16)  :: CDSUFF
	LOGICAL :: LDF,LDAVAN,LDEXIS
	INTEGER :: IC,ILONG
	INTEGER :: KPOSEX,KNIV,J
	INTEGER :: KNGRIB,KNBITS,KSTRON,KPUILA
	INTEGER :: IREP,IINDIP
!
!      CHAMPS SPECIAUX FLUX/TENSION avec REGROUPEMENT
!
	INTEGER,PARAMETER :: NINDIP=4
!	
	LOGICAL,DIMENSION(NINDIP) ::  LINDIP
	REAL,DIMENSION(KLON,KLAT,NINDIP) ::  ZTAMP
!
!       CHAMP LU ET ECRIT peut etre
        REAL,DIMENSION(KLON*KLAT) ::  ZCHAMP
!
!      0.0/ INITIALISATION
!
	LDF=.FALSE.
        LINDIP=.FALSE.
!
  	DO   IC=1,KCHAAL
!
!      1.0/ AVANCEE D UN ARTICLE
!
	LDAVAN=.FALSE.
!
        ILONG=KLON*KLAT
	CALL LFICAS(IREP,KULA,CDNOMA,ILONG,KPOSEX,LDAVAN)
	IF(IREP.NE.0) THEN
  	  GO TO 1001
	ELSE IF(ILONG.EQ.0) THEN
          WRITE(KULOUT,*) ' FIN DU FICHIER ANORMAL'
          RETURN
	ELSE
!
!      1.1 / TEST DU CODE DE CHAMPS
!
         CDPREF='            '
         CDSUFF='                '
!
	  CALL PROCOR2(CDNOMA,KDATE,CDOMT,CDPREF,CDSUFF,KNIV,
     &     KSEC1,KFCC)
!
          IF(LLBAVE) THEN
          WRITE(KULOUT,*) '* ',CDNOMA,' : ',
     &   	  (KSEC1(J),J=6,20),KFCC
          ENDIF
!
	  IF (KSEC1(6).NE.-999 ) THEN
!
!      2.0/ LECTURE SEQUENTIEL
!
!        2.1  lecture du codage grib fullpos!!
!
          CALL FANION(IREP,KULA,CDPREF,KNIV,CDSUFF,LDEXIS,
     &                LDF,KNGRIB,KNBITS,KSTRON,KPUILA)
!
!         2.2 Controle niveau de codage GRIB et nombre de bits
!
! 
           IF (KNGRIB.NE.2.AND.LLBAVE) THEN
           WRITE(KULOUT,*) ' FANION -> KNGRIB ', KNGRIB
           ENDIF
!
           IF (KFCC.NE.KNBITS.AND.LLBAVE)  THEN
!--------------------- on pourrait forcer a la valeur de compactage rentrante
           WRITE(KULOUT,*) 'POUR ',CDNOMA,' KFCC ',
     &                  KFCC,' et KNBITS ',KNBITS
           ENDIF
!-----------------------------------------------------
!
!         2.3 FAcile,va !
!
	   CALL FACILE(IREP,KULA,CDPREF,KNIV,CDSUFF,ZCHAMP,LDF)
!
	  IF(IREP.NE.0) THEN
	   WRITE(KULOUT,*) ' PROB FACILE ',IREP,CDPREF,' ',KNIV,' ',
     &                  CDSUFF,' ',CDNOMA
           ELSE
!
!      3.0/ ECRITURE SEQUENTIEL
!
	    IINDIP=NINDIP
	    CALL PROECR(KNUL,ZCHAMP,ZTAMP,KLON,KLAT,
     &                   LINDIP,IINDIP,KCHALU,LLBAVE,
     &      KSEC1,KSEC2,KFCC)
!
           ENDIF
          ELSE
!
!----------------- cas d'un champ non demande ----------
!                de facon a bien se positionner
!
           CALL LFILAS(IREP,KULA,CDNOMA,ZCHAMP,ILONG)
!
	  ENDIF
!
	ENDIF
!
        ENDDO
!
	RETURN
1001    CONTINUE
	WRITE(KULOUT,*) ' PROBLEME SUR L UNITE ',KULA,' IREP' ,IREP
	STOP 888
	END
