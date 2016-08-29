	SUBROUTINE PROLEC(KULA,KCHAAL,KNUL,KLON,KLAT,
     &                      KDATE,CDOMT,KCHALU,LLBAVE,
     &     KSEC1,KSEC2,KFCC,CHOPER,KHCTPI,LDMASK,PMASK,KTUNIT,
     &     LDFA,CDONLY,KONLY,CDSKIP,KSKIP)
      USE PARKIND1, ONLY : JPRB, JPIM
!
!       BUT:
!       -----
!       ECRITURE ET LECTURE DES CHAMPS
!                EN ENTREE :
!                               KULA    UNITE DE LECTURE
!                               KCHAAL NOMBRE DE CHAMPS A LIRE
!                               KNUL    UNITE D'ECRITURE
!                               KLAT    NOMBRE DE LATITUDE
!                               KLON    NOMBRE DE LONGITUDE
!                               KDATE   DATE LUE
!                               CDOMT   NOM DOMAINE
!                               LLBAVE  VERSION BAVARDE OU NON
!                               KSEC1,KSEC2,KFCC
!                               CHOPER
!                               KHCTPI  pour prevision CTPINI
!
!               EN SORTIE :
!                       KCHALU NOMBRE DE CHAMPS LUS ET ECRITS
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
!                         JMA nov 98
!                         JMA  fev 99 ( Hoper argument)
!                         JMA  oct 2000 ( avancee de lecture
!                                      en cas de plantage FACILE)
!                         JMA Aout 2002 Forcage totale du grib par Full_pos
!                         JMA jan 2006  Ajout parametre KHCTPI
!                         JMA aout 2007 augmentation taille Zchamp pour cas KNBITS=0
!---------------------------------------------------------------------------
!--
	IMPLICIT NONE
!
        INTEGER :: KULA
	INTEGER :: KCHAAL
	INTEGER :: KNUL
	INTEGER :: KLAT
	INTEGER :: KLON
        INTEGER :: KHCTPI
	INTEGER , DIMENSION(22):: KDATE
	CHARACTER (LEN=12) :: CDOMT
	LOGICAL  :: LLBAVE 
	INTEGER :: KCHALU
!                nombre de champs	
       INTEGER,DIMENSION(37) :: KSEC1
!   	    parameter for GRIB code section 1
       INTEGER,DIMENSION(22) :: KSEC2
!      parameter for GRIB code section 2, section de description de la grille
!               ici ce sera une lat/lon
        INTEGER ::  KFCC
!      Masque
        LOGICAL :: LDMASK, LDFA
        REAL (KIND=JPRB) :: PMASK (KLON*KLAT)
        INTEGER           :: KONLY, KSKIP
        CHARACTER (LEN=*) :: CDONLY (KONLY), CDSKIP (KSKIP)
!      Unite de temps
        INTEGER :: KTUNIT
!        	Compactage KSEC4(2) parameter for GRIB data section 4
!	
        CHARACTER  (LEN=1) :: CHOPER
!      compactage  C ou K
        INTEGER(KIND=JPIM) :: KULOUT =6
        CHARACTER (LEN=16) :: CDNOMA
        CHARACTER (LEN=4)  :: CDPREF
        CHARACTER (LEN=16)  :: CDSUFF
        LOGICAL :: LDF,LDAVAN,LDEXIS
        INTEGER(KIND=JPIM) :: IC,ILONG,ILONGA
        INTEGER(KIND=JPIM) :: KPOSEX,KNIV,J
        INTEGER(KIND=JPIM) :: KNGRIB,KNBITS,KSTRON,KPUILA
        INTEGER(KIND=JPIM) :: IREP,IINDIP
!
!      CHAMPS SPECIAUX FLUX/TENSION avec REGROUPEMENT
!
        INTEGER(KIND=JPIM),PARAMETER :: NINDIP=4
!
        LOGICAL,DIMENSION(NINDIP) ::  LINDIP
        REAL(KIND=JPRB),DIMENSION(KLON,KLAT,NINDIP) :: ZTAMP
!
!       CHAMP LU ET ECRIT peut etre
        REAL(KIND=JPRB),ALLOCATABLE,DIMENSION(:) :: ZCHAMP
        LOGICAL :: LLSKIP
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
 
        LLSKIP = .FALSE.
        IF (KSKIP > 0) LLSKIP = LLSKIP .OR. ANY (CDNOMA == CDSKIP)
        IF (KONLY > 0) LLSKIP = LLSKIP .OR. ALL (CDNOMA /= CDONLY)
        

        IF(IREP.NE.0) THEN
          GO TO 1001
        ELSE IF(ILONG.EQ.0) THEN
          WRITE(KULOUT,*) ' FIN DU FICHIER ANORMAL'
          RETURN
        ELSEIF (LLSKIP) THEN
          CALL LFICAS(IREP,KULA,CDNOMA,ILONG,KPOSEX,.TRUE.)
        ELSE
!
!      1.1 / TEST DU CODE DE CHAMPS
!
         CDPREF='            '
         CDSUFF='                '
!
	  CALL PROCOR2(CDNOMA,KDATE,CDOMT,CDPREF,CDSUFF,KNIV,
     &     KSEC1,KFCC,KHCTPI,KTUNIT)
!
          IF(LLBAVE) THEN
          WRITE(KULOUT,*) '* ',CDNOMA,' : ',                            &
     &            (KSEC1(J),J=6,20),KFCC
          ENDIF
!                  Allocation taille ZCHAMP pour FACILE et LFILAS
           ILONGA=KLON*KLAT
          IF(ILONGA.LT.ILONG) ILONGA=ILONG
            IF (ALLOCATED(ZCHAMP)) DEALLOCATE(ZCHAMP)
           ALLOCATE (ZCHAMP(ILONGA))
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
!         ce test a ete debranche par commodite
!           IF (KNGRIB.NE.2.AND.LLBAVE) THEN
!          WRITE(KULOUT,*) ' FANION -> KNGRIB ', KNGRIB
!          ENDIF
!
           IF (KFCC.NE.KNBITS.AND.KNBITS.NE.0)  THEN
!--------------------- on  force a la valeur de compactage rentrante
           IF(LLBAVE) WRITE(KULOUT,*) 'POUR ',CDNOMA,' KFCC ',
     &                  KFCC,' et KNBITS ',KNBITS
           KFCC=KNBITS
           ENDIF
!-----------------------------------------------------
!
!         2.3 FAcile,va !
!
           CALL FACILE(IREP,KULA,CDPREF,KNIV,CDSUFF,ZCHAMP,LDF)
!
          IF(IREP.NE.0.OR.LDF) THEN
	   WRITE(KULOUT,*) ' PROB FACILE ',IREP,CDPREF,' ',KNIV,' ',
     &                  CDSUFF,' ',CDNOMA,' LDF Spectral ',LDF
!          avancee d'un article pour ne pas boucler
            IF(IREP.NE.0) CALL LFILAS(IREP,KULA,CDNOMA,ZCHAMP,ILONG)
           ELSE
!
!      3.0/ ECRITURE SEQUENTIEL
!
            IINDIP=NINDIP
	    CALL PROECR(KNUL,ZCHAMP,ZTAMP,KLON,KLAT,
     &                   LINDIP,IINDIP,KCHALU,LLBAVE,
     &      KSEC1,KSEC2,KFCC,CHOPER,LDMASK,PMASK,CDNOMA,LDFA)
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
        IF(ALLOCATED(ZCHAMP)) DEALLOCATE(ZCHAMP)
!
        ENDDO
        IF(ALLOCATED(ZCHAMP)) DEALLOCATE(ZCHAMP)
!
        RETURN
1001    CONTINUE
        WRITE(KULOUT,*) ' PROBLEME SUR L UNITE ',KULA,' IREP' ,IREP
        STOP 888
        ENDSUBROUTINE PROLEC

