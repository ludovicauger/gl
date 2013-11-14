      SUBROUTINE PROLECN(KULA,KCHAAL,KULSOR,KTRONC,KDGL,KNXLON,         &
     &                  KLEV,KDATE,CDOMT,KCHALU,LLBAVE,LDFICP,          &
     &   KSEC1,KSEC2PL,KSEC2ML,KSEC2GG,KSEC3,KSEC4,PSEC2,PSEC3 )
!       BUT:
!       -----
!       ECRITURE ET LECTURE DES CHAMPS
!                EN ENTREE :
!                               KULA    UNITE DE LECTURE
!                               KCHAAL NOMBRE DE CHAMPS A LIRE
!                               KULSOR PROLEC   UNITE D'ECRITURE
!                               KDGL    NOMBRE DE LATITUDE
!                               KNXLON    NOMBRE DE LONGITUDE
!                               KDATE   DATE LUE
!                               CDOMT   NOM DOMAINE
!                               LLBAVE  VERSION BAVARDE OU NON
!                               LDFICP point au pole sur le fichier d'entree.
!                               KSEC1,KSEC2..,KSEC3.....
!
!               EN SORTIE :
!                       KCHALU NOMBRE DE CHAMPS LUS ET ECRITS
!       METHODE.
!       ---------
!            LECTURE SEQUENTIELLE DES CHAMPS ET TEST SI LE CHAMP
!                  EST CONNU PAR UN CODE GRID
!
!        REFERENCE.
!       -----------
!
!        AUTEUR.
!        --------
!
!        Jean-Marc AUDOIN  CNRM/GMAP/EXT     6/7/08
!
!        MODIFICATIONS.
!        --------------
!         JMA  fev 01
!      D. Paradis & R. El Khatib : 04-07-22 GRIBEX
!------------------------------------------------------------------------
!--
        IMPLICIT NONE
!
        INTEGER :: KULA
        INTEGER :: KCHAAL
        INTEGER :: KULSOR
        INTEGER              :: KTRONC
        INTEGER              :: KDGL
        INTEGER              :: KNXLON
        INTEGER              :: KLEV
        INTEGER , DIMENSION(11):: KDATE
        CHARACTER (LEN=8) :: CDOMT
        LOGICAL  :: LLBAVE
        LOGICAL  :: LDFICP
!        point aux poles ou pas
        INTEGER :: KCHALU
!                nombre de champs
       INTEGER,DIMENSION(37) :: KSEC1
!           parameter for GRIB code section 1
       INTEGER,DIMENSION(22) :: KSEC2PL
       INTEGER,DIMENSION(22) :: KSEC2ML
       INTEGER,DIMENSION(22+KDGL) :: KSEC2GG
       INTEGER,DIMENSION(22+KDGL) :: KSEC2
       REAL(KIND=8),DIMENSION(10+2*(KLEV+1)) :: PSEC2
!               real parameter for GRIB section 2
        INTEGER,DIMENSION(2) ::  KSEC3
!               parameter for grib section 3 bip map section

        REAL,DIMENSION(2)    :: PSEC3
!               real parameter for GRIB section 3 missing data value
!
       INTEGER,DIMENSION(42) ::  KSEC4
!
        INTEGER  :: KFCC
        INTEGER :: KULOUT =6
        CHARACTER (LEN=16) :: CDNOMA
        CHARACTER (LEN=4)  :: CDPREF
        CHARACTER (LEN=16)  :: CDSUFF
        LOGICAL :: LDF,LDAVAN,LDEXIS
        INTEGER :: IC,ILONG
        INTEGER :: KPOSEX,KNIV,J
        INTEGER :: KNGRIB,KNBITS,KSTRON,KPUILA
        INTEGER :: IREP,IINDIP,INDEX,JGL,JLON
!
!       CHAMP LU ET ECRIT peut etre
!
       REAL(KIND=8),DIMENSION(MAX((KTRONC+2)*(KTRONC+1),                &
     &                             KNXLON*(KDGL+2)))::ZC
       REAL(KIND=8),DIMENSION(MAX((KTRONC+2)*(KTRONC+1),                &
     &                             KNXLON*(KDGL+2)))::ZCN
!                Necessaire pour les index
       INTEGER,DIMENSION(0:KTRONC)       :: IASMO
       INTEGER,DIMENSION(0:KTRONC)       :: ISPZERO
       INTEGER,DIMENSION((KTRONC+1)*(KTRONC+1)):: ISPINDX
       INTEGER                       :: KLONGML,KLONGPL,KLONGPG
!
!      0.0/ INITIALISATION
!
        LDF=.FALSE.
        KLONGML= (KTRONC+2)*(KTRONC+1)
        KLONGPL= (KTRONC+2)*(KTRONC+1)
        KLONGPG= KNXLON*(KDGL+2)
        ZC=0.0_8
        ZCN=0.0_8
!
!               PREPARATION DES ARRANGEMENTs d'INDICE
!                 CALCUL FAIT UNE SEULE FOIS

        CALL PROINDEX(KTRONC,IASMO,ISPINDX,ISPZERO)
!
!
        DO   IC=1,KCHAAL
!
!      1.0/ AVANCEE D UN ARTICLE
!
        LDAVAN=.FALSE.
!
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
          CALL PROCOR1(CDNOMA,KDATE,CDOMT,CDPREF,CDSUFF,KNIV,           &
     &     KSEC1,KFCC)
!
          IF(LLBAVE) THEN
          WRITE(KULOUT,*) '* ',CDNOMA,' : ',                            &
     &            (KSEC1(J),J=6,20),KFCC
          ENDIF
!
          IF (KSEC1(6).NE.-999 ) THEN
!  attention  barriere  possible
!
!
!      2.0/ LECTURE SEQUENTIEL
!
!        2.1  lecture du codage grib fullpos!!
!
          CALL FANION(IREP,KULA,CDPREF,KNIV,CDSUFF,LDEXIS,              &
     &                LDF,KNGRIB,KNBITS,KSTRON,KPUILA)
!
          IF(LLBAVE) WRITE(*,*) ' LDF en sortie de FANION ',LDF
!
!         2.2 Controle niveau de codage GRIB et nombre de bits
!
!
           IF (KNGRIB.NE.2.AND.LLBAVE) THEN
           WRITE(KULOUT,*) ' FANION -> KNGRIB ', KNGRIB
           ENDIF
!       forcage au compactage grib rentrant
           IF (KFCC.NE.KNBITS.AND.KNBITS.NE.0)  THEN
           IF(LLBAVE) WRITE(KULOUT,*) 'POUR ',CDNOMA,' KFCC ',          &
     &                  KFCC,' et KNBITS ',KNBITS
           KFCC=KNBITS
           ENDIF
!
!-----------------------------------------------------
!
!         2.3 FAcile,va !
!
           IF ((KNGRIB.EQ.-1 .OR. KNGRIB.EQ.3) .AND. LDF) THEN
             CALL FACILE(IREP,KULA,CDPREF,KNIV,CDSUFF,ZCN,LDF)
           ELSE
             CALL FACILE(IREP,KULA,CDPREF,KNIV,CDSUFF,ZC,LDF)
           ENDIF
!
          IF(IREP.NE.0) THEN
           WRITE(KULOUT,*) ' PROB FACILE ',IREP,CDPREF,' ',KNIV,' ',    &
     &                  CDSUFF,' ',CDNOMA
           ELSE
!
!      3.0/ ECRITURE SEQUENTIEL
!
            IF (LDF) THEN
!        3.1/ cas spectral
!             rearrangement spectral
             IF (.NOT.(KNGRIB.EQ.-1 .OR. KNGRIB.EQ.3)) THEN
               CALL PROORDSPE(KTRONC,ISPINDX,ISPZERO,ZC,ZCN)
             ENDIF
!
             IF (CDPREF.EQ.'S') THEN
!        champ sur niveau modele
             KSEC2=KSEC2ML
                CALL PROECRN(KULSOR,ZCN,KLONGML,KLEV,KDGL,KCHALU,       &
     &      LLBAVE,KSEC1,KSEC2,KSEC3,KSEC4,PSEC2,PSEC3,KFCC)
!
             ELSEIF(CDPREF.EQ.'P') THEN
!        champ niveau pression
              KSEC2=KSEC2PL
                CALL PROECRN(KULSOR,ZCN,KLONGPL,KLEV,KDGL,KCHALU,       &
     &       LLBAVE,KSEC1,KSEC2,KSEC3,KSEC4,PSEC2,PSEC3,KFCC)
!        champ sol mais niveau 1 du modele
             ELSEIF (CDPREF.EQ.'SURF'.OR.(CDPREF.EQ.'SPEC'.AND.         &
     &       KSEC1(3).NE.777) ) THEN
!           " premiere modification  laide de ce qui deviendra
!            une usine a gaz ! " JMA 10/9/98
             KSEC1(7)=109
             KSEC1(8)=1
!
             KSEC2=KSEC2ML
             CALL PROECRN(KULSOR,ZCN,KLONGML,KLEV,KDGL,KCHALU,          &
     &      LLBAVE,KSEC1,KSEC2,KSEC3,KSEC4,PSEC2,PSEC3,KFCC)
             ENDIF
!
           ELSEIF(KSEC1(3).NE.777) THEN
!            3.2  TRAITEMENT POINTS DE GRILLE
!
        INDEX=0
        IF(LDFICP) INDEX=KSEC2GG(22+1)
!                       suppression des points aux poles !
        ILONG=1
         DO JGL=1,KDGL
            DO JLON=1,KSEC2GG(22+JGL)
             ZCN(ILONG)=ZC(INDEX+JLON)
             ILONG=ILONG+1
              ENDDO
          INDEX=INDEX+KSEC2GG(22+JGL)
         ENDDO
!
           KLONGPG=ILONG - 1
           KSEC2=KSEC2GG
              CALL PROECRN(KULSOR,ZCN,KLONGPG,KLEV,KDGL,KCHALU,         &
     &         LLBAVE,KSEC1,KSEC2,KSEC3,KSEC4,PSEC2,PSEC3,KFCC)
!

             ENDIF
!
           ENDIF
          ELSE
!
!----------------- cas d'un champ non demande ----------
!                de facon a bien se positionner
!
           CALL LFILAS(IREP,KULA,CDNOMA,ZC,ILONG)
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
        ENDSUBROUTINE PROLECN
