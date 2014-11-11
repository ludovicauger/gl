        SUBROUTINE PROAJOUTEC(IUFD,IUFDA,INLATI,INXLON,INIV,LLBON)
!***** SUBROUTINE  LIT UN CERTAIN NOMBRE DE CHAMPS
!
!       BUT.
!      ------
!
!       CETTE SUBROUTINE LIT UN CERTAIN NOMBRE DE CHAMPS
!       DU FICHIER 12 et LES MET SUR 11
!       ou
!       REMPLIT avec une MEME VALEUR UN CHAMP de L'UNITE 11
!
!
!       METHODE.
!     ------------
!
!     UTILISATION D'UNE NAMELISTE
!   NBC,CDPREFM,CDSUFM,NBVIV,LOPC,VPARDFO 6 parametres
!   NBC nombre de champ
!  CDPREFM,CDSUFM prefixe suffixe = nom du champ (4+16)  voir facomph
!   NBNIV nombre de niveaux PAS POSSIBLE DE CHANGER 1 NIVEAU Particulier
!  LOPC  Ecrasement champ sur 11  true ou False
!  VPARDFO Valeur constante pour un champ
!
!
!
!      REMARQUE.
!    ----------------
!
!   POUR LES DIMENSIONS, On suppose que le logiciel FA se debrouille
!                        avec les vraies dimensions internes au fichier FA
!                        en principe ca marche
!
!        SOUS PROGRAMMES EXTERNES
!     ------------------------------
!       facile,faienc
!
!        REFERENCE.
!     --------------
!
!
!        AUTEUR.
!        --------
!
!        Jean-Marc AUDOIN  CNRM/GMAP/COOPE  29/06/2007
!
!
!        MODIFICATIONS.
!        --------------
!       JMA 16/11/2007  clean
!       JMA 19/11/2007  ajout niveau
!       JMA 30/11/2007  lecture champs spectraux et champ non compacte
!       JMA  3/12/2007    re clean mais du coup moins clair ,:)
!------------------------------------------------------------------
!
        USE PARKIND1  ,ONLY : JPIM     ,JPRB
!
        IMPLICIT NONE
        INTEGER(KIND=JPIM) :: IUFD
        INTEGER(KIND=JPIM) :: IUFDA
        INTEGER(KIND=JPIM) :: KREP, KNGRIB, KNBITS, KSTRON, KPUILA
        LOGICAL  :: LDEXIS , LDCOSP ,LDEXISA,LLBON
        INTEGER(KIND=JPIM) :: INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,IDMOPL

        INTEGER(KIND=JPIM),PARAMETER :: INB=60
!
        INTEGER(KIND=JPIM) :: INLATI
        INTEGER(KIND=JPIM) :: INXLON
        INTEGER(KIND=JPIM) :: INIV
        INTEGER(KIND=JPIM) :: JI,JF,IREP
        CHARACTER (LEN=4)  :: CDPREF
        CHARACTER (LEN=4),DIMENSION (INB) :: CDPREFM

        CHARACTER (LEN=16)  :: CDSUFF
        CHARACTER  (LEN=16),DIMENSION (INB) :: CDSUFM

        INTEGER(KIND=JPIM),DIMENSION (INB) :: NBNIV
!
        LOGICAL ,DIMENSION (INB)       :: LOPC
        REAL(KIND=JPRB), DIMENSION (INB) :: VPARDFO

        INTEGER(KIND=JPIM) :: NBC
!    nombre de nom de champ sur nameliste

        INTEGER(KIND=JPIM) :: JFC,NBNIVEAU

        INTEGER(KIND=JPIM) :: IULNAM=4

        NAMELIST /NAML/NBC,CDPREFM,CDSUFM,NBNIV,LOPC,VPARDFO

        LOGICAL  ::  LLEXISTN ,LFORM
        INTEGER(KIND=JPIM) :: KULOUT=6

!        champ a lire

         REAL(KIND=JPRB),ALLOCATABLE :: Z_LIRE(:)
         REAL(KIND=JPRB) :: ZMAX,ZMIN

!        INITIALISATION

         ALLOCATE(Z_LIRE(INLATI*INXLON))
!          surdimensionne pour champs spectraux
!         on pourrait avoir la vraie taille avec lficas mais
!          probleme de refaire le vrai  nom du champ

         NBNIV=1
!       ----------- NIVEAU SOL mono niveau
         NBC=1

         CDPREFM='SURF'
         CDSUFM='1234567890123456'
         LOPC=.FALSE.
!        OPTION PAR DEFAUT ON n ECRASE PAS le CHAMP SI IL Y EST !
         VPARDFO=0.0_JPRB
!         Valeur du champ constant

!        TEST PRESENCE NAMELISTE

         INQUIRE(FILE='fort.4',EXIST=LLEXISTN)
        IF (LLEXISTN) THEN
             OPEN(IULNAM,STATUS='UNKNOWN')
             READ(IULNAM,NAML)
        ELSE
          WRITE(KULOUT,*) " EH LA NAMELIST OUBLIEE ??? "
          CALL ABORT()
        ENDIF


!       on recupere les caracteristiques generales du fichier fort.11
      CALL FAVEUR(IREP,IUFD,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,IDMOPL)
!
       WRITE(KULOUT,*) ' '
       WRITE(KULOUT,*) ' CHAMPS CONSTANTS AJOUTES '
       WRITE(KULOUT,*) ' --------------------------'

       JI=0
!                       indicateur mono niveau
       DO JF=1,NBC

        CDPREF=CDPREFM(JF)
        CDSUFF=CDSUFM(JF)
        LFORM=.FALSE.
! en general point de grille
        Z_LIRE=0.0_JPRB
!     pour etre sur

!                           controle nb Niveau
        IF(NBNIV(JF).LE.INIV) THEN
        NBNIVEAU=NBNIV(JF)
        ELSE
        WRITE(KULOUT,*) "WARNING DEPASSEMENT NB NIVEAUX  "              &
     &  ,NBNIV(JF)," > ",INIV, " On force !"
        NBNIVEAU=INIV
!                    on force !
        ENDIF

        DO JFC=1,NBNIVEAU

        IF(NBNIVEAU.NE.1) JI=JFC
!           cas plusieurs niveaux

!
!         test de presence
!
        CALL FANION ( KREP, IUFD, CDPREF, JI, CDSUFF, LDEXIS,           &
     &              LDCOSP, KNGRIB, KNBITS, KSTRON, KPUILA )

        IF((.NOT.LDEXIS).OR.LOPC(JF)) THEN
!        on va combler le trou sur le fichier fort.11  ou on ecrase le champ

         IF (LLBON) THEN
!           le fichier 12  existe
        CALL FANION ( KREP, IUFDA, CDPREF, JI, CDSUFF, LDEXIS,          &
     &              LDCOSP, KNGRIB, KNBITS, KSTRON, KPUILA )

         IF(LDEXIS) THEN
         LFORM=LDCOSP
!        on force LFORM a l unite rentrante 12

         CALL FACILE(IREP,IUFDA,CDPREF,JI,CDSUFF,Z_LIRE,LFORM)
!          Z_LIRE contient les valeurs reelles lues

          ELSE

          WRITE(KULOUT,*) " WARNING Probleme LECTURE - unit ",IUFDA,    &
     &    " --> Champ MANQUANT : ",CDPREF,CDSUFF,JI
!    pour eviter l erreur fatale  d un champ absent sur le fichier Fort.12
          WRITE(KULOUT,*) " PUT TO ",VPARDFO(JF)," -> ",CDPREF,CDSUFF,JI
          Z_LIRE=VPARDFO(JF)
!  -------------------------- valeur par defaut

          ENDIF
         ELSE
!              le fichier 12  inexistant
          WRITE(KULOUT,*) " No unit ",IUFDA
          WRITE(KULOUT,*) " PUT TO ",VPARDFO(JF)," -> ",CDPREF,CDSUFF,JI
!            cela permet  de rentrer des nouveaux champs
          Z_LIRE=VPARDFO(JF)
!  -------------------------- valeur par defaut
          ENDIF

!         Juste pour info, fausse en cas coefficients spectraux (min=0)
          ZMAX=MAXVAL(Z_LIRE)
          ZMIN=MINVAL(Z_LIRE)

         IF (LOPC(JF)) THEN
         WRITE(KULOUT,*) "Info ",CDPREF,CDSUFF,                         &
     &   " MAX et MIN ",ZMAX," ",ZMIN," ECRASEMENT CHAMP - unit ",IUFD
         ELSE
         WRITE(KULOUT,*) "Info ",CDPREF,CDSUFF,                         &
     &    " MAX et MIN ",ZMAX," ",ZMIN

         ENDIF

         IF(LLBON) THEN
!         on recupere l'entourage de codage du champ particulier
        CALL FANION ( KREP, IUFDA, CDPREF, JI, CDSUFF, LDEXISA,         &
     &              LDCOSP, KNGRIB, KNBITS, KSTRON, KPUILA )
!          on remet le champ avec le compactage desire
         ENDIF
         IF(.NOT.LDEXISA.OR..NOT.LLBON) THEN
!             on fait un peu  l impasse du champ inexistant sur fort.12
!                           pour les carateristiques de compactage
           KNGRIB=INGRIB
           KNBITS=12
        ENDIF

      CALL FAGOTE(IREP,IUFD,KNGRIB,KNBITS,INBCSP,ISTRON,IPUILA,IDMOPL)
!          on ecrit
      CALL FAIENC(IREP,IUFD,CDPREF,JI,CDSUFF,Z_LIRE,LFORM)
       IF(IREP.NE.0) THEN
       WRITE(KULOUT,*)'ERREUR ECRITURE unit ',IUFD," -> ",CDPREF,CDSUFF
       CALL ABORT()
       ENDIF
!                               test fanion
         ENDIF
!                               boucle niveau
         ENDDO
         ENDDO
         WRITE(KULOUT,*) ''
!
         DEALLOCATE(Z_LIRE)

         RETURN
         ENDSUBROUTINE PROAJOUTEC
