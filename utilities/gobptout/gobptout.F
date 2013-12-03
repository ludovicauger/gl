         PROGRAM GOBPTOUT
!
! *** PROGRAMME LIT FICHIER ARPEGE/ALADIN/FULLPOS  ET ECRIVANT EN GRIB
!
!       BUT.
!      ------
!
!       CE PROGRAMME LIT TOUT UNE SERIE DE FICHIERS ARPEGE
!                    ET LES TRANSFORME EN FICHIERS GRIBES
!
!
!       METHODE.
!     ------------
!
!        LECTURE DE LA NAMELIST fort.4
!        LECTURE DU CADRE DU FICHIER FA , DE LA DATE
!        LECTURE SEQUENTIEL DES CHAMPS A EXTRAIRE DU FICHIER FA
!        PUIS ECRITURE DE CEUX-CI, AU FORMAT GRIB.
!
!      REMARQUE.
!    ----------------
!      Attention au DATA des domaines ,des coordonnees
!                        des modeles et des echeances !!!
!
!        SOUS-PROGRAMMES INTERNES.
!      ----------------------------
!         PROENTETE PROGEOM
!
!
!
!        SOUS PROGRAMMES EXTERNES
!     ------------------------------
!        lfilec,fanion,facile,faitou,lficas,lfilaf,lfinfo,lfifer,lfilas
!        pbopen,pbwrite ...
!
!        REFERENCE.
!     --------------
!
!
!        AUTEUR.
!        --------
!
!        Jean-Marc AUDOIN  CNRM/GMAP/EXT    16/7/98
!
!
!        MODIFICATIONS.
!        --------------
!
!                  JMA aout 98
!                  JMA fevr 01
!------------------------------------------------------------------
!
        USE PARKIND1  ,ONLY : JPIM     ,JPRB
!
        IMPLICIT NONE
!                         Nb de bits pour les entiers 64 sur FA
        INTEGER(KIND=JPIM),PARAMETER  :: JPINTLEN=8
!
        INTEGER(KIND=JPIM),PARAMETER  ::  JPMAX=12
!                        Contenu namelist
!
!
        INTEGER(KIND=JPIM) :: INUMOD
        LOGICAL  :: LLBAVE
        INTEGER(KIND=JPIM) :: IN
        INTEGER(KIND=JPIM) :: NBDOM
        CHARACTER  (LEN=24),DIMENSION(JPMAX) :: CDNOMF
!
!                                Fichier d'entree
!
        INTEGER(KIND=JPIM) :: IULNAM=4
        INTEGER(KIND=JPIM) :: IUFD=11
        INTEGER(KIND=JPIM) :: INIMES=1
        INTEGER(KIND=JPIM) :: IBARP=1
        INTEGER(KIND=JPIM) :: IREP,IBARI
        INTEGER(KIND=JPIM) :: ICHAAL
!
        LOGICAL  ::  LLNOMM, LLERFA, LLIMST
        LOGICAL  ::  LLOUT, LLEXIST
        CHARACTER (LEN=16)   :: CADRE
!
        INTEGER(KIND=JPIM) :: KDATE(11)
!
!        Fichier de sortie
        INTEGER(KIND=JPIM) :: IULSOR,IREPON
        CHARACTER(LEN=128) ::  CLFSOR
        CHARACTER (LEN=1)  :: CLMSOR='w'
!
        CHARACTER (LEN=8 )   :: CDOMT
!                          domaine
        INTEGER(KIND=JPIM),DIMENSION(37) :: KSEC1
!           parameter for GRIB code section 1
!
       NAMELIST /NAML/INUMOD,LLBAVE,NBDOM,CDNOMF
!      namelist sur fort.4 ou doit se trouver la liste des fichiers ..
!
        INTEGER(KIND=JPIM) :: KULOUT=6
!
!_____________________________________________________________________
!
!       0.0 LECTURE NAMELIST et MODELE/GRIB et Bavard ou pas
!
!        IL faut initialiser le numero du modele au sens GRIB
!         plusieurs cas soit Operationnel soit double
!          Soit chaine d'assimilation soit prevision soit analyse
!        A la date du 6/10/95 :
!                     201 analyse operationnelle
!                     211 prevision  operationnelle
!                     12  assimilation operationnelle
!                     202 analyse arpege double
!                     212 prevision double
!                     22  assimilation double
!       A la date du 22/11/95
!                     255 climatologie de surface
!
!       A la date du 20/02/96
!                     177 aladin France
!       a une date indeterminee
!                     777 analyse pour le cep sert a eliminer les pt de grille
!
!                      Valeur par defaut de NAMELIST
!
        LLBAVE=.FALSE.
        INUMOD=-999
        NBDOM=1
        CDNOMF(1)='PFFPOSATOUR10+0000'
!
        OPEN(IULNAM,STATUS='UNKNOWN')
!
        READ(IULNAM,NAML,END=1000)

        WRITE(*,*) ' NB DE FICHIER A TRAITER',NBDOM
        WRITE(*,*) ' LISTE DES FICHIERS A TRAITER ',                    &
     &         (CDNOMF(IN),IN=1,NBDOM)
!
        DO IN=1,NBDOM
!
         WRITE (*,*) ' TRAITEMENT DU FICHIER ', CDNOMF(IN),IN
!
        INQUIRE(FILE=CDNOMF(IN),EXIST=LLEXIST)
!
         IF(LLEXIST) THEN
!
!
!       1./RECUPERATION DU CADRE DU FICHIER ARPEGE EN ENTREE
!
!       1.0/ INITIALISATION
!
        IUFD= 11 + IN
        LLNOMM=.TRUE.
        LLERFA=.FALSE.
        LLIMST=.FALSE.
        CDOMT=CDNOMF(IN)(7:13)
        WRITE(CDOMT(8:8),FMT='(I1)') IN
        CADRE=CDNOMF(IN)(7:13)//CDOMT(8:8)
!
!   on presuppose que les noms  sont de la forme PFFPOSXXXXXXX ou ICMSHXXXXX
!      et on y ajoute un char pour departager
!
!
!       1.1/ OUVERTURE DU FICHIER ARPEGE
!
        CALL FAITOU(IREP,IUFD,LLNOMM,CDNOMF(IN),'UNKNOWN',LLERFA,       &
     &            LLIMST,INIMES,IBARP,IBARI,CADRE)

!       1.3/ LECTURE  ET TEST DU CADRE DU FICHIER ARPEGE
!
        IF (LLBAVE)  THEN
          LLOUT=.TRUE.
          CALL LFILAF(IREP,IUFD,LLOUT)
        ENDIF
!
!
!       1.4/ LECTURE DE LA DATE
!    PREFACE DU FICHIER GRIB VALABLE QUELQUE SOIT LE CHAMP
!
        CALL PROENTETE(IUFD,INUMOD,KDATE,KSEC1)
!
!       2/ OUVERTURE DU FICHIER DE SORTIE GRIBE
!          theoriquement le fichier a traiter existe
!
        CLFSOR='GRID'//CDOMT
        CALL PBOPEN(IULSOR,CLFSOR,CLMSOR,IREPON)
        IF (IREPON.NE.0) THEN
        GO TO 1003
        ENDIF
!
        IF(LLBAVE) WRITE(KULOUT,*) 'UNITE DE SORTIE ',IULSOR

!       2.0  On passe la main au traitement des champs
!
        WRITE(KULOUT,*) '-----------------------------------------'
        ICHAAL=IBARI -7
        WRITE(KULOUT,*) ' NOMBRE DE CHAMPS A LIRE ',ICHAAL
!
       CALL PROGEOM(CADRE,IUFD,ICHAAL,IULSOR,KDATE,KSEC1,LLBAVE)
!
!       5.0  ON FERME LES FICHIERS
!
        CALL LFIFER(IREP,IUFD,.TRUE.)
        IBARP=1
        INIMES=1
        IBARI=0
!
        CALL PBCLOSE (IULSOR,IREPON)
        IF (IREPON.NE.0) THEN
        GO TO 1003
        ENDIF
!
        ELSE
        WRITE(KULOUT,*) ' PAS DE FICHIER A LIRE ',CDNOMF(IN)
        ENDIF
!
        ENDDO
!
        STOP
1000    WRITE(KULOUT,*) ' NAMELIST TERMINEE ABRUPTEMENT'
        STOP 10
1001    WRITE(KULOUT,*) ' ERREUR DANS LE FICHIER LFI : ',IREP
        STOP 11
1002    WRITE(KULOUT,*) ' CE N EST PAS UN FICHIER FULLPOS'
        STOP 12
1003    WRITE(KULOUT,*) ' PROBLEME FICHIER SORTIE ',IULSOR,IREPON
        STOP 13
1004    WRITE(KULOUT,*) ' CE N EST PAS UN FICHIER CLIM '
        STOP 14
        ENDPROGRAM GOBPTOUT
