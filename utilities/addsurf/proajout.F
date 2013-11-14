        PROGRAM PROAJOUT
!
! ***** PROGRAMME LISANT  DES FICHIERS ARPEGE/ALADIN ET  EN MODIFIE UN
!
!       BUT.
!      ------
!
!       CE PROGRAMME LIT UN FICHIER  ALADIN OU ARPEGE
!                    ET RAJOUTE DES CHAMPS
!
!       METHODE.
!     ------------
!
!        LECTURE DU CADRE DU FICHIER FA , DE LA DATE
!
!      REMARQUE.
!    ----------------
!
!
!        SOUS-PROGRAMMES INTERNES.
!      ----------------------------
!
!
!
!        SOUS PROGRAMMES EXTERNES
!     ------------------------------
!        lfilec,fanion,facile,faitou,lficas,lfilaf,lfinfo,lfifer,lfilas
!
!        REFERENCE.
!     --------------
!
!
!        AUTEUR.
!        --------
!
!        Jean-Marc AUDOIN  CNRM/GMAP/COOPE  24/01/2007
!
!
!        MODIFICATIONS.
!        --------------
!        JMA 14/12/2007 clean
!------------------------------------------------------------------
!
        USE PARKIND1  ,ONLY : JPIM     ,JPRB
!
        IMPLICIT NONE
!                         Nb de bits pour les entiers 64 sur FA
        INTEGER(KIND=JPIM),PARAMETER :: JPINTLEN=8
!                                Fichier d'entree
!
        INTEGER(KIND=JPIM) :: IUFD=11
        INTEGER(KIND=JPIM) :: IUFDA=12
        INTEGER(KIND=JPIM) :: INUMER=13
!
        INTEGER(KIND=JPIM) :: INLATI,INXLON
        INTEGER(KIND=JPIM) :: INLATIA,INXLONA
        INTEGER(KIND=JPIM) :: IGUX,ILUX
        INTEGER(KIND=JPIM) :: IGUXA,ILUXA
        INTEGER(KIND=JPIM) :: JJ
        INTEGER(KIND=JPIM) :: IREP
        INTEGER(KIND=JPIM) :: INIV,INIVA
        LOGICAL  :: LBON,LBONA

        CHARACTER (LEN=16)   :: CADRE
        CHARACTER (LEN=16)   :: CADREA
!
        INTEGER(KIND=JPIM) :: KDATE(11)
        INTEGER(KIND=JPIM) :: KDATEA(11)

        INTEGER(KIND=JPIM) :: KULOUT=6
!
        WRITE(KULOUT,*) ''
        WRITE(KULOUT,*) ' --------------------------------------'
        WRITE(KULOUT,*) ''
        WRITE(KULOUT,*)  '  PROGRAMME PROAJOUT          '
        WRITE(KULOUT,*)  ' FICHIER A REMPLIR - unit :',IUFD
        WRITE(KULOUT,*) ''
        WRITE(KULOUT,*)  ' Et si besoin : '
        WRITE(KULOUT,*)  ' FICHIER NOUVEAUX CHAMPS - unit :',IUFDA
        WRITE(KULOUT,*) ' -> Seulement test coherence Taille/Size '
        WRITE(KULOUT,*) '  sous responsabilite utilisateur '
        WRITE(KULOUT,*) ''
        WRITE(KULOUT,*) ' ----------------------------------------'

        LBON=.TRUE.
        LBONA=.TRUE.
!
!
!       1./ LECTURE  ARPEGE EN ENTREE  FORT.11
!
!
        CADRE="FPOS"

        CALL PROLECFA(IUFD,CADRE,INLATI,INXLON,KDATE                    &
     &                   ,INIV,IGUX,ILUX,LBON)

        IF(.NOT.LBON) CALL ABORT()
!
!       2./ LECTURE  ARPEGE EN ENTREE  FORT.12

!
        CADREA="FPOSA"

        CALL PROLECFA(IUFDA,CADREA,INLATIA,INXLONA,KDATEA               &
     &                  ,INIVA,IGUXA,ILUXA,LBONA)

        IF(LBONA) THEN
!
!      3./ TEST  CONTROLE  SIMPLIFIE
!

        IF(INLATI.NE.INLATIA.OR.INXLON.NE.INXLONA) THEN
!   test simple car on suppose que le modificateur sait ce qu il fait

        WRITE(KULOUT,*) ' **************************************'
        WRITE(KULOUT,*) '  ----ERREUR LONGITUDE/LATITUDE--------'
        WRITE(KULOUT,*) ' unit 11 INLATI  INXLON  ', INLATI,INXLON
        WRITE(KULOUT,*) ' unit 12 INLATIA INXLONA ',INLATIA,INXLONA
        WRITE(KULOUT,*) ' ***************************************'
!   on arrete  erreur trop grave
         CALL ABORT()
        ENDIF

!              Pas de test sur le nombre de niveaux INIV/INIVA
!                    en cas d'ajout de champ provenant de la CLIM

       IF(KDATE(1).NE.KDATEA(1).OR.KDATE(2).NE.KDATEA(2).OR.            &
     &   KDATE(3).NE.KDATEA(3).OR.KDATE(4).NE.KDATEA(4)) THEN
        WRITE(KULOUT,*) ' ***********************************'
        WRITE(KULOUT,*) '   ------WARNING   DATES --------'
        WRITE(KULOUT,*) ' unit 11 KDATE  ',(KDATE(JJ),JJ=1,11)
        WRITE(KULOUT,*) ' unit 12 KDATEA ',(KDATEA(JJ),JJ=1,11)
        WRITE(KULOUT,*) '       juste un signalement        '
        WRITE(KULOUT,*) ' ***********************************'
        WRITE(KULOUT,*) ''
!                  juste un signalement
        ENDIF

        ENDIF
!
!      4./  AJOUT OU REMPLACEMENT  DES CHAMPS de 12 dans 11
!
        CALL PROAJOUTEC(IUFD,IUFDA,INLATI,INXLON,INIV,LBONA)

!
         CALL FAIRME(IREP,IUFD,'KEEP')
         IF(LBONA) CALL FAIRME(IREP,IUFDA,'KEEP')

         WRITE(KULOUT,*) ''
         WRITE(KULOUT,*) ' -----------------------------'
         WRITE(KULOUT,*)  '  AJOUTS TERMINES         '
         WRITE(KULOUT,*) ' -----------------------------'
!        fini
        STOP

        ENDPROGRAM PROAJOUT
