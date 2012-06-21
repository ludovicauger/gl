      PROGRAM CONVD
      ! --------------------------------------------------------------------------
      ! **** *lfi2lfa*  Conversion d'un fichier LFI de ddh en donnees formattees.
      ! --------------------------------------------------------------------------
      ! Sujet:
      ! ------
      ! Arguments explicites: /
      ! ---------------------
      ! Arguments implicites: /
      ! ---------------------
      ! Methode:
      ! Methode:
      ! --------
      ! Externes: /
      ! ---------
      ! Auteur:           94-10, J.M. Piriou.
      ! -------
      ! Modifications:
      ! --------------------------------------------------------------------------
      ! En entree:
      ! argument 1 de la ligne de commande: nom du fichier LFI d'entree.
      ! argument 2 de la ligne de commande: nom du fichier-liste des cham
      ! argument 3 de la ligne de commande: nom du fichier lfa de sortie.
      ! En sortie:
      ! --------------------------------------------------------------------------
      !
      ! Dimensions maximales des donnees de fichiers de DDH.
      !
      ! Ligne suivante: nombre maximal de niveaux de variables.
      PARAMETER(JPLEV=50)
      ! Ligne suivante: nombre maximal de niveaux de flux.
      PARAMETER(JPLEV2=JPLEV+1)
      ! Ligne suivante: nombre maximal de domaines.
      PARAMETER(JPDOM=420)
      ! Ligne suivante: nombre de champs maxi au sein d'un fichier DDH-LFP.
      PARAMETER(JPNOMCT=300)
      ! Ligne suivante: nombre de champs maxi au sein d'un fichier DDH-LFI.
      PARAMETER(JPNOMCL=JPDOM*JPNOMCT)
      ! Ligne suivante: nombre max. d'arguments sur la ligne de commande.
      PARAMETER(JPARG=80)
      ! Ligne suivante: dimension maxi du tableau unidim. total.
      PARAMETER(JPPROD=JPLEV2*JPDOM)
      ! Ligne suivante: longueur des articles de documentation des domaines.
      PARAMETER(JPDOC=11)
      ! Ligne suivante: longueur maxi d'un tableau de champs sol.
      PARAMETER(JPSOL=50)
      ! Ligne suivante: longueur maxi d'un tableau unidim. de champs so
      PARAMETER(JPSOLT=JPSOL*JPDOM)
      IMPLICIT LOGICAL (L)
      IMPLICIT CHARACTER*80 (C)
      !
      CHARACTER CLADCOU*16
      CHARACTER *80 CLLISCT(JPNOMCL)
      !
      REAL ZTAB(JPLEV)
      REAL ZTABT(JPPROD)
      !
      ! Ligne suivante: tableau de sortie de LFILEC Sol.
      REAL ZSOLE(JPSOL)
      ! Ligne suivante: tableau intermediaire sol.
      REAL ZSOLT(JPSOL,JPDOM)
      ! Ligne suivante: tableau d'entree de lfaECRR sol.
      REAL ZSOLS(JPDOM)
      !
      INTEGER IDATEF(11)
      REAL ZDOCDOM(11)
      INTEGER IDOCFI(15)
      IULENT=14
      CALL GETARGP(1,CLFE)
      !
      ! Le fichier existe-t-il?
      !
      INQUIRE(FILE=CLFE,EXIST=LLEX)
      IF(.NOT.LLEX) THEN
        PRINT*,'ddh-lfi2lfa/ERREUR: fichier d''entrée inexistant!...'
        STOP 1
      ENDIF
      !
      ! Ouverture du fichier lfa de sortie.
      !
      CALL GETARGP(2,CLFS)
      CALL LONC(CLFS,ILFS)
      if (ILFS.eq.0) stop 1
      PRINT*,'Ouverture du fichier LFA de sortie ',CLFS(1:ILFS)
      IULSOR=9
      CALL LFAOUV(IULSOR,CLFS,'W')
      IPREC=4
      CALL LFAPRECR(IULSOR,IPREC)
      CALL LFAPRECI(IULSOR,IPREC)
      !
      ! Le fichier est-il déja de type lfa?
      !
      CALL LFATEST(IULENT,CLFE,LLLFA)
      IF(LLLFA) THEN
        !
        ! Le fichier est déjà lfa.
        ! On se contente de le recopier globalement.
        ! Ouverture du fichier lfa d'entrée.
        !
        CALL LONC(CLFE,ILFE)
        PRINT*,'Ouverture du fichier lfa d''entrée ',CLFE(1:ILFE)
        CALL LFAOUV(IULENT,CLFE,'R')
  100   CONTINUE
        !
        ! Renseignements sur l'article suivant du fichier.
        !
        CLNA=' '
        CALL LFACAS(IULENT,CLNA,CLTYPE,ILONG,IRET)
        IF(IRET.EQ.0) THEN
          !
          ! On n'est pas en fin de fichier.
          ! Copie de l'article courant sur le fichier de sortie.
          !
          CALL LFACOP(IULENT,CLNA,IULSOR)
          GOTO 100
        ELSE
          !
          ! Fermeture du fichier d'entrée.
          !
          CALL LFAFER(IULENT)
        ENDIF
      ELSE
        !
        ! Le fichier n'est pas lfa.
        ! Ouverture du fichier LFI de DDH.
        !
        LLNOMM=.TRUE.
        CLSTTU='OLD'
        LLERFA=.TRUE.
        LLIMST=.FALSE.
        INIMES=0
        INBARP=15
        INBARI=0
        CALL LONC(CLFE,ILFNOM)
        PRINT*,'Ouverture du fichier LFI d''entrée ',CLFE(1:ILFNOM)
        CALL LFIOUV(IREP,IULENT,LLNOMM,CLFE,CLSTTU,LLERFA,LLIMST, &
        INIMES,INBARP,INBARI)
        !
        ! On rend non fatale toute erreur de lecture du fichier.
        !
        CALL LFIERF(IREP,IULENT,.FALSE.)
        !
        ! Lecture du premier article: indice en 4 lettres de l'experience.
        !
        CALL LFICAS(IREP,IULENT,CLNAMX,ILONG,IPOSEX,.FALSE.)
        CALL LFAECRC(IULSOR,'INDICE EXPERIENCE',CLNAMX,1)
        PRINT*,'INDICE EXPERIENCE=',CLNAMX
        !
        ! Lecture du 2eme    article: DATE.
        !
        ILONG=11
        CLADCOU='DATE'
        CALL LFIINTLEC(IREP,IULENT,CLADCOU,IDATEF(1),ILONG)
        CALL LFAECRI(IULSOR,CLADCOU,IDATEF,ILONG)
        PRINT*,'DATE=',IDATEF
        !
        ! Lecture du 3eme    article: DOCFICHIER.
        !
        ILONG=15
        CLADCOU='DOCFICHIER'
        CALL LFIINTLEC(IREP,IULENT,CLADCOU,IDOCFI(1),ILONG)
        CALL LFAECRI(IULSOR,CLADCOU,IDOCFI,ILONG)
        !
        ! Lecture article d'echeance.
        !
        ILONG=1
        CLADCOU='ECHEANCE'
        CALL LFILEC(IREP,IULENT,CLADCOU,ZECH,ILONG)
        CALL LFAECRR(IULSOR,CLADCOU,ZECH,ILONG)
        PRINT*,'ECHEANCE=',ZECH
        !
        ! Articles de renseignement sur les domaines.
        !
        IDOM=IDOCFI(15)
        DO JDOM=1,IDOM
          WRITE(CLADCOU,FMT='(a,i3.3)') 'DOCD',JDOM
          ILONG=11
          CALL LFILEC(IREP,IULENT,CLADCOU,ZDOCDOM(1),ILONG)
          CALL LFAECRR(IULSOR,CLADCOU,ZDOCDOM,ILONG)
        ENDDO
        !
        ! On rend non fatale toute erreur de lecture du fichier.
        !
        CALL LFIERF(IREP,IULENT,.FALSE.)
        !
        ! Chargement de la liste de conversion.
        ! On obtient dans un premier temps la liste de TOUS les articles
        ! écrits sur le fichier LFI.
        !
        CALL ETALAE(IULENT,CLLISCT,JPNOMCL,ILISCT0)
        PRINT*,ILISCT0,' champs presents dans le fichier LFI.'
        !
        ! On va ne garder de cette liste que les noms différents
        ! au sens DDH du terme, i.e. 001VQV0 et 002VQV0
        ! fourniront le même nom en sortie,
        ! et un nom tel que 'DATE' ne sera pas conservé.
        !
        ILISCT=0
        ! Ligne suivante: on démarre à 2 car le premier est l'indice expérience.
        DO JLISCT=2,ILISCT0
          CLLIS=CLLISCT(JLISCT)
          CALL LONC(CLLIS,ILLIS)
          IF(CLLIS(1:ILLIS).NE.'DATE' &
          .AND.CLLIS(1:ILLIS).NE.'DOCFICHIER' &
          .AND.CLLIS(4:7).NE.'S V0' &
          .AND.CLLIS(4:7).NE.'S V1' &
          .AND.CLLIS(4:10).NE.'S FVRAC' &
          .AND.CLLIS(1:4).NE.'DOCD' &
          .AND.CLLIS(1:ILLIS).NE.'ECHEANCE') THEN
            !
            ! Il s'agit d'un article de champ réel DDH.
            ! On va vérifier qu'il n'a pas déjà été rencontré.
            !
            IOK=1
            DO JLISCT2=1,ILISCT
              IF(CLLISCT(JLISCT2)(4:16).EQ.CLLISCT(JLISCT)(4:16)) THEN
                !
                ! Cet article a déjà été rencontré.
                !
                IOK=0
              ENDIF
            ENDDO
            IF(IOK.EQ.1) THEN
              !
              ! On le porte sur la liste de sortie.
              !
              ILISCT=ILISCT+1
              CLLISCT(ILISCT)=CLLISCT(JLISCT)
            ENDIF
          ENDIF
        ENDDO
        !
        ! On va lire tous les champs a traiter.
        !
        DO JLISCT=1,ILISCT
          CLLIS=CLLISCT(JLISCT)
          !
          ! La ligne du fichier-liste n'est pas de commentaire.
          !
          IB=0
          DO JDOM=1,IDOM
            !
            ! Ecriture du nom de l'article.
            !
            WRITE(CLADCOU,FMT='(i3.3,a)') JDOM,CLLIS(4:16)
            IF(CLADCOU(4:4).EQ.'F') THEN
              ILONG=IDOCFI(6)+1
            ELSE
              ILONG=IDOCFI(6)
            ENDIF
            !
            ! Lecture sur le fichier LFI de DDH.
            !
            CALL LFILEC(IREP,IULENT,CLADCOU,ZTAB,ILONG)
            IF(IREP.NE.0) THEN
              PRINT*,'Probleme sur le champ ',CLADCOU,': irep=',IREP &
              ,'!...'
              GOTO 755
            ENDIF
            !
            ! Afin de ne pas faire "planter" les stations
            ! de travail, les reels trop petits
            ! ou grands en valeur absolue
            ! sont portes sur une valeur seuil donnee.
            !
            ZSEUIL=1.E-20
            ZSEUILX=1./ZSEUIL
            DO JREE=1,ILONG
              IF(ABS(ZTAB(JREE)).LT.ZSEUIL.AND.ZTAB(JREE).NE.0.) THEN
                IF(ZTAB(JREE).LT.0.) THEN
                  ZTAB(JREE)=-ZSEUIL
                ELSE
                  ZTAB(JREE)=ZSEUIL
                ENDIF
              ELSEIF(ABS(ZTAB(JREE)).GT.ZSEUILX) THEN
                IF(ZTAB(JREE).LT.0.) THEN
                  ZTAB(JREE)=-ZSEUILX
                ELSE
                  ZTAB(JREE)=ZSEUILX
                ENDIF
              ENDIF
            ENDDO
            !
            ! Le champ existe dans le fichier LFI de DDH.
            ! On l'ecrit sur le tableau ztabt
            ! qui sera porte sur le lfa.
            !
            DO JX=1,ILONG
              IB=IB+1
              ZTABT(IB)=ZTAB(JX)
            ENDDO
          ENDDO
          CALL LFAECRR(IULSOR,CLADCOU(4:),ZTABT,IB)
          ! print*,'Champ ',cladcou(4:),' ecrit sur fichier lfa.'
  755     CONTINUE
        ENDDO
        !
        ! ** Lecture des champs sol.
        !
        ! Variables initiales.
        !
        ! Ligne suivante: nombre de variables sol initiales ou finales.
        INOMVS=IDOCFI(12)
        DO JDOM=1,IDOM
          WRITE(CLADCOU,FMT='(i3.3,a)') JDOM,'S V0'
          ILONG=IDOCFI(12)
          CALL LFILEC(IREP,IULENT,CLADCOU,ZSOLE,ILONG)
          DO JCHAMP=1,INOMVS
            ZSOLT(JCHAMP,JDOM)=ZSOLE(JCHAMP)
          ENDDO
        ENDDO
        !
        ! Ecriture sur le lfa.
        !
        DO JCHAMP=1,INOMVS
          DO JDOM=1,IDOM
            ZSOLS(JDOM)=ZSOLT(JCHAMP,JDOM)
          ENDDO
          WRITE(CLSOL,FMT='(a,i2.2,a)') 'S',JCHAMP,'_0'
          CALL LFAECRR(IULSOR,CLSOL,ZSOLS,IDOM)
        ENDDO
        !
        ! Variables finales.
        !
        DO JDOM=1,IDOM
          WRITE(CLADCOU,FMT='(i3.3,a)') JDOM,'S V1'
          ILONG=IDOCFI(12)
          CALL LFILEC(IREP,IULENT,CLADCOU,ZSOLE,ILONG)
          DO JCHAMP=1,INOMVS
            ZSOLT(JCHAMP,JDOM)=ZSOLE(JCHAMP)
          ENDDO
        ENDDO
        !
        ! Ecriture sur le lfa.
        !
        DO JCHAMP=1,INOMVS
          DO JDOM=1,IDOM
            ZSOLS(JDOM)=ZSOLT(JCHAMP,JDOM)
          ENDDO
          WRITE(CLSOL,FMT='(a,i2.2,a)') 'S',JCHAMP,'_1'
          CALL LFAECRR(IULSOR,CLSOL,ZSOLS,IDOM)
        ENDDO
        !
        ! Flux.
        !
        ! Ligne suivante: nombre de variables initiales ou finales.
        INOMVS=IDOCFI(14)
        DO JDOM=1,IDOM
          WRITE(CLADCOU,FMT='(i3.3,a)') JDOM,'S FVRAC'
          ILONG=IDOCFI(14)
          CALL LFILEC(IREP,IULENT,CLADCOU,ZSOLE,ILONG)
          DO JCHAMP=1,INOMVS
            ZSOLT(JCHAMP,JDOM)=ZSOLE(JCHAMP)
          ENDDO
        ENDDO
        !
        ! Ecriture sur le lfa.
        !
        DO JCHAMP=1,INOMVS
          DO JDOM=1,IDOM
            ZSOLS(JDOM)=ZSOLT(JCHAMP,JDOM)
          ENDDO
          WRITE(CLSOL,FMT='(a,i2.2)') 'G',JCHAMP
          CALL LFAECRR(IULSOR,CLSOL,ZSOLS,IDOM)
        ENDDO
        !
        ! Fermeture du fichier DDH d'entree
        !
        CALL LFIFER(IREP,IULENT,'UNKNOWN')
      ENDIF
      !
      ! Fermeture du lfa de sortie.
      !
      CALL LFAFER(IULSOR)
      END
      SUBROUTINE ETALAE(KUL,CDCHA,KDCHA,KNCHA)
      ! --------------------------------------------------------------------------
      ! **** *ETALAE*  Etablissement de la liste des articles du LFI d'entrée.
      ! --------------------------------------------------------------------------
      ! Sujet:
      ! ------
      ! Arguments explicites:
      ! ---------------------
      ! Arguments implicites: /
      ! ---------------------
      ! Methode:
      ! --------
      ! Externes:
      ! ---------
      ! Auteur:  J.M.Piriou
      ! -------
      ! Modifications.
      ! --------------
      ! Original : 96-01
      ! --------------------------------------------------------------------------
      ! En entree:
      ! fichier LFI
      ! En sortie:
      ! kncha contient le nombre d'articles de ce fichier.
      ! cdcha(1, ..., kncha) contient le nom de ces articles.
      ! --------------------------------------------------------------------------
      CHARACTER*16 CLNOMA
      CHARACTER*(*) CDCHA(KDCHA)
      !
      ! On positionne le pointeur en début de fichier.
      !
      CALL LFIPOS(IREP,KUL)
      KNCHA=0
      IERR=0
  100 CONTINUE
      !
      ! Lecture de l'article suivant.
      !
      CALL LFICAS(IREP,KUL,CLNOMA,ILONG,IPOSEX,.TRUE.)
      ! Ligne suivante: on est en fin de fichier.
      IF(ILONG.EQ.0) GOTO 200
      KNCHA=KNCHA+1
      IF(KNCHA.GT.KDCHA) THEN
        IERR=1
      ELSE
        CDCHA(KNCHA)=CLNOMA
      ENDIF
      GOTO 100
  200 CONTINUE
      IF(IERR.EQ.1) THEN
        WRITE(*,*) 'ERREUR etalae: kdcha plus petit'
        WRITE(*,*) 'que le nombre de champs du fichier!...'
        WRITE(*,*) KNCHA, KDCHA
        STOP 1
      ENDIF
      END
