#ifdef VPP
@OPTIONS NODOUBLE
#endif

      SUBROUTINE PRIDOCF(KDOCFI,KDATEF,CDNAMX,PECH,PECHDV,KULSOR)
      ! --------------------------------------------------------------------------
      ! **** *PRIDOCF* Impression du contenu de l'article de doc. DOCFICHIER.
      ! --------------------------------------------------------------------------
      ! Sujet:
      ! ------
      ! Arguments explicites: /
      ! ---------------------
      ! Arguments implicites: /
      ! ---------------------
      ! Methode:
      ! --------
      ! Externes: /
      ! ---------
      ! Original :
      ! ----------
      ! 92-03-01, J.M. Piriou.
      !
      ! Modifications:
      ! --------------
      ! 92-06-05, J.M. Piriou: echeance en secondes lue sur article 'ECHEANCE
      ! 92-12-04, J.M. Piriou: adaptation au calcul sur CRAY.
      !
      ! --------------------------------------------------------------------------
      CHARACTER*(*) CDNAMX
      INTEGER KDOCFI(15)
      INTEGER KDATEF(11)
      CALL LONC(CDNAMX,ILNAMX)
      WRITE(KULSOR,'(3a,i4.4,4(a,i2.2),a,$)') &
      ' Run ',CDNAMX(1:ILNAMX),', base ',KDATEF(1) &
      ,'-',KDATEF(2),'-',KDATEF(3),' ',KDATEF(4),':',KDATEF(5),','
      !
      ! -------------------------------------------------
      ! Echéance totale.
      ! -------------------------------------------------
      !
      IF(PECH.LT.3600.) THEN
        !
        ! On fournit l'échéance en minutes jusqu'à une heure.
        !
        ZECH=PECH/60.
        WRITE(KULSOR,'(a,f5.2,a,$)')' ech tot ',ZECH,' mn'
      ELSEIF(PECH.LT.259200.) THEN
        !
        ! On fournit l'échéance en heures jusqu'à 3 jours.
        !
        ZECH=PECH/3600.
        WRITE(KULSOR,'(a,f5.2,a,$)')' ech tot ',ZECH,' h'
      ELSE
        !
        ! On fournit l'échéance en jours au-delà.
        !
        ZECH=PECH/86400.
        WRITE(KULSOR,'(a,f6.2,a,$)')' ech tot ',ZECH,' j'
      ENDIF
      !
      ! -------------------------------------------------
      ! Echéance variables.
      ! -------------------------------------------------
      !
      IF(PECHDV.NE.PECH) THEN
        IF(PECHDV.LT.3600.) THEN
          !
          ! On fournit l'échéance en minutes jusqu'à une heure.
          !
          ZECHDV=PECHDV/60.
          WRITE(KULSOR,'(a,f5.2,a)')', ech var ',ZECHDV,' mn.'
        ELSEIF(PECHDV.LT.259200.) THEN
          !
          ! On fournit l'échéance en heures jusqu'à 3 jours.
          !
          ZECHDV=PECHDV/3600.
          WRITE(KULSOR,'(a,f5.2,a)')', ech var ',ZECHDV,' h.'
        ELSE
          !
          ! On fournit l'échéance en jours au-delà.
          !
          ZECHDV=PECHDV/86400.
          WRITE(KULSOR,'(a,f6.2,a)')', ech var ',ZECHDV,' j.'
        ENDIF
      ELSE
        WRITE(KULSOR,'(a)') '.'
      ENDIF
      !
      ! -------------------------------------------------
      ! Type de domaines.
      ! -------------------------------------------------
      !
      IF(KDOCFI(1).EQ.1) THEN
        WRITE(KULSOR,'(a,$)')' DOMAINES LIMITES'
      ELSEIF(KDOCFI(1).EQ.5) THEN
        WRITE(KULSOR,'(a,$)')' DOMAINE GLOBAL'
      ELSEIF(KDOCFI(1).EQ.6) THEN
        WRITE(KULSOR,'(a,$)')' DOMAINES ZONAUX'
      ELSE
        WRITE(KULSOR,'(a,$)' &
        )' PRIDOCF/ERREUR: type de domaine inconnu!...'
      ENDIF
      WRITE(KULSOR,'(i5,a,$)')KDOCFI(5),' pas de temps,'
      WRITE(KULSOR,'(2(i3,a))') KDOCFI(6),' niveaux, ',KDOCFI(15) &
      ,' domaines.'
      END
      SUBROUTINE INTCAR(KENT,CDCAR,KCAR)
      ! --------------------------------------------------------------------------
      ! **** *INTCAR*  - Conversion entier > chaine de caractere
      ! --------------------------------------------------------------------------
      ! Auteur:  J.M.Piriou
      ! -------
      ! Modifications.
      ! --------------
      ! Original : 95-03
      ! --------------------------------------------------------------------------
      ! En entree:
      ! kent entier a convertir
      ! En sortie:
      ! cdcar chaine recevant l'entier
      ! kcar: nombre de caracteres ecrits sur cdcar
      ! --------------------------------------------------------------------------
      CHARACTER *(*) CDCAR
      CHARACTER*1 CLINT
      CDCAR=' '
      IENT=KENT
      KCAR=0
      !
      ! --------------------------------------------------------------------------
      !
      ! Traitement du signe.
      IF(IENT.LT.0) THEN
        ISIGN=-1
        IENT=-IENT
      ELSE
        ISIGN=1
      ENDIF
      !
      ! --------------------------------------------------------------------------
      !
      ! Conversion entier vers chaine de caracteres.
  100 CONTINUE
      IMOD=MOD(IENT,10)
      KCAR=KCAR+1
      WRITE(CDCAR(KCAR:KCAR),FMT='(i1.1)') IMOD
      IENT=IENT/10
      IF(IENT.NE.0) GOTO 100
      !
      ! --------------------------------------------------------------------------
      !
      ! A ce stade, cdcar(1:kcar) contient l'entier cherche,
      ! mais ecrit en sens inverse.
      ! On va operer une symetrie centrale sur cdcar.
      DO JC=1,KCAR/2
        CLINT=CDCAR(JC:JC)
        CDCAR(JC:JC)=CDCAR(KCAR-JC+1:KCAR-JC+1)
        CDCAR(KCAR-JC+1:KCAR-JC+1)=CLINT
      ENDDO
      !
      ! --------------------------------------------------------------------------
      !
      ! Traitement du signe: ajout du "-" si necessaire.
      IF(ISIGN.EQ.-1) THEN
        CDCAR='-'//CDCAR(1:KCAR)
        KCAR=KCAR+1
      ENDIF
      END
      FUNCTION ZMODYX(PX,PY,PZ)
      ! --------------------------------------------------------------
      ! **** *zmodyx* amène px dans l'intervalle [py,pz[ modulo (pz-py).
      ! --------------------------------------------------------------
      ! Sujet:
      ! Arguments explicites:
      ! Arguments implicites:
      ! Methode:
      ! Externes:
      ! Auteur:   96-11, J.M. Piriou.
      ! Modifications:
      ! --------------------------------------------------------------
      ! i.e.zmodyx sera le réel tel que
      ! py <= zmodyx < pz, et px-zmodyx=k*(pz-py.)
      ! --------------------------------------------------------------
      REAL ZMODYX
      ZMODYX=PX-(PZ-PY)*REAL(NINT((PX-PY)/(PZ-PY)-0.5))
      END
      FUNCTION ZMODULO(PX,PY)
      ! --------------------------------------------------------------
      ! **** *zmodulo* fonction modulo périodique sur l'ensemble des reels.
      ! --------------------------------------------------------------
      ! Sujet:
      ! Arguments explicites:
      ! Arguments implicites:
      ! Methode:
      ! Externes:
      ! Auteur:   96-11, J.M. Piriou.
      ! Modifications:
      ! --------------------------------------------------------------
      REAL ZMODULO
      ZMODULO=PY*(PX/PY-REAL(NINT(PX/PY-0.5)))
      END
      PROGRAM DDHR
      ! --------------------------------------------------------------------------
      ! **** *DDHR* Renseignements sur le type de fichier de DDH.
      ! --------------------------------------------------------------------------
      ! Sujet:
      ! ------
      ! Arguments explicites: /
      ! ---------------------
      ! Arguments implicites: /
      ! ---------------------
      ! Methode:
      ! --------
      ! Externes: /
      ! ---------
      ! Original :
      ! ----------
      ! 92-03-01, J.M. Piriou.
      !
      ! Modifications:
      ! --------------
      ! 92-12-04, J.M. Piriou: adaptation au calcul sur CRAY.
      ! 94-10-27, J.M. Piriou: adaptation au calcul sur lfa.
      !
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
      IMPLICIT CHARACTER*240 (C)
      IMPLICIT LOGICAL (L)
      ! ----------------------------------------------------------------------
      ! cgconf: configuration de DDHT.
      ! lgrens: renseignements sur output standard.
      ! cgnfe1: nom du fichier d'entree 1.
      ! cgnfe2: nom du fichier d'entree 2.
      ! cgnfso: nom du fichier de sortie.
      ! cgnflc: nom du fichier-liste des champs a traiter.
      ! lgdebu: option debugging.
      ! lgfilaf: liste des articles ecrits sur le fichier de sortie.
      ! ----------------------------------------------------------------------
      COMMON/DDTENT/CGCONF,LGRENS,CGNFE1,CGNFSO,CGNFE2,CGNFLC, &
      LGDEBU,LGFILAF
      CHARACTER *80 CLNAMX
      ! Ligne suivante: nom des fichiers de DDH d'entrée.
      CHARACTER*80 CLFICDDH(JPARG)
      INTEGER IDATEF(11)
      INTEGER IDOCFI(15)
      REAL ZDOCD(11)
      REAL ZVPP0(JPPROD)
      REAL ZPRES(JPLEV)
      ! Ligne suivante: nombre d'arguments.
      IARG=IARGC()
      IF(IARG.EQ.0) THEN
        ! L'utilisateur n'a tape aucun argument.
        WRITE(*,FMT='(a)') ' '
        WRITE(*,FMT='(a)') &
        'Renseignements sur un(plusieurs) fichier(s) de DDH-LFA.'
        WRITE(*,FMT='(a)') ' '
        WRITE(*,FMT='(a)') &
        'Utilisation: ddhr [-i] [-b] [-be] [-e] [-es] [-eh] [-d] [-dc] [-ddd] [-n] [-nnn] [-g] F1 [F2 ... Fn]'
        WRITE(*,FMT='(a)') ' '
        WRITE(*,FMT='(a)') 'avec'
        WRITE(*,FMT='(a)') &
        '	F1 [F2 ... Fn] nom du(des) fichier(s) de DDH.'
        WRITE(*,FMT='(a)') &
        '	-i sortie de l''indice de l''expérience du fichier (4 caractères).'
        WRITE(*,FMT='(a)') '	-b sortie de la base du fichier.'
        WRITE(*,FMT='(a)') &
        '	-be sortie de la base et de l''échéance du fichier.'
        WRITE(*,FMT='(a)') &
        '	-e sortie de l''échéance du fichier en jours en mode texte.'
        WRITE(*,FMT='(a)') &
        '	-es sortie de l''échéance du fichier en secondes.'
        WRITE(*,FMT='(a)') &
        '	-eh sortie de l''échéance du fichier en heures,'
        WRITE(*,FMT='(a)') '	    arrondie à l''entier le plus proche.'
        WRITE(*,FMT='(a)') '	-d   domaines: sortie de leur nombre.'
        WRITE(*,FMT='(a)') &
        '	-dc  domaines: renseignements en clair sur chacun.'
        WRITE(*,FMT='(a)') &
        '	-ddd domaines: tracé de ces domaines sur fichier type "dd".'
        WRITE(*,FMT='(a)') '	-n sortie du nombre de niveaux du fichier.'
        WRITE(*,FMT='(a)') &
        '	-nnn sortie de la courbe p=f(niveaux) en moyenne sur tous les domaines.'
        WRITE(*,FMT='(a)') &
        '	-g grille (i.e. domaines + niveaux) du fichier.'
        WRITE(*,FMT='(a)') &
        '	-type: fournit lfa sur output standard si le fichier est lfa, NON_lfa sinon.'
        STOP 1
      ENDIF
      !
      ! Initialisation par défaut.
      !
      LLI=.FALSE.
      LLB=.FALSE.
      LLBE=.FALSE.
      LLE=.FALSE.
      LLES=.FALSE.
      LLEH=.FALSE.
      LLD=.FALSE.
      LLDC=.FALSE.
      LLDDD=.FALSE.
      LLN=.FALSE.
      LLNNN=.FALSE.
      LLG=.FALSE.
      LLTYPE=.FALSE.
      LLTOUT=.TRUE.
      CLNFE='DZ.lfa'
      ! Ligne suivante: nombre de fichiers de DDH à traiter.
      IFICDDH=0
      !
      ! Obtention des parametres d'entree par ligne de commande.
      !
      IERR=0
      DO JARG=1,IARG
        CLARG=' '
        CALL GETARG(JARG,CLARG)
        CALL LONC(CLARG,ILARG)
        IF(CLARG(1:ILARG).EQ.'-i') THEN
          LLI=.TRUE.
          LLTOUT=.FALSE.
        ELSEIF(CLARG(1:ILARG).EQ.'-b') THEN
          LLB=.TRUE.
          LLTOUT=.FALSE.
        ELSEIF(CLARG(1:ILARG).EQ.'-be') THEN
          LLBE=.TRUE.
          LLTOUT=.FALSE.
        ELSEIF(CLARG(1:ILARG).EQ.'-e') THEN
          LLE=.TRUE.
          LLTOUT=.FALSE.
        ELSEIF(CLARG(1:ILARG).EQ.'-es') THEN
          LLES=.TRUE.
          LLTOUT=.FALSE.
        ELSEIF(CLARG(1:ILARG).EQ.'-eh') THEN
          LLEH=.TRUE.
          LLTOUT=.FALSE.
        ELSEIF(CLARG(1:ILARG).EQ.'-d') THEN
          LLD=.TRUE.
          LLTOUT=.FALSE.
        ELSEIF(CLARG(1:ILARG).EQ.'-dc') THEN
          LLDC=.TRUE.
          LLTOUT=.FALSE.
        ELSEIF(CLARG(1:ILARG).EQ.'-ddd') THEN
          LLDDD=.TRUE.
          LLTOUT=.FALSE.
        ELSEIF(CLARG(1:ILARG).EQ.'-n') THEN
          LLN=.TRUE.
          LLTOUT=.FALSE.
        ELSEIF(CLARG(1:ILARG).EQ.'-nnn') THEN
          LLNNN=.TRUE.
          LLTOUT=.FALSE.
        ELSEIF(CLARG(1:ILARG).EQ.'-g') THEN
          LLG=.TRUE.
          LLTOUT=.FALSE.
        ELSEIF(CLARG(1:ILARG).EQ.'-type') THEN
          LLTYPE=.TRUE.
          LLTOUT=.FALSE.
        ELSE
          !
          ! -------------------------------------------------
          ! L'argument est un nom de fichier de DDH.
          ! -------------------------------------------------
          !
          IFICDDH=IFICDDH+1
          IF(IFICDDH.GT.JPARG) THEN
            !
            ! On va déborder physiquement le tableau clficddh.
            !
            PRINT*,'DDHR/ERREUR: trop de fichiers d''entrée.'
            PRINT*,'Recompiler avec une valeur plus grande de jparg!...'
            STOP 1
          ENDIF
          CLFICDDH(IFICDDH)=CLARG(1:ILARG)
        ENDIF
      ENDDO
      !
      ! -------------------------------------------------
      ! Boucle sur les ificddh fichiers de DDH à traiter.
      ! -------------------------------------------------
      !
      DO JFICDDH=1,IFICDDH
        CLNFE=CLFICDDH(JFICDDH)
        IF(LLTOUT) THEN
          PRINT* &
          ,'------------------------------------------------------'
          PRINT*,'Fichier ',CLNFE(1:INDEX(CLNFE,' ')-1)
        ENDIF
        !
        ! --------------------------------------------------------------------------
        ! **   Ouverture.
        !
        IULENT=14
        IF(LLTYPE) THEN
          !
          ! Teste si le fichier est bien lfa.
          !
          CALL LFATEST(IULENT,CLNFE,LLLFA)
          IF(LLLFA) THEN
            WRITE(*,FMT='(a)') 'lfa'
          ELSE
            WRITE(*,FMT='(a)') 'NON_lfa'
          ENDIF
          STOP
        ENDIF
        CALL LFAOUV(IULENT,CLNFE,'R')
        !
        ! --------------------------------------------------------------------------
        ! **   Lecture des articles de documentation.
        !
        ! Lecture du premier article: indice en 4 lettres de l'experience.
        !
        CALL LFALECC(IULENT,'INDICE EXPERIENCE',1,CLNAMX,ILONG,IERR)
        !
        ! Lecture du 2eme    article: DATE.
        !
        CALL LFALECI(IULENT,'DATE',11,IDATEF,ILONG,IERR)
        !
        ! Lecture du 3eme    article: DOCFICHIER.
        !
        CALL LFALECI(IULENT,'DOCFICHIER',15,IDOCFI,ILONG,IERR)
        ! Ligne suivante: nombre de domaines.
        IDOM=IDOCFI(15)
        ! Ligne suivante: nombre de niveaux.
        ILEV=IDOCFI(6)
        !
        ! Lecture du 4eme    article: ECHEANCE.
        !
        CALL LFALECR(IULENT,'ECHEANCE',1,ZECH,ILONG,IERR)
        IF(ZECH.GE.259200.) THEN
          ! Cas de runs de plus de 3 jours >> commentaire en jours
          ZECHO=ZECH/86400.
          CLZUE=' J'
        ELSE
          ! Cas de runs de moins de 3 jours >> commentaire en heures
          ZECHO=ZECH/3600.
          CLZUE=' H'
        ENDIF
        !
        ! Affichage de l'echeance avec deux chiffres apres la virgule.
        ! Si l'echeance est voisine d'un entier a mieux que 10**-5 pres,
        ! on l'affiche au format entier.
        !
        CALL REECAR(ZECHO,2,2,CLZE,ILZE)
        CLECH=CLZE(1:ILZE)//CLZUE
        CALL LONC(CLECH,ILECH)
        !
        ! Lecture de l'ECHEANCEDV.
        !
        CALL LFACAS(IULENT,'ECHEANCEDV',CLTYPE,ILONG,IERR)
        IF(IERR.EQ.0) THEN
          !
          ! Cet article existe bien dans le fichier.
          ! On le lit.
          !
          CALL LFALECR(IULENT,'ECHEANCEDV',1,ZECHDV,ILONG,IERR)
          IF(ZECHDV.GE.259200.) THEN
            ! Cas de runs de plus de 3 jours >> commentaire en jours
            ZECHDVO=ZECHDV/86400.
            CLZUE=' J'
          ELSE
            ! Cas de runs de moins de 3 jours >> commentaire en heures
            ZECHDVO=ZECHDV/3600.
            CLZUE=' H'
          ENDIF
          !
          ! Affichage de l'echeance avec deux chiffres apres la virgule.
          ! Si l'echeance est voisine d'un entier a mieux que 10**-5 pres,
          ! on l'affiche au format entier.
          !
          CALL REECAR(ZECHDVO,2,2,CLZE,ILZE)
          CLECHDV=CLZE(1:ILZE)//CLZUE
          CALL LONC(CLECHDV,ILECHDV)
        ELSE
          !
          ! Cet article n'existe pas dans le fichier.
          ! On assimile cette échéance à l'article ECHEANCE.
          !
          ZECHDV=ZECH
          CLECHDV=CLECH
          ILECHDV=ILECH
        ENDIF
        !
        ! Impression de la valeur de ces articles documentaires.
        !
        IF(LLI) THEN
          !
          ! Impression de l'indice expérience.
          !
          CALL LONC(CLNAMX,ILNAMX)
          WRITE(*,'(a)') CLNAMX(1:ILNAMX)
        ENDIF
        IF(LLB) THEN
          !
          ! Impression de la base.
          !
          WRITE(*,'(i4.4,4(a,i2.2),a,f5.1,a)') IDATEF(1),'-',IDATEF(2) &
          ,'-',IDATEF(3),'-',IDATEF(4),':',IDATEF(5)
        ENDIF
        IF(LLBE) THEN
          !
          ! Impression de la base-échéance.
          !
          WRITE(*,'(a,i4.4,4(a,i2.2),2a)') 'BASE ',IDATEF(1),'-', &
          IDATEF(2) &
          ,'-',IDATEF(3),' ',IDATEF(4),':',IDATEF(5),' ECH ',CLECH(1: &
          ILECH)
        ENDIF
        IF(LLE) THEN
          !
          ! Impression de l'échéance.
          !
          WRITE(*,'(a)') CLECH(1:ILECH)
        ENDIF
        IF(LLES) THEN
          !
          ! Impression de l'échéance en secondes.
          !
          CALL REECAR(ZECH,-1,7,CLECH,ILECH)
          WRITE(*,'(a)') CLECH(1:ILECH)
        ENDIF
        IF(LLEH) THEN
          !
          ! Impression de l'échéance en heures.
          !
          IECH1=NINT(ZECH/3600.)
          WRITE(CLECH,FMT='(i5.5)') IECH1
          ILECH=5
          WRITE(*,'(a)') CLECH(1:ILECH)
        ENDIF
        IF(LLD) THEN
          !
          ! Impression du nombre de domaines.
          !
          CALL INTCAR(IDOCFI(15),CLPRI,ILPRI)
          WRITE(*,'(a)') CLPRI(1:ILPRI)
        ENDIF
        IF(LLDC.OR.LLDDD) THEN
          !
          ! Impression de renseignements sur chacun des domaines.
          !
          ZCONRD=45./ATAN(1.)
          IF(IDOCFI(1).EQ.1) THEN
            PRINT*,'DOMAINES LIMITES'
          ELSEIF(IDOCFI(1).EQ.5) THEN
            PRINT*,'DOMAINE GLOBAL'
          ELSEIF(IDOCFI(1).EQ.6) THEN
            PRINT*,'BANDES ZONALES'
          ELSE
            PRINT*,'ddhr ERREUR: type de domaine inconnu!...'
            STOP 1
          ENDIF
          IF(LLDDD) THEN
            CLFDOC=CLNFE(1:INDEX(CLNFE,' ')-1)//'.tmp.dom.doc'
            CLFDTA=CLNFE(1:INDEX(CLNFE,' ')-1)//'.tmp.dom.dta'
            IULDOC=22
            IULDTA=23
            OPEN(IULDOC,FILE=CLFDOC,FORM='formatted')
            OPEN(IULDTA,FILE=CLFDTA,FORM='formatted')
            ! Ligne suivante: saut de plume.
            CLSAUT='999.999 999.999'
            CALL LONC(CLSAUT,ILSAUT)
            WRITE(IULDOC,FMT='(9a)') '#FORMAT=LLT'
            WRITE(IULDOC,'(a,i4.4,4(a,i2.2),3a)') '#DATE=',IDATEF(1),'-' &
            ,IDATEF(2),'-',IDATEF(3),' ',IDATEF(4),':',IDATEF(5) &
            ,' ECH ',CLECH(1:ILECH),'.'
            WRITE(IULDOC,FMT='(9a)') '#CHAMP=Domaines DDH de ',CLNFE(1: &
            INDEX(CLNFE,' ')-1)
            WRITE(IULDOC,FMT='(9a)') '#ORIGINE=',CLNFE(1:INDEX(CLNFE &
            ,' ')-1)
            WRITE(IULDOC,FMT='(9a)') '#LEGENDE_X=longitude'
            WRITE(IULDOC,FMT='(9a)') '#LEGENDE_Y=latitude'
          ENDIF
          DO JDOM=1,IDOM
            PRINT*,'Domaine ',JDOM,':'
            !
            ! On lit la documentation du domaine jdom.
            !
            WRITE(CLART,FMT='(a,i3.3)') 'DOCD',JDOM
            CALL LFALECR(IULENT,CLART(1:7),11,ZDOCD,ILONG,IERR)
            !
            ! Pour chaque type de domaine, on affiche
            ! ses caractéristiques.
            !
            IF(NINT(ZDOCD(11)).EQ.1.OR.NINT(ZDOCD(11)).EQ.4) THEN
              !
              ! Type point.
              !
              ZLON=ZCONRD*ZDOCD(3)
              ZLAT=ZCONRD*ASIN(ZDOCD(4))
              ZLON=ZMODYX(ZLON,-180.,180.)
              PRINT*,'	type point, longitude=',ZLON,', latitude=',ZLAT
              IF(LLDDD) THEN
                WRITE(IULDTA,FMT='(a)') CLSAUT(1:ILSAUT)
                WRITE(IULDTA,*) ZLON,ZLAT
                WRITE(IULDTA,*) ZLON,ZLAT
              ENDIF
            ELSEIF(NINT(ZDOCD(11)).EQ.2) THEN
              !
              ! Type quadrilatère.
              !
              ZLON1=ZCONRD*ZDOCD(3)
              ZLON2=ZCONRD*ZDOCD(5)
              ZLON3=ZCONRD*ZDOCD(7)
              ZLON4=ZCONRD*ZDOCD(9)
              !
              ZLAT1=ZCONRD*ASIN(ZDOCD(4))
              ZLAT2=ZCONRD*ASIN(ZDOCD(6))
              ZLAT3=ZCONRD*ASIN(ZDOCD(8))
              ZLAT4=ZCONRD*ASIN(ZDOCD(10))
              !
              ZLON1=ZMODYX(ZLON1,-180.,180.)
              ZLON2=ZMODYX(ZLON2,-180.,180.)
              ZLON3=ZMODYX(ZLON3,-180.,180.)
              ZLON4=ZMODYX(ZLON4,-180.,180.)
              !
              PRINT*,'	type quadrilatère'
              PRINT*,'	coin1: longitude=',ZLON1,', latitude=',ZLAT1
              PRINT*,'	coin2: longitude=',ZLON2,', latitude=',ZLAT2
              PRINT*,'	coin3: longitude=',ZLON3,', latitude=',ZLAT3
              PRINT*,'	coin4: longitude=',ZLON4,', latitude=',ZLAT4
              IF(LLDDD) THEN
                WRITE(IULDTA,FMT='(a)') CLSAUT(1:ILSAUT)
                WRITE(IULDTA,*) ZLON1,ZLAT1
                WRITE(IULDTA,*) ZLON2,ZLAT2
                WRITE(IULDTA,*) ZLON3,ZLAT3
                WRITE(IULDTA,*) ZLON4,ZLAT4
                WRITE(IULDTA,*) ZLON1,ZLAT1
              ENDIF
            ELSEIF(NINT(ZDOCD(11)).EQ.3) THEN
              !
              ! Type rectangle.
              !
              ZLON1=ZCONRD*ZDOCD(3)
              ZLAT1=ZCONRD*ASIN(MIN(1.,MAX(-1.,ZDOCD(4))))
              ZLON2=ZCONRD*ZDOCD(5)
              ZLAT2=ZCONRD*ASIN(MIN(1.,MAX(-1.,ZDOCD(8))))
              !
              ZLON1=ZMODYX(ZLON1,-180.,180.)
              ZLON2=ZMODYX(ZLON2,-180.,180.)
              IF(ZLON2.LT.ZLON1) ZLON2=ZLON2+360.
              !
              PRINT*,'	type rectangle'
              PRINT*,'	coin1: longitude=',ZLON1,', latitude=',ZLAT1
              PRINT*,'	coin2: longitude=',ZLON2,', latitude=',ZLAT2
              IF(LLDDD) THEN
                WRITE(IULDTA,FMT='(a)') CLSAUT(1:ILSAUT)
                WRITE(IULDTA,*) ZLON1,ZLAT1
                WRITE(IULDTA,*) ZLON2,ZLAT1
                WRITE(IULDTA,*) ZLON2,ZLAT2
                WRITE(IULDTA,*) ZLON1,ZLAT2
                WRITE(IULDTA,*) ZLON1,ZLAT1
              ENDIF
            ELSEIF(NINT(ZDOCD(11)).EQ.5) THEN
              !
              ! Type globe.
              !
              PRINT*,'	type globe entier'
            ELSEIF(NINT(ZDOCD(11)).EQ.6) THEN
              !
              ! Type bande zonale.
              !
              ZLAT=ZCONRD*ASIN(ZDOCD(4))
              PRINT*,'	type bande zonale, de latitude ',ZLAT
              IF(LLDDD) THEN
                ZLAT1=ZCONRD*ASIN(1.-(FLOAT(JDOM-1))*2./ &
                FLOAT(IDOCFI(15)))
                ZLAT2=ZCONRD*ASIN(1.-(FLOAT(JDOM))*2./FLOAT(IDOCFI(15)))
                WRITE(IULDTA,FMT='(a)') CLSAUT(1:ILSAUT)
                WRITE(IULDTA,*) -180.,ZLAT1
                WRITE(IULDTA,*)  180.,ZLAT1
                WRITE(IULDTA,*)  180.,ZLAT2
                WRITE(IULDTA,*) -180.,ZLAT2
                WRITE(IULDTA,*) -180.,ZLAT1
              ENDIF
            ELSE
              PRINT*,'ddhr ERREUR: le type de domaine ',NINT(ZDOCD(11)) &
              ,' n''est pas traité actuellement!...'
              STOP 1
            ENDIF
          ENDDO
          IF(LLDDD) THEN
            CLOSE(IULDOC)
            CLOSE(IULDTA)
            PRINT*,'Tracé des domaines porté sur les fichiers'
            PRINT*,CLFDOC(1:INDEX(CLFDOC,' ')-1)
            PRINT*,CLFDTA(1:INDEX(CLFDTA,' ')-1)
          ENDIF
        ENDIF
        IF(LLN) THEN
          !
          ! Impression du nombre de niveaux.
          !
          CALL INTCAR(ILEV,CLPRI,ILPRI)
          WRITE(*,'(a)') CLPRI(1:ILPRI)
        ENDIF
        IF(LLNNN) THEN
          !
          ! Sortie de la courbe p=f(niveaux).
          !
          CALL LFALECR(IULENT,'VPP0',JPPROD,ZVPP0,ILONG,IERR)
          CLFDOC=CLNFE(1:INDEX(CLNFE,' ')-1)//'.tmp.niv.doc'
          CLFDTA=CLNFE(1:INDEX(CLNFE,' ')-1)//'.tmp.niv.dta'
          IULDOC=22
          IULDTA=23
          OPEN(IULDOC,FILE=CLFDOC,FORM='formatted')
          OPEN(IULDTA,FILE=CLFDTA,FORM='formatted')
          WRITE(IULDOC,FMT='(9a)') '#FORMAT=XV'
          WRITE(IULDOC,'(a,i4.4,4(a,i2.2),3a)') '#DATE=',IDATEF(1),'-' &
          ,IDATEF(2),'-',IDATEF(3),' ',IDATEF(4),':',IDATEF(5) &
          ,' ECH ',CLECH(1:ILECH),'.'
          WRITE(IULDOC,FMT='(9a)') '#CHAMP=Coordonnée pression de ', &
          CLNFE(1:INDEX(CLNFE,' ')-1)
          WRITE(IULDOC,FMT='(9a)') '#ORIGINE=',CLNFE(1:INDEX(CLNFE,' ') &
          -1)
          WRITE(IULDOC,FMT='(9a)') '#UNITE=hPa'
          WRITE(IULDOC,FMT='(9a)') '#LEGENDE_X=niveaux'
          WRITE(IULDOC,FMT='(9a)') '#LEGENDE_Y=pression'
          DO JLEV=1,ILEV
            ZPRES(JLEV)=0.
          ENDDO
          DO JDOM=1,IDOM
            ZPRESL=0.
            DO JLEV=1,ILEV
              !
              ! On intègre le champ VPP0
              ! moyen sur tous les domaines sur la verticale
              ! en le multipliant par g/100 pour avoir
              ! des hPa.
              !
              ZPRESL=ZPRESL+ZVPP0(JLEV)*9.80665/100.
              ZPRES(JLEV)=ZPRES(JLEV)+ZPRESL/IDOM
            ENDDO
          ENDDO
          DO JLEV=1,ILEV
            IF(JLEV.EQ.1) THEN
              ZPRESSION=0.5*ZPRES(JLEV)
            ELSE
              ZPRESSION=0.5*(ZPRES(JLEV)+ZPRES(JLEV-1))
            ENDIF
            WRITE(IULDTA,FMT='(i3,f8.2)') JLEV,ZPRESSION
          ENDDO
          CLOSE(IULDOC)
          CLOSE(IULDTA)
          PRINT*,'Tracé des niveaux moyens porté sur les fichiers'
          PRINT*,CLFDOC(1:INDEX(CLFDOC,' ')-1)
          PRINT*,CLFDTA(1:INDEX(CLFDTA,' ')-1)
        ENDIF
        IF(LLG) THEN
          !
          ! Impression de la grille.
          !
          WRITE(*,*) IDOCFI(15),' dom., ',ILEV,' niv.'
        ENDIF
        IF(LLTYPE) THEN
          !
          ! Teste si le fichier est bien lfa.
          !
          WRITE(*,*) IDOCFI(15),' dom., ',ILEV,' niv.'
        ENDIF
        IF(LLTOUT) CALL PRIDOCF(IDOCFI,IDATEF,CLNAMX,ZECH,ZECHDV,6)
        !
        ! --------------------------------------------------------------------------
        ! **   Fermeture des fichiers d'entree.
        !
        CALL LFAFER(IULENT)
      ENDDO
      END
