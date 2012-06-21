      SUBROUTINE CANARI
!---------------------------------------------------------------------------
!  CANARI : Controle de l'analyse par interpolation optimale
!  ------
!  auteur        : CB 03/90
!  modifications : PC 01/92, PM 05/92, PC 08/92, FT 01/93, VC 05/93,
!                  PC 11/93, PC 04/94, FT 06/94, DG 07/95, PC 03/96
!---------------------------------------------------------------------------
!  But : Controle de l'analyse par interpolation optimale
!  ---
!  Sequence d'appel     : CALL CANARI
!  ----------------
!  Arguments d'entree   :
!  ------------------
!  Arguments de sortie  : fichiers ARPEGE contenant :
!  -------------------      1 : les champs analyses par I.O.
!                           2 : historique analyse (stat, incr Hu2m)

!  Sous-programme amont : CAN1
!  --------------------
!  Algorithme :
!  ----------
!    - chargement de l'ebauche en memoire centrale
!    - initialisation des statistiques liees a l'ebauche
!    - chargement des observations en memoire centrale
!    - calcul des residus observes ou initialises
!    - controle de la qualite des observations
!    - analyse Ps, UVT, Hu, T2m, H2m, V1m, PR, CS, SST, CD
!    - mise a jour des constantes de surface (pour ISBA)
!    - ecriture des champs analyses
!    - visualisation  des tableaux  d'observations et statistiques
!      sur l'utilisation des observations
!    - alimentation fichier historique analyse
!    - calcul des residus analyses
!    - recopie du fichier d'observations
!    - creation  du fichier utilise pour la reecriture des codes
!      qualite dans la BDM
!---------------------------------------------------------------------------

      USE PARDIMO  , ONLY : JPNOTP
      USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
      USE YOMCMA   , ONLY : LECFIO
      USE YOMCMBDY , ONLY : NCMOMN   ,NCMOMF
      USE YOMCT0   , ONLY : NTASKS   ,LELAM    ,LCASIG   ,LMESSP   ,
     &            NPROC
      USE YOMLUN   , ONLY : NULOUT   ,NULASE   ,NULASS   ,NULERR
      USE YOMCMDDR , ONLY : NCD1NUP
      USE YOMOBA   , ONLY : MOBDD1
      USE YOMMP    , ONLY : MYPROC   ,NSTRIN   ,NSTROUT
      USE QAPABL   , ONLY : JP3KSE
      USE QANADA   , ONLY : NINSELG  ,NIASELG  ,RZDSELG
      USE QADIAG   , ONLY : RCATSL   ,RCARES   ,RCASIG
      USE QACTEX   , ONLY : LAEINC   ,LAEOBS   ,LAERH2Q  ,LAEOMF   ,
     &            LAEOMN   ,LAECHK   ,LAEPDS   ,LAEUVT   ,LAEHUM   ,
     &            LAET2M   ,LAEH2M   ,LAEV1M   ,LAESNM   ,LAESST   ,
     &            LAEICS   ,LAECDS   ,LAESTA   ,LAEWIO   ,LAERFO   ,
     &            LAEFCQ   ,NAEINC   ,RLISWS
      USE QAIMPO   , ONLY : LAVISO   ,LAVOLO   ,LAVORO   ,LAVOCQ   ,
     &            LAVOAN   ,NBSYVO   ,NBAIVO   ,NBSBVO   ,NBDRVO   ,
     &            NBTPVO   ,NBPLVO   ,NBSTVO   ,NINDVO
      USE QALBAR   , ONLY : LRESCPL  ,NRESECR
      USE QACVEG   , ONLY : LISSEW

      IMPLICIT LOGICAL (L)

      REAL      ZXCPU
      CHARACTER CLDAT*8, CLTIM*10, CLCONF*9

!  CLCONF(x) :  x = 1 ecriture d'une trajectoire
!               x = 2 transformee de Legendre inverse
!               x = 3 transformee de Fourier inverse
!               x = 5 calculs en point de grille
!               x = 7 transformee de Fourier directe
!               x = 8 transformee de Legendre directe

!-----------------------------------------------------------------------
!  - 1 -  Initialisation des statistiques liees a l'ebauche
!         -------------------------------------------------

      IF ( LAEINC ) THEN
        CALL RDFPINC
      ENDIF

      CALL DATE_AND_TIME (CLDAT,CLTIM)
      ZXCPU = second()
      WRITE(NULERR,'(A2,A1,A2,A1,A2,A29)') CLTIM(1:2),':',CLTIM(3:4),
     &      ':',CLTIM(5:6),'         Debut stat. ebauche '

      IREPO=0
      IREPN=0
      CALL CALIFE(IREPO,IREPN)

      CALL DATE_AND_TIME (CLDAT,CLTIM)
      WRITE(NULERR,'(A2,A1,A2,A1,A2,F8.2,A19)') CLTIM(1:2),':',
     &      CLTIM(3:4),':',CLTIM(5:6),second()-ZXCPU,
     &      ' Fin stat. ebauche '

      CALL FLUSH(NULOUT)

!-----------------------------------------------------------------------
!  - 2 -  Chargement des observations en memoire centrale
!         -----------------------------------------------

      CALL DATE_AND_TIME (CLDAT,CLTIM)
      ZXCPU = second()
      WRITE(NULERR,'(A2,A1,A2,A1,A2,A30)') CLTIM(1:2),':',CLTIM(3:4),
     &      ':',CLTIM(5:6),'         Debut charg. des obs.'

      CALL CAMELO
      CALL CAFFAR

      CALL DATE_AND_TIME (CLDAT,CLTIM)
      WRITE(NULERR,'(A2,A1,A2,A1,A2,F8.2,A25)') CLTIM(1:2),':',
     &      CLTIM(3:4),':',CLTIM(5:6),second()-ZXCPU,
     &      ' Fin chargement des obs. '

      IF ( LAVOLO ) THEN
        CALL CAVISO( NBSYVO , NBAIVO , NBSBVO , NBDRVO , NBTPVO ,
     &               NBPLVO , NBSTVO , NINDVO )
      ENDIF

      CALL FLUSH(NULOUT)

!-----------------------------------------------------------------------
!  - 3 -  Initialisations necessaires aux differentes analyses
!         ----------------------------------------------------

!  - 3.1 -  Lecture des namelists pour la selection des predicteurs

      CALL CANAMI

!  - 3.2 -  Initialisation des tableaux de calculs des statistiques imprimees

      CALL CA0DGU

!  - 3.3 -  Lecture increment Hu2m pour rappel diurne Ws

      IF ( LAEICS ) THEN
        CALL UPDTIM (0,0.,0.,.FALSE.)
        IF ( RLISWS.GT.0. ) THEN
          WRITE(NULOUT,'(/,'' LECTURE INCREMENT LISSAGE Ws'')')
          IF (IREPO.EQ.0) CALL CAOHIS(.FALSE.,IREPO)
          IF (IREPO.EQ.2) THEN
            WRITE(NULOUT,'(''   fichier donnees incompatible'',/)')
            RLISWS=10.
          ELSE
            IF (MYPROC.LE.NSTRIN) THEN
              CALL CALHIS (.TRUE.)
              CALL FAIRME (IREP,NULASE,'KEEP')
            ENDIF
          ENDIF
        ELSE
          WRITE(NULOUT,'(/,'' PAS DE LISSAGE SUR Ws '',/)')
        ENDIF
        IF ( LISSEW ) THEN
          IF ( LMESSP ) THEN
            CALL CALINCWDM
          ELSE
            CALL CALINCWSM
          ENDIF
        ENDIF
      ENDIF

!-----------------------------------------------------------------------
!  - 4 -  Premier calcul des residus (avec toutes les interpolations)
!         -----------------------------------------------------------

      ICMOMF = NCMOMF
      IF ( LAEOMF ) THEN
        CALL DATE_AND_TIME (CLDAT,CLTIM)
        ZXCPU = second()
        WRITE(NULERR,'(A2,A1,A2,A1,A2,A32)') CLTIM(1:2),':',CLTIM(3:4),
     &        ':',CLTIM(5:6),'         1er calcul des residus '

        IF ( NAEINC.EQ.2 ) THEN
          NCMOMF = NCMOMN 
        ENDIF
        NRESECR = NCMOMF

        LRESCPL = .TRUE.
        LCASIG  = .TRUE.

        CALL CADAVR

! mise a jour des obs en copie sur d'autres processeurs et des obs de
! mon halo
        IF ( LMESSP .AND. NPROC.GT.1 .AND. LECFIO ) CALL CAUPDO(1)

        IF ( NAEINC.EQ.1 ) THEN
          MOBDD1(NCD1NUP,1) = 0
          CALL CAIFC1
        ENDIF

        CALL DATE_AND_TIME (CLDAT,CLTIM)
        WRITE(NULERR,'(A2,A1,A2,A1,A2,F8.2,A24)') CLTIM(1:2),':',
     &        CLTIM(3:4),':',CLTIM(5:6),second()-ZXCPU,
     &        ' Fin 1er calcul residus '

        IF ( LAVORO ) THEN
          CALL CAVISO( NBSYVO , NBAIVO , NBSBVO , NBDRVO , NBTPVO ,
     &                 NBPLVO , NBSTVO , NINDVO )
        ENDIF

        CALL FLUSH(NULOUT)
      ENDIF

!-----------------------------------------------------------------------
!  - 5 -  Allocation tableaux de travail pour checking et analyse.
!         -------------------------------------------------------

      LLANA = LAEPDS .OR. LAEUVT .OR. LAEHUM .OR. LAET2M .OR.
     &        LAEH2M .OR. LAEV1M .OR. LAESNM .OR. LAESST .OR.
     &        LAEICS .OR. LAECDS
      IF ( LLANA ) THEN
        IDLON = NPROMA
      ELSE
        IDLON = 1
      ENDIF

      IF ( LAECHK .OR. LLANA ) THEN
        WRITE (NULOUT,*) '  '
        ALLOCATE(NINSELG(JPNOTP,IDLON,NTASKS))
        WRITE(NULOUT,9990) 'NINSELG   ', SIZE(NINSELG), SHAPE(NINSELG)
        ALLOCATE(NIASELG(JP3KSE,IDLON,NTASKS))
        WRITE(NULOUT,9990) 'NIASELG   ', SIZE(NIASELG), SHAPE(NIASELG)
        ALLOCATE(RZDSELG(JP3KSE,IDLON,NTASKS))
        WRITE(NULOUT,9990) 'RZDSELG   ', SIZE(RZDSELG), SHAPE(RZDSELG)
      ENDIF

!-----------------------------------------------------------------------
!  - 6 -  Controle de la qualite des observations
!         ---------------------------------------

!  - 6.1 -  Controle de coherence spatiale

      IF ( LAECHK ) THEN
        CALL DATE_AND_TIME (CLDAT,CLTIM)
        ZXCPU = second()
        WRITE(NULERR,'(A2,A1,A2,A1,A2,A32)') CLTIM(1:2),':',CLTIM(3:4),
     &        ':',CLTIM(5:6),'         Debut controle qualite '

        WRITE (NULOUT,602)
        CALL CAVODK
        WRITE (NULOUT,603)

        CALL DATE_AND_TIME (CLDAT,CLTIM)
        WRITE(NULERR,'(A2,A1,A2,A1,A2,F8.2,A22)') CLTIM(1:2),':',
     &        CLTIM(3:4),':',CLTIM(5:6),second()-ZXCPU,
     &        ' Fin controle qualite '

      ELSE
        WRITE (NULOUT,601)
      ENDIF

!  - 6.2 -  Synthese des codes qualite

      CALL CANTIK

!  - 6.3 -  Mise a jour des obs si necessaire

      IF ( LMESSP.AND.NPROC.GT.1.AND.LECFIO.AND.LLANA ) CALL CAUPDO(3)

!  - 6.4 -  Conversion des hum. relatives des TEMPs en hum. specifiques

!     IF ( LAERH2Q ) CALL CARH2Q

!  - 6.5 -  Impressions

      IF ( LAVOCQ ) THEN
        CALL CAVISO( NBSYVO , NBAIVO , NBSBVO , NBDRVO , NBTPVO ,
     &               NBPLVO , NBSTVO , NINDVO )
      ENDIF

      CALL FLUSH(NULOUT)

 601  FORMAT(/,/,3X,'**********************************',/,
     &           3X,'*   pas de controle de qualite   *',/,
     &           3X,'**********************************')
 602  FORMAT(/,/,3X,'************************************',/,
     &           3X,'*   debut du controle de qualite   *',/,
     &           3X,'************************************',/)
 603  FORMAT(/,3X,'**********************************',/,
     &         3X,'*   fin du controle de qualite   *',/,
     &         3X,'**********************************')

!-----------------------------------------------------------------------
!  - 7 -  Analyses
!         --------

      IF ( LLANA ) THEN
        CALL DATE_AND_TIME (CLDAT,CLTIM)
        ZXCPU = second()
        WRITE(NULERR,'(A2,A1,A2,A1,A2,A24)') CLTIM(1:2),':',CLTIM(3:4),
     &        ':',CLTIM(5:6),'         Debut analyses '

        WRITE (NULOUT,701)
        ALLOCATE(RCATSL(NPROMA,NFLEVG,NTASKS))
        WRITE(NULOUT,9990) 'RCATSL    ', SIZE(RCATSL ), SHAPE(RCATSL )
        ALLOCATE(RCARES(NPROMA,NFLEVG,NTASKS))
        WRITE(NULOUT,9990) 'RCARES    ', SIZE(RCARES ), SHAPE(RCARES )
        ALLOCATE(RCASIG(NPROMA,NFLEVG,NTASKS))
        WRITE(NULOUT,9990) 'RCASIG    ', SIZE(RCASIG ), SHAPE(RCASIG )
        WRITE(NULOUT,*) '   '

        IF (.NOT.LELAM) THEN
          CALL STEPO('0M1001AA0')
        ELSE
          CALL STEPO('0M2001AA0')
        ENDIF

        CALL DATE_AND_TIME (CLDAT,CLTIM)
        WRITE(NULERR,'(A2,A1,A2,A1,A2,F8.2,A18)') CLTIM(1:2),':',
     &        CLTIM(3:4),':',CLTIM(5:6),second()-ZXCPU,
     &        ' Fin analyses !!! '

! Les obs de mon halo ont peut etre ete utilisees et modifiees (NCMFLG)
! il faut faire la mise a jour sur les processeurs qui les possedent.
! Reciproquement, les obs que possede mon proc (hormis le halo) ont peut
! etre ete touchees par d'autres proc: il faut en faire la mise a jour.
! De meme, le tableau MUTILW doit etre mis a jour en prenant en compte
! le nb de fois que les obs de mon halo ont ete utilisees pour mes analyses
! et en le reportant vers le MUTILW du proc qui possede ces obs.

        IF ( LMESSP .AND. NPROC.GT.1 .AND. LECFIO ) CALL CAUPDO(2)

        WRITE(NULOUT,*) '     '
        CALL CAIDGU

        IF ( LAVOAN ) THEN
          CALL CAVISO( NBSYVO , NBAIVO , NBSBVO , NBDRVO , NBTPVO ,
     &                 NBPLVO , NBSTVO , NINDVO )
        ENDIF

        CALL FLUSH(NULOUT)

        WRITE (NULOUT,702)
        DEALLOCATE(RCATSL)
        DEALLOCATE(RCARES)
        DEALLOCATE(RCASIG)
      ENDIF

      IF (ALLOCATED(NINSELG)) DEALLOCATE(NINSELG)
      IF (ALLOCATED(NIASELG)) DEALLOCATE(NIASELG)
      IF (ALLOCATED(RZDSELG)) DEALLOCATE(RZDSELG)

 701  FORMAT(/,3X,'**********************',/,
     &         3X,'*   debut analyses   *',/,
     &         3X,'**********************',/)
 702  FORMAT(3X,'********************',/,
     &       3X,'*   fin analyses   *',/,
     &       3X,'********************',/)

!-----------------------------------------------------------------------
!  - 8 -  Ecriture du fichier analyse
!         ---------------------------

      IF ( LAEWIO ) THEN
        CALL CARCLI
        CLCONF(1:9) = 'A00000000'
        CALL STEPO(CLCONF)
      ELSE
        IF (LELAM) THEN
          CALL ESPNORMSM(0)
        ELSE
          CALL SPNORM(0)
        ENDIF
      ENDIF

!-----------------------------------------------------------------------
!  - 9 -  Statistiques sur l'utilisation des observations
!         et gestion des ecart-types d'erreur d'analyse
!         -----------------------------------------------

      IF ( LAEPDS .OR. LAEUVT .OR. LAEHUM ) THEN
        CALL CAVIAR(4)
        CALL CAAPAR
        CALL FLUSH(NULOUT)
      ENDIF

      ICOM=0
      IF ( LAESTA ) THEN
        IF (IREPN.NE.1) CALL CAOHIS(.TRUE.,IREPN)
        ICOM=ICOM+1
        WRITE(NULOUT,'(//,''REMPLISSAGE FICHIER STATISTIQUE ANALYSE'')')
        IF (LMESSP) THEN
          CALL CALICEDM
        ELSE
          CALL CALICESM
        ENDIF
      ENDIF

!-----------------------------------------------------------------------
!  - 10 -  Gestion des increments d'humidite a 2m pour
!          rappel diurne de reservoir d'eau de surface
!          -------------------------------------------

      IF ( LAEICS .AND. RLISWS.GT.0. ) THEN
        IF (IREPN.NE.1) CALL CAOHIS(.TRUE.,IREPN)
        ICOM=ICOM+1
        IF (ICOM.EQ.1) WRITE(NULOUT,
     &          '(/,'' REMPLISSAGE FICHIER STATISTIQUE ANALYSE'')')
        CALL CALHIS(.FALSE.)
      ENDIF
      IF ( LAEICS .AND. LISSEW ) THEN
        IF (LMESSP) THEN
          CALL CAEINCWDM
        ELSE
          CALL CAEINCWSM
        ENDIF
      ENDIF
      IF (IREPN.EQ.1.AND.MYPROC.LE.NSTROUT) THEN
        WRITE(NULOUT,'(''    '')')
        CALL FAIRME(IREP,NULASS,'KEEP')
      ENDIF

!-----------------------------------------------------------------------
!  - 11 -  Second calcul des residus 
!          -------------------------

      IF ( LAEOMN ) THEN
        CALL DATE_AND_TIME (CLDAT,CLTIM)
        ZXCPU = second()
        WRITE(NULERR,'(A2,A1,A2,A1,A2,A32)') CLTIM(1:2),':',CLTIM(3:4),
     &        ':',CLTIM(5:6),'         Debut residus analyses '

        NRESECR = NCMOMN
        LRESCPL = .NOT.LAEOMF
        LCASIG  = .NOT.LAEOMF
        CALL CADAVR

        CALL DATE_AND_TIME (CLDAT,CLTIM)
        WRITE(NULERR,'(A2,A1,A2,A1,A2,F8.2,A22)') CLTIM(1:2),':',
     &        CLTIM(3:4),':',CLTIM(5:6),second()-ZXCPU,
     &        ' Fin residus analyses '

        CALL FLUSH(NULOUT)
      ENDIF

!-----------------------------------------------------------------------
!  - 12 -  Recopie des tableaux d'observations
!          -----------------------------------

      NCMOMF=ICMOMF
      IF ( LAERFO .AND. LAEOBS .AND. LECFIO ) CALL CARCFO
      CALL FLUSH(NULOUT)

!-----------------------------------------------------------------------
!  - 13 -  Creation du fichier utilise pour la
!          reecriture des codes qualite dans la BDM
!          ----------------------------------------

      IF ( LAEFCQ .AND. LAEOBS .AND. LECFIO ) THEN
        CALL DATE_AND_TIME (CLDAT,CLTIM)
        ZXCPU = second()
        WRITE(NULERR,'(A2,A1,A2,A1,A2,A33)') CLTIM(1:2),':',CLTIM(3:4),
     &        ':',CLTIM(5:6),'         Debut codes qualite BDM '

        CALL CAFLGO

        CALL DATE_AND_TIME (CLDAT,CLTIM)
        WRITE(NULERR,'(A2,A1,A2,A1,A2,F8.2,A23)') CLTIM(1:2),':',
     &        CLTIM(3:4),':',CLTIM(5:6),second()-ZXCPU,
     &        ' Fin codes qualite BDM '
      ENDIF

!---------------------------------------------------------------------------
!  - 14 -  Visualisation des obs. en fin d'analyse
!          ---------------------------------------

      IF ( LAVISO ) THEN
        CALL CAVISO( NBSYVO , NBAIVO , NBSBVO , NBDRVO , NBTPVO ,
     &               NBPLVO , NBSTVO , NINDVO )
        CALL FLUSH(NULOUT)
      ENDIF

!---------------------------------------------------------------------------
 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

      RETURN
      END SUBROUTINE CANARI
