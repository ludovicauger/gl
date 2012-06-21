      SUBROUTINE PPSYDH (KTRDDH,KTX,PDHSFD,PDDHCV,PDDHCS,
     & KTID,KMASK)
!****
!     ------------------------------------------------------------------

!     SYNTHESE DES MOYENNES INTERNES POUR UN DOMAINE UTILISATEUR
!     DIAGNOSTICS PAR DOMAINES HORIZONTAUX
!     ------------------------------------

!       -------------------------------------------------------
!     BUT
!     ---
!      CONSTITUER UN TABLEAU EN VUE DE SORTIES EN REGROUPANT
!     LES MOYENNES HORIZONTALES SUR DES DOMAINES INTERNES
!     ET PAR PROCESSEUR EN UN ENSEMBLE UNIQUE POUR UNE
!     SUITE DONNEE DE DOMAINES INTERNES DEFINISSANT UN DOMAINE
!     TYPE UTILISATEUR

!      LA STRUCTURE DE CE TABLEAU EST LEGEREMENT DIFFERENTE DE
!     CELLE DU TABLEAU DE CUMUL. ON TROUVE
!      DE 1 A NDHVV : VARIABLES A L'INSTANT INITIAL
!      DE NDHVV+1 A NDHCV : TENDANCES ET FLUX CUMULES DE 0 A NSTEP
!      DE NDHCV+1 A NDHCV+NDHVV : VARIABLES A L'INSTANT COURANT

!     ARGUMENTS D ENTREE
!     ------------------
!      KTRDDH (KTX) : SUITE DES DOMAINES INTERNES DEFINISSANT LE DOMAINE
!                     DEMANDE
!      KTX : NB DE DOMAINES INTERNES IMPLIQUES
!      PDHSFD : SURFACE OU POIDS DU DOMAINE DEMANDE

!     ARGUMENTS IMPLICITES
!     --------------------
!       UNITE NULOUT
!       INDICATEURS LOGIQUES, COMMON /YOMLDDH/
!         DANS LE COMDECK * YOMMDDH * POUR LES MASQUES
!       DIMENSIONS PROPRES AUX MASQUES DIAGNOSTIQUES DDH, COMMON /DDHDIM/
!       ET DIMENSIONS POUR LES TABLEAUX DE CUMULS
!         DANS LE COMDECK * YOMTDDH * POUR LES TABLEAUX DE CUMULS
!       POINTEURS PROPRES AUX TABLEAUX DE CUMULS DDH, COMMON /POMTDDH/
!       DECLARATION DES TABLEAUX DE CUMULS
!       RG : GRAVITE
!       NSTEP : NUMERO DU PAS DE TEMPS
!       TSTEP : PAS DE TEMPS NOMINAL

!     AUTRES ENTREES
!     --------------

!     SORTIES
!     -------
!      PDDHCV (0:NFLEVG,NDHCV+NDHVV) : TABLEAU DE SORTIE, PROFILS
!            CE TABLEAU EST TRAITE EN UNE DIMENSION
!      PDDHCS (NDHVS+NDHCS) : TABLEAU DE SORTIE, SOL

!     ECRIT PAR
!     --------- ALAIN JOLY

!     6/2/91

!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG
      USE YOMLUN   , ONLY : NULOUT   ,NULERR
      USE YOMCST   , ONLY : RG
      USE YOMDYN   , ONLY : TSTEP
      USE YOMCT0   , ONLY : LMESSP
      USE YOMCT3   , ONLY : NSTEP
      USE YOMMP    , ONLY : MYPROC
      USE YOMLDDH  , ONLY : LHDLIST
      USE YOMMDDH  , ONLY : NDHTSK   ,NDHCS    ,NDHCV    ,NDHCVSU  ,
     &            NDHCSSU  ,NDHVV    ,NDHVS    ,NDHVFS
      USE YOMTDDH  , ONLY : HDCVB0   ,HDCVB1   ,HDCS0    ,HDCS1

      IMPLICIT LOGICAL (L)

!     ------------------------------------------------------------------
      REAL PDDHCV ((NFLEVG+1)*(NDHCVSU+NDHVV))
      REAL PDDHCS (NDHCSSU+NDHVS)
      REAL ZBUFFER((NFLEVG+1)*(NDHCVSU+NDHVV)+NDHCSSU+NDHVS+1)
      INTEGER KTRDDH (KTX)

      IF ( LHDLIST ) THEN
        WRITE (NULOUT,*) ' '
        WRITE (NULOUT,*) ' DDH * PPSYDH - SYNTHESE '
        WRITE (NULOUT,*) ' DDH * LE DOMAINE EST LA SUITE ',
     &   (KTRDDH(JDHI),JDHI=1,KTX)
        WRITE (NULOUT,*) ' KTX = ',KTX,' POIDS = ',PDHSFD
        WRITE (NULOUT,*) ' RG = ', RG,' NSTEP*TSTEP = ',
     &   NSTEP*TSTEP,' EN HEURES : ',NSTEP*TSTEP/3600.
      ENDIF
!*
!     ------------------------------------------------------------------
!     1.- INITIALISATION
!     POINTEUR DERNIERE VARIABLE INITIALE
      IPLVAR0 = NDHVV*(NFLEVG+1)
!     POINTEUR DERNIER FLUX
      IPLFIL = NDHCV*(NFLEVG+1)
!     POINTEUR DERNIERE VARAIABLE ACTUELLE
      IPLVAR1 = (NDHCV+NDHVV)*(NFLEVG+1)
!     POINTEUR DERNIERE VARAIABLE INITIALE SOL
      IPLVAS0 = NDHVS
!     POINTER LAST FREE-STYLE FLUX
      IPLFIS = NDHCS
!     POINTEUR DERNIERE VARIABLE ACTUELLE SOL
      IPLVAS1 = NDHCS+NDHVS

      IF ( LHDLIST ) THEN
        WRITE (NULOUT,*) ' PPSY DDH * IPLVAR0 = ',IPLVAR0,
     &   ' IPLFIL = ',IPLFIL,' IPLVAR1= ',IPLVAR1
        WRITE (NULOUT,*) ' IPLVAS0= ',IPLVAS0,
     &   ' IPLFIS= ',IPLFIS,' IPLVAS1= ',IPLVAS1
      ENDIF

      DO JCV = 1, IPLVAR1
        PDDHCV(JCV) = 0.
      ENDDO
      DO JCS = 1, NDHCS+NDHVS
        PDDHCS(JCS) = 0.
      ENDDO
!*
!     ------------------------------------------------------------------
!     2.- SYNTHESE DES VARIABLES INITIALES ET DES FLUX/TENDANCES
!     CUMULES DE 0 A NSTEP
      DO JROC = 1, NDHTSK
        DO JDHI = 1, KTX
          DO JCV = 1, IPLFIL
            PDDHCV(JCV) = PDDHCV(JCV) +
     &       HDCVB0(JCV,KTRDDH(JDHI),JROC)
          ENDDO
        ENDDO
      ENDDO
      DO JROC = 1, NDHTSK
        DO JDHI = 1, KTX
          DO JCS = 1, NDHVS
            PDDHCS(JCS) = PDDHCS(JCS) +
     &       HDCS0(JCS,KTRDDH(JDHI),JROC)
          ENDDO
        ENDDO
      ENDDO
      DO JROC = 1, NDHTSK
        DO JDHI = 1, KTX
          DO JCS = NDHVS+NDHVFS+1, IPLFIS
            PDDHCS(JCS) = PDDHCS(JCS) +
     &       HDCS0(JCS,KTRDDH(JDHI),JROC)
          ENDDO
        ENDDO
      ENDDO
!*
!     ------------------------------------------------------------------
!     3.- SYNTHESE DES VARIABLES INSTANTANEES
      DO JROC = 1, NDHTSK
        DO JDHI = 1, KTX
          DO JCV = 1, IPLVAR0
            PDDHCV(IPLFIL+JCV) = PDDHCV(IPLFIL+JCV) +
     &       HDCVB1(JCV,KTRDDH(JDHI),JROC)
          ENDDO
        ENDDO
      ENDDO

      DO JROC = 1, NDHTSK
        DO JDHI = 1, KTX
          DO JCS = 1, IPLVAS0
            PDDHCS(IPLFIS+JCS) = PDDHCS(IPLFIS+JCS) +
     &       HDCS1(JCS,KTRDDH(JDHI),JROC)
          ENDDO
        ENDDO
      ENDDO
      DO JROC = 1, NDHTSK
        DO JDHI = 1, KTX
          DO JCS = NDHVS+1, NDHVS+NDHVFS
            PDDHCS(JCS) = PDDHCS(JCS) + HDCS1(JCS,KTRDDH(JDHI),JROC)
          ENDDO
        ENDDO
      ENDDO
!*
!     ------------------------------------------------------------------
!fw
!fw       Normalisation has to be moved up into posddh
!fw       or seperate routine called by posddh since only
!fw       performed by master (if lmessp=.true.)
!fw
      IF (LMESSP) THEN
        IOFF=0
        DO J=1,(NFLEVG+1)*(NDHCVSU+NDHVV)
          ZBUFFER(J)=PDDHCV(J)
        ENDDO
        IOFF=(NFLEVG+1)*(NDHCVSU+NDHVV)
        DO J=1,NDHCSSU+NDHVS
          ZBUFFER(IOFF+J)=PDDHCS (J)
        ENDDO
        IOFF=IOFF+NDHCSSU+NDHVS
        ZBUFFER(IOFF+1)=PDHSFD

        CALL DRESDDH(ZBUFFER,KTID,KMASK)

        IF(MYPROC.EQ.1) THEN
          IOFF=0
          DO J=1,(NFLEVG+1)*(NDHCVSU+NDHVV)
            PDDHCV(J)=ZBUFFER(J)
          ENDDO
          IOFF=(NFLEVG+1)*(NDHCVSU+NDHVV)
          DO J=1,NDHCSSU+NDHVS
            PDDHCS (J)=ZBUFFER(IOFF+J)
          ENDDO
          IOFF=IOFF+NDHCSSU+NDHVS
          ZDHSFD=ZBUFFER(IOFF+1)
        ENDIF
      ELSE
        ZDHSFD=PDHSFD
      ENDIF
!     4.- NORMALISATIONS
!         TOUTES LES INTEGRALES SPATIALES SONT RAMENEES A
!         LA SURFACE DU DOMAINE UTILISATEUR
!         LES VARIABLES SONT RAMENEES AU KG/M**2
!         LES TENDANCES ET LES FLUX SONT MULTIPLIES PAR
!                       -----------
!         LA DUREE D INTEGRATION TEMPORELLE

      IF(MYPROC.EQ.1) THEN
        IF(ZDHSFD.GT.0) THEN
          ZUSFCG = 1./( ZDHSFD*RG )
          ZUSFC = 1./ZDHSFD
          ZDTUSF = TSTEP/ZDHSFD
          DO JCV = 1, IPLVAR0
            PDDHCV(JCV) = PDDHCV(JCV)*ZUSFCG
          ENDDO
          DO JCV = IPLVAR0+1, IPLFIL
            PDDHCV(JCV) = PDDHCV(JCV)*ZDTUSF
          ENDDO
          DO JCV = IPLFIL+1, IPLVAR1
            PDDHCV(JCV) = PDDHCV(JCV)*ZUSFCG
          ENDDO
!     SURFACE
          DO JCS = 1, NDHVS+NDHVFS
            PDDHCS(JCS) = PDDHCS(JCS)*ZUSFC
          ENDDO
          DO JCS = NDHVS+NDHVFS+1, IPLFIS
            PDDHCS(JCS) = PDDHCS(JCS)*ZDTUSF
          ENDDO
          DO JCS = IPLFIS+1, IPLVAS1
            PDDHCS(JCS) = PDDHCS(JCS)*ZUSFC
          ENDDO

          IF ( LHDLIST ) THEN
            WRITE (NULOUT,*) ' DDH * PPSY FINI '
          ENDIF 
        ELSE
          WRITE(NULERR,*) ' ERROR PPSYDHZ ZDHSFD<=0 ',ZDHSFD
          WRITE(NULERR,*) ' KTID=',KTID,' KMASK=',KMASK
          CALL ABOR1('PPSYDH:ZDHSFD<=0')
        ENDIF
      ENDIF
      RETURN
      END SUBROUTINE PPSYDH
