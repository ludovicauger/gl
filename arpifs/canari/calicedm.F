      SUBROUTINE CALICEDM
!****--------------------------------------------------------------------------
!****   CALICEDM : CALCUL DES ECART-TYPES D'ERREUR D'ANALYSE ET ALIMENTATION
!****   --------   DU FICHIER POUR L'ASSIMILATION DES STATISTIQUES.
!****
!****    Auteurs :      P. MOLL et F. TAILLEFER    16/11/92
!****--------------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NFLSUR   ,NSEFRE   ,NSPEC2   ,
     &            NFLEVL   ,NSPEC2G
      USE YOMCT0   , ONLY : LELAM
      USE YOMGEM   , ONLY : NSTAGP   ,NBDYSZ
      USE YOMLUN   , ONLY : NULOUT   ,NULASS
      USE YOMMP    , ONLY : NBSETSP  ,MYSETB   ,MYPROC   ,MYSETA   ,
     &            NPTRLL
      USE YOMOP    , ONLY : NASPIO
      USE YOMMPG   , ONLY : NPOSSP
      USE QACTEX   , ONLY : LAEUVT   ,LAEKAL
      USE QASSET   , ONLY : ESIG
      USE QAGPSF   , ONLY : RSGHUM   ,RSGPHI

#ifdef DOC
!* BUT : CALCUL DES ECART-TYPES D'ERREUR D'ANALYSE POUR PHI ET HU (SI ELLES
!* ---   ONT ETE ANALYSEES BIEN SUR !!!) SUR LES NFLEV NIVEAUX DU MODELE.
!*       OUVERTURE ET ALIMENTATION DU FICHIER STATISTIQUE PAR CES DEUX CHAMPS
!*       (POUR INTEGRATION DANS LE CALCUL DES ECART-TYPES D'ERREUR DE
!*       PREVISION DANS LA FUTURE ANALYSE QUI UTILISERA UN GUESS FABRIQUE A
!*       PARTIR DE L'ANALYSE ACTUELLE).

!* ROUTINE APPELANTE :    *CANARI*
!* -----------------

!* SOUS-PROGRAMME APPELE :  REESPEDM - EREESPEDM
!* ---------------------

!* ARGUMENT D'ENTREE :
!* -----------------
!*    Explicite : aucun
!*    Implicite : YOMDIM YOMCT0 YOMGEM YOMLAP YOMLUN
!*                QASSET QACTEX  QAGPSF

!* ARGUMENT DE SORTIE :
!* ------------------
!*    Explicite : aucun
!*    Implicite : aucun

!* MODIFICATIONS :
!* -------------
!*     95-10-12 F. TAILLEFER : le fichier des statistiques assimilees est
!*                             desormais en coordonnees spectrales (et non plus
!*                             en points de grille).
!*     95-12-25 Y. Bouteloup : Recuperation d'ecarts types utiles en previsibilite
!*     97-12-15 D. Giard     : call to EREESPESM
!      98-02-13 R. El Khatib : DIWRSPE -> DIWRSPE+SPREORD
!****--------------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

      CHARACTER *8 CLTYP(2*NFLEVG)
      INTEGER ILEV(2*NFLEVG)
      REAL ZCH1(NBDYSZ,NFLEVL), ZCH2(NBDYSZ,NFLEVL), ZECH(NSPEC2)
      REAL ZICH1(NFLSUR,NSPEC2), ZICH2(NFLSUR,NSPEC2)
      REAL ZSPECG(NSPEC2G,2*NFLEVG), ZDATA(NSEFRE)

!**----------------------------------------------------------------------------
!**   1.    Calcul de sigma PHI.
!**         -------------------

      IF ( .NOT. LAEUVT ) THEN
        RSGPHI(:,:)=ESIG(1:NFLEVG,:)
      ENDIF

!**----------------------------------------------------------------------------
!**   2.    Calcul de sigma Humidite.
!**         ------------------------

!     IF ( .NOT. LAEHUM ) THEN
        RSGHUM(:,:)=ESIG(NFLEVG+1:2*NFLEVG,:)
!     ENDIF

!**----------------------------------------------------------------------------
!**   3.    Ecriture des champs d'ecart-types.
!**         ---------------------------------

!*    3.1.  Passage des champs d'ecart-type dans l'espace spectral

      IF (MYSETB.EQ.NBSETSP) THEN

        DO JN = 1 , NFLEVL
          DO JPG = 1 , NBDYSZ
            ZCH1(JPG,JN)=RSGPHI(JN,JPG)
            ZCH2(JPG,JN)=RSGHUM(JN,JPG)
          ENDDO
        ENDDO

        INUML=0
        IF ( .NOT. LELAM ) THEN
          CALL REESPEDM(NFLSUR,NFLEVL,ZICH1,ZCH1)
          CALL REESPEDM(NFLSUR,NFLEVL,ZICH2,ZCH2)
        ELSE
          CALL EREESPEDM(NFLSUR,NFLEVL,ZICH1,ZCH1)
          CALL EREESPEDM(NFLSUR,NFLEVL,ZICH2,ZCH2)
        ENDIF
        DO JLEV = 1 , NFLEVL
          IJLEVG=NPTRLL(MYSETB)+JLEV-1
          INUML=INUML+1
          CLTYP(INUML)='ETAPHI'
          ILEV(INUML)=IJLEVG
          ZECH(:)=ZICH1(JLEV,:)
          IF (NASPIO(1,INUML).NE.MYPROC) THEN
            IOPROC=NASPIO(1,INUML)
            CALL DIWRSPE(IOPROC,INUML,0,IJLEVG,NSPEC2,ZECH)
          ELSE
            IND=1
            DO JSP = NPOSSP(MYSETA) , NPOSSP(MYSETA+1)-1
              ZSPECG(JSP,INUML)=ZECH(IND)
              IND=IND+1
            ENDDO
          ENDIF
          INUML=INUML+1
          ZECH(:)=ZICH2(JLEV,:)
          CLTYP(INUML)='ETAHU'
          ILEV(INUML)=IJLEVG
          IF (NASPIO(1,INUML).NE.MYPROC) THEN
            IOPROC=NASPIO(1,INUML)
            CALL DIWRSPE(IOPROC,INUML,0,IJLEVG,NSPEC2,ZECH)
          ELSE
            IND=1
            DO JSP = NPOSSP(MYSETA) , NPOSSP(MYSETA+1)-1
              ZSPECG(JSP,INUML)=ZECH(IND)
              IND=IND+1
            ENDDO
          ENDIF
        ENDDO

      ENDIF

      KBSOUT=INUML

!*    3.2.  Alimentation fichier

      WRITE(NULOUT,'(/,'' --> alimentation par ecart-types''
     &                ,'' d erreur d analyse'')')

      DO JFLD = 1 , KBSOUT
        IF (NASPIO(1,JFLD).EQ.MYPROC) THEN
          IOPROC=NASPIO(1,JFLD)
          CALL DIWRSPE(IOPROC,JFLD,1,ILEV(JFLD),NSPEC2G,ZSPECG(1,JFLD))
          CALL SPREORD(1,ZDATA,ZSPECG(1,JFLD),.FALSE.)
          CALL FAIENC(IREP,NULASS,'S',ILEV(JFLD),CLTYP(JFLD),ZDATA,
     &                .TRUE.)
        ENDIF
      ENDDO

!**----------------------------------------------------------------------------
!**   4.    Recuperation ecart-types pour previsibilite.
!**         -------------------------------------------
!**            (ecriture prealable de RCAPER (Modif de Y.Bouteloup))

      IF (LAEKAL) CALL SUPMP0

!**----------------------------------------------------------------------------
      RETURN
      END SUBROUTINE CALICEDM
