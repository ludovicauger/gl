      SUBROUTINE CALICE
!****--------------------------------------------------------------------------
!**** DK CALICE : CALCUL DES ECART-TYPES D'ERREUR D'ANALYSE ET ALIMENTATION
!****    ------   DU FICHIER POUR L'ASSIMILATION DES STATISTIQUES.
!****
!****  Auteurs :      P. MOLL et F. TAILLEFER    16/11/92
!****--------------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEV    ,NFLSUR   ,NSEFRE   ,NSPEC2
      USE YOMCT0   , ONLY : LELAM
      USE YOMGEM   , ONLY : NSTAGP   ,NBDYSZ
      USE YOMLUN   , ONLY : NULOUT   ,NULASS
      USE YOMLAP   , ONLY : NSPINDX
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
!*
!* ROUTINE APPELANTE :    *CANARI*
!* -----------------
!*
!* SOUS-PROGRAMME APPELE :  FAIENC
!* ---------------------    REESPESM - EREESPESM
!*
!* ARGUMENT D'ENTREE :
!* -----------------
!*    Explicite : aucun
!*    Implicite : YOMDIM YOMCT0 YOMGEM YOMLAP YOMLUN
!*                QASSET QACTEX  QAGPSF
!*
!* ARGUMENT DE SORTIE :
!* ------------------
!*    Explicite : aucun
!*    Implicite : aucun
!*
!* MODIFICATIONS :
!* -------------
!*         F. TAILLEFER : le fichier des statistiques assimilees est
!*            12/10/95    desormais en coordonnees spectrales (et non plus
!*                        en points de grille).
!*         Y.Bouteloup : 25/12/95 Recuperation d'ecarts types utiles 
!*                       en previsibilite
!*         D. Giard    : 97-12-15 , call to EREESPESM
!****--------------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

      REAL ZCH1(NBDYSZ,NFLEV), ZECH1(NSEFRE)
      REAL ZCH2(NBDYSZ,NFLEV), ZECH2(NSEFRE)
      REAL ZSCH1(NFLSUR,NSEFRE), ZSCH2(NFLSUR,NSEFRE)
      REAL ZICH1(NFLSUR,NSPEC2), ZICH2(NFLSUR,NSPEC2)

!**----------------------------------------------------------------------------
!**   1.    Calcul de sigma PHI.
!**         -------------------

      IF ( .NOT. LAEUVT ) THEN
        DO JN = 1 , NFLEV
          DO JPG = 1 , NBDYSZ
            RSGPHI(JPG,JN)=ESIG(JN,JPG)
          ENDDO
        ENDDO
      ENDIF

!**----------------------------------------------------------------------------
!**   2.    Calcul de sigma Humidite.
!**         ------------------------

!     IF ( .NOT. LAEHUM ) THEN
      DO JN = 1 , NFLEV
        ILEVHU=NFLEV+JN
        DO JPG = 1 , NBDYSZ
          RSGHUM(JPG,JN)=ESIG(ILEVHU,JPG)
        ENDDO
      ENDDO
!     ENDIF

!**----------------------------------------------------------------------------
!**   3.    Ecriture des champs d'ecart-types.
!**         ---------------------------------

!*    3.1.  Passage des champs d'ecart-type dans l'espace spectral

      ZCH1(:,:)=RSGPHI(:,:)
      ZCH2(:,:)=RSGHUM(:,:)

      IF ( .NOT. LELAM ) THEN
        CALL REESPESM(NFLSUR,NFLEV,ZICH1,ZCH1)
        CALL REESPESM(NFLSUR,NFLEV,ZICH2,ZCH2)
        DO JN = 1 , NFLEV
          DO JNSP = 1 , NSEFRE
            ZSCH1(JN,JNSP) = ZICH1(JN,NSPINDX(JNSP))
            ZSCH2(JN,JNSP) = ZICH2(JN,NSPINDX(JNSP))
          ENDDO
        ENDDO
      ELSE
        CALL EREESPESM(NFLSUR,NFLEV,ZSCH1,ZCH1)
        CALL EREESPESM(NFLSUR,NFLEV,ZSCH2,ZCH2)
      ENDIF

!*    3.2.  Alimentation fichier

      WRITE(NULOUT,'(/,'' --> alimentation par ecart-types''
     &               ,'' d erreur d analyse'')')

      DO JLEV = 1 , NFLEV

        DO JNSP = 1 , NSEFRE
          ZECH1(JNSP)=ZSCH1(JLEV,JNSP)
          ZECH2(JNSP)=ZSCH2(JLEV,JNSP)
        ENDDO

        CALL FAIENC(IREP,NULASS,'S',JLEV,'ETAPHI',ZECH1,.TRUE.)
        CALL FAIENC(IREP,NULASS,'S',JLEV,'ETAHU',ZECH2,.TRUE.)

      ENDDO

!**----------------------------------------------------------------------------
!**   4.    Recuperation ecart-types pour previsibilite.
!**         -------------------------------------------
!**            (ecriture prealable de RCAPER (Modif de Y.Bouteloup))

      IF (LAEKAL) CALL SUPMP0

!**----------------------------------------------------------------------------
      RETURN
      END SUBROUTINE CALICE
