      SUBROUTINE CALICE
!****--------------------------------------------------------------------------
!**** DK CALICE : CALCUL DES ECART-TYPES D'ERREUR D'ANALYSE ET ALIMENTATION
!****    ------   DU FICHIER POUR L'ASSIMILATION DES STATISTIQUES.
!****
!****  Auteurs :      P. MOLL et F. TAILLEFER    16/11/92
!****--------------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NFLEV    ,NFLSUR   ,NSEFRE   ,
     &            NSPEC2
      USE YOMCT0   , ONLY : LELAM
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NBDYSZ
      USE YOMLUN   , ONLY : NULOUT   ,NULASS
      USE YOMLAP   , ONLY : NSPINDX
      USE QACTEX   , ONLY : LAEUVT   ,LAEKAL
      USE QASSET   , ONLY : EPHI     ,EHU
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
!* ---------------------    REESPESM - EREESPE
!*
!* ARGUMENT D'ENTREE :
!* -----------------
!*    Explicite : aucun
!*    Implicite : PARDIM PARDIMG YOMDIM YOMDIMG YOMCT0 YOMGEM YOMLAP YOMLUN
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
!**

      IF ( .NOT. LAEUVT ) THEN
        DO JN = 1 , NFLEV
          DO JLA = 1 , NDGL
            DO JLON = 1 , NLOEN(JLA)
              RSGPHI(JLON,JLA,JN)=EPHI(JLON,JN,JLA)
            ENDDO
          ENDDO
        ENDDO
      ENDIF

!**----------------------------------------------------------------------------
!**   2.    Calcul de sigma Humidite.
!**         ------------------------
!**

!     IF ( .NOT. LAEHUM ) THEN
      DO JN = 1 , NFLEV
        DO JLA = 1 , NDGL
          DO JLON = 1 , NLOEN(JLA)
            RSGHUM(JLON,JLA,JN)=EHU(JLON,JN,JLA)
          ENDDO
        ENDDO
      ENDDO
!     ENDIF

!**----------------------------------------------------------------------------
!**   3.    Ecriture des champs d'ecart-types.
!**         ---------------------------------
!**

!*    3.1.  Passage des champs d'ecart-type dans l'espace spectral

      DO JLEV = 1 , NFLEV
        DO JGL = 1 , NDGL
          DO JLON = 1 , NLOEN(JGL)
            ZCH1(JLON+NSTAGP(JGL),JLEV)=RSGPHI(JLON,JGL,JLEV)
            ZCH2(JLON+NSTAGP(JGL),JLEV)=RSGHUM(JLON,JGL,JLEV)
          ENDDO
        ENDDO
      ENDDO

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
        LGLOBAL=.FALSE.
        CALL EREESPE(NFLSUR,NFLEV,ZSCH1,ZCH1,LGLOBAL)
        CALL EREESPE(NFLSUR,NFLEV,ZSCH2,ZCH2,LGLOBAL)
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
!**   4.    Recuperation ecarts-type pour previsibilite.
!**         -------------------------------------------
!**            (ecriture prealable de RCAPER (Modif de Y.Bouteloup))
!**
      IF (LAEKAL) CALL SUPMP0

!**----------------------------------------------------------------------------
      RETURN
      END SUBROUTINE CALICE
