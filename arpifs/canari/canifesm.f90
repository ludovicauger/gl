      SUBROUTINE CANIFESM
!****-----------------------------------------------------------------------
!****   CANIFESM : SAUVEGARDE SUR FICHIER DES ECART-TYPES D'ERREUR DU GUESS.
!****   --------
!****   Auteur :    F. TAILLEFER  14/01/93
!****-----------------------------------------------------------------------
!**    Modifications :
!**    -------------
!**         F. TAILLEFER : le fichier des statistiques assimilees est
!**            12/10/95    desormais en coordonnees spectrales (et non plus
!**                        en points de grille).
!**         D. Giard    : 97-12-15 , call to EREESPESM
!****-----------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NFLSUR   ,NSEFRE   ,NSPEC2
      USE YOMCT0   , ONLY : LELAM
      USE YOMGEM   , ONLY : NBDYSZ
      USE YOMLUN   , ONLY : NULOUT   ,NULASS
      USE YOMLAP   , ONLY : NSPINDX
      USE QAGPSF   , ONLY : RSGHUM   ,RSGPHI

      IMPLICIT LOGICAL (L)

      REAL ZCH1(NBDYSZ,NFLEVG), ZECH1(NSEFRE)
      REAL ZCH2(NBDYSZ,NFLEVG), ZECH2(NSEFRE)
      REAL ZSCH1(NFLSUR,NSEFRE), ZSCH2(NFLSUR,NSEFRE)
      REAL ZICH1(NFLSUR,NSPEC2), ZICH2(NFLSUR,NSPEC2)

!**-------------------------------------------------------------------------
!**   1.    Remplissage du fichier par les champs d'ecart-types.
!**         ---------------------------------------------------

      WRITE(NULOUT,'(/,'' REMPLISSAGE FICHIER STATISTIQUE ANALYSE'')')
      WRITE(NULOUT,'('' --> alimentation par ecart-types'',
     &               '' d erreur du guess'')')

!*    1.1.  Passage des champs d'ecart-type dans l'espace spectral

      DO JN = 1 , NFLEVG
        DO JPG = 1 , NBDYSZ
          ZCH1(JPG,JN)=RSGPHI(JN,JPG)
          ZCH2(JPG,JN)=RSGHUM(JN,JPG)
        ENDDO
      ENDDO

      IF ( .NOT. LELAM ) THEN
        CALL REESPESM(NFLSUR,NFLEVG,ZICH1,ZCH1)
        CALL REESPESM(NFLSUR,NFLEVG,ZICH2,ZCH2)
        DO JN = 1 , NFLEVG
          DO JNSP = 1 , NSEFRE
            ZSCH1(JN,JNSP) = ZICH1(JN,NSPINDX(JNSP))
            ZSCH2(JN,JNSP) = ZICH2(JN,NSPINDX(JNSP))
          ENDDO
        ENDDO
      ELSE
        CALL EREESPESM(NFLSUR,NFLEVG,ZSCH1,ZCH1)
        CALL EREESPESM(NFLSUR,NFLEVG,ZSCH2,ZCH2)
      ENDIF

!*    1.2.  Alimentation fichier

      DO JLEV = 1 , NFLEVG

        DO JNSP = 1 , NSEFRE
          ZECH1(JNSP)=ZSCH1(JLEV,JNSP)
          ZECH2(JNSP)=ZSCH2(JLEV,JNSP)
        ENDDO

        CALL FAIENC(IREP,NULASS,'S',JLEV,'ETPPHI',ZECH1,.TRUE.)
        CALL FAIENC(IREP,NULASS,'S',JLEV,'ETPHU',ZECH2,.TRUE.)

      ENDDO

!**-------------------------------------------------------------------------
      RETURN
      END SUBROUTINE CANIFESM
