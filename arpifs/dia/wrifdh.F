      SUBROUTINE WRIFDH (KCOREP,KPODDH,CDNOMA,PDAT,KLEN)
!-----------------------------------------------------------------------
!**** WRIFDH * INTERFACE LFI-(ECMWF-FILE-TYPE) D'ECRITURE DE DDH SUR FICHIER.
!              DIAGNOSTICS PAR DOMAINES HORIZONTAUX
!-----------------------------------------------------------------------
!     BUT
!     ---
!     TRANSFERT DES RESULTATS OBTENUS POUR UN DOMAINE IDENTIFIE
!     PAR PDHNOM SUR UN FICHIER LFI

!     ARGUMENTS D'ENTREE
!     ------------------
!     KPODDH   UNITE LOGIQUE DU FICHIER DE SORTIE
!     CDNOMA   NOM DE L'ARTICLE ECRIT
!     PDAT     TABLEAU DES REELS A ECRIRE
!     KLEN     LONGUEUR DU TABLEAU PDAT

!     ARGUMENTS DE SORTIE
!     -------------------
!     KCOREP               CODE REPONSE D'ERREUR DU LOGICIEL DE FICHIERS
!     FICHIER LFI COMPLETE

!     ORIGINAL
!     --------
!     94-01-01, P. Viterbo.

!     MODIFICATIONS
!     -------------

!-----------------------------------------------------------------------


      USE YOMLDDH  , ONLY : LHDLFI

      IMPLICIT LOGICAL(L)
      CHARACTER CDNOMA*16
      REAL PDAT(KLEN)

      IF(LHDLFI) THEN
        CALL LFIECR(KCOREP,KPODDH,CDNOMA(1:16),PDAT,KLEN)
      ELSE
        READ(CDNOMA,'(I3,A13)') INUM
        CALL ADDPGR(CDNOMA(4:16),INUM,PDAT,KLEN)
      ENDIF

      RETURN
      END SUBROUTINE WRIFDH
