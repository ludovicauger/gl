      SUBROUTINE CPCUVDH
!****
!     ------------------------------------------------------------------

!     CUMUL TEMPOREL EN MODE CONTROLE
!     DIAGNOSTICS PAR DOMAINES HORIZONTAUX
!     ------------------------------------

!       -------------------------------------------------------
!     BUT
!     ---
!      SOUS LHDVRF, CUMUL DE LA TENDANCE/FLUX

!     ARGUMENTS D ENTREE
!     ------------------

!     ARGUMENTS IMPLICITES
!     --------------------
!       UNITE NULOUT
!       NSTEP
!       NSTOP
!       INDICATEURS LOGIQUES, COMMON /YOMLDDH/
!         DANS LE COMDECK * YOMMDDH * POUR LES MASQUES
!       DIMENSIONS PROPRES AUX MASQUES DIAGNOSTIQUES DDH, COMMON /DDHDIM/
!       ET DIMENSIONS POUR LES TABLEAUX DE CUMULS

!     AUTRES ENTREES
!     --------------

!     SORTIES
!     -------
!      CONSERVE LA VARIABLE AU PREMIER PAS DE TEMPS
!      CUMUL DE LA TENDANCE/FLUX EN VDHF0 SAUF AU DERNIER PAS DE TEMPS

!     ECRIT PAR
!     --------- ALAIN JOLY

!     14/2/91

!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NSTOP
      USE YOMCT3   , ONLY : NSTEP
      USE YOMLDDH  , ONLY : LHDLIST
      USE YOMMDDH  , ONLY : VDHV0    ,VDHV1    ,VDHF0    ,VDHF1    ,
     &            NVDHCT2

      IMPLICIT LOGICAL (L)

!     ------------------------------------------------------------------
!*
      IF ( NSTEP.LT.0 ) RETURN
!     ------------------------------------------------------------------
!     1.- RECOPIE VALEUR INITIALE
      IF ( NSTEP.EQ.0 ) THEN
        DO JLEV = 1, NFLEVG
          VDHV0(JLEV) = VDHV1(JLEV)
        ENDDO
        IF ( LHDLIST ) THEN
          WRITE (NULOUT,*) ' CPCUV DDH * VARIABLE 0 SAUVE '
        ENDIF
      ENDIF
!*
!     ------------------------------------------------------------------
!     2.- CUMUL TENDANCE/FLUX
      IF ( NSTEP.NE.NSTOP ) THEN
        NVDHCT2 = NVDHCT2 + 1
        DO JLEV = 0, NFLEVG
          VDHF0(JLEV) = VDHF0(JLEV) + VDHF1(JLEV)
        ENDDO
        IF ( LHDLIST ) THEN
          WRITE (NULOUT,*) ' CPCUV DDH * CUMUL '
        ENDIF
      ENDIF

      RETURN
      END SUBROUTINE CPCUVDH
