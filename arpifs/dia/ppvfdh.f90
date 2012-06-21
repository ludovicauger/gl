      SUBROUTINE PPVFDH
!****
!     ------------------------------------------------------------------

!     EDITION DU CONTROLE EN UN POINT
!     DIAGNOSTICS PAR DOMAINES HORIZONTAUX
!     ------------------------------------

!       -------------------------------------------------------
!     BUT
!     ---
!      EDITION DES PROFILS EN UN POINT POUR VERIFICATION

!     ARGUMENTS D ENTREE
!     ------------------

!     ARGUMENTS IMPLICITES
!     --------------------
!       UNITE NULOUT
!       NSTOP
!       NSTEP
!       TSTEP
!       INDICATEURS LOGIQUES, COMMON /YOMLDDH/
!         DANS LE COMDECK * YOMMDDH * POUR LES MASQUES
!       DIMENSIONS PROPRES AUX MASQUES DIAGNOSTIQUES DDH, COMMON /DDHDIM/
!       ET DIMENSIONS POUR LES TABLEAUX DE CUMULS

!     AUTRES ENTREES
!     --------------

!     SORTIES
!     -------
!      IMPRESSIONS

!     ECRIT PAR
!     --------- ALAIN JOLY

!     14/2/91

!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDYN   , ONLY : TSTEP
      USE YOMMDDH  , ONLY : VDHV0    ,VDHV1    ,VDHF0    ,VDHF1    ,
     &            NVDHLO   ,NVDHGL   ,NVDHCT1  ,NVDHCT2  ,NVDHCT3  ,
     &            NVDHFL

      IMPLICIT LOGICAL (L)

!     ------------------------------------------------------------------

      WRITE (NULOUT,*) ' '
      WRITE (NULOUT,*) ' DDH * VERIF * DDH * DDH * DDH * DDH * DDH'
      WRITE (NULOUT,*) ' '
      WRITE (NULOUT,*) ' CONTROLE 1 POINT - 1 VARIABLE - 1 CUMUL'
      WRITE (NULOUT,*) ' '
      WRITE (NULOUT,*) ' DDH * VRF JLON = ',NVDHLO,' JLAT = ',
     & NVDHGL
      WRITE (NULOUT,*) ' DDH * VRF SORTIE NSTEP = ',NSTEP
      WRITE (NULOUT,*) ' DDH * VRF NB DE RELEVES ',
     & '(TEND/FLUX) = ',NVDHCT1
      WRITE (NULOUT,*) ' DDH * VRF NB DE RELEVES ',
     & '(VAR) = ',NVDHCT3
      WRITE (NULOUT,*) ' DDH * VRF NB DE CUMULS = ',NVDHCT2
      WRITE (NULOUT,*) ' DDH * VRF NVDHFL = ',NVDHFL
      IF ( NVDHFL.NE.1 .AND. NVDHFL.NE.0 ) THEN
        WRITE (NULOUT,*) ' ERREUR DDH * NVDHFL INDEFINI '
      ENDIF
      WRITE (NULOUT,*) ' TSTEP = ',TSTEP
      WRITE (NULOUT,*) ' '
!*
!     ------------------------------------------------------------------
!     CALCUL DES MOYENNES VERTICALES
      ZVDHIV0 = 0.
      ZVDHIV1 = 0.
      DO JLEV = 1, NFLEVG
        ZVDHIV0 = ZVDHIV0 + VDHV0(JLEV)
        ZVDHIV1 = ZVDHIV1 + VDHV1(JLEV)
      ENDDO
      ZVDHIT0 = 0.
      ZVDHIT1 = 0.
      IF ( NVDHFL.EQ.0 ) THEN
!     ON OPERE SUR UNE TENDANCE
        DO JLEV = 1, NFLEVG
          ZVDHIT0 = ZVDHIT0 + VDHF0(JLEV)
          ZVDHIT1 = ZVDHIT1 + VDHF1(JLEV)
        ENDDO
      ENDIF
      IF ( NVDHFL.EQ.1 ) THEN
!     ON OPERE SUR UN FLUX
        ZVDHIT0 = VDHF0(0) - VDHF0(NFLEVG)
        ZVDHIT1 = VDHF1(0) - VDHF1(NFLEVG)
      ENDIF
!     LE CUMUL EST MULTIPLIE PAR TSTEP
      ZVDHIT0 = ZVDHIT0*TSTEP

!     ------------------------------------------------------------------
!     IMPRESSION DES PROFILS
 5500 FORMAT ( 16X,'      PROFIL T=0           PROFIL T=1     ',
     & '         CUMUL        I   VALEUR INSTANT. ' )
 5502 FORMAT ( 5X,' JLEV = ',I3,3(1X,G20.12),' I ',G20.12 )
 5506 FORMAT ( 5X,' JLEV = ',I3,2(21X),
     & 1X,G20.12,' I ',G20.12 )
      WRITE (NULOUT,*) ' DDH * PROFILS '
      WRITE (NULOUT,*) ' ------- '
      WRITE (NULOUT,*) ' '
      WRITE (NULOUT,5500)
      IF ( NVDHFL.EQ.1 ) WRITE (NULOUT,5506) 0,
     & VDHF0(0)*TSTEP, VDHF1(0)
      DO JLEV = 1, NFLEVG
        WRITE (NULOUT,5502) JLEV, VDHV0(JLEV), VDHV1(JLEV),
     &   VDHF0(JLEV)*TSTEP, VDHF1(JLEV)
      ENDDO
!     BILAN MOYENNE VERTICALE
      WRITE (NULOUT,*) ' '
      WRITE (NULOUT,*) ' DDH * VRF -- INTEGRALES VERTICALES '
      WRITE (NULOUT,*) ' '
 5504 FORMAT ( 16X,'      INTEG  T=0           INTEG  T=1     ',
     & '   CUMUL INTEG        I   VALEUR INSTANT. ' )
      WRITE (NULOUT,5504)
      WRITE (NULOUT,5502) 0,ZVDHIV0,ZVDHIV1,ZVDHIT0,ZVDHIT1
      WRITE (NULOUT,*) ' '
      WRITE (NULOUT,*) ' DDH * VERIF * DDH * DDH * DDH * DDH * DDH'

      RETURN
      END SUBROUTINE PPVFDH
