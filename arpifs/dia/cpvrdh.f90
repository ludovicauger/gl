      SUBROUTINE CPVRDH (KPROMA, KFL0, KFLEV, PFILD,
     & CDTYP, KDIVG, KVDHGO, KVDHJ)
!****
!     ------------------------------------------------------------------

!     RELEVES D UN PROFIL DANS L OPTION VERIFICATION
!     DIAGNOSTICS PAR DOMAINES HORIZONTAUX
!     ------------------------------------

!       -------------------------------------------------------
!     BUT
!     ---
!      FACILITER LE RELEVE D UN PROFIL EN UN POINT DANS L OPTION
!     DE VERIFICATION

!     ARGUMENTS D ENTREE
!     ------------------
!      KPROMA : DIMENSION HORIZONTALE DE PFILD
!      KFL0:KFLEV : DIMENSIONS VERTICALES DE PFILD
!      PFILD  : CHAMP A RELEVER (EVENTUELLEMENT)
!      CDTYP  : 'VAR' LE CHAMP EST UNE VARIABLE
!               'TEN' LE CHAMP EST UNE TENDANCE
!               'FLU' LE CHAMP EST UN FLUX
!      KDIVG  : 1, CHAMP PFILD STOCKE TEL QUEL
!               2, LE CHAMP PFILD/RG EST STOCKE
!               -1, LE CHAMP -PFILD EST STOCKE
!               -2, LE CHAMP -PFILD/RG EST STOCKE
!      KVDHGO : LE RELEVE EST A FAIRE SI KVDHGO = 1
!      KVDHJ  : INDICE HORIZONTAL DU POINT A RELEVER

!     ARGUMENTS IMPLICITES
!     --------------------
!       UNITE NULOUT
!       INDICATEURS LOGIQUES, COMMON /YOMLDDH/
!         DANS LE COMDECK * YOMMDDH * POUR LES TABLEAUX DE RELEVE ET
!       COMPTEURS
!       DIMENSIONS PROPRES AUX MASQUES DIAGNOSTIQUES DDH, COMMON /DDHDIM/
!       ET DIMENSIONS POUR LES TABLEAUX DE CUMULS
!       POINTEURS PROPRES AUX MASQUES DIAGNOSTIQUES DDH, COMMON /POMMDDH/
!       NSTEP POUR LES SECURITES

!     AUTRES ENTREES
!     --------------

!     SORTIES
!     -------
!      STOCKAGE POSSIBLE DANS VDHV1 (VAR) OU VDHF1 (TEN OU FLU)

!     ECRIT PAR
!     --------- ALAIN JOLY

!     18/2/91

!     ------------------------------------------------------------------


      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT3   , ONLY : NSTEP
      USE YOMCST   , ONLY : RG
      USE YOMLDDH  , ONLY : LSDDH    ,LHDLIST  ,LHDVRF
      USE YOMMDDH  , ONLY : VDHV1    ,VDHF1    ,NVDHCT1  ,NVDHCT3  ,
     &            NVDHFL

      IMPLICIT LOGICAL (L)

!     ------------------------------------------------------------------
      DIMENSION PFILD(KPROMA,KFL0:KFLEV)
      CHARACTER*(*) CDTYP
!*
!     ------------------------------------------------------------------
!     1.- ADMISSION EVENTUELLE
      IF ( (.NOT.LSDDH) .OR. (.NOT.LHDVRF) ) RETURN
      IF ( KVDHGO.NE.1 .OR. NSTEP.LT.0 ) RETURN
      ZFACG = 1.
      IF ( KDIVG.LT.0 ) ZFACG = -1.
      IF ( IABS(KDIVG).EQ.2 ) ZFACG = ZFACG/RG
!*
!     ------------------------------------------------------------------
!     2.- RELEVE D UNE VARIABLE
      IF ( CDTYP.EQ.'VAR' ) THEN
        IF ( NVDHCT3.NE.NSTEP ) THEN
          WRITE (NULOUT,*) ' ERREUR DDH * VRF *** ',
     &     ' RELEVE DEJA EFFECTUE NVDHCT3 = ',NVDHCT3,
     &     ' NSTEP = ',NSTEP
        ENDIF
        NVDHCT3 = NVDHCT3 + 1
        DO JLEV = 1, KFLEV
          VDHV1(JLEV) = PFILD(KVDHJ,JLEV)*ZFACG
        ENDDO
      ENDIF
!*
!     ------------------------------------------------------------------
!     3.- RELEVE D UNE TENDANCE
      IF ( CDTYP.EQ.'TEN' ) THEN
        IF ( NVDHCT1.NE.NSTEP ) THEN
          WRITE (NULOUT,*) ' ERREUR DDH * VRF *** ',
     &     ' RELEVE DEJA EFFECTUE NVDHCT1 = ',NVDHCT1,
     &     ' NSTEP = ',NSTEP
        ENDIF
        NVDHCT1 = NVDHCT1 + 1
        IF ( NVDHFL .EQ. 1 ) THEN
          WRITE (NULOUT,*) ' ERREUR DDH * VRF *** ',
     &     ' UN FLUX A ETE RELEVE: CETTE TENDANCE VA L ECRASER'
        ENDIF
        NVDHFL = 0
        DO JLEV = 1, KFLEV
          VDHF1(JLEV) = PFILD(KVDHJ,JLEV)*ZFACG
        ENDDO
      ENDIF
!*
!     ------------------------------------------------------------------
!     4.- RELEVE D UN FLUX
      IF ( CDTYP.EQ.'FLU' ) THEN
        IF ( NVDHCT1.NE.NSTEP ) THEN
          WRITE (NULOUT,*) ' ERREUR DDH * VRF *** ',
     &     ' RELEVE DEJA EFFECTUE NVDHCT1 = ',NVDHCT1,
     &     ' NSTEP = ',NSTEP
        ENDIF
        NVDHCT1 = NVDHCT1 + 1
        IF ( NVDHFL .EQ. 0 ) THEN
          WRITE (NULOUT,*) ' ERREUR DDH * VRF *** ',
     &     ' UNE TENDANCE A ETE RELEVEE: CE FLUX VA L ECRASER'
        ENDIF
        NVDHFL = 1
        DO JLEV = 0, KFLEV
          VDHF1(JLEV) = PFILD(KVDHJ,JLEV)*ZFACG
        ENDDO
      ENDIF

      IF ( LHDLIST ) THEN
        WRITE (NULOUT,*) ' DDH * VRF CPVR KVDHGO = ',KVDHGO,
     &   ' KVDHJ = ',KVDHJ,' CDTYP = ',CDTYP,' NSTEP = ',NSTEP,
     &   ' 1/FAC = ',1./ZFACG
      ENDIF

      RETURN
      END SUBROUTINE CPVRDH
