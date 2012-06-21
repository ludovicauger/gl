!-----------------------------------------------------------------------
      SUBROUTINE AMDRME ( KIDIA,KFDIA,KLON,KTDIA,KLEV,KPOSI,
!-----------------------------------------------------------------------
! - INPUT  2D .
     &                    PCP,PDELP,PT,PU,PV,
! - OUTPUT 2D .
     &                    PFRMH,PSTRMU,PSTRMV,
! - CONSTANTES .
     &                    PMESOT,PMESOU,PSTAT)

!**** *AMDRME* - GESTION MEMOIRE POUR COMPATIBILITE AVEC FTN STANDARD.

!     Sujet.
!     ------
!     - ROUTINE TAMPON NON PORTABLE : GESTION DE LA MEMOIRE.
!     - NON-STANDARD-FORTRAN BUFFER-ROUTINE:
!       ACDRME LOCAL FIELDS DYNAMICAL ALLOCATION.

!**   Interface.
!     ----------
!        *CALL* *AMDRME*

!-----------------------------------------------------------------------

! -   ARGUMENTS D'ENTREE.
! -   INPUT ARGUMENTS.
!     -------------------

! KPOSI      : INDICE DE POSITIONNEMENT DANS LA LISTE DES "TASKS".
! KPOSI      : POSITION IN "TASKS" LIST.

!-----------------------------------------------------------------------
! NOTA:    LA DOCUMENTATION DES AUTRES VARIABLES EN ENTREE ET(OU) SORTIE
!              EST DANS LE CODE D'ACDRME.
! WARNING: THE ENGLISH VERSION OF VARIABLES' NAMES IS TO BE READ IN THE
!              "APLPAR" CODE.
!-----------------------------------------------------------------------

!     Externes.
!     ---------
!        CALL ATDRME  (test d'initialisation des variables)
!        CALL ABOR1   (en cas de variable non initialisee)
!        CALL ACDRME   (calcul des flux physiques)

!     Methode.
!     --------

!     Auteur.
!     -------
!        91-06, A. Lasserre-Bigorry

!     Modifications.
!     --------------
!        91-11-21 : Michel Deque, mise a la norme.

!-----------------------------------------------------------------------


      USE YOMPHY   , ONLY : LTDRME

      IMPLICIT LOGICAL (L)


      REAL PU(KLON,KLEV),PV(KLON,KLEV)
     &    ,PSTRMU(KLON,0:KLEV),PSTRMV(KLON,0:KLEV)
     &    ,PCP(KLON,KLEV),PT(KLON,KLEV)
     &    ,PFRMH(KLON,0:KLEV),PDELP(KLON,KLEV)
     &    ,PMESOU(KLEV),PMESOT(KLEV),PSTAT(KLEV)
      REAL ZTENU(KLON,KLEV),ZTENV(KLON,KLEV),ZTENT(KLON,KLEV)
     &    ,ZUREL(KLEV),ZVREL(KLEV),ZTREL(KLEV)

!     SUIVI DU FLUX D'ENTREES/SORTIES DE ACDRME SI LTDRME EST
!     POSITIONNEE A ( .T. ) ET KPOSI EGAL A UN.

!     FOLLOW-UP OF THE FLUX OF INPUT/OUTPUT OF ACDRME IF LTDRME IS
!     POSITIONED TO ( .T. ) AND KPOSI EQUAL TO ONE.

      IERR=1
      IF (LTDRME.AND.KPOSI.EQ.1) THEN
        CALL ATDRME ( IERR )
        IF ( IERR.EQ.1 ) CALL ABOR1 ('VAR. NON INIT. DANS ACDRME')
      ENDIF

!     ON EVITE TOUT NOUVEL APPEL DE LA ROUTINE TEST.

!     ONE AVOIDS ANY NEW CALL TO THE TEST ROUTINE.

      IF (KPOSI.EQ.1) THEN
        LTDRME=.FALSE.
      ENDIF

      CALL ACDRME ( KIDIA,KFDIA,KLON,KTDIA,KLEV,
     &              PCP,PDELP,PT,PU,PV,
     &              PFRMH,PSTRMU,PSTRMV,
     &              PMESOT,PMESOU,PSTAT,
     &              ZTENT,ZTENU,ZTENV,
     &              ZTREL,ZUREL,ZVREL)
      RETURN
      END SUBROUTINE AMDRME
