!-----------------------------------------------------------------------
      SUBROUTINE AMNEBR ( KTURB,KIDIA,KFDIA,KLON,KTDIAT,KTDIAN,KLEV,
!-----------------------------------------------------------------------
! - INPUT  2D .
     &                    KNEBH,KPOSI,PAPHI,PAPHIF,PAPRSF,PCP,PLSCPE,PQ,
     &                    PQSAT,PR,PT,PU,PV,
! - INPUT  1D .
     &                    PCPS,PGZ0,PNEBH,PQS,PTS,
! - OUTPUT 2D .
     &                    PKTROV,PKUROV,PNBVNO,PNEB,PNEBS,PQICE,PQLI,
     &                    PQLIS,
! - OUTPUT 1D .
     &                    PCLCC,PCLCH,PCLCL,PCLCM,PCLCT)

!**** *AMNEBR* - GESTION MEMOIRE POUR COMPATIBILITE AVEC FTN STANDARD.

!     Sujet.
!     ------
!     - ROUTINE TAMPON NON PORTABLE : GESTION DE LA MEMOIRE.
!       ALLOCATION DYNAMIQUE DES TABLEAUX LOCAUX DE ACNEBR.
!     - NON-STANDARD-FORTRAN BUFFER-ROUTINE:
!       ACNEBR LOCAL FIELDS DYNAMICAL ALLOCATION.

!**   Interface.
!     ----------
!        *CALL* *AMNEBR*

!-----------------------------------------------------------------------

! -   ARGUMENTS D'ENTREE.
! -   INPUT ARGUMENTS.
!     -------------------

! KPOSI      : INDICE DE POSITIONNEMENT DANS LA LISTE DES "TASKS".
! KPOSI      : POSITION IN "TASKS" LIST.

!-----------------------------------------------------------------------
! NOTA:    LA DOCUMENTATION DES AUTRES VARIABLES EN ENTREE ET(OU) SORTIE
!              EST DANS LE CODE D'ACNEBR.
! WARNING: THE ENGLISH VERSION OF VARIABLES' NAMES IS TO BE READ IN THE
!              "APLPAR" CODE.
!-----------------------------------------------------------------------

!     Externes.
!     ---------
!        CALL ATNEBR (test d'initialisation des variables)
!        CALL ABOR1   (en cas de variable non initialisee)
!        CALL ACNEBR  (calcul des flux physiques)

!     Methode.
!     --------

!     Auteur.
!     -------
!        92-01-23, Christian CASTEJON et Elisabeth GERARD.

!     Modifications.
!     --------------

!-----------------------------------------------------------------------


      USE YOMPHY   , ONLY : LTNEBR

      IMPLICIT LOGICAL (L)


      REAL PAPHI(KLON,0:KLEV),PAPHIF(KLON,KLEV),PAPRSF(KLON,KLEV)
     &    ,PCP(KLON,KLEV),PLSCPE(KLON,KLEV)
     &    ,PQ(KLON,KLEV),PQSAT(KLON,KLEV),PR(KLON,KLEV),PT(KLON,KLEV)
     &    ,PU(KLON,KLEV),PV(KLON,KLEV)
     &    ,PCPS(KLON),PGZ0(KLON),PNEBH(KLON,KNEBH),PQS(KLON),PTS(KLON)
      REAL PKTROV(KLON,0:KLEV),PKUROV(KLON,0:KLEV),PNBVNO(KLON,0:KLEV)
     &    ,PNEB(KLON,KLEV),PNEBS(KLON,KLEV)
     &    ,PQICE(KLON,KLEV),PQLI(KLON,KLEV),PQLIS(KLON,KLEV)
     &    ,PCLCC(KLON),PCLCH(KLON)
     &    ,PCLCL(KLON),PCLCM(KLON),PCLCT(KLON)
      REAL ZA(KLON,KLEV),ZDELTQ(KLON,KLEV),ZDTL(KLON,KLEV)
     &    ,ZGKT(KLON,KLEV),ZGKU(KLON,KLEV),ZIGMAS(KLON,KLEV)
     &    ,ZQ11(KLON,KLEV),ZRI(KLON,KLEV),ZTV(KLON,KLEV)
      REAL ZDIFF(KLON),ZDPHI(KLON)
     &    ,ZDVENT(KLON),ZINDN(KLON),ZLE(KLON)
     &    ,ZQ1MAX(KLON),ZQ1MIN(KLON),ZRIC(KLON)
     &    ,ZRIH(KLON),ZSTABS(KLON),ZTTB(KLON)

!     SUIVI DU FLUX D'ENTREES/SORTIES DE ACNEBR SI LTNEBR EST
!     POSITIONNEE A ( .T. ) ET KPOSI EGAL A UN.

!     FOLLOW-UP OF THE FLUX OF INPUT/OUTPUT OF ACNEBR IF LTNEBR IS
!     POSITIONED TO ( .T. ) AND KPOSI EQUAL TO ONE.


      IERR=1
      IF (LTNEBR.AND.KPOSI.EQ.1) THEN
        CALL ATNEBR ( IERR )
        IF ( IERR.EQ.1 ) CALL ABOR1 ('VAR. NON INIT. DANS ACNEBR')
      ENDIF

!     ON EVITE TOUT NOUVEL APPEL DE LA ROUTINE TEST.

!     ONE AVOIDS ANY NEW CALL TO THE TEST ROUTINE.

      IF (KPOSI.EQ.1) THEN
        LTNEBR=.FALSE.
      ENDIF

      CALL ACNEBR ( KTURB,KIDIA,KFDIA,KLON,KTDIAT,KTDIAN,KLEV,KNEBH,
     &             PAPHI,PAPHIF,PAPRSF,PCP,PLSCPE,PQ,PQSAT,
     &             PR,PT,PU,PV,
     &             PCPS,PGZ0,PNEBH,PQS,PTS,
     &             PKTROV,PKUROV,PNBVNO,PNEB,PNEBS,PQICE,PQLI,PQLIS,
     &             PCLCC,PCLCH,PCLCL,PCLCM,PCLCT,
     &             ZA,ZDELTQ,ZDTL,ZGKT,ZGKU,ZIGMAS,ZQ11,ZRI,ZTV,
     &             ZDIFF,ZDPHI,ZDVENT,ZINDN,ZLE,
     &             ZQ1MAX,ZQ1MIN,ZRIC,ZRIH,ZSTABS,ZTTB )
      RETURN
      END SUBROUTINE AMNEBR
