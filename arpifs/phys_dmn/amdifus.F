!-----------------------------------------------------------------------
      SUBROUTINE AMDIFUS ( KIDIA,KFDIA,KLON,KTDIA,KLEV,KPOSI,KCSS,
!-----------------------------------------------------------------------
! - INPUT  2D .
     &                     PAPHI,PAPHIF,PCP,PDELP,PFRSO,PKTROV,PKUROV,
     &                     PQ,PRDELP,PT,PU,PV,PXTROV,PXUROV,
! - INPUT  1D .
     &                     PCD,PCDN,PCDROV,PCHROV,PCPS,PCT,PDQSTS,PEMIS,
     &                     PHQ,PHTR,PHU,PHV,PITM,PIVEG,PNEIJ,PQS,PQSATS,
     &                     PTP,PTS,PVEG,PXDROV,PXHROV,
! - OUTPUT 2D .
     &                     PDIFTQ,PDIFTS,PFCQNG,PSTRTU,PSTRTV,
! - OUTPUT 1D .
     &                     PFCHSP,PFCLL,PFCLN,PFCS,PFEVL,PFEVN,PFEVV,
     &                     PFTR,PLHS,
! - INPUT/OUTPUT 2D .
     &                     PFRTH,
! - INPUT/OUTPUT 1D .
     &                     PGZ0F )

!**** *AMDIFUS* - GESTION MEMOIRE POUR COMPATIBILITE AVEC FTN STANDARD.

!     Sujet.
!     ------
!     - ROUTINE TAMPON NON PORTABLE : GESTION DE LA MEMOIRE.
!       ALLOCATION DYNAMIQUE DES TABLEAUX LOCAUX DE ACDIFUS.
!     - NON-STANDARD-FORTRAN BUFFER-ROUTINE:
!       ACDIFUS LOCAL FIELDS DYNAMICAL ALLOCATION.

!**   Interface.
!     ----------
!        *CALL* *AMDIFUS*

!-----------------------------------------------------------------------

! -   ARGUMENTS D'ENTREE.
! -   INPUT ARGUMENTS.
!     -------------------

! KPOSI      : INDICE DE POSITIONNEMENT DANS LA LISTE DES "TASKS".
! KPOSI      : POSITION IN "TASKS" LIST.

!-----------------------------------------------------------------------
! NOTA:    LA DOCUMENTATION DES AUTRES VARIABLES EN ENTREE ET(OU) SORTIE
!              EST DANS LE CODE D'ACDIFUS.
! WARNING: THE ENGLISH VERSION OF VARIABLES' NAMES IS TO BE READ IN THE
!              "APLPAR" CODE.
!-----------------------------------------------------------------------

!     Externes.
!     ---------
!        CALL ATDIFUS (test d'initialisation des variables)
!        CALL ABOR1 (en cas de variable non initialisee)
!        CALL ACDIFUS (calcul des flux physiques)

!     Methode.
!     --------

!     Auteur.
!     -------
!        89-12, J.F. Geleyn.

!     Modifications.
!     --------------
!        89-04, mise en conformite avec les modifs de ACx - J.F. Geleyn.
!        92-02, soil/veg param. - H. Giordani, W. Maurel, P. Le Moigne.
!        95-04, int. de l'anti-fibrillation Girard-Delage - J.F. Geleyn.

!-----------------------------------------------------------------------


      USE YOMPHY   , ONLY : LTDIFUS

      IMPLICIT LOGICAL (L)


      REAL PAPHI(KLON,0:KLEV),PAPHIF(KLON,KLEV),PCP(KLON,KLEV)
     &    ,PDELP(KLON,KLEV),PFRSO(KLON,0:KLEV),PKTROV(KLON,0:KLEV)
     &    ,PKUROV(KLON,0:KLEV),PQ(KLON,KLEV),PRDELP(KLON,KLEV)
     &    ,PT(KLON,KLEV),PU(KLON,KLEV),PV(KLON,KLEV),PXTROV(KLON,0:KLEV)
     &    ,PXUROV(KLON,0:KLEV),PCD(KLON),PCDN(KLON),PCDROV(KLON)
     &    ,PCHROV(KLON),PCPS(KLON),PCT(KLON),PDQSTS(KLON),PEMIS(KLON)
     &    ,PHQ(KLON),PHTR(KLON),PHU(KLON),PHV(KLON),PITM(KLON)
     &    ,PNEIJ(KLON),PQS(KLON),PQSATS(KLON),PTP(KLON,KCSS),PTS(KLON)
     &    ,PVEG(KLON),PDIFTQ(KLON,0:KLEV),PDIFTS(KLON,0:KLEV)
     &    ,PFCQNG(KLON,0:KLEV),PSTRTU(KLON,0:KLEV),PSTRTV(KLON,0:KLEV)
     &    ,PFCHSP(KLON,KCSS),PFCLL(KLON),PFCLN(KLON),PFCS(KLON)
     &    ,PFEVL(KLON),PFEVN(KLON),PFEVV(KLON),PFTR(KLON),PLHS(KLON)
     &    ,PFRTH(KLON,0:KLEV),PGZ0F(KLON),PXDROV(KLON),PXHROV(KLON)
      REAL PIVEG(KLON)
      REAL ZDSE(KLON,KLEV),ZIPOI(KLON,KLEV),ZKQRV(KLON,0:KLEV)
     &    ,ZKSRV(KLON,0:KLEV),ZN1(KLON,KLEV),ZN2(KLON,KLEV)
     &    ,ZPOID(KLON,KLEV),ZQCOR(KLON,KLEV),ZSUB1(KLON,KLEV)
     &    ,ZSUB2(KLON,KLEV),ZXQRO(KLON,0:KLEV),ZXTRO(KLON,0:KLEV)
     &    ,ZXURO(KLON,0:KLEV),ZCHRL(KLON),ZCHRS(KLON),ZCQVQ(KLON)
     &    ,ZCQVT(KLON),ZCSDT(KLON),ZCSVT(KLON),ZCTVQ(KLON)
     &    ,ZCTVS(KLON),ZCTVT(KLON),ZDLLS(KLON),ZDLLW(KLON)
     &    ,ZDLS(KLON),ZDRCN(KLON),ZDTPL(KLON,KCSS),ZLHS(KLON)
     &    ,ZLHW(KLON),ZNTS(KLON),ZPN(KLON),ZRCOR(KLON),ZRHSQ(KLON)
     &    ,ZRHSS(KLON),ZRHST(KLON),ZSUBS(KLON),ZXDRO(KLON)
     &    ,ZXLRO(KLON),ZXSRO(KLON)

!     SUIVI DU FLUX D'ENTREES/SORTIES DE ACDIFUS SI LTDIFUS EST
!     POSITIONNEE A ( .T. ) ET KPOSI EGAL A UN.

!     FOLLOW-UP OF THE FLUX OF INPUT/OUTPUT OF ACDIFUS IF LTDIFUS IS
!     POSITIONED TO ( .T. ) AND KPOSI EQUAL TO ONE.

      IERR=1
      IF (LTDIFUS.AND.KPOSI.EQ.1) THEN
        CALL ATDIFUS ( IERR )
        IF ( IERR.EQ.1 ) CALL ABOR1 ('VAR. NON INIT. DANS ACDIFUS')
      ENDIF

!     ON EVITE TOUT NOUVEL APPEL DE LA ROUTINE TEST.

!     ONE AVOIDS ANY NEW CALL TO THE TEST ROUTINE.

      IF (KPOSI.EQ.1) THEN
        LTDIFUS=.FALSE.
      ENDIF

      CALL ACDIFUS ( KIDIA,KFDIA,KLON,KTDIA,KLEV,KCSS,
     &              PAPHI,PAPHIF,PCP,PDELP,PFRSO,PKTROV,PKUROV,
     &               PQ,PRDELP,PT,PU,PV,PXTROV,PXUROV,
     &              PCD,PCDN,PCDROV,PCHROV,PCPS,PCT,PDQSTS,PEMIS,
     &               PHQ,PHTR,PHU,PHV,PITM,PIVEG,PNEIJ,PQS,PQSATS,
     &               PTP,PTS,PVEG,PXDROV,PXHROV,
     &              PDIFTQ,PDIFTS,PFCQNG,PSTRTU,PSTRTV,
     &              PFCHSP,PFCLL,PFCLN,PFCS,PFEVL,PFEVN,PFEVV,
     &              PFTR,PLHS,
     &              PFRTH,
     &              PGZ0F,
     &              ZDSE,ZIPOI,ZKQRV,ZKSRV,ZN1,ZN2,ZPOID,
     &               ZQCOR,ZSUB1,ZSUB2,ZXQRO,ZXTRO,ZXURO,
     &              ZCHRL,ZCHRS,ZCQVQ,ZCQVT,ZCSDT,ZCSVT,
     &               ZCTVQ,ZCTVS,ZCTVT,ZDLLS,ZDLLW,ZDLS,
     &               ZDRCN,ZDTPL,ZLHS,ZLHW,ZNTS,ZPN,ZRCOR,
     &               ZRHSQ,ZRHSS,ZRHST,ZSUBS,ZXDRO,ZXLRO,
     &               ZXSRO )
      RETURN
      END SUBROUTINE AMDIFUS
