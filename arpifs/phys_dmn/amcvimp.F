!-----------------------------------------------------------------------
      SUBROUTINE AMCVIMP ( KIDIA,KFDIA,KLON,KTDIA,KLEV,KPOSI,
!-----------------------------------------------------------------------
! - INPUT  2D .
     &                     PALPH,PAPHI,PAPHIF,PAPRS,PAPRSF,PCP,PCVGQ,
     &                     PDELP,PLNPR,PQ,PQW,PR,PRDELP,PT,PTW,PU,PV,
! - INPUT  1D .
     &                     PQS,PTS,
! - OUTPUT 2D .
     &                     PDIFCQ,PDIFCS,PFPLCL,PFPLCN,PSTRCU,PSTRCV,
     &                     KNLAB,
! - OUTPUT 1D .
     &                     KNND,
! - INPUT/OUTPUT 2D .
     &                     PDIFTQ,PDIFTS )

!**** *AMCVIMP* - GESTION MEMOIRE POUR COMPATIBILITE AVEC FTN STANDARD.

!     Sujet.
!     ------
!     - ROUTINE TAMPON NON PORTABLE : GESTION DE LA MEMOIRE.
!       ALLOCATION DYNAMIQUE DES TABLEAUX LOCAUX DE ACCVIMP.
!     - NON-STANDARD-FORTRAN BUFFER-ROUTINE:
!       ACCVIMP LOCAL FIELDS DYNAMICAL ALLOCATION.

!**   Interface.
!     ----------
!        *CALL* *AMCVIMP*

!-----------------------------------------------------------------------

! -   ARGUMENTS D'ENTREE.
! -   INPUT ARGUMENTS.
!     -------------------

! KPOSI      : INDICE DE POSITIONNEMENT DANS LA LISTE DES "TASKS".
! KPOSI      : POSITION IN "TASKS" LIST.

!-----------------------------------------------------------------------
! NOTA:    LA DOCUMENTATION DES AUTRES VARIABLES EN ENTREE ET(OU) SORTIE
!              EST DANS LE CODE D'ACCVIMP.
! WARNING: THE ENGLISH VERSION OF VARIABLES' NAMES IS TO BE READ IN THE
!              "APLPAR" CODE.
!-----------------------------------------------------------------------

!     Externes.
!     ---------
!        CALL ATCVIMP (test d'initialisation des variables)
!        CALL ABOR1 (en cas de variable non initialisee)
!        CALL ACCVIMP (calcul des flux physiques)

!     Methode.
!     --------

!     Auteur.
!     -------
!        89-12, J.F. Geleyn.

!     Modifications.
!     --------------
!        92-04, mise en conformite avec les modifs de ACx - J.F. Geleyn.

!-----------------------------------------------------------------------


      USE YOMPHY   , ONLY : LTCVIMP

      IMPLICIT LOGICAL (L)


      REAL PALPH(KLON,KLEV),PAPHI(KLON,0:KLEV),PAPHIF(KLON,KLEV)
     &    ,PAPRS(KLON,0:KLEV),PAPRSF(KLON,KLEV),PCP(KLON,KLEV)
     &    ,PCVGQ(KLON,KLEV),PDELP(KLON,KLEV),PLNPR(KLON,KLEV)
     &    ,PQ(KLON,KLEV),PQW(KLON,KLEV),PR(KLON,KLEV),PRDELP(KLON,KLEV)
     &    ,PT(KLON,KLEV),PTW(KLON,KLEV),PU(KLON,KLEV),PV(KLON,KLEV)
     &    ,PQS(KLON),PTS(KLON),PDIFCQ(KLON,0:KLEV),PDIFCS(KLON,0:KLEV)
     &    ,PFPLCL(KLON,0:KLEV),PFPLCN(KLON,0:KLEV),PSTRCU(KLON,0:KLEV)
     &    ,PSTRCV(KLON,0:KLEV),PDIFTQ(KLON,0:KLEV),PDIFTS(KLON,0:KLEV)
      INTEGER KNLAB(KLON,KLEV),KNND(KLON)
      REAL ZDSE(KLON,KLEV),ZFORM(KLON,0:KLEV),ZFQSC(KLON,KLEV)
     &    ,ZFSSC(KLON,KLEV),ZFUSC(KLON,KLEV),ZFVSC(KLON,KLEV)
     &    ,ZIPOI(KLON,KLEV),ZLHE(KLON,KLEV),ZLHL(KLON,0:KLEV)
     &    ,ZLHN(KLON,0:KLEV),ZPOID(KLON,KLEV),ZQDN(KLON,KLEV)
     &    ,ZSDN(KLON,KLEV),ZSNP(KLON,0:KLEV),ZZLHP(KLON,0:KLEV)
     &    ,ZALF(KLON),ZALFP(KLON),ZALFS(KLON),ZCP(KLON),ZFMDQ(KLON)
     &    ,ZFMDS(KLON),ZFMDU(KLON),ZFMDV(KLON),ZHCMH(KLON)
     &    ,ZICVG(KLON),ZLB(KLON),ZLH(KLON),ZLHSB(KLON),ZLN(KLON)
     &    ,ZQB(KLON),ZQN(KLON),ZRBB(KLON),ZRBH(KLON),ZRVH(KLON)
     &    ,ZS1(KLON),ZS2(KLON),ZS3(KLON),ZS4(KLON),ZS5(KLON)
     &    ,ZS6(KLON),ZS7(KLON),ZS8(KLON),ZS9(KLON),ZS10(KLON)
     &    ,ZS11(KLON),ZTB(KLON),ZTN(KLON)

!     SUIVI DU FLUX D'ENTREES/SORTIES DE ACCVIMP SI LTCVIMP EST
!     POSITIONNEE A ( .T. ) ET KPOSI EGAL A UN.

!     FOLLOW-UP OF THE FLUX OF INPUT/OUTPUT OF ACCVIMP IF LTCVIMP IS
!     POSITIONED TO ( .T. ) AND KPOSI EQUAL TO ONE.

      IERR=1
      IF (LTCVIMP.AND.KPOSI.EQ.1) THEN
        CALL ATCVIMP ( IERR )
        IF ( IERR.EQ.1 ) CALL ABOR1 ('VAR. NON INIT. DANS ACCVIMP')
      ENDIF

!     ON EVITE TOUT NOUVEL APPEL DE LA ROUTINE TEST.

!     ONE AVOIDS ANY NEW CALL TO THE TEST ROUTINE.

      IF (KPOSI.EQ.1) THEN
        LTCVIMP=.FALSE.
      ENDIF

      CALL ACCVIMP ( KIDIA,KFDIA,KLON,KTDIA,KLEV,
     &              PALPH,PAPHI,PAPHIF,PAPRS,PAPRSF,PCP,PCVGQ,
     &               PDELP,PLNPR,PQ,PQW,PR,PRDELP,PT,PTW,PU,PV,
     &              PQS,PTS,
     &              PDIFCQ,PDIFCS,PFPLCL,PFPLCN,PSTRCU,PSTRCV,
     &               KNLAB,
     &              KNND,
     &              PDIFTQ,PDIFTS,
     &              ZDSE,ZFORM,ZFQSC,ZFSSC,ZFUSC,ZFVSC,
     &               ZIPOI,ZLHE,ZLHL,ZLHN,ZPOID,ZQDN,ZSDN,
     &               ZSNP,ZZLHP,
     &              ZALF,ZALFP,ZALFS,ZCP,ZFMDQ,ZFMDS,ZFMDU,
     &               ZFMDV,ZHCMH,ZICVG,ZLB,ZLH,ZLHSB,ZLN,
     &               ZQB,ZQN,ZRBB,ZRBH,ZRVH,ZS1,ZS2,ZS3,
     &               ZS4,ZS5,ZS6,ZS7,ZS8,ZS9,ZS10,ZS11,
     &               ZTB,ZTN )
      RETURN
      END SUBROUTINE AMCVIMP
