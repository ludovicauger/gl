!-----------------------------------------------------------------------
      SUBROUTINE AMRANEB ( KIDIA,KFDIA,KLON,KTDIA,KLEV,KJN,KPOSI,
!-----------------------------------------------------------------------
! - INPUT  2D .
     &                     PAPRS,PAPRSF,PDELP,PNEB,PQ,PQCO2,PQICE,PQLI,
     &                     PQO3,PT,
! - INPUT  1D .
     &                     PALB,PEMIS,PMU0,PTS,
! - OUTPUT 2D .
     &                     PFRSO,PFRTH,
! - OUTPUT 1D .
     &                     PFRSODS,PFRSOPS,
! - CONSTANTES .
     &                     PDAER )

!**** *AMRANEB* - GESTION MEMOIRE POUR COMPATIBILITE AVEC FTN STANDARD.

!     Sujet.
!     ------
!     - ROUTINE TAMPON NON PORTABLE : GESTION DE LA MEMOIRE.
!       ALLOCATION DYNAMIQUE DES TABLEAUX LOCAUX DE ACRANEB.
!     - NON-STANDARD-FORTRAN BUFFER-ROUTINE:
!       ACRANEB LOCAL FIELDS DYNAMICAL ALLOCATION.

!**   Interface.
!     ----------
!        *CALL* *AMRANEB*

!-----------------------------------------------------------------------

! -   ARGUMENTS D'ENTREE.
! -   INPUT ARGUMENTS.
!     -------------------

! KPOSI      : INDICE DE POSITIONNEMENT DANS LA LISTE DES "TASKS".
! KPOSI      : POSITION IN "TASKS" LIST.

!-----------------------------------------------------------------------
! NOTA:    LA DOCUMENTATION DES AUTRES VARIABLES EN ENTREE ET(OU) SORTIE
!              EST DANS LE CODE D'ACRANEB.
! WARNING: THE ENGLISH VERSION OF VARIABLES' NAMES IS TO BE READ IN THE
!              "APLPAR" CODE.
!-----------------------------------------------------------------------

!     Externes.
!     ---------
!        CALL ATRANEB (test d'initialisation des variables)
!        CALL ABOR1 (en cas de variable non initialisee)
!        CALL ACRANEB (calcul des flux physiques)

!     Methode.
!     --------

!     Auteur.
!     -------
!        89-12, J.F. Geleyn.

!     Modifications.
!     --------------
!        89-04, mise en conformite avec les modifs de ACx - J.F. Geleyn.
!        92-05, ajout diagnostics - C. Dreveton.
!        94-01, nettoyage - M. Deque

!-----------------------------------------------------------------------


      USE YOMPHY   , ONLY : LTRANEB

      IMPLICIT LOGICAL (L)


      REAL PAPRS(KLON,0:KLEV),PAPRSF(KLON,KLEV),PDELP(KLON,KLEV)
     &    ,PNEB(KLON,KLEV),PQ(KLON,KLEV),PQCO2(KLON,KLEV)
     &    ,PQICE(KLON,KLEV),PQLI(KLON,KLEV),PQO3(KLON,0:KLEV)
     &    ,PT(KLON,KLEV),PALB(KLON),PEMIS(KLON),PMU0(KLON),PTS(KLON)
     &    ,PFRSO(KLON,0:KLEV),PFRTH(KLON,0:KLEV),PFRSODS(KLON)
     &    ,PFRSOPS(KLON)
      REAL PDAER(KLEV)
      REAL ZBB(KLON,0:KLEV),ZB1(KLON,KLEV),ZB2(KLON,KLEV)
     &    ,ZB3(KLON,KLEV),ZB4(KLON,KLEV),ZDEOS(KLON,KLEV)
     &    ,ZDEOT(KLON,KLEV),ZFDC(KLON,0:KLEV),ZFDN(KLON,0:KLEV)
     &    ,ZFMC(KLON,0:KLEV),ZFMN(KLON,0:KLEV),ZFPC(KLON,0:KLEV)
     &    ,ZFPN(KLON,0:KLEV),ZTU1(KLON,KLEV),ZTU2(KLON,KLEV)
     &    ,ZTU3(KLON,KLEV),ZTU4(KLON,KLEV),ZTU5(KLON,KLEV)
     &    ,ZTU6(KLON,KLEV),ZTU7(KLON,KLEV),ZTU8(KLON,KLEV)
     &    ,ZTU9(KLON,KLEV),ZUEOS(KLON,KLEV),ZUEOT(KLON,KLEV)
     &    ,ZZFDC(KLON,0:KLEV),ZZFDN(KLON,0:KLEV),ZZFMC(KLON,0:KLEV)
     &    ,ZZFMN(KLON,0:KLEV)
      REAL ZAL1(KLON),ZAL2(KLON),ZA1C(KLON),ZA1N(KLON),ZA2C(KLON)
     &    ,ZA2N(KLON),ZA3C(KLON),ZA3N(KLON),ZA4C(KLON),ZA4N(KLON)
     &    ,ZA5C(KLON),ZA5N(KLON),ZBE1(KLON),ZBE2(KLON),ZCTH(KLON)
     &    ,ZDE1(KLON),ZDE2(KLON),ZDM0I(KLON),ZEOS(KLON),ZEOSO(KLON)
     &    ,ZEOSS(KLON),ZEOT(KLON),ZEOTO(KLON),ZEOTS(KLON)
     &    ,ZFRB(KLON),ZFRS(KLON),ZGA1(KLON),ZGA2(KLON),ZMU0I(KLON)
     &    ,ZNMNB(KLON),ZNMNH(KLON),ZNMXB(KLON),ZNMXH(KLON)
     &    ,ZNSC(KLON),ZNSH(KLON),ZNSO(KLON),ZNSOR(KLON),ZNTC(KLON)
     &    ,ZNTH(KLON),ZNTO(KLON),ZRSC(KLON),ZRSH(KLON),ZRSO(KLON)
     &    ,ZRTC(KLON),ZRTH(KLON),ZRTO(KLON),ZTRB(KLON),ZTRS(KLON)
     &    ,ZUETS(KLON),ZUSA(KLON),ZUSI(KLON),ZUSN(KLON),ZZTRB(KLON)
     &    ,ZZTRS(KLON)
      INTEGER IFDIA(KJN),IIDIA(KJN)

!     SUIVI DU FLUX D'ENTREES/SORTIES DE ACRANEB SI LTRANEB EST
!     POSITIONNEE A ( .T. ) ET KPOSI EGAL A UN.

!     FOLLOW-UP OF THE FLUX OF INPUT/OUTPUT OF ACRANEB IF LTRANEB IS
!     POSITIONED TO ( .T. ) AND KPOSI EQUAL TO ONE.

      IERR=1
      IF (LTRANEB.AND.KPOSI.EQ.1) THEN
        CALL ATRANEB ( IERR )
        IF ( IERR.EQ.1 ) CALL ABOR1 ('VAR. NON INIT. DANS ACRANEB')
      ENDIF

!     ON EVITE TOUT NOUVEL APPEL DE LA ROUTINE TEST.

!     ONE AVOIDS ANY NEW CALL TO THE TEST ROUTINE.

      IF (KPOSI.EQ.1) THEN
        LTRANEB=.FALSE.
      ENDIF

      CALL ACRANEB ( KIDIA,KFDIA,KLON,KTDIA,KLEV,KJN,
     &              PAPRS,PAPRSF,PDELP,PNEB,PQ,PQCO2,PQICE,PQLI,
     &              PQO3,PT,
     &              PALB,PEMIS,PMU0,PTS,
     &              PFRSO,PFRTH,
     &              PFRSODS,PFRSOPS,
     &              PDAER,
     &              ZBB,ZB1,ZB2,ZB3,ZB4,ZDEOS,ZDEOT,ZFDC,
     &               ZFDN,ZFMC,ZFMN,ZFPC,ZFPN,ZTU1,ZTU2,
     &               ZTU3,ZTU4,ZTU5,ZTU6,ZTU7,ZTU8,ZTU9,
     &               ZUEOS,ZUEOT,ZZFDC,ZZFDN,ZZFMC,ZZFMN,
     &              ZAL1,ZAL2,ZA1C,ZA1N,ZA2C,ZA2N,ZA3C,
     &               ZA3N,ZA4C,ZA4N,ZA5C,ZA5N,ZBE1,ZBE2,
     &               ZCTH,ZDE1,ZDE2,ZDM0I,ZEOS,ZEOSO,ZEOSS,
     &               ZEOT,ZEOTO,ZEOTS,ZFRB,ZFRS,ZGA1,ZGA2,
     &               ZMU0I,ZNMNB,ZNMNH,ZNMXB,ZNMXH,ZNSC,
     &               ZNSH,ZNSO,ZNSOR,ZNTC,ZNTH,ZNTO,ZRSC,
     &               ZRSH,ZRSO,ZRTC,ZRTH,ZRTO,ZTRB,ZTRS,
     &               ZUETS,ZUSA,ZUSI,ZUSN,ZZTRB,ZZTRS,
     &               IFDIA,IIDIA )
      RETURN
      END SUBROUTINE AMRANEB
