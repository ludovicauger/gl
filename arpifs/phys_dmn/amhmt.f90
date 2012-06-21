!-----------------------------------------------------------------------
SUBROUTINE AMHMT ( KIDIA,KFDIA,KLON,KTDIA,KLEV,KPOSI,&
!-----------------------------------------------------------------------
! - INPUT  2D .
                   &PAPHI,PAPHIF,PAPRS,PAPRSF,PCP,PQ,PR,PT,PU,PV,&
! - INPUT  1D .
                   &PDPHIT,PDPHIV,PGZ0F,PGZ0HF,PGZ0RLF,PHV,PITM,&
                   &PNEIJG,PNEIJV,PSNS,PTS,PVEG0,PWFC,PWS,&
! - INPUT  LOGIQUE .
                   &LDCLS,LDHMT,LDZ0H,&
! - OUTPUT 2D .
                   &PNBVNO,&
! - OUTPUT 1D .
                   &PCD,PCDN,PCDROV,PCH,PCHROV,PCPS,PDQSTS,PGWDCS,&
                   &PGZZ,PGZ0,PHQ,PHU,PNEIJ,PQCLS,PQS,PQSATS,&
                   &PRHCLS,PRS,PSTAB,PTCLS,PUCLS,PVCLS,PVEG,&
                   &PXDROV,PXHROV )

!**** *AMHMT* - GESTION MEMOIRE POUR COMPATIBILITE AVEC FTN STANDARD.

!     Sujet.
!     ------
!     - ROUTINE TAMPON NON PORTABLE : GESTION DE LA MEMOIRE.
!       ALLOCATION DYNAMIQUE DES TABLEAUX LOCAUX DE ACHMT.
!     - NON-STANDARD-FORTRAN BUFFER-ROUTINE:
!       ACHMT LOCAL FIELDS DYNAMICAL ALLOCATION.

!**   Interface.
!     ----------
!        *CALL* *AMHMT*

!-----------------------------------------------------------------------

! -   ARGUMENTS D'ENTREE.
! -   INPUT ARGUMENTS.
!     -------------------

! KPOSI      : INDICE DE POSITIONNEMENT DANS LA LISTE DES "TASKS".
! KPOSI      : POSITION IN "TASKS" LIST.

!-----------------------------------------------------------------------
! NOTA:    LA DOCUMENTATION DES AUTRES VARIABLES EN ENTREE ET(OU) SORTIE
!              EST DANS LE CODE D'ACHMT.
! WARNING: THE ENGLISH VERSION OF VARIABLES' NAMES IS TO BE READ IN THE
!              "APLPAR" CODE.
!-----------------------------------------------------------------------

!     Externes.
!     ---------
!        CALL ATHMT (test d'initialisation des variables)
!        CALL ABOR1 (en cas de variable non initialisee)
!        CALL ACHMT (calcul des flux physiques)

!     Methode.
!     --------

!     Auteur.
!     -------
!        89-12, J.F. Geleyn.

!     Modifications.
!     --------------
!        92-03, fusion de AMHMT/AMCLS/AMNTCLS - R. El Khatib.
!        92-04, mise en conformite avec les modifs de ACx - J.F. Geleyn.
!        92-02, soil/veg param. - H. Giordani, W. Maurel, P. Le Moigne.
!        94-11, Z0 thermique - P. Lacarrere.
!        95-01, calcul de la fraction de neige - H. Douville.
!        95-04, int. de l'anti-fibrillation Girard-Delage - J.F. Geleyn.

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMPHY   , ONLY : LTHMT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KPOSI
INTEGER_M :: KTDIA

!     DUMMY LOGICAL SCALARS
LOGICAL LDCLS
LOGICAL LDHMT
LOGICAL LDZ0H




REAL_B :: PAPHI(KLON,0:KLEV),PAPHIF(KLON,KLEV),PAPRS(KLON,0:KLEV)&
    &,PAPRSF(KLON,KLEV),PCP(KLON,KLEV),PQ(KLON,KLEV),PR(KLON,KLEV)&
    &,PT(KLON,KLEV),PU(KLON,KLEV),PV(KLON,KLEV),PDPHIT(KLON)&
    &,PDPHIV(KLON),PGZ0F(KLON),PGZ0HF(KLON),PGZ0RLF(KLON)&
    &,PHV(KLON),PITM(KLON),PNEIJG(KLON),PNEIJV(KLON)&
    &,PSNS(KLON),PTS(KLON),PVEG0(KLON),PWFC(KLON),PWS(KLON)&
    &,PNBVNO(KLON,0:KLEV),PCD(KLON),PCDN(KLON),PCDROV(KLON)&
    &,PCH(KLON),PCHROV(KLON),PCPS(KLON),PDQSTS(KLON),PGWDCS(KLON)&
    &,PGZZ(KLON),PGZ0(KLON),PHQ(KLON),PHU(KLON),PNEIJ(KLON)&
    &,PQCLS(KLON),PQS(KLON),PQSATS(KLON),PRHCLS(KLON),PRS(KLON)&
    &,PSTAB(KLON),PTCLS(KLON),PUCLS(KLON),PVCLS(KLON),PVEG(KLON)&
    &,PXDROV(KLON),PXHROV(KLON)
REAL_B :: ZCDNH(KLON),ZDELT(KLON),ZDPHI(KLON),ZESP(KLON)&
    &,ZRTI(KLON),ZSTA(KLON),ZU(KLON),ZWSMX(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR


!     SUIVI DU FLUX D'ENTREES/SORTIES DE ACHMT SI LTHMT EST
!     POSITIONNEE A ( .T. ) ET KPOSI EGAL A UN.

!     FOLLOW-UP OF THE FLUX OF INPUT/OUTPUT OF ACHMT IF LTHMT IS
!     POSITIONED TO ( .T. ) AND KPOSI EQUAL TO ONE.

IERR=1
IF (LTHMT.AND.KPOSI == 1) THEN
  CALL ATHMT ( IERR )
  IF ( IERR == 1 ) CALL ABOR1 ('VAR. NON INIT. DANS ACHMT')
ENDIF

!     ON EVITE TOUT NOUVEL APPEL DE LA ROUTINE TEST.

!     ONE AVOIDS ANY NEW CALL TO THE TEST ROUTINE.

IF (KPOSI == 1) THEN
  LTHMT=.FALSE.
ENDIF

CALL ACHMT ( KIDIA,KFDIA,KLON,KTDIA,KLEV,&
            &PAPHI,PAPHIF,PAPRS,PAPRSF,PCP,PQ,PR,PT,PU,PV,&
            &PDPHIT,PDPHIV,PGZ0F,PGZ0HF,PGZ0RLF,PHV,PITM,&
            &PNEIJG,PNEIJV,PSNS,PTS,PVEG0,PWFC,PWS,&
            &LDCLS,LDHMT,LDZ0H,&
            &PNBVNO,&
            &PCD,PCDN,PCDROV,PCH,PCHROV,PCPS,PDQSTS,PGWDCS,&
             &PGZZ,PGZ0,PHQ,PHU,PNEIJ,PQCLS,PQS,PQSATS,&
             &PRHCLS,PRS,PSTAB,PTCLS,PUCLS,PVCLS,PVEG,&
             &PXDROV,PXHROV,&
            &ZCDNH,ZDELT,ZDPHI,ZESP,ZRTI,ZSTA,ZU,&
             &ZWSMX )
RETURN
END SUBROUTINE AMHMT
