!-----------------------------------------------------------------------
SUBROUTINE AMSUP ( KIDIA,KFDIA,KLON,KTDIA,KLEV,KPOSI,&
!-----------------------------------------------------------------------
! - INPUT  2D .
                   &PALPH,PAPHI,PAPHIF,PAPRS,PAPRSF,PCP,PCVGQ,&
                   &PDELP,PLNPR,PQ,PQW,PR,PRDELP,PT,&
                   &PTW,PU,PV,&
! - INPUT  1D .
                   &PQS,PTS,&
! - OUTPUT 2D .
                   &PDIFCQ,PDIFCS,&
                   &PFPLCL,PFPLCN,PFPLSL,PFPLSN,PSTRCU,PSTRCV,&
                   &KNLAB,&
! - OUTPUT 1D .
                   &KNND )
! - INPUT/OUTPUT 2D .

!**** *AMSUP  * - GESTION MEMOIRE POUR COMPATIBILITE AVEC FTN STANDARD.

!     Sujet.
!     ------
!     - ROUTINE TAMPON NON PORTABLE : GESTION DE LA MEMOIRE.
!       ALLOCATION DYNAMIQUE DES TABLEAUX LOCAUX DE ACSUP.
!     - NON-STANDARD-FORTRAN BUFFER-ROUTINE:
!       ACSUP LOCAL FIELDS DYNAMICAL ALLOCATION.

!**   Interface.
!     ----------
!        *CALL* *AMSUP  *

!-----------------------------------------------------------------------

! -   ARGUMENTS D'ENTREE.
! -   INPUT ARGUMENTS.
!     -------------------

! KPOSI      : INDICE DE POSITIONNEMENT DANS LA LISTE DES "TASKS".
! KPOSI      : POSITION IN "TASKS" LIST.

!-----------------------------------------------------------------------
! NOTA:    LA DOCUMENTATION DES AUTRES VARIABLES EN ENTREE ET(OU) SORTIE
!              EST DANS LE CODE D'ACSUP.
! WARNING: THE ENGLISH VERSION OF VARIABLES' NAMES IS TO BE READ IN THE
!              "APLPAR" CODE.
!-----------------------------------------------------------------------

!     Externes.
!     ---------
!        CALL ATSUP (test d'initialisation des variables)
!        CALL ABOR1 (en cas de variable non initialisee)
!        CALL ACSUP (calcul des flux physiques)

!     Methode.
!     --------

!     Auteur.
!     -------
!        93-26, J.M. Piriou.

!     Modifications.
!     --------------

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMPHY   , ONLY : LTSUP


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KPOSI
INTEGER_M :: KTDIA




REAL_B :: PALPH(KLON,KLEV),PAPHI(KLON,0:KLEV),PAPHIF(KLON,KLEV)&
    &,PAPRS(KLON,0:KLEV),PAPRSF(KLON,KLEV),PCP(KLON,KLEV)&
    &,PCVGQ(KLON,KLEV),PDELP(KLON,KLEV)&
    &,PLNPR(KLON,KLEV),PQ(KLON,KLEV)&
    &,PQW(KLON,KLEV),PR(KLON,KLEV),PRDELP(KLON,KLEV),PT(KLON,KLEV)&
    &,PTW(KLON,KLEV),PU(KLON,KLEV),PV(KLON,KLEV),PQS(KLON)&
    &,PTS(KLON),PDIFCQ(KLON,0:KLEV),PDIFCS(KLON,0:KLEV)&
    &,PFPLCL(KLON,0:KLEV),PFPLCN(KLON,0:KLEV)&
    &,PFPLSL(KLON,0:KLEV),PFPLSN(KLON,0:KLEV)&
    &,PSTRCU(KLON,0:KLEV),PSTRCV(KLON,0:KLEV)
INTEGER_M :: KNLAB(KLON,KLEV),KNND(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR


!     SUIVI DU FLUX D'ENTREES/SORTIES DE ACSUP SI LTSUP EST
!     POSITIONNEE A ( .T. ) ET KPOSI EGAL A UN.

!     FOLLOW-UP OF THE FLUX OF INPUT/OUTPUT OF ACSUP IF LTSUP IS
!     POSITIONED TO ( .T. ) AND KPOSI EQUAL TO ONE.

IERR=1
IF (LTSUP.AND.KPOSI == 1) THEN
  CALL ATSUP ( IERR )
  IF ( IERR == 1 ) CALL ABOR1 ('VAR. NON INIT. DANS ACSUP')
ENDIF

!     ON EVITE TOUT NOUVEL APPEL DE LA ROUTINE TEST.

!     ONE AVOIDS ANY NEW CALL TO THE TEST ROUTINE.

IF (KPOSI == 1) THEN
  LTSUP=.FALSE.
ENDIF

!     CALL ACSUP ( KIDIA,KFDIA,KLON,KTDIA,KLEV,KPOSI,
!    *                   PALPH,PAPHI,PAPHIF,PAPRS,PAPRSF,PCP,PCVGQ,
!    *                   PDELP,PLNPR,PQ,PQW,PR,PRDELP,PT,
!    *                   PTW,PU,PV,
!    *                   PQS,PTS,
!    *                   PDIFCQ,PDIFCS,
!    *                   PFPLCL,PFPLCN,PFPLSL,PFPLSN,PSTRCU,PSTRCV,
!    *                   KNLAB,
!    *                   KNND )

RETURN
END SUBROUTINE AMSUP
