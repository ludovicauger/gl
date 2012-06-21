!-----------------------------------------------------------------------
SUBROUTINE AMCOEFK ( KIDIA,KFDIA,KLON,KTDIA,KLEV,KPOSI,&
!-----------------------------------------------------------------------
! - INPUT  2D .
                     &PAPHI,PAPHIF,PAPRS,PLSCPE,PQ,PQSAT,PR,PT,PU,&
                     &PV,&
! - INPUT  1D .
                     &PGZ0,&
! - OUTPUT 2D .
                     &PKTROV,PKUROV,PNBVNO,PXTROV,PXUROV )

!**** *AMCOEFK* - GESTION MEMOIRE POUR COMPATIBILITE AVEC FTN STANDARD.

!     Sujet.
!     ------
!     - ROUTINE TAMPON NON PORTABLE : GESTION DE LA MEMOIRE.
!       ALLOCATION DYNAMIQUE DES TABLEAUX LOCAUX DE ACCOEFK :
!     - NON-STANDARD-FORTRAN BUFFER-ROUTINE:
!       ACCOEFK LOCAL FIELDS DYNAMICAL ALLOCATION.

!**   Interface.
!     ----------
!        *CALL* *AMCOEFK*

!-----------------------------------------------------------------------

! -   ARGUMENTS D'ENTREE.
! -   INPUT ARGUMENTS.
!     -------------------

! KPOSI      : INDICE DE POSITIONNEMENT DANS LA LISTE DES "TASKS".
! KPOSI      : POSITION IN "TASKS" LIST.

!-----------------------------------------------------------------------
! NOTA:    LA DOCUMENTATION DES AUTRES VARIABLES EN ENTREE ET(OU) SORTIE
!              EST DANS LE CODE D'ACCOEFK.
! WARNING: THE ENGLISH VERSION OF VARIABLES' NAMES IS TO BE READ IN THE
!              "APLPAR" CODE.
!-----------------------------------------------------------------------

!     Externes.
!     ---------
!        CALL ATCOEFK (test d'initialisation des variables)
!        CALL ABOR1 (en cas de variable non initialisee)
!        CALL ACCOEFK (calcul des flux physiques)

!     Methode.
!     --------

!     Auteur.
!     -------
!        89-12, J.F. Geleyn.

!     Modifications.
!     --------------
!        95-04, int. de l'anti-fibrillation Girard-Delage - J.F. Geleyn.

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMPHY   , ONLY : LTCOEFK


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KPOSI
INTEGER_M :: KTDIA




REAL_B :: PAPHI(KLON,0:KLEV),PAPHIF(KLON,KLEV),PAPRS(KLON,0:KLEV)&
    &,PLSCPE(KLON,KLEV),PQ(KLON,KLEV),PQSAT(KLON,KLEV)&
    &,PR(KLON,KLEV),PT(KLON,KLEV),PU(KLON,KLEV),PV(KLON,KLEV)&
    &,PGZ0(KLON),PKTROV(KLON,0:KLEV),PKUROV(KLON,0:KLEV)&
    &,PNBVNO(KLON,0:KLEV),PXTROV(KLON,0:KLEV),PXUROV(KLON,0:KLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR


!     SUIVI DU FLUX D'ENTREES/SORTIES DE ACCOEFK SI LTCOEFK EST
!     POSITIONNEE A ( .T. ) ET KPOSI EGAL A UN.

IERR=1
IF (LTCOEFK.AND.KPOSI == 1) THEN
  CALL ATCOEFK ( IERR )
  IF ( IERR == 1 ) CALL ABOR1 ('VAR. NON INIT. DANS ACCOEFK')
ENDIF

!     ON EVITE TOUT NOUVEL APPEL DE LA ROUTINE TEST.

IF (KPOSI == 1) THEN
  LTCOEFK=.FALSE.
ENDIF

CALL ACCOEFK ( KIDIA,KFDIA,KLON,KTDIA,KLEV,&
              &PAPHI,PAPHIF,PAPRS,PLSCPE,PQ,PQSAT,PR,PT,PU,&
               &PV,&
              &PGZ0,&
              &PKTROV,PKUROV,PNBVNO,PXTROV,PXUROV )
RETURN
END SUBROUTINE AMCOEFK
