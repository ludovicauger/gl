!-----------------------------------------------------------------------
SUBROUTINE AMPLUIS ( KIDIA,KFDIA,KLON,KTDIA,KLEV,KPOSI,&
!-----------------------------------------------------------------------
! - INPUT  2D .
                     &PAPRSF,PDELP,PNEBS,PQ,PQLIS,PQW,PR,PT,&
! - OUTPUT 2D .
                     &PFPLSL,PFPLSN )

!**** *AMPLUIS* - GESTION MEMOIRE POUR COMPATIBILITE AVEC FTN STANDARD.

!     Sujet.
!     ------
!     - ROUTINE TAMPON NON PORTABLE : GESTION DE LA MEMOIRE.
!       ALLOCATION DYNAMIQUE DES TABLEAUX LOCAUX DE ACPLUIS.
!     - NON-STANDARD-FORTRAN BUFFER-ROUTINE:
!       ACPLUIS LOCAL FIELDS DYNAMICAL ALLOCATION.

!**   Interface.
!     ----------
!        *CALL* *AMPLUIS*

!-----------------------------------------------------------------------

! -   ARGUMENTS D'ENTREE.
! -   INPUT ARGUMENTS.
!     -------------------

! KPOSI      : INDICE DE POSITIONNEMENT DANS LA LISTE DES "TASKS".
! KPOSI      : POSITION IN "TASKS" LIST.

!-----------------------------------------------------------------------
! NOTA:    LA DOCUMENTATION DES AUTRES VARIABLES EN ENTREE ET(OU) SORTIE
!              EST DANS LE CODE D'ACPLUIS.
! WARNING: THE ENGLISH VERSION OF VARIABLES' NAMES IS TO BE READ IN THE
!              "APLPAR" CODE.
!-----------------------------------------------------------------------

!     Externes.
!     ---------
!        CALL ATPLUIS (test d'initialisation des variables)
!        CALL ABOR1   (en cas de variable non initialisee)
!        CALL ACPLUIS  (calcul des flux physiques)

!     Methode.
!     --------

!     Auteur.
!     -------
!        92-01-23, Christian CASTEJON et Elisabeth GERARD.

!     Modifications.
!     --------------

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMPHY   , ONLY : LTPLUIS


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KPOSI
INTEGER_M :: KTDIA




REAL_B :: PAPRSF(KLON,KLEV),PDELP(KLON,KLEV),PNEBS(KLON,KLEV)&
    &,PQ(KLON,KLEV),PQLIS(KLON,KLEV),PQW(KLON,KLEV)&
    &,PR(KLON,KLEV),PT(KLON,KLEV)&
    &,PFPLSL(KLON,0:KLEV),PFPLSN(KLON,0:KLEV)
REAL_B :: ZNEIGE(KLON),ZPLH(KLON),ZRME(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR


!     SUIVI DU FLUX D'ENTREES/SORTIES DE ACPLUIS SI LTPLUIS EST
!     POSITIONNEE A ( .T. ) ET KPOSI EGAL A UN.

!     FOLLOW-UP OF THE FLUX OF INPUT/OUTPUT OF ACPLUIS IF LTCVIMP IS
!     POSITIONED TO ( .T. ) AND KPOSI EQUAL TO ONE.


IERR=1
IF (LTPLUIS.AND.KPOSI == 1) THEN
  CALL ATPLUIS ( IERR )
  IF ( IERR == 1 ) CALL ABOR1 ('VAR. NON INIT. DANS ACPLUIS')
ENDIF

!     ON EVITE TOUT NOUVEL APPEL DE LA ROUTINE TEST.

!     ONE AVOIDS ANY NEW CALL TO THE TEST ROUTINE.

IF (KPOSI == 1) THEN
  LTPLUIS=.FALSE.
ENDIF

CALL ACPLUIS ( KIDIA,KFDIA,KLON,KTDIA,KLEV,&
              &PAPRSF,PDELP,PNEBS,PQ,PQLIS,PQW,PR,PT,&
              &PFPLSL,PFPLSN,&
              &ZNEIGE,ZPLH,ZRME )
RETURN
END SUBROUTINE AMPLUIS
