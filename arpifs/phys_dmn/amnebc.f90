!-----------------------------------------------------------------------
SUBROUTINE AMNEBC ( KIDIA,KFDIA,KLON,KTDIA,KLEV,KNEBH,KPOSI,&
!-----------------------------------------------------------------------
! - INPUT  2D .
                    &PFPLCL,PFPLCN,KNLAB,&
! - INPUT  1D .
                    &KNND,&
! - OUTPUT 1D .
                    &PNEBH)

!**** *AMNEBC* - GESTION MEMOIRE POUR COMPATIBILITE AVEC FTN STANDARD.

!     Sujet.
!     ------
!     - ROUTINE TAMPON NON PORTABLE : GESTION DE LA MEMOIRE.
!       ALLOCATION DYNAMIQUE DES TABLEAUX LOCAUX DE ACNEBC.
!     - NON-STANDARD-FORTRAN BUFFER-ROUTINE:
!       ACNEBC LOCAL FIELDS DYNAMICAL ALLOCATION.

!**   Interface.
!     ----------
!        *CALL* *AMNEBC*

!-----------------------------------------------------------------------

! -   ARGUMENTS D'ENTREE.
! -   INPUT ARGUMENTS.
!     -------------------

! KPOSI      : INDICE DE POSITIONNEMENT DANS LA LISTE DES "TASKS".
! KPOSI      : POSITION IN "TASKS" LIST.

!-----------------------------------------------------------------------
! NOTA:    LA DOCUMENTATION DES AUTRES VARIABLES EN ENTREE ET(OU) SORTIE
!              EST DANS LE CODE D'ACNEBC.
! WARNING: THE ENGLISH VERSION OF VARIABLES' NAMES IS TO BE READ IN THE
!              "APLPAR" CODE.
!-----------------------------------------------------------------------

!     Externes.
!     ---------
!        CALL ATNEBC (test d'initialisation des variables)
!        CALL ABOR1 (en cas de variable non initialisee)
!        CALL ACNEBC (calcul des flux physiques)

!     Methode.
!     --------

!     Auteur.
!     -------
!        91-06, M. Deque.

!     Modifications.
!     --------------

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMPHY   , ONLY : LTNEBC


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KNEBH
INTEGER_M :: KPOSI
INTEGER_M :: KTDIA




REAL_B :: PFPLCL(KLON,0:KLEV),PFPLCN(KLON,0:KLEV),PNEBH(KLON,KNEBH)
INTEGER_M :: KNLAB(KLON,KLEV),KNND(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR


!     SUIVI DU FLUX D'ENTREES/SORTIES DE ACNEBC SI LTNEBC EST
!     POSITIONNEE A ( .T. ) ET KPOSI EGAL A UN.

!     FOLLOW-UP OF THE FLUX OF INPUT/OUTPUT OF ACNEBC IF LTNEBC IS
!     POSITIONED TO ( .T. ) AND KPOSI EQUAL TO ONE.

IERR=1
IF (LTNEBC.AND.KPOSI == 1) THEN
  CALL ATNEBC ( IERR )
  IF ( IERR == 1 ) CALL ABOR1 ('VAR. NON INIT. DANS ACNEBC')
ENDIF

!     ON EVITE TOUT NOUVEL APPEL DE LA ROUTINE TEST.

!     ONE AVOIDS ANY NEW CALL TO THE TEST ROUTINE.

IF (KPOSI == 1) THEN
  LTNEBC=.FALSE.
ENDIF

CALL ACNEBC ( KIDIA,KFDIA,KLON,KTDIA,KLEV,KNEBH,&
             &PFPLCL,PFPLCN,KNLAB,&
             &KNND,&
             &PNEBH)
RETURN
END SUBROUTINE AMNEBC
