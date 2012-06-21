!-----------------------------------------------------------------------
SUBROUTINE AMTQSAT ( KIDIA,KFDIA,KLON,KTDIA,KLEV,KPOSI,&
!-----------------------------------------------------------------------
! - INPUT  2D .
                     &PAPRSF,PCP,PQ,PT,&
! - OUTPUT 2D .
                     &PLH,PLSCPE,PQSAT,PQW,PRH,PTW )

!**** *AMTQSAT* - GESTION MEMOIRE POUR COMPATIBILITE AVEC FTN STANDARD.

!     Sujet.
!     ------
!     - ROUTINE TAMPON NON PORTABLE : GESTION DE LA MEMOIRE.
!       ALLOCATION DYNAMIQUE DES TABLEAUX LOCAUX DE ACTQSAT.
!     - NON-STANDARD-FORTRAN BUFFER-ROUTINE:
!       ACTQSAT LOCAL FIELDS DYNAMICAL ALLOCATION.

!**   Interface.
!     ----------
!        *CALL* *AMTQSAT*

!-----------------------------------------------------------------------

! -   ARGUMENTS D'ENTREE.
! -   INPUT ARGUMENTS.
!     -------------------

! KPOSI      : INDICE DE POSITIONNEMENT DANS LA LISTE DES "TASKS".
! KPOSI      : POSITION IN "TASKS" LIST.

!-----------------------------------------------------------------------
! NOTA:    LA DOCUMENTATION DES AUTRES VARIABLES EN ENTREE ET(OU) SORTIE
!              EST DANS LE CODE D'ACTQSAT.
! WARNING: THE ENGLISH VERSION OF VARIABLES' NAMES IS TO BE READ IN THE
!              "APLPAR" CODE.
!-----------------------------------------------------------------------

!     Externes.
!     ---------
!        CALL ATTQSAT (test d'initialisation des variables)
!        CALL ABOR1 (en cas de variable non initialisee)
!        CALL ACTQSAT (calcul des flux physiques)

!     Methode.
!     --------

!     Auteur.
!     -------
!        89-12, J.F. Geleyn.

!     Modifications.
!     --------------
!        89-04, mise en conformite avec les modifs de ACx - J.F. Geleyn.

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMPHY   , ONLY : LTTQSAT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KPOSI
INTEGER_M :: KTDIA




REAL_B :: PAPRSF(KLON,KLEV),PCP(KLON,KLEV),PQ(KLON,KLEV),PT(KLON,KLEV)&
    &,PLH(KLON,KLEV),PLSCPE(KLON,KLEV),PQSAT(KLON,KLEV)&
    &,PQW(KLON,KLEV),PRH(KLON,KLEV),PTW(KLON,KLEV)
REAL_B :: ZCP(KLON),ZLH(KLON),ZQWI(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR


!     SUIVI DU FLUX D'ENTREES/SORTIES DE ACTQSAT SI LTTQSAT EST
!     POSITIONNEE A ( .T. ) ET KPOSI EGAL A UN.

!     FOLLOW-UP OF THE FLUX OF INPUT/OUTPUT OF ACTQSAT IF LTTQSAT IS
!     POSITIONED TO ( .T. ) AND KPOSI EQUAL TO ONE.

IERR=1
IF (LTTQSAT.AND.KPOSI == 1) THEN
  CALL ATTQSAT ( IERR )
  IF ( IERR == 1 ) CALL ABOR1 ('VAR. NON INIT. DANS ACTQSAT')
ENDIF

!     ON EVITE TOUT NOUVEL APPEL DE LA ROUTINE TEST.

!     ONE AVOIDS ANY NEW CALL TO THE TEST ROUTINE.

IF (KPOSI == 1) THEN
  LTTQSAT=.FALSE.
ENDIF

CALL ACTQSAT ( KIDIA,KFDIA,KLON,KTDIA,KLEV,&
              &PAPRSF,PCP,PQ,PT,&
              &PLH,PLSCPE,PQSAT,PQW,PRH,PTW,&
              &ZCP,ZLH,ZQWI )
RETURN
END SUBROUTINE AMTQSAT
