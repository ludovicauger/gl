!-----------------------------------------------------------------------
SUBROUTINE AMNEBT ( KIDIA,KFDIA,KLON,KTDIA,KLEV,KNEBH,KPOSI,&
!-----------------------------------------------------------------------
! - INPUT  2D .
                    &PAPHI,PAPHIF,PAPRSF,PCP,PLSCPE,PQ,PQSAT,PR,PT,&
                    &PVERVEL,&
! - INPUT  1D .
                    &PCPS,PNEBH,PTS,&
! - OUTPUT 2D .
                    &PNEB,PQICE,PQLI,&
! - OUTPUT 1D .
                    &PCLCC,PCLCH,PCLCL,PCLCM,PCLCT,&
! - CONSTANTES .
                    &PHUC,PHUC2)

!**** *AMNEBT* - GESTION MEMOIRE POUR COMPATIBILITE AVEC FTN STANDARD.

!     Sujet.
!     ------
!     - ROUTINE TAMPON NON PORTABLE : GESTION DE LA MEMOIRE.
!       ALLOCATION DYNAMIQUE DES TABLEAUX LOCAUX DE ACNEBT.
!     - NON-STANDARD-FORTRAN BUFFER-ROUTINE:
!       ACNEBT LOCAL FIELDS DYNAMICAL ALLOCATION.

!**   Interface.
!     ----------
!        *CALL* *AMNEBT*

!-----------------------------------------------------------------------

! -   ARGUMENTS D'ENTREE.
! -   INPUT ARGUMENTS.
!     -------------------

! KPOSI      : INDICE DE POSITIONNEMENT DANS LA LISTE DES "TASKS".
! KPOSI      : POSITION IN "TASKS" LIST.

!-----------------------------------------------------------------------
! NOTA:    LA DOCUMENTATION DES AUTRES VARIABLES EN ENTREE ET(OU) SORTIE
!              EST DANS LE CODE D'ACNEBT.
! WARNING: THE ENGLISH VERSION OF VARIABLES' NAMES IS TO BE READ IN THE
!              "APLPAR" CODE.
!-----------------------------------------------------------------------

!     Externes.
!     ---------
!        CALL ATNEBT (test d'initialisation des variables)
!        CALL ABOR1 (en cas de variable non initialisee)
!        CALL ACNEBT (calcul des flux physiques)

!     Methode.
!     --------

!     Auteur.
!     -------
!        91-06-15, M. Deque.

!     Modifications.
!     --------------
!        89-04, mise en conformite avec les modifs de ACx - J.F. Geleyn.
!        94-03, nebulosite de la convection peu profonde - M. Deque

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMPHY   , ONLY : LTNEBT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KNEBH
INTEGER_M :: KPOSI
INTEGER_M :: KTDIA




REAL_B :: PAPHI(KLON,0:KLEV),PAPHIF(KLON,KLEV),PAPRSF(KLON,KLEV)&
    &,PCP(KLON,KLEV),PLSCPE(KLON,KLEV),PNEBH(KLON,KNEBH)&
    &,PQ(KLON,KLEV),PQSAT(KLON,KLEV),PR(KLON,KLEV),PT(KLON,KLEV)&
    &,PVERVEL(KLON,KLEV),PCPS(KLON),PTS(KLON),PNEB(KLON,KLEV)&
    &,PQICE(KLON,KLEV),PQLI(KLON,KLEV),PCLCC(KLON),PCLCH(KLON)&
    &,PCLCL(KLON),PCLCM(KLON),PCLCT(KLON)
REAL_B :: PHUC(KLEV),PHUC2(KLEV)
REAL_B :: ZNCPP(KLON,KLEV),ZCNCP(KLON),ZINDN(KLON),ZSTAB(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR


!     SUIVI DU FLUX D'ENTREES/SORTIES DE ACNEBT SI LTNEBT EST
!     POSITIONNEE A ( .T. ) ET KPOSI EGAL A UN.

!     FOLLOW-UP OF THE FLUX OF INPUT/OUTPUT OF ACNEBT IF LTNEBT IS
!     POSITIONED TO ( .T. ) AND KPOSI EQUAL TO ONE.

IERR=1
IF (LTNEBT.AND.KPOSI == 1) THEN
  CALL ATNEBT ( IERR )
  IF ( IERR == 1 ) CALL ABOR1 ('VAR. NON INIT. DANS ACNEBT')
ENDIF

!     ON EVITE TOUT NOUVEL APPEL DE LA ROUTINE TEST.

!     ONE AVOIDS ANY NEW CALL TO THE TEST ROUTINE.

IF (KPOSI == 1) THEN
  LTNEBT=.FALSE.
ENDIF

CALL ACNEBT ( KIDIA,KFDIA,KLON,KTDIA,KLEV,KNEBH,&
             &PAPHI,PAPHIF,PAPRSF,PCP,PLSCPE,PQ,PQSAT,PR,PT,&
             &PVERVEL,&
             &PCPS,PNEBH,PTS,&
             &PNEB,PQICE,PQLI,&
             &PCLCC,PCLCH,PCLCL,PCLCM,PCLCT,&
             &PHUC,PHUC2,&
             &ZNCPP,&
             &ZCNCP,ZINDN,ZSTAB)
RETURN
END SUBROUTINE AMNEBT
