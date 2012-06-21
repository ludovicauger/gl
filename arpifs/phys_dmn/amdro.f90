!-----------------------------------------------------------------------
SUBROUTINE AMDRO ( KIDIA,KFDIA,KLON,KTDIA,KLEV,KPOSI,&
!-----------------------------------------------------------------------
! - INPUT  2D .
                   &PFPLCL,PFPLCN,PFPLSL,PFPLSN,PFRSO,PFRTH,&
! - INPUT  1D .
                   &PFCHSP,PFCLL,PFCLN,PFCS,PFEVL,PFEVN,PITM,PSNS,&
                   &PTS,PWP,PWS,PCT,&
! - OUTPUT 1D .
                   &PFLWSP,PFONTE,PRUISP,PRUISS )

!**** *AMDRO* - GESTION MEMOIRE POUR COMPATIBILITE AVEC FTN STANDARD.

!     Sujet.
!     ------
!     - ROUTINE TAMPON NON PORTABLE : GESTION DE LA MEMOIRE.
!       ALLOCATION DYNAMIQUE DES TABLEAUX LOCAUX DE ACDRO.
!     - NON-STANDARD-FORTRAN BUFFER-ROUTINE:
!       ACDRO LOCAL FIELDS DYNAMICAL ALLOCATION.

!**   Interface.
!     ----------
!        *CALL* *AMDRO*

!-----------------------------------------------------------------------

! -   ARGUMENTS D'ENTREE.
! -   INPUT ARGUMENTS.
!     -------------------

! KPOSI      : INDICE DE POSITIONNEMENT DANS LA LISTE DES "TASKS".
! KPOSI      : POSITION IN "TASKS" LIST.

!-----------------------------------------------------------------------
! NOTA:    LA DOCUMENTATION DES AUTRES VARIABLES EN ENTREE ET(OU) SORTIE
!              EST DANS LE CODE D'ACDRO.
! WARNING: THE ENGLISH VERSION OF VARIABLES' NAMES IS TO BE READ IN THE
!              "APLPAR" CODE.
!-----------------------------------------------------------------------

!     Externes.
!     ---------
!        CALL ATDRO (test d'initialisation des variables)
!        CALL ABOR1 (en cas de variable non initialisee)
!        CALL ACDRO (calcul des flux physiques)

!     Methode.
!     --------

!     Auteur.
!     -------
!        89-12, J.F. Geleyn.

!     Modifications.
!     --------------
!     97-02, J.M. Piriou: soil inertia.

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMPHY   , ONLY : LTDRO


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KPOSI
INTEGER_M :: KTDIA




REAL_B :: PFPLCL(KLON,0:KLEV),PFPLCN(KLON,0:KLEV),PFPLSL(KLON,0:KLEV)&
    &,PFPLSN(KLON,0:KLEV),PFRSO(KLON,0:KLEV),PFRTH(KLON,0:KLEV)&
    &,PFCHSP(KLON),PFCLL(KLON),PFCLN(KLON),PFCS(KLON),PFEVL(KLON)&
    &,PFEVN(KLON),PITM(KLON),PSNS(KLON),PTS(KLON),PWP(KLON)&
    &,PWS(KLON),PFLWSP(KLON),PFONTE(KLON),PRUISP(KLON),PRUISS(KLON)&
    &,PCT(KLON)
REAL_B :: ZCSDT(KLON),ZITP(KLON),ZITS(KLON),ZWPMX(KLON),ZWSMX(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR


!     SUIVI DU FLUX D'ENTREES/SORTIES DE ACDRO SI LTDRO EST
!     POSITIONNEE A ( .T. ) ET KPOSI EGAL A UN.

!     FOLLOW-UP OF THE FLUX OF INPUT/OUTPUT OF ACDRO IF LTDRO IS
!     POSITIONED TO ( .T. ) AND KPOSI EQUAL TO ONE.

IERR=1
IF (LTDRO.AND.KPOSI == 1) THEN
  CALL ATDRO ( IERR )
  IF ( IERR == 1 ) CALL ABOR1 ('VAR. NON INIT. DANS ACDRO')
ENDIF

!     ON EVITE TOUT NOUVEL APPEL DE LA ROUTINE TEST.

!     ONE AVOIDS ANY NEW CALL TO THE TEST ROUTINE.

IF (KPOSI == 1) THEN
  LTDRO=.FALSE.
ENDIF

CALL ACDRO ( KIDIA,KFDIA,KLON,KTDIA,KLEV,&
            &PFPLCL,PFPLCN,PFPLSL,PFPLSN,PFRSO,PFRTH,&
            &PFCHSP,PFCLL,PFCLN,PFCS,PFEVL,PFEVN,PITM,PSNS,&
             &PTS,PWP,PWS,PCT,&
            &PFLWSP,PFONTE,PRUISP,PRUISS,&
            &ZCSDT,ZITP,ZITS,ZWPMX,ZWSMX )
RETURN
END SUBROUTINE AMDRO
