!-----------------------------------------------------------------------
SUBROUTINE AMPLUIE ( KIDIA,KFDIA,KLON,KTDIA,KLEV,KPOSI,&
!-----------------------------------------------------------------------
! - INPUT  2D .
                     &PAPRS,PDELP,PQ,PQW,PT,&
! - OUTPUT 2D .
                     &PFPLSL,PFPLSN)

!**** *AMPLUIE* - GESTION MEMOIRE POUR COMPATIBILITE AVEC FTN STANDARD.

!     Sujet.
!     ------
!     - ROUTINE TAMPON NON PORTABLE : GESTION DE LA MEMOIRE.
!       ALLOCATION DYNAMIQUE DES TABLEAUX LOCAUX DE ACPLUIE.
!     - NON-STANDARD-FORTRAN BUFFER-ROUTINE:
!       ACPLUIE LOCAL FIELDS DYNAMICAL ALLOCATION.

!**   Interface.
!     ----------
!        *CALL* *AMPLUIE*

!-----------------------------------------------------------------------

! -   ARGUMENTS D'ENTREE.
! -   INPUT ARGUMENTS.
!     -------------------

! KPOSI      : INDICE DE POSITIONNEMENT DANS LA LISTE DES "TASKS".
! KPOSI      : POSITION IN "TASKS" LIST.

!-----------------------------------------------------------------------
! NOTA:    LA DOCUMENTATION DES AUTRES VARIABLES EN ENTREE ET(OU) SORTIE
!              EST DANS LE CODE D'ACPLUIE.
! WARNING: THE ENGLISH VERSION OF VARIABLES' NAMES IS TO BE READ IN THE
!              "APLPAR" CODE.
!-----------------------------------------------------------------------

!     Externes.
!     ---------
!        CALL ATPLUIE (test d'initialisation des variables)
!        CALL ABOR1 (en cas de variable non initialisee)
!        CALL ACPLUIE (calcul des flux physiques)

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

USE YOMPHY   , ONLY : LTPLUIE


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KPOSI
INTEGER_M :: KTDIA




REAL_B :: PAPRS(KLON,0:KLEV),PDELP(KLON,KLEV),PQ(KLON,KLEV)&
    &,PQW(KLON,KLEV),PT(KLON,KLEV),PFPLSL(KLON,0:KLEV)&
    &,PFPLSN(KLON,0:KLEV)
REAL_B :: ZPOID(KLON,KLEV),ZDQ(KLON),ZFPTB(KLON),ZFPTH(KLON)&
    &,ZIPB(KLON),ZIPH(KLON),ZRME(KLON),ZRMI(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR


!     SUIVI DU FLUX D'ENTREES/SORTIES DE ACPLUIE SI LTPLUIE EST
!     POSITIONNEE A ( .T. ) ET KPOSI EGAL A UN.

!     FOLLOW-UP OF THE FLUX OF INPUT/OUTPUT OF ACPLUIE IF LTPLUIE IS
!     POSITIONED TO ( .T. ) AND KPOSI EQUAL TO ONE.

IERR=1
IF (LTPLUIE.AND.KPOSI == 1) THEN
  CALL ATPLUIE ( IERR )
  IF ( IERR == 1 ) CALL ABOR1 ('VAR. NON INIT. DANS ACPLUIE')
ENDIF

!     ON EVITE TOUT NOUVEL APPEL DE LA ROUTINE TEST.

!     ONE AVOIDS ANY NEW CALL TO THE TEST ROUTINE.

IF (KPOSI == 1) THEN
  LTPLUIE=.FALSE.
ENDIF

CALL ACPLUIE ( KIDIA,KFDIA,KLON,KTDIA,KLEV,&
              &PAPRS,PDELP,PQ,PQW,PT,&
              &PFPLSL,PFPLSN,&
              &ZPOID,&
              &ZDQ,ZFPTB,ZFPTH,ZIPB,ZIPH,ZRME,ZRMI )
RETURN
END SUBROUTINE AMPLUIE
