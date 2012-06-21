!-----------------------------------------------------------------------
SUBROUTINE AMOZONE ( KIDIA,KFDIA,KLON,KTDIA,KLEV,KVCLIS,KPOSI,&
!-----------------------------------------------------------------------
! - INPUT  2D .
                    &PAPRS,PAPRSF,PDELP,PKOZO,POZONE,PT,&
! - INPUT  1D .
! - OUTPUT 2D .
                    &PFCHOZ )

!**** *AMOZONE* - GESTION MEMOIRE POUR COMPATIBILITE AVEC FTN STANDARD.

!     Sujet.
!     ------
!     - ROUTINE TAMPON NON PORTABLE : GESTION DE LA MEMOIRE.
!       ALLOCATION DYNAMIQUE DES TABLEAUX LOCAUX DE ACOZONE.
!     - NON-STANDARD-FORTRAN BUFFER-ROUTINE:
!       ACOZONE LOCAL FIELDS DYNAMICAL ALLOCATION.

!**   Interface.
!     ----------
!        *CALL* *AMOZONE*

!-----------------------------------------------------------------------

! -   ARGUMENTS D'ENTREE.
! -   INPUT ARGUMENTS.
!     -------------------

! KPOSI      : INDICE DE POSITIONNEMENT DANS LA LISTE DES "TASKS".
! KPOSI      : POSITION IN "TASKS" LIST.

!-----------------------------------------------------------------------
! NOTA:    LA DOCUMENTATION DES AUTRES VARIABLES EN ENTREE ET(OU) SORTIE
!              EST DANS LE CODE D'ACOZONE.
! WARNING: THE ENGLISH VERSION OF VARIABLES' NAMES IS TO BE READ IN THE
!              "APLPAR" CODE.
!-----------------------------------------------------------------------

!     Externes.
!     ---------
!        CALL ATOZONE (test d'initialisation des variables)
!        CALL ABOR1   (en cas de variable non initialisee)
!        CALL ACOZONE  (calcul des flux physiques)

!     Methode.
!     --------

!     Auteur.
!     -------
!        91-06, A. Lasserre-Bigorry

!     Modifications.
!     --------------
!        91-11-21 : Michel Deque, mise a la norme.

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMPHY   , ONLY : LTOZONE


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KPOSI
INTEGER_M :: KTDIA
INTEGER_M :: KVCLIS




REAL_B :: POZONE(KLON,KLEV),PAPRS(KLON,0:KLEV),PAPRSF(KLON,KLEV)&
    &,PT(KLON,KLEV),PDELP(KLON,KLEV)&
    &,PFCHOZ(KLON,0:KLEV),PKOZO(KLON,KLEV,KVCLIS)
REAL_B :: ZCOLO3(KLON,KLEV),ZANEX(KLON,KLEV)&
    &,ZDELPI(KLON,KLEV),ZDELPS(KLON,KLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR


!     SUIVI DU FLUX D'ENTREES/SORTIES DE ACOZONE SI LTOZONE EST
!     POSITIONNEE A ( .T. ) ET KPOSI EGAL A UN.

!     FOLLOW-UP OF THE FLUX OF INPUT/OUTPUT OF ACOZONE IF LTOZONE IS
!     POSITIONED TO ( .T. ) AND KPOSI EQUAL TO ONE.

IERR=1
IF (LTOZONE.AND.KPOSI == 1) THEN
  CALL ATOZONE ( IERR )
  IF ( IERR == 1 ) CALL ABOR1 ('VAR. NON INIT. DANS ATOZONE')
ENDIF

!     ON EVITE TOUT NOUVEL APPEL DE LA ROUTINE TEST.

!     ONE AVOIDS ANY NEW CALL TO THE TEST ROUTINE.

IF (KPOSI == 1) THEN
  LTOZONE=.FALSE.
ENDIF

CALL ACOZONE ( KIDIA,KFDIA,KLON,KTDIA,KLEV,KVCLIS,&
               &PAPRS,PAPRSF,PDELP,PKOZO,POZONE,PT,&
               &PFCHOZ,&
               &ZANEX,ZCOLO3,ZDELPI,ZDELPS)
RETURN
END SUBROUTINE AMOZONE
