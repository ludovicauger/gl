!-----------------------------------------------------------------------
SUBROUTINE AMDROV ( KIDIA,KFDIA,KLON,KTDIA,KLEV,KCSS,KPOSI,&
!-----------------------------------------------------------------------
! - INPUT  2D .
                   &PFPLCL,PFPLCN,PFPLSL,PFPLSN,PFRSO,PFRTH,&
! - INPUT  1D .
                   &PC1,PC2,PC3,PCN,PCT,PD2,PFEVV,PFTR,PVEG,PWFC,&
                   &PWPMX,PWL,PWLMX,PWSEQ,PWSMX,&
                   &PFCHSP,PFCLL,PFCLN,PFCS,PFEVL,PFEVN,PITM,PSNS,&
                   &PTP,PTS,PWP,PWS,&
! - OUTPUT 1D .
                   &PFLWSP,PFONTE,PRUISP,PRUISL,PRUISS )

!**** *AMDROV* - GESTION MEMOIRE POUR COMPATIBILITE AVEC FTN STANDARD.

!     Sujet.
!     ------
!     - ROUTINE TAMPON NON PORTABLE : GESTION DE LA MEMOIRE.
!       ALLOCATION DYNAMIQUE DES TABLEAUX LOCAUX DE ACDROV.
!     - NON-STANDARD-FORTRAN BUFFER-ROUTINE:
!       ACDROV LOCAL FIELDS DYNAMICAL ALLOCATION.

!**   Interface.
!     ----------
!        *CALL* *AMDROV*

!-----------------------------------------------------------------------

! -   ARGUMENTS D'ENTREE.
! -   INPUT ARGUMENTS.
!     -------------------

! KPOSI      : INDICE DE POSITIONNEMENT DANS LA LISTE DES "TASKS".
! KPOSI      : POSITION IN "TASKS" LIST.

!-----------------------------------------------------------------------
! NOTA:    LA DOCUMENTATION DES AUTRES VARIABLES EN ENTREE ET(OU) SORTIE
!              EST DANS LE CODE D'ACCVIMP.
! WARNING: THE ENGLISH VERSION OF VARIABLES' NAMES IS TO BE READ IN THE
!              "APLPAR" CODE.
!-----------------------------------------------------------------------

!     Externes.
!     ---------
!        CALL ATDROV (test d'initialisation des variables)
!        CALL ABOR1   (en cas de variable non initialisee)
!        CALL ACDROV  (calcul des flux physiques)

!     Methode.
!     --------

!     Auteur.
!     -------
!        91-12, J. Noilhan.

!     Modifications.
!     --------------
!        95-01, calcul du taux de fonte de la neige - H. Douville.

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMPHY   , ONLY : LTDROV


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KCSS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KPOSI
INTEGER_M :: KTDIA




REAL_B :: PFPLCL(KLON,0:KLEV),PFPLCN(KLON,0:KLEV),PFPLSL(KLON,0:KLEV)&
    &,PFPLSN(KLON,0:KLEV),PFRSO(KLON,0:KLEV),PFRTH(KLON,0:KLEV)&
    &,PFCHSP(KLON),PFCLL(KLON),PFCLN(KLON),PFCS(KLON),PFEVL(KLON)&
    &,PFEVN(KLON),PITM(KLON),PSNS(KLON),PTP(KLON,KCSS),PTS(KLON)&
    &,PWP(KLON),PWS(KLON)&
    &,PFLWSP(KLON),PFONTE(KLON),PRUISP(KLON),PRUISS(KLON)

REAL_B :: PC1(KLON),PC2(KLON),PCN(KLON),PCT(KLON)&
    &,PFEVV(KLON),PFTR(KLON)&
    &,PRUISL(KLON),PVEG(KLON),PWPMX(KLON),PWL(KLON),PWLMX(KLON)&
    &,PWSEQ(KLON),PWSMX(KLON)&
    &,PC3(KLON),PWFC(KLON),PD2(KLON)

REAL_B :: ZITS(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR


!     SUIVI DU FLUX D'ENTREES/SORTIES DE ACDROV SI LTDROV EST
!     POSITIONNEE A ( .T. ) ET KPOSI EGAL A UN.

!     FOLLOW-UP OF THE FLUX OF INPUT/OUTPUT OF ACCVIMP IF LTCVIMP IS
!     POSITIONED TO ( .T. ) AND KPOSI EQUAL TO ONE.

IERR=1
IF (LTDROV.AND.KPOSI == 1) THEN
  CALL ATDROV ( IERR )
  IF ( IERR == 1 ) CALL ABOR1 ('VAR. NON INIT. DANS ACDROV')
ENDIF

!     ON EVITE TOUT NOUVEL APPEL DE LA ROUTINE TEST.

!     ONE AVOIDS ANY NEW CALL TO THE TEST ROUTINE.

IF (KPOSI == 1) THEN
  LTDROV=.FALSE.
ENDIF

CALL ACDROV ( KIDIA,KFDIA,KLON,KTDIA,KLEV,KCSS,&
            &PFPLCL,PFPLCN,PFPLSL,PFPLSN,PFRSO,PFRTH,&
            &PC1,PC2,PC3,PCN,PCT,PD2,PFEVV,PFTR,PVEG,PWFC,&
            &PWPMX,PWL,PWLMX,PWSEQ,PWSMX,&
            &PFCHSP,PFCLL,PFCLN,PFCS,PFEVL,PFEVN,PITM,PSNS,&
            &PTP,PTS,PWP,PWS,&
            &PFLWSP,PFONTE,PRUISP,PRUISL,PRUISS,&
            &ZITS )
RETURN
END SUBROUTINE AMDROV
