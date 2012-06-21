!-----------------------------------------------------------------------
SUBROUTINE AMDRAC ( KIDIA,KFDIA,KLON,KTDIA,KLEV,KNEBH,KPOSI,&
!-----------------------------------------------------------------------
! - INPUT  2D .
                   &PAPRS,PDELP,PNBVNO,PRDELP,PU,PV,&
! - INPUT  1D .
                   &PFPLCL,PFPLCN,PNEBH,&
! - INPUT-OUTPUT 2D .
                   &PSTRCU,PSTRCV)

!**** *AMDRAC* - GESTION MEMOIRE POUR COMPATIBILITE AVEC FTN STANDARD.

!     Sujet.
!     ------
!     - ROUTINE TAMPON NON PORTABLE : GESTION DE LA MEMOIRE.
!       ALLOCATION DYNAMIQUE DES TABLEAUX LOCAUX DE ACDRAC.
!     - NON-STANDARD-FORTRAN BUFFER-ROUTINE:
!       ACDRAC LOCAL FIELDS DYNAMICAL ALLOCATION.

!**   Interface.
!     ----------
!        *CALL* *AMDRAC*

!-----------------------------------------------------------------------

! -   ARGUMENTS D'ENTREE.
! -   INPUT ARGUMENTS.
!     -------------------

! KPOSI      : INDICE DE POSITIONNEMENT DANS LA LISTE DES "TASKS".
! KPOSI      : POSITION IN "TASKS" LIST.

!-----------------------------------------------------------------------
! NOTA:    LA DOCUMENTATION DES AUTRES VARIABLES EN ENTREE ET(OU) SORTIE
!              EST DANS LE CODE D'ACDRAC.
! WARNING: THE ENGLISH VERSION OF VARIABLES' NAMES IS TO BE READ IN THE
!              "APLPAR" CODE.
!-----------------------------------------------------------------------

!     Externes.
!     ---------
!        CALL ATDRAC (test d'initialisation des variables)
!        CALL ABOR1 (en cas de variable non initialisee)
!        CALL ACDRAC (calcul des flux physiques)

!     Methode.
!     --------

!     Auteur.
!     -------
!        93-11, D. Cariolle

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMPHY   , ONLY : LTDRAC


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KNEBH
INTEGER_M :: KPOSI
INTEGER_M :: KTDIA




REAL_B :: PAPRS(KLON,0:KLEV),PDELP(KLON,KLEV)&
    &,PNBVNO(KLON,0:KLEV),PRDELP(KLON,KLEV),PU(KLON,KLEV)&
    &,PV(KLON,KLEV)&
    &,PSTRCU(KLON,0:KLEV),PSTRCV(KLON,0:KLEV)&
    &,PFPLCL(KLON,0:KLEV),PFPLCN(KLON,0:KLEV),PNEBH(KLON,KNEBH)
INTEGER_M :: IUPC(KLON), IDWC(KLON)
REAL_B :: ZIPOI(KLON,KLEV)&
    &,ZRAPP(KLON,0:KLEV)&
    &,ZSTRCU(KLON,0:KLEV),ZSTRCV(KLON,0:KLEV)&
    &,ZFACS(KLON),ZSTUS(KLON),ZSTVS(KLON),ZUS(KLON)
REAL_B :: ZCU(KLON),ZCV(KLON),ZUSO(KLON),ZVSO(KLON),ZNSO(KLON)&
    &,ZUBA(KLON),ZVBA(KLON),ZGWC(KLON),ZPSO(KLON),ZPBA(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR


!     SUIVI DU FLUX D'ENTREES/SORTIES DE ACDRAC SI LTDRAC EST
!     POSITIONNEE A ( .T. ) ET KPOSI EGAL A UN.

!     FOLLOW-UP OF THE FLUX OF INPUT/OUTPUT OF ACDRAC IF LTDRAC IS
!     POSITIONED TO ( .T. ) AND KPOSI EQUAL TO ONE.

IERR=1
IF (LTDRAC.AND.KPOSI == 1) THEN
  CALL ATDRAC ( IERR )
  IF ( IERR == 1 ) CALL ABOR1 ('VAR. NON INIT. DANS ACDRAC')
ENDIF

!     ON EVITE TOUT NOUVEL APPEL DE LA ROUTINE TEST.

!     ONE AVOIDS ANY NEW CALL TO THE TEST ROUTINE.

IF (KPOSI == 1) THEN
  LTDRAC=.FALSE.
ENDIF

CALL ACDRAC ( KIDIA,KFDIA,KLON,KTDIA,KLEV,KNEBH,&
             &PAPRS,PDELP,PNBVNO,PRDELP,PU,PV,&
             &PFPLCL,PFPLCN,PNEBH,&
             &PSTRCU,PSTRCV,&
             &ZIPOI,ZRAPP,&
             &ZSTRCU,ZSTRCV,&
             &IUPC,IDWC,&
             &ZCU,ZCV,ZFACS,ZGWC,ZNSO,ZPBA,ZPSO,&
             &ZSTUS,ZSTVS,ZUBA,ZUS,ZUSO,ZVBA,ZVSO)
RETURN
END SUBROUTINE AMDRAC
