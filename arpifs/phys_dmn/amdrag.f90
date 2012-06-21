!-----------------------------------------------------------------------
SUBROUTINE AMDRAG ( KIDIA,KFDIA,KLON,KTDIA,KLEV,KPOSI,&
!-----------------------------------------------------------------------
! - INPUT  2D .
                    &PAPRS,PAPRSF,PDELP,PNBVNO,PRDELP,PU,PV,&
! - INPUT  1D .
                    &PGETRL,PGWDCS,PVRLAN,PVRLDI,&
! - OUTPUT 2D .
                    &PSTRDU,PSTRDV )

!**** *AMDRAG* - GESTION MEMOIRE POUR COMPATIBILITE AVEC FTN STANDARD.

!     Sujet.
!     ------
!     - ROUTINE TAMPON NON PORTABLE : GESTION DE LA MEMOIRE.
!       ALLOCATION DYNAMIQUE DES TABLEAUX LOCAUX DE ACDRAG.
!     - NON-STANDARD-FORTRAN BUFFER-ROUTINE:
!       ACDRAG LOCAL FIELDS DYNAMICAL ALLOCATION.

!**   Interface.
!     ----------
!        *CALL* *AMDRAG*

!-----------------------------------------------------------------------

! -   ARGUMENTS D'ENTREE.
! -   INPUT ARGUMENTS.
!     -------------------

! KPOSI      : INDICE DE POSITIONNEMENT DANS LA LISTE DES "TASKS".
! KPOSI      : POSITION IN "TASKS" LIST.

!-----------------------------------------------------------------------
! NOTA:    LA DOCUMENTATION DES AUTRES VARIABLES EN ENTREE ET(OU) SORTIE
!              EST DANS LE CODE D'ACDRAG.
! WARNING: THE ENGLISH VERSION OF VARIABLES' NAMES IS TO BE READ IN THE
!              "APLPAR" CODE.
!-----------------------------------------------------------------------

!     Externes.
!     ---------
!        CALL ATDRAG (test d'initialisation des variables)
!        CALL ABOR1 (en cas de variable non initialisee)
!        CALL ACDRAG (calcul des flux physiques)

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

USE YOMPHY   , ONLY : LTDRAG


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KPOSI
INTEGER_M :: KTDIA




REAL_B :: PAPRS(KLON,0:KLEV),PAPRSF(KLON,KLEV),PDELP(KLON,KLEV)&
    &,PNBVNO(KLON,0:KLEV),PRDELP(KLON,KLEV),PU(KLON,KLEV)&
    &,PV(KLON,KLEV),PGETRL(KLON),PGWDCS(KLON),PVRLAN(KLON)&
    &,PVRLDI(KLON),PSTRDU(KLON,0:KLEV),PSTRDV(KLON,0:KLEV)
REAL_B :: ZIPOI(KLON,KLEV),ZNFNO(KLON,0:KLEV),ZPOID(KLON,KLEV)&
    &,ZRAPP(KLON,0:KLEV),ZU(KLON,KLEV),ZV(KLON,KLEV)&
    &,ZWGHT(KLON,0:KLEV),ZDS1(KLON),ZDS2(KLON),ZFACS(KLON)&
    &,ZOBST(KLON),ZPR1(KLON),ZPR2(KLON),ZREF(KLON),ZSTM(KLON)&
    &,ZSTS(KLON),ZSTUS(KLON),ZSTVS(KLON),ZSUM(KLON)&
    &,ZSUMD(KLON),ZSUMF(KLON),ZSUMU(KLON),ZSUMV(KLON)&
    &,ZSUSR(KLON),ZTST1(KLON),ZTST2(KLON),ZUSR(KLON)&
    &,ZUSUR(KLON),ZVSUR(KLON),ZZAA(KLON),ZZBB(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR


!     SUIVI DU FLUX D'ENTREES/SORTIES DE ACDRAG SI LTDRAG EST
!     POSITIONNEE A ( .T. ) ET KPOSI EGAL A UN.

!     FOLLOW-UP OF THE FLUX OF INPUT/OUTPUT OF ACDRAG IF LTDRAG IS
!     POSITIONED TO ( .T. ) AND KPOSI EQUAL TO ONE.

IERR=1
IF (LTDRAG.AND.KPOSI == 1) THEN
  CALL ATDRAG ( IERR )
  IF ( IERR == 1 ) CALL ABOR1 ('VAR. NON INIT. DANS ACDRAG')
ENDIF

!     ON EVITE TOUT NOUVEL APPEL DE LA ROUTINE TEST.

!     ONE AVOIDS ANY NEW CALL TO THE TEST ROUTINE.

IF (KPOSI == 1) THEN
  LTDRAG=.FALSE.
ENDIF

CALL ACDRAG ( KIDIA,KFDIA,KLON,KTDIA,KLEV,&
             &PAPRS,PAPRSF,PDELP,PNBVNO,PRDELP,PU,PV,&
             &PGETRL,PGWDCS,PVRLAN,PVRLDI,&
             &PSTRDU,PSTRDV,&
             &ZIPOI,ZNFNO,ZPOID,ZRAPP,ZU,ZV,ZWGHT,&
             &ZDS1,ZDS2,ZFACS,ZOBST,ZPR1,ZPR2,ZREF,&
              &ZSTM,ZSTS,ZSTUS,ZSTVS,ZSUM,ZSUMD,ZSUMF,&
              &ZSUMU,ZSUMV,ZSUSR,ZTST1,ZTST2,ZUSR,&
              &ZUSUR,ZVSUR,ZZAA,ZZBB )
RETURN
END SUBROUTINE AMDRAG
