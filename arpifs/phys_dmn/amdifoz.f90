SUBROUTINE AMDIFOZ ( KIDIA,KFDIA,KLON,KTDIA,KLEV,KPOSI,&
!-----------------------------------------------------------------------
! - INPUT  2D .
                    &PAPRSF,PDELP,PFPLCL,PFPLSL,PFRSO,&
                    &PKTROV,POZONE,PRDELP,PT,PXTROV,&
! - INPUT  1D .
                    &PNEIJ,PGEMU,PIVEG,&
! - OUTPUT 2D .
                    &PDIFTO)


!**** *AMDIFOZ* - GESTION MEMOIRE POUR COMPATIBILITE AVEC FTN STANDARD.

!     Sujet.
!     ------
!     - ROUTINE TAMPON NON PORTABLE : GESTION DE LA MEMOIRE.
!       ALLOCATION DYNAMIQUE DES TABLEAUX LOCAUX DE ACDIFOZ.
!     - NON-STANDARD-FORTRAN BUFFER-ROUTINE:
!       ACDIFOZ LOCAL FIELDS DYNAMICAL ALLOCATION.

!**   Interface.
!     ----------
!        *CALL* *AMDIFOZ*

!-----------------------------------------------------------------------

! -   ARGUMENTS D'ENTREE.
! -   INPUT ARGUMENTS.
!     -------------------

! KPOSI      : INDICE DE POSITIONNEMENT DANS LA LISTE DES "TASKS".
! KPOSI      : POSITION IN "TASKS" LIST.

!-----------------------------------------------------------------------
! NOTA:    LA DOCUMENTATION DES AUTRES VARIABLES EN ENTREE ET(OU) SORTIE
!              EST DANS LE CODE D'ACDIFUS.
! WARNING: THE ENGLISH VERSION OF VARIABLES' NAMES IS TO BE READ IN THE
!              "APLPAR" CODE.
!-----------------------------------------------------------------------

!     Externes.
!     ---------
!        CALL ATDIFOZ (test d'initialisation des variables)
!        CALL ABOR1 (en cas de variable non initialisee)
!        CALL ACDIFOZ (calcul des flux physiques)

!     Methode.
!     --------

!     Auteur.
!     -------
!        95-11, P. Mercier.

!     Modifications.
!     --------------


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



!*
!     ------------------------------------------------------------------

REAL_B :: PAPRSF(KLON,KLEV)&
    &,PDELP(KLON,KLEV),PFPLCL(KLON,0:KLEV),PFPLSL(KLON,0:KLEV)&
    &,PFRSO(KLON,0:KLEV),PKTROV(KLON,0:KLEV),POZONE(KLON,KLEV)&
    &,PRDELP(KLON,KLEV),PT(KLON,KLEV),PXTROV(KLON,0:KLEV)&
    &,PNEIJ(KLON),PGEMU(KLON),PIVEG(KLON)&
    &,PDIFTO(KLON,0:KLEV)
REAL_B :: ZIPOI(KLON,KLEV),ZN1(KLON,KLEV),ZPOID(KLON,KLEV)&
    &,ZSUB1(KLON,KLEV),ZXTRO(KLON,0:KLEV)
REAL_B :: ZGDIFO(99,2,2,5),ZVD(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR



!     SUIVI DU FLUX D'ENTREES/SORTIES DE ACDIFOZ SI LTDIFOZ EST
!     POSITIONNEE A ( .T. ) ET KPOSI EGAL A UN.
!     PROVISOIREMENT ON UTILISE LA CLE LTOZONE A LA PLACE

!     FOLLOW-UP OF THE FLUX OF INPUT/OUTPUT OF ACDIFOZ IF LTDIFUS IS
!     POSITIONED TO ( .T. ) AND KPOSI EQUAL TO ONE.

IERR=1

IF (LTOZONE.AND.KPOSI == 1) THEN
  CALL ATDIFOZ ( IERR )
  IF ( IERR == 1 ) CALL ABOR1 ('VAR. NON INIT. DANS ACDIFOZ')
ENDIF

!     ON EVITE TOUT NOUVEL APPEL DE LA ROUTINE TEST.

!     ONE AVOIDS ANY NEW CALL TO THE TEST ROUTINE.

IF (KPOSI == 1) THEN
  LTOZONE=.FALSE.
ENDIF


CALL ACDIFOZ ( KIDIA,KFDIA,KLON,KTDIA,KLEV,&
              &PAPRSF,PDELP,PFPLCL,PFPLSL,PFRSO,&
              &PKTROV,POZONE,PRDELP,PT,PXTROV,&
              &PNEIJ,PGEMU,PIVEG,&
              &PDIFTO,&
              &ZIPOI,ZN1,ZPOID,ZSUB1,ZXTRO,ZGDIFO,ZVD)
RETURN
END SUBROUTINE AMDIFOZ


