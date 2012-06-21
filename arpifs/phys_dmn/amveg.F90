!-----------------------------------------------------------------------
SUBROUTINE AMVEG ( KIDIA,KFDIA,KLON,KLEV,KPOSI,&
!-----------------------------------------------------------------------
! - INPUT  2D .
                   &PFRSO,PQ,PQSAT,PT,&
! - INPUT  1D
                   &PD2,PITM,PIVEG,PLAI,PNEIJ,PVEG,PRSMIN,&
                   &PCHROV,PGWDCS,PWFC,PWL,PWWILT,PWP,PQSATS,&
! - OUTPUT 1D .
                   &PHQ,PHTR,PHU,PHV,PWLMX )


!**** *AMVEG* - GESTION MEMOIRE POUR COMPATIBILITE AVEC FTN STANDARD.

!     Sujet.
!     ------
!     - ROUTINE TAMPON NON PORTABLE : GESTION DE LA MEMOIRE.
!       ALLOCATION DYNAMIQUE DES TABLEAUX LOCAUX DE ACVEG.
!     - NON-STANDARD-FORTRAN BUFFER-ROUTINE:
!       ACVEG LOCAL FIELDS DYNAMICAL ALLOCATION.

!**   Interface.
!     ----------
!        *CALL* *AMVEG*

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
!        CALL ATVEG (test d'initialisation des variables)
!        CALL ABOR1   (en cas de variable non initialisee)
!        CALL ACVEG  (CALCUL DES RESISTANCES HV ET HTR NECESSAIRES AU CA
!                     des flux d'evapotranspiration et de transpiration.
!                     CETTE ROUTINE CALCULE AUSSI LE CONTENU EN EAU MAXI
!                     WLMX du reservoir d'interception )

!     Methode.
!     --------

!     Auteur.
!     -------
!        91-12, H. Giordani.

!     Modifications.
!     --------------

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMPHY   , ONLY : LTVEG


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KPOSI




REAL_B :: PFRSO(KLON,0:KLEV)&
    &,PQ(KLON,KLEV),PQSAT(KLON,KLEV),PT(KLON,KLEV)&
    &,PD2(KLON),PITM(KLON),PIVEG(KLON),PLAI(KLON),PNEIJ(KLON)&
    &,PVEG(KLON),PRSMIN(KLON),PCHROV(KLON),PGWDCS(KLON)&
    &,PWFC(KLON),PWL(KLON),PWWILT(KLON),PWP(KLON),PQSATS(KLON)&
    &,PHQ(KLON),PHTR(KLON),PHU(KLON),PHV(KLON),PWLMX(KLON)
REAL_B :: ZDELTA(KLON),ZRSTO(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR



!     SUIVI DU FLUX D'ENTREES/SORTIES DE ACSOL SI LTVEG EST
!     POSITIONNEE A ( .T. ) ET KPOSI EGAL A UN.

!     FOLLOW-UP OF THE FLUX OF INPUT/OUTPUT OF ACCVIMP IF LTCVIMP IS
!     POSITIONED TO ( .T. ) AND KPOSI EQUAL TO ONE.

IERR=1
IF (LTVEG.AND.KPOSI == 1) THEN
  CALL ATVEG ( IERR )
  IF ( IERR == 1 ) CALL ABOR1 ('VAR. NON INIT. DANS ACVEG')
ENDIF

!     ON EVITE TOUT NOUVEL APPEL DE LA ROUTINE TEST.

!     ONE AVOIDS ANY NEW CALL TO THE TEST ROUTINE.

IF (KPOSI == 1) THEN
  LTVEG=.FALSE.
ENDIF

CALL ACVEG ( KIDIA,KFDIA,KLON,KLEV,&
             &PFRSO,PQ,PQSAT,PT,&
             &PD2,PITM,PIVEG,PLAI,PNEIJ,PVEG,PRSMIN,&
             &PCHROV,PGWDCS,PWFC,PWL,PWWILT,PWP,PQSATS,&
             &PHQ,PHTR,PHU,PHV,PWLMX,&
             &ZDELTA,ZRSTO )

RETURN

END SUBROUTINE AMVEG
