!-----------------------------------------------------------------------
SUBROUTINE AMSOL ( KIDIA,KFDIA,KLON,KPOSI,&
!-----------------------------------------------------------------------
! - INPUT  1D .
                   &PARG,PD2,PGZ0F,PGZ0RLF,PITM,PIVEG,&
                   &PRHONS,PSAB,PSNS,PTS,PVEG0,PWP,PWS,&
! - INPUT LOGIQUE
                   &LDHMT,&
! - OUTPUT 1D .
                   &PC1,PC2,PC3,PCG,PCN,PCT,PNEIJG,PNEIJV,&
                   &PWFC,PWPMX,PWSEQ,PWSMX,PWWILT )


!**** *AMSOL* - GESTION MEMOIRE POUR COMPATIBILITE AVEC FTN STANDARD.

!     Sujet.
!     ------
!     - ROUTINE TAMPON NON PORTABLE : GESTION DE LA MEMOIRE.
!       ALLOCATION DYNAMIQUE DES TABLEAUX LOCAUX DE ACSOL.
!     - NON-STANDARD-FORTRAN BUFFER-ROUTINE:
!       ACSOL LOCAL FIELDS DYNAMICAL ALLOCATION.

!**   Interface.
!     ----------
!        *CALL* *AMSOL*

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
!        CALL ATSOL (test d'initialisation des variables)
!        CALL ABOR1   (en cas de variable non initialisee)
!        CALL ACSOL (calcul des coefficients thermo-hydriques et des
!          teneurs en eau maxi des reservoirs profond et superficiel.
!          Cette routine calcule aussi les teneurs en eau a la capacite
!          aux champs et au point de fletrissement.)

!     Methode.
!     --------

!     Auteur.
!     -------
!        91-12, J. Noilhan.

!     Modifications.
!     --------------
!     D. Giard    94/10/07  PC2REF en sortie (pour l'analyse); nettoyage
!     M. Deque    94/11/14  PC3 en sortie
!     H. Douville 95/01/13  Calcul du coefficient thermique Cn
!     D. Giard    95/09/08  Ajout de PTS pour le calcul de C1
!     D. Giard    97/06/09  Suppression de PC2REF
!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMPHY   , ONLY : LTSOL


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLON
INTEGER_M :: KPOSI

!     DUMMY LOGICAL SCALARS
LOGICAL LDHMT




REAL_B :: PARG(KLON),PD2(KLON),PGZ0F(KLON),PGZ0RLF(KLON)&
    &,PITM(KLON),PIVEG(KLON),PRHONS(KLON),PSAB(KLON),PSNS(KLON)&
    &,PTS(KLON),PVEG0(KLON),PWP(KLON),PWS(KLON)&
    &,PC1(KLON),PC2(KLON),PC3(KLON),PCG(KLON),PCN(KLON),PCT(KLON)&
    &,PNEIJG(KLON),PNEIJV(KLON)&
    &,PWFC(KLON),PWPMX(KLON),PWSEQ(KLON),PWSMX(KLON),PWWILT(KLON)
REAL_B :: ZWSAT(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR



!     SUIVI DU FLUX D'ENTREES/SORTIES DE ACSOL SI LTSOL EST
!     POSITIONNEE A ( .T. ) ET KPOSI EGAL A UN.

!     FOLLOW-UP OF THE FLUX OF INPUT/OUTPUT OF ACCVIMP IF LTCVIMP IS
!     POSITIONED TO ( .T. ) AND KPOSI EQUAL TO ONE.

IERR=1
IF (LTSOL.AND.KPOSI == 1) THEN
  CALL ATSOL ( IERR )
  IF ( IERR == 1 ) CALL ABOR1 ('VAR. NON INIT. DANS ACSOL')
ENDIF

!     ON EVITE TOUT NOUVEL APPEL DE LA ROUTINE TEST.

!     ONE AVOIDS ANY NEW CALL TO THE TEST ROUTINE.

IF (KPOSI == 1) THEN
  LTSOL=.FALSE.
ENDIF

CALL ACSOL ( KIDIA,KFDIA,KLON,&
             &PARG,PD2,PGZ0F,PGZ0RLF,PITM,PIVEG,&
             &PRHONS,PSAB,PSNS,PTS,PVEG0,PWP,PWS,&
             &LDHMT,&
             &PC1,PC2,PC3,PCG,PCN,PCT,PNEIJG,PNEIJV,&
             &PWFC,PWPMX,PWSEQ,PWSMX,PWWILT,&
             &ZWSAT )

RETURN
END SUBROUTINE AMSOL
