SUBROUTINE CARCFO
!-----------------------------------------------------------------------
!   CARCFO : Mise a jour finale des observations a l'issue de CANARI
!   ------
!   auteur : Ph.Caille  01/92 
!-----------------------------------------------------------------------
!  Sequence d'appel     : CALL CARCFO
!  ----------------
!  Sous-programme amont : CANARI
!  --------------------
!  Modifications        : Ph. Caille  08/96  passage du cmafoc au cmafoc
!  -------------          D. Paradis  11/97  retrait du halo si LMESSP=T
!                         F.Taillefer 12/00  passage CMAFOC --> ODB
!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIMO  , ONLY : NOBTOT
USE YOMDB
USE YOMVNMB  , ONLY : NVNUMB
USE YOMLUN   , ONLY : NULOUT   ,NCMAFL
USE YOMANCS  , ONLY : RMDI
USE YOMCUN   , ONLY : CMAFILES


IMPLICIT NONE

!     LOCAL INTEGER SCALARS
INTEGER_M :: INWAG, INFO, IRET, IVNM, JW

! LOCAL REAL SCALARS
REAL_B :: ZINFO

#include "openmp_obs.h"

!-----------------------------------------------------------------------
!  - 1 -  Recuperation des observations en memoire.
!         ----------------------------------------

WRITE (NULOUT,101)

CALL GETDB('CARCFO',0, IRET, INFO, 0, ZINFO, 0, -1, -1, -1, -1, -1)

101 FORMAT(/,6X,23('*'),/,6X,'*   Debut de CARCFO   *',/,6X,23('*'))

!-----------------------------------------------------------------------
!  - 2 -  Conversion des pressions ( Log P en P ).
!         ------------------------

INWAG=SIZE(MOBODY,1)-1

DO JW = 1 , INWAG
  IVNM = MOBODY(JW,MDBVNM)
  IF ( ROBODY(JW,MDBRBPIO) /= RMDI ) &
    &ROBODY(JW,MDBRBPIO) = EXP (ROBODY(JW,MDBRBPIO))
  IF ( IVNM == NVNUMB(4) .AND. ROBODY(JW,MDBPRL) /= RMDI ) &
    &ROBODY(JW,MDBPRL) = NINT ( EXP(ROBODY(JW,MDBPRL)) )
ENDDO

!-----------------------------------------------------------------------
!  - 3 -  Sauvegarde des pressions des observations.
!         -----------------------------------------

CALL PUTDB('CARCFO', 0, IRET, INFO, 0, ZINFO, 0)

WRITE (NULOUT,301) INWAG

301 FORMAT(/,2X,I15,' parametres traites')

!-----------------------------------------------------------------------
!  - 4 -  Mise a jour definitive de la base des observations.
!	  --------------------------------------------------

WRITE (NULOUT,401) CMAFILES(1)
CALL WRITEOBA(NCMAFL(1),CMAFILES(1),1)

WRITE (NULOUT,402)

401 FORMAT(/,' Creation du fichier ',A12)
402 FORMAT(/,6X,21('*'),/,6X,'*	  Fin de CARCFO	  *',/,6X,21('*'),//)

!-----------------------------------------------------------------------
RETURN
END SUBROUTINE CARCFO
