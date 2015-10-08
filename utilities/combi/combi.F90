PROGRAM COMBI
!
!**** *COMBI*   COMBI tool in the PEACE framework
!
!     Purpose.
!     --------
!        This program calls different subroutines : 
!        to compute coefficient for this combination (COMBI_STAT),
!        to execute Singular Vectors combinations (COMBI_OPTI),
!        to build perturbed Initial Conditions (COMBI_PERT).
!
!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        PEACE documentation.

!     Author.
!     -------
!        J. NICOLAU (METEO FRANCE/DPREVI/COMPAS/P)

!     Modifications.
!     --------------
!        Original : DECEMBER 2004.
!        Janvier 2007 : C. Labadie  - redefinition des types selon ARPEGE
!                                     passage en implicit none
!                                     suppression de la subroutine abor1
!	       Mars 2009    : L. Descamps - modifications pour couplage a AEARP
!  ------------------------------------------------------------------
!
USE PARKIND1,ONLY : JPIM, JPRB
USE YOMLUN,   ONLY : NULOUT

IMPLICIT NONE

INTEGER(KIND=JPIM) :: NMOD
LOGICAL            :: LVS,LANAP,LBRED

#include "abor1.intfb.h"

!     Lecture du mode d'execution
!
NAMELIST/NAMMOD/NMOD,LVS,LANAP,LBRED
!
OPEN(4,FILE='namcombi')
REWIND (4)
READ(4,NAMMOD)
CLOSE (4)
!
WRITE(NULOUT,'('' [COMBI] /NAMMOD/ NMOD  = '',I2)') NMOD

SELECT CASE (NMOD)
  CASE (1)
    IF(LVS) THEN
      CALL COMBI_OPTI(1)
    ELSE
      CALL ABOR1(' [COMBI] Pas de VS demande. ABORT.')
    ENDIF

  CASE (2)
    IF(LVS) THEN
      CALL COMBI_STAT(1)
	    CALL COMBI_OPTI(2)
    ELSE
      CALL ABOR1(' [COMBI] Pas de VS demande. ABORT.')
    ENDIF

  CASE (3)
    IF(LVS.AND.LANAP.AND.LBRED) THEN
      CALL ABOR1(' [COMBI] Erreur NAMELIST namcombi, choisir entre breeding et Aearp. ABORT.')
    ELSE IF(.NOT.(LVS.OR.LANAP.OR.LBRED)) THEN
      CALL ABOR1(" [COMBI] Erreur NAMELIST namcombi, choisir au moins un type d'initialisation. ABORT.")
    ENDIF
    CALL COMBI_PERT(LVS,LBRED,LANAP)

  CASE (6)
    IF(LBRED) THEN
      CALL COMBI_STAT(2)
    ELSE
      CALL ABOR1(" [COMBI] Calcul d'un coefficient breeding sans breeding ! ABORT.")
    ENDIF

  CASE DEFAULT
    CALL ABOR1(' [COMBI] Erreur sur argument : combi ne sait pas faire ! ABORT.')
END SELECT
!
END PROGRAM COMBI
