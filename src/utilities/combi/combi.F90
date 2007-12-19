PROGRAM COMBI
!
!**** *COMBI*   COMBI tool in the PEACE framework
!
!     Purpose.
!     --------
!          This program calls different subroutines : 
!          to compute coefficient for this combination (STAT),
!          to execute Singular Vectors combinations (COMBI_OPTI),
!          to build perturbed Initial Conditions (COMBI_PERT),
!          to provide values only over a particular area (MASQUE),
!          to compute probability fields (PROBA).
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
!        Janvier 2007 : C. Labadie - redefinition des types selon ARPEGE
!                                    passage en implicit none
!                                    suppression de la subroutine abor1
!  -------------------------------------------------------------------------------
!
USE PARKIND1  ,ONLY : JPIM     ,JPRB

 IMPLICIT NONE

      INTEGER(KIND=JPIM) :: NMOD
      REAL(KIND=JPRB)    :: RCOEFF
!Ajout
      REAL(KIND=JPRB)    :: ZMUL(32,8)
!AJout
 EXTERNAL STAT
!
!     Lecture du mode d'execution
!
NAMELIST/NAMMOD/NMOD
!
ZMUL=0.0_JPRB
!
OPEN(4,FILE='namcombi')
REWIND (4)
READ(4,NAMMOD)
CLOSE (4)
!
      SELECT CASE (NMOD)
      CASE (1)
        CALL COMBI_OPTI(1.)
      CASE (2)
        CALL STAT(RCOEFF)
        CALL COMBI_OPTI(RCOEFF)
      CASE (3)
        CALL COMBI_PERT
      CASE (4)
        CALL MASQUE
      CASE (5) 
        CALL PROBA
      CASE DEFAULT
          PRINT*,'Erreur sur argument (1 ou 2)'
      END SELECT
!
END
         subroutine remark2
         return
         end
