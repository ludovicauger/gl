PROGRAM COMBI
!
!**** *COMBI*   COMBI tool in the PEACE framework
!
!     Purpose.
!     --------
!          This program calls different subroutines : 
!          to compute coefficient for this combination (COMBI_STAT),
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
!  ------------------------------------------------------------------
!
USE PARKIND1  ,ONLY : JPIM     ,JPRB

 IMPLICIT NONE
      INTEGER(KIND=JPIM) :: NMOD
      INTEGER(KIND=JPIM) :: NCOEFF
      LOGICAL            :: LBRED,LVS
!Ajout
      REAL(KIND=JPRB)    :: ZMUL(32,8)
!AJout
 EXTERNAL STAT
!
!     Lecture du mode d'execution
!
NAMELIST/NAMMOD/NMOD,LBRED,LVS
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
       IF(LVS) THEN
        CALL COMBI_OPTI(1)
       ELSE
        PRINT*,'PAS DE VS demande'
       ENDIF
      CASE (2)
       IF(LVS) THEN
         NCOEFF=1
         CALL COMBI_STAT(NCOEFF)
	 CALL COMBI_OPTI(2)
       ELSE
        PRINT*,'PAS DE VS demande'
       ENDIF
      CASE (3)
       IF((.NOT.LVS).AND.(.NOT.LBRED)) THEN
        PRINT*,'Erreur NAMELIST namcombi'
	PRINT*,'mettre LVS et/ou LBRED a TRUE'
       ENDIF
       IF((LVS).AND.(LBRED)) THEN
        CALL COMBI_PERT(1)
       ENDIF
       IF((LVS).AND.(.NOT.LBRED)) THEN
         CALL COMBI_PERT(2)
       ENDIF
       IF((.NOT.LVS).AND.(LBRED)) THEN
         CALL COMBI_PERT(3)
       ENDIF
      CASE (4)
        CALL MASQUE
      CASE (5) 
        CALL PROBA
      CASE (6)
       IF(LBRED) THEN
        NCOEFF=2
        CALL COMBI_STAT(NCOEFF)
       ELSE
        PRINT*,'PAS DE BM demande'
       ENDIF
      CASE DEFAULT
          PRINT*,'Erreur sur argument (1 ou 2)'
      END SELECT
!
END
         subroutine remark2
         return
         end

