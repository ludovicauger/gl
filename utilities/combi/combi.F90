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
!
!        Mars 2009 : L. Descamps - modifications pour couplage a AEARPE
!  ------------------------------------------------------------------
!
USE PARKIND1  ,ONLY : JPIM     ,JPRB

 IMPLICIT NONE
      INTEGER(KIND=JPIM) :: NMOD
      LOGICAL            :: LVS,LANAP,LBRED

!     Lecture du mode d'execution
!
NAMELIST/NAMMOD/NMOD,LVS,LANAP,LBRED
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
         CALL COMBI_STAT(1)
         CALL COMBI_OPTI(2)
       ELSE
        PRINT*,'PAS DE VS demande'
       ENDIF
      CASE (3)
       IF((.NOT.LVS).AND.(.NOT.LANAP).AND.(.NOT.LBRED)) THEN
        PRINT*,'Erreur NAMELIST namcombi'
        PRINT*,'mettre LVS et/ou LANAP et/ou LBRED a TRUE'
        STOP
       ENDIF
       IF((LVS).AND.(LANAP).AND.(LBRED)) THEN
        PRINT*,'Erreur NAMELIST namcombi'
        PRINT*,'CHOISIR LANAP ou LBRED'
        STOP
       ENDIF
       IF((LVS).AND.(LANAP)) THEN
        CALL COMBI_PERT(3)
       ENDIF
       IF((LVS).AND.(.NOT.LANAP).AND.(.NOT.LBRED)) THEN
         CALL COMBI_PERT(2)
       ENDIF
       IF((.NOT.LVS).AND.(LANAP).AND.(.NOT.LBRED)) THEN
         CALL COMBI_PERT(1)
       ENDIF
       IF((LVS).AND.(LBRED)) THEN
         CALL COMBI_PERT(6)
       ENDIF
       IF((.NOT.LVS).AND.(LBRED).AND.(.NOT.LANAP)) THEN
         CALL COMBI_PERT(4)
       ENDIF
       IF((LANAP).AND.(LBRED)) THEN
         CALL COMBI_PERT(5)
       ENDIF
      CASE (4)
        CALL MASQUE
      CASE (5)
        CALL PROBA
      CASE (6)
       IF(LBRED) THEN
        CALL COMBI_STAT(2)
       ELSE
        PRINT*,'PAS DE BM demande'
       ENDIF
      CASE DEFAULT
          PRINT*,'Erreur sur argument (1 ou 2)'
      END SELECT
!
END PROGRAM COMBI
         subroutine remark2
         return
         end subroutine remark2

