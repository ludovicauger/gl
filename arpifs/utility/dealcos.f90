      SUBROUTINE DEALCOS

!**** *DEALCOS* - Deallocate the arrays for the cost function computation.

!     Purpose.
!     -------
!           Deallocation of the arrays needed to store the cost function
!     FJO,FJG,...

!**   Interface.
!**   ---------
!**   *CALL* * DEALCOS*
!**   DEALCOS is called from routine FREEMEM

!     Author.
!     -------
!        R. El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 95-09-28
!     ------------------------------------------------------------------

      USE YOMCOSJB , ONLY : FJBCOST  ,RINCLJB
      USE YOMCOSJO1, ONLY : FJO      ,FJOS
      USE YOMCOSJC , ONLY : FJCCOST  ,RINCLJC
      USE YOMCOSJR , ONLY : FALTSEL  ,FSURSEL  ,FSPALT   ,FSPSUR

      IMPLICIT LOGICAL (L)
!------------------------------------------------------

!*        1.    DEALLOCATE
!               ----------

      IF (ALLOCATED(FJO    )) DEALLOCATE(FJO)
      IF (ALLOCATED(FJOS   )) DEALLOCATE(FJOS)
      IF (ALLOCATED(FJBCOST)) DEALLOCATE(FJBCOST)
      IF (ALLOCATED(FJCCOST)) DEALLOCATE(FJCCOST)
      IF (ALLOCATED(FALTSEL)) DEALLOCATE(FALTSEL)
      IF (ALLOCATED(FSURSEL)) DEALLOCATE(FSURSEL)
      IF (ALLOCATED(FSPALT )) DEALLOCATE(FSPALT)
      IF (ALLOCATED(FSPSUR )) DEALLOCATE(FSPSUR)
      IF (ALLOCATED(RINCLJB)) DEALLOCATE(RINCLJB)
      IF (ALLOCATED(RINCLJC)) DEALLOCATE(RINCLJC)


      RETURN
      END SUBROUTINE DEALCOS
