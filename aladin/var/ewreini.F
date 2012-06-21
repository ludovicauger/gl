      SUBROUTINE EWREINI(SIMUL,KDIM,PX,PG,PDX)

#ifdef DOC
!********  EWREINI  

!       Purpose
!       -------
!       Write perturbed inital file 

!       Explicit arguments
!       ------------------
!       KDIM - input space dimension
!       PX   - state variable 
!       PG   - precomputed gradient
!       PDX  - initial perturbation

!       Externals - SIM4D,  STEPO 
!       ---------

!       Author
!       ------
!          Cornel Soci *INMH-Romania*

!       Modifications
!       -------------
!          Original : 98-09-30

#endif
      USE YEMECAIN , ONLY : ECAIN
      USE YOMCT3   , ONLY : NSTEP
      USE YOMVAR   , ONLY : LTWGRA, LGRASCAL
      USE YOM_DISTRIBUTED_VECTORS

!      IMPLICIT NONE

!       Interface
      EXTERNAL SIMUL
      INTEGER, INTENT(IN) :: KDIM
      REAL, INTENT(IN) :: PDX
      TYPE (DISTRIBUTED_VECTOR), INTENT(IN) :: PX,PG

!        Main local variables
      TYPE (DISTRIBUTED_VECTOR) :: ZX
      TYPE (DISTRIBUTED_VECTOR) :: ZG   

!        1. Initialization

      CALL ALLOCATE_VECTOR(ZX,KDIM)
      CALL ALLOCATE_VECTOR(ZG,KDIM)

!        2. Compute f at the new point X=Xini-alpha.Grad(J)
      
      ZG%LOCAL(:)=-PG%LOCAL(:)
      ZX%LOCAL(:)=PX%LOCAL(:)+PDX*ZG%LOCAL(:)

!        3. Write perturbed initial file  

      LTWGRA=.FALSE.
      LGRASCAL=.FALSE.
      NSTEP=0   

      CALL ECAIN(ZX)
      CALL STEPO('A00000000')

!        4. Deallocate

      CALL DEALLOCATE_VECTOR(ZX)
      CALL DEALLOCATE_VECTOR(ZG)

      RETURN
      END SUBROUTINE EWREINI
