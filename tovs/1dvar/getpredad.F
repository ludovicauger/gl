      SUBROUTINE GETPREDAD(NX,KNPF,KLENPF,PROF,PROF5,PRED)

! ROUTINE.
! --------
!     GETPREDAD

! PURPOSE.
! --------
!     AD of routine called to create model layer thickness, total column
!     water vapour and surface skin temperature bias predictors
!     for many profiles.

! INTERFACE.
! ----------
!     CALL GETPREDAD(NX,KNPF,KLENPF,PROF5,PRED)

! INPUT.
! ------
!   NX        - Number of bias predictors used
!   KNPF      - Number of profile vectors
!   KLENPF    - Length of each profile vector
!   PROF5     - Array of profile vectors
!   PRED      - AD of bias predictors

! OUTPUT.
! -------
!   PROF      - AD array of profile vectors

! AUTHOR.
! -------
!   Brett Harris (April 97)

#include "param_1dvar.h"

!  Dummy Variables

      INTEGER, INTENT(IN)  :: NX, KNPF, KLENPF
      REAL,    INTENT(IN)  :: PROF5(KLENPF,KNPF)
      REAL,    INTENT(IN)  :: PRED(NX,KNPF)

      REAL,    INTENT(INOUT)  :: PROF(KLENPF,KNPF)

!  Common Blocks

#include "cplevs.h"

!  Local Variables

      REAL, ALLOCATABLE :: temp(:,:), temp5(:,:), T_skin(:)
      REAL, ALLOCATABLE :: tv(:,:), tv5(:,:), hum(:,:), hum5(:,:)

      INTEGER :: JPF

! Start of Routine
! ----------------

      ALLOCATE(temp(JPRTLEV,KNPF))
      ALLOCATE(temp5(JPRTLEV,KNPF))
      ALLOCATE(T_skin(KNPF))
      ALLOCATE(tv(JPRTLEV,KNPF))
      ALLOCATE(tv5(JPRTLEV,KNPF))
      ALLOCATE(hum(JPRTLEV,KNPF))
      ALLOCATE(hum5(JPRTLEV,KNPF))

!  Loop over profiles

      DO JPF=1, KNPF

!    Get model profile variables

        temp5(1:JPRTLEV,JPF) = PROF5(1:JPRTLEV,JPF)
        hum5(JPRTLEV-JPHUMLV+1:JPRTLEV,JPF) =
     *             EXP(PROF5(JPRTLEV+1:JPRTLEV+JPHUMLV,JPF))/1000.0
        hum5(1:JPRTLEV-JPHUMLV,JPF) = 0.0

        tv5(:,JPF) = temp5(:,JPF)/(1.0 - 0.6*hum5(:,JPF))

!    Get model profile AD variables
 
!     Stage 1

        hum(40,JPF)   = 0.5 * Kpc * DP(39) * PRED(4,JPF)
        hum(2:39,JPF) = 0.5 * Kpc * (DP(2:39) + DP(1:38)) * PRED(4,JPF)
        hum(1,JPF)    = 0.5 * Kpc * DP(1)  * PRED(4,JPF)

        tv(40,JPF)    = 0.5 * Kth * DLP(39) * PRED(1,JPF)
        tv(27:39,JPF) = 0.5 * Kth * (DLP(27:39) + DLP(26:38)) 
     *                                                    * PRED(1,JPF)
        tv(26,JPF)    = 0.5 * Kth * DLP(26) * PRED(1,JPF)

        tv(25,JPF)    = 0.0

        tv(24,JPF)    = 0.5 * Kth * DLP(23) * PRED(2,JPF)
        tv(17:23,JPF) = 0.5 * Kth * (DLP(17:23) + DLP(16:22))
     *                                                    * PRED(2,JPF)
        tv(16,JPF)    = 0.5 * Kth * DLP(16) * PRED(2,JPF)

        tv(1:15,JPF)  = 0.0

        T_skin(JPF)   = PRED(3,JPF)

!     Stage 2

        hum(:,JPF) = hum(:,JPF) +
     *              0.6*(tv5(:,JPF)*tv5(:,JPF)/temp5(:,JPF)) * tv(:,JPF)

        temp(:,JPF) = (tv5(:,JPF)/temp5(:,JPF)) * tv(:,JPF)

!     Stage 3

        PROF(1:JPRTLEV,JPF) = PROF(1:JPRTLEV,JPF) + temp(1:JPRTLEV,JPF)

        PROF(JPRTLEV+1:JPRTLEV+JPHUMLV,JPF) = 
     *                 PROF(JPRTLEV+1:JPRTLEV+JPHUMLV,JPF) +
     *                 hum5(JPRTLEV-JPHUMLV+1:JPRTLEV,JPF)
     *               * hum(JPRTLEV-JPHUMLV+1:JPRTLEV,JPF)

        PROF(IOFS+3,JPF) = PROF(IOFS+3,JPF) + T_skin(JPF)

!       all others no contribution

      ENDDO

! End of Routine
! --------------

      DEALLOCATE(temp)
      DEALLOCATE(temp5)
      DEALLOCATE(T_skin)
      DEALLOCATE(tv)
      DEALLOCATE(tv5)
      DEALLOCATE(hum)
      DEALLOCATE(hum5)

      RETURN
      END SUBROUTINE GETPREDAD
