      SUBROUTINE GETPREDAD(NX,KNPF,PAV,PSSV,PAV5,PRED)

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
!     CALL GETPREDAD(NX,KNPF,PAV,PSSV,PAV5,PRED)

! INPUT.
! ------
!   NX        - Number of bias predictors used
!   KNPF      - Number of profile vectors
!   KLENPF    - Length of each profile vector
!   PAV5      - Array of air variable profiles
!   PRED      - AD of bias predictors

! OUTPUT.
! -------
!   PAV       - AD of air variable profiles
!   PSSV      - AD of surface skin variables

! AUTHOR.
! -------
!   Brett Harris (April 97)
!   Rose Munro (Aug 98) Modified for new interface

#include "param_1dvar.h"

!  Dummy Variables

      INTEGER, INTENT(IN)  :: NX, KNPF
      REAL,    INTENT(IN)  :: PAV5(JPRTLEV,JPRTAV,KNPF)
      REAL,    INTENT(IN)  :: PRED(NX,KNPF)

      REAL,    INTENT(INOUT) :: PAV(JPRTLEV,JPRTAV,KNPF)
      REAL,    INTENT(INOUT) :: PSSV(JPRTSSV,KNPF)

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

        temp5(1:JPRTLEV,JPF) = PAV5(1:JPRTLEV,1,JPF)
        hum5(1:JPRTLEV,JPF)  = PAV5(1:JPRTLEV,2,JPF)

        tv5(:,JPF) = temp5(:,JPF)/(1.0 - 0.6*hum5(:,JPF))

!    Get model profile AD variables
 
!     Stage 1

        hum(43,JPF)   = 0.5 * Kpc * DP(42) * PRED(4,JPF)
        hum(2:42,JPF) = 0.5 * Kpc * (DP(2:42) + DP(1:41)) * PRED(4,JPF)
        hum(1,JPF)    = 0.5 * Kpc * DP(1)  * PRED(4,JPF)

        tv(43,JPF)    = 0.0

        tv(42,JPF)    = 0.5 * Kth * DLP(41) * PRED(1,JPF)
        tv(26:41,JPF) = 0.5 * Kth * (DLP(26:41) + DLP(25:40)) 
     *                                                    * PRED(1,JPF)
        tv(25,JPF)    = 0.5 * Kth * DLP(25) * PRED(1,JPF)

        tv(22:24,JPF) = 0.0

        tv(21,JPF)    = 0.5 * Kth * DLP(20) * PRED(2,JPF)
        tv(14:20,JPF) = 0.5 * Kth * (DLP(14:20) + DLP(13:19))
     *                                                    * PRED(2,JPF)
        tv(13,JPF)    = 0.5 * Kth * DLP(13) * PRED(2,JPF)
        tv(1:12,JPF)  = 0.0

        T_skin(JPF)   = PRED(3,JPF)

!     Stage 2

        hum(:,JPF) = hum(:,JPF) +
     *              0.6*(tv5(:,JPF)*tv5(:,JPF)/temp5(:,JPF)) * tv(:,JPF)

        temp(:,JPF) = (tv5(:,JPF)/temp5(:,JPF)) * tv(:,JPF)

!     Stage 3

        PAV(1:JPRTLEV,1,JPF) = PAV(1:JPRTLEV,1,JPF) 
     *                       + temp(1:JPRTLEV,JPF)

        PAV(1:JPRTLEV,2,JPF) = PAV(1:JPRTLEV,2,JPF) +
     *          hum5(1:JPRTLEV,JPF)*hum(1:JPRTLEV,JPF)

        PSSV(1,JPF) = PSSV(1,JPF) + T_skin(JPF)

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
