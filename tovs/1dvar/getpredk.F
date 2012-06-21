      SUBROUTINE GETPREDK(NX,KNPF,KLENPF,PROF5,PRED)

! ROUTINE
! -------
!     GETPREDK

! PURPOSE.
! --------
!     ROUTINE CALLED TO PRODUCE GRADIENT OF MODEL BIAS PREDICTORS
!     FOR MANY PROFILES.

! INTERFACE.
! ----------
!     CALL GETPREDK(NX,KNPF,KLENPF,PROF5,PRED)

! INPUT.
! ------
!   NX        - Number of bias predictors used
!   KNPF      - Number of profile vectors
!   KLENPF    - Length of each profile vector
!   PROF5     - Array of profile vectors

! OUTPUT.
! -------
!   PRED      - Gradient of model bias predictors

! AUTHOR.
! -------
!   Brett Harris (August 97)
!   Modified to accept multiple profiles (Sept 97)

#include "param_1dvar.h"

!  Dummy Variables

      INTEGER, INTENT(IN)  :: NX, KNPF, KLENPF
      REAL,    INTENT(IN)  :: PROF5(KLENPF,KNPF)
      REAL,    INTENT(OUT) :: PRED(NX,KLENPF,KNPF)

!  Common Blocks

#include "cplevs.h"

!  Local Variables

      REAL, ALLOCATABLE :: temp(:,:,:), temp5(:,:), T_skin(:,:)
      REAL, ALLOCATABLE :: tv(:,:,:), tv5(:,:), hum(:,:,:), hum5(:,:)

      INTEGER :: JPF, I

! Start of Routine
! ----------------

      ALLOCATE(temp(NX,JPRTLEV,KNPF))
      ALLOCATE(temp5(JPRTLEV,KNPF))
      ALLOCATE(T_skin(NX,KNPF))
      ALLOCATE(tv(NX,JPRTLEV,KNPF))
      ALLOCATE(tv5(JPRTLEV,KNPF))
      ALLOCATE(hum(NX,JPRTLEV,KNPF))
      ALLOCATE(hum5(JPRTLEV,KNPF))

      hum(:,:,:)  = 0.0
      tv(:,:,:)   = 0.0
      T_skin(:,:) = 0.0
      PRED(:,:,:) = 0.0

!  Loop over profiles

      DO JPF=1, KNPF

!    Get model profile variables

        temp5(1:JPRTLEV,JPF) = PROF5(1:JPRTLEV,JPF)
        hum5(JPRTLEV-JPHUMLV+1:JPRTLEV,JPF) =
     *             EXP(PROF5(JPRTLEV+1:JPRTLEV+JPHUMLV,JPF))/1000.0
        hum5(1:JPRTLEV-JPHUMLV,JPF) = 0.0

        tv5(:,JPF) = temp5(:,JPF)/(1.0 - 0.6*hum5(:,JPF))

!    Get model profile K variables
 
!     Stage 1

        hum(4,40,JPF)   = 0.5 * Kpc * DP(39)
        hum(4,2:39,JPF) = 0.5 * Kpc * (DP(2:39) + DP(1:38))
        hum(4,1,JPF)    = 0.5 * Kpc * DP(1)


        tv(1,40,JPF)    = 0.5 * Kth * DLP(39)
        tv(1,27:39,JPF) = 0.5 * Kth * (DLP(27:39) + DLP(26:38)) 
        tv(1,26,JPF)    = 0.5 * Kth * DLP(26)

        tv(1,25,JPF)    = 0.0

        tv(2,24,JPF)    = 0.5 * Kth * DLP(23)
        tv(2,17:23,JPF) = 0.5 * Kth * (DLP(17:23) + DLP(16:22))
        tv(2,16,JPF)    = 0.5 * Kth * DLP(16)

        tv(2,1:15,JPF)  = 0.0

        T_skin(3,JPF)   = 1.0

!     Stage 2

        DO I=1, NX

          hum(I,:,JPF) = hum(I,:,JPF) +
     *           0.6*(tv5(:,JPF)*tv5(:,JPF)/temp5(:,JPF)) * tv(I,:,JPF)

          temp(I,:,JPF) = (tv5(:,JPF)/temp5(:,JPF)) * tv(I,:,JPF)

!     Stage 3

          PRED(I,1:JPRTLEV,JPF) = temp(I,1:JPRTLEV,JPF)

          PRED(I,JPRTLEV+1:JPRTLEV+JPHUMLV,JPF) = 
     *                 hum5(JPRTLEV-JPHUMLV+1:JPRTLEV,JPF)
     *               * hum(I,JPRTLEV-JPHUMLV+1:JPRTLEV,JPF)

          PRED(I,IOFS+3,JPF) = T_skin(I,JPF)

!         all others no contribution

        ENDDO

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
      END SUBROUTINE GETPREDK
