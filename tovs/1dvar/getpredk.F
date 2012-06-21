      SUBROUTINE GETPREDK(NX,KNPF,PAV5,PSSV5,PREDAV,PREDSSV)

! ROUTINE
! -------
!     GETPREDK

! PURPOSE.
! --------
!     ROUTINE CALLED TO PRODUCE GRADIENT OF MODEL BIAS PREDICTORS
!     FOR MANY PROFILES.

! INTERFACE.
! ----------
!     CALL GETPREDK(NX,KNPF,PAV5,PSSV5,PRED)

! INPUT.
! ------
!   NX        - Number of bias predictors used
!   KNPF      - Number of profile vectors
!   KLENPF    - Length of each profile vector
!   PAV5      - Array of air variable profiles
!   PSSV5     - Array of surface skin variables

! OUTPUT.
! -------
!   PRED      - Gradient of model bias predictors

! AUTHOR.
! -------
!   Brett Harris (August 97)
!   Modified to accept multiple profiles (Sept 97)
!   Rose Munro (Aug 98) Modified for new interface

#include "param_1dvar.h"

!  Dummy Variables

      INTEGER, INTENT(IN)  :: NX, KNPF
      REAL,    INTENT(IN)  :: PAV5(JPRTLEV,JPRTAV,KNPF)
      REAL,    INTENT(IN)  :: PSSV5(JPRTSSV,KNPF)
      REAL,    INTENT(OUT) :: PREDAV(NX,JPRTLEV,JPRTAV,KNPF)
      REAL,    INTENT(OUT) :: PREDSSV(NX,JPRTSSV,KNPF)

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

      hum(:,:,:)      = 0.0
      tv(:,:,:)       = 0.0
      T_skin(:,:)     = 0.0
      PREDAV(:,:,:,:) = 0.0
      PREDSSV(:,:,:)  = 0.0

!  Loop over profiles

      DO JPF=1, KNPF

!    Get model profile variables

        temp5(1:JPRTLEV,JPF) = PAV5(1:JPRTLEV,1,JPF)
        hum5(1:JPRTLEV,JPF)  = PAV5(1:JPRTLEV,2,JPF)

        tv5(:,JPF) = temp5(:,JPF)/(1.0 - 0.6*hum5(:,JPF))

!    Get model profile K variables
 
!     Stage 1

        hum(4,43,JPF)   = 0.5 * Kpc * DP(40)
        hum(4,2:42,JPF) = 0.5 * Kpc * (DP(2:42) + DP(1:41))
        hum(4,1,JPF)    = 0.5 * Kpc * DP(1)

        tv(1,43,JPF)    = 0.0
        tv(1,42,JPF)    = 0.5 * Kth * DLP(41)
        tv(1,26:41,JPF) = 0.5 * Kth * (DLP(26:41) + DLP(25:40)) 
        tv(1,25,JPF)    = 0.5 * Kth * DLP(25)

        tv(1,22:24,JPF) = 0.0

        tv(2,21,JPF)    = 0.5 * Kth * DLP(20)
        tv(2,14:20,JPF) = 0.5 * Kth * (DLP(14:20) + DLP(13:19))
        tv(2,13,JPF)    = 0.5 * Kth * DLP(13)

        tv(2,1:12,JPF)  = 0.0

        T_skin(3,JPF)   = 1.0

!     Stage 2

        DO I=1, NX

          hum(I,:,JPF) = hum(I,:,JPF) +
     *           0.6*(tv5(:,JPF)*tv5(:,JPF)/temp5(:,JPF)) * tv(I,:,JPF)

          temp(I,:,JPF) = (tv5(:,JPF)/temp5(:,JPF)) * tv(I,:,JPF)

!     Stage 3

          PREDAV(I,1:JPRTLEV,1,JPF) = temp(I,1:JPRTLEV,JPF)

          PREDAV(I,1:JPRTLEV,2,JPF) = 
     *                 hum5(1:JPRTLEV,JPF) * hum(I,1:JPRTLEV,JPF)

          PREDSSV(I,1,JPF) = T_skin(I,JPF)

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
