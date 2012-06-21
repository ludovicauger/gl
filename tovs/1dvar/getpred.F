      SUBROUTINE GETPRED(NX,KNPF,KLENPF,PROF,PRED)

! ROUTINE.
! --------
!     GETPRED

! PURPOSE.
! --------
!     ROUTINE CALLED TO CREATE MODEL LAYER THICKNESS, TOTAL COLUMN
!     WATER VAPOUR AND SURFACE SKIN TEMPERATURE BIAS PREDICTORS
!     FOR MANY PROFILES

! INTERFACE.
! ----------
!     CALL GETPRED(NX,KNPF,KLENPF,PRED,PROF)

! INPUT.
! ------
!   NX        - Number of bias predictors used
!   KNPF      - Number of profile vectors
!   KLENPF    - Length of each profile vector
!   PROF      - Array of profile vectors

! OUTPUT.
! -------
!   PRED(1,:) -  1000-300 thickness for each input profile
!   PRED(2,:) -  200-50 thickness
!   PRED(3,:) -  T_skin
!   PRED(4,:) -  total column precipitable water

! AUTHOR.
! -------
!   Brett Harris (April 97)
!   Modified to accept multiple profile (Sept 97)

#include "param_1dvar.h"

!  Dummy Variables


      INTEGER, INTENT(IN)  :: NX, KNPF, KLENPF
      REAL,    INTENT(IN)  :: PROF(KLENPF,KNPF)
      REAL,    INTENT(OUT) :: PRED(NX,KNPF)

!  Common Blocks

#include "cplevs.h"

!  Local Variables

      REAL, ALLOCATABLE :: temp(:,:), T_skin(:)
      REAL, ALLOCATABLE :: tv(:,:), hum(:,:)

      INTEGER :: JPF

! Start of Routine
! ----------------

      ALLOCATE(temp(JPRTLEV,KNPF))
      ALLOCATE(T_skin(KNPF))
      ALLOCATE(tv(JPRTLEV,KNPF))
      ALLOCATE(hum(JPRTLEV,KNPF))

!  Loop over profiles

      DO JPF=1, KNPF

!    Get model profile

        temp(1:JPRTLEV,JPF) = PROF(1:JPRTLEV,JPF)
        hum(JPRTLEV-JPHUMLV+1:JPRTLEV,JPF) =
     *             EXP(PROF(JPRTLEV+1:JPRTLEV+JPHUMLV,JPF))/1000.0
        hum(1:JPRTLEV-JPHUMLV,JPF) = 0.0
        T_skin(JPF) = PROF(IOFS+3,JPF)

!    Convert all temperatures to virtual temperatures

        tv(:,JPF) = temp(:,JPF)/(1.0 - 0.6*hum(:,JPF))

!    Construct averages for NESDIS thick layers

        pred(1,JPF) = Kth * 0.5 * SUM((tv(27:40,JPF) + tv(26:39,JPF))
     *                * DLP(26:39))
        pred(2,JPF) = Kth * 0.5 * SUM((tv(17:24,JPF) + tv(16:23,JPF))
     *                * DLP(16:23))
        pred(3,JPF) = T_skin(JPF)
        pred(4,JPF) = Kpc * 0.5 * SUM((hum(2:40,JPF) + hum(1:39,JPF))
     *                * DP(1:39))

      ENDDO

! End of Routine
! --------------

      DEALLOCATE(temp)
      DEALLOCATE(T_skin)
      DEALLOCATE(tv)
      DEALLOCATE(hum)

      RETURN
      END SUBROUTINE GETPRED
