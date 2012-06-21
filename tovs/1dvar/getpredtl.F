      SUBROUTINE GETPREDTL(NX,KNPF,KLENPF,PROF,PROF5,PRED)

! ROUTINE.
! --------
!     GETPREDTL

! PURPOSE.
! --------
!     TL of routine called to create model layer thickness, total column
!     water vapour and surface skin temperature bias predictors
!     for many profiles.

! INTERFACE.
! ----------
!     CALL GETPREDTL(NX,KNPF,KLENPF,PROF5,PRED)

! INPUT.
! ------
!   NX        - Number of bias predictors used
!   KNPF      - Number of profile vectors
!   KLENPF    - Length of each profile vector
!   PROF      - TL array of profile vectors
!   PROF5     - Array of profile vectors

! OUTPUT.
! -------
!   PRED(1,:) -  TL of 1000-300 thickness for each input profile
!   PRED(2,:) -  TL of 200-50 thickness
!   PRED(3,:) -  TL of T_skin
!   PRED(4,:) -  TL of total column precipitable water

! AUTHOR.
! -------
!   Brett Harris (April 97)

#include "param_1dvar.h"

!  Dummy Variables

      INTEGER, INTENT(IN)  :: NX, KNPF, KLENPF
      REAL,    INTENT(IN)  :: PROF(KLENPF,KNPF)
      REAL,    INTENT(IN)  :: PROF5(KLENPF,KNPF)
      REAL,    INTENT(OUT) :: PRED(NX,KNPF)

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

!    Get model profile TL variables

        temp(1:JPRTLEV,JPF) = PROF(1:JPRTLEV,JPF)
        hum(JPRTLEV-JPHUMLV+1:JPRTLEV,JPF) =
     *               hum5(JPRTLEV-JPHUMLV+1:JPRTLEV,JPF)
     *             * PROF(JPRTLEV+1:JPRTLEV+JPHUMLV,JPF)
        hum(1:JPRTLEV-JPHUMLV,JPF) = 0.0
        T_skin(JPF) = PROF(IOFS+3,JPF)

!    TL of temperatures to virtual temperatures

        tv(:,JPF) = (tv5(:,JPF)/temp5(:,JPF)) * temp(:,JPF) +
     *            0.6*(tv5(:,JPF)*tv5(:,JPF)/temp5(:,JPF)) * hum(:,JPF)

!    Construct averages for NESDIS thick layers

        PRED(1,JPF) = Kth * 0.5 * SUM((tv(27:40,JPF) + tv(26:39,JPF))
     *                * DLP(26:39))
        PRED(2,JPF) = Kth * 0.5 * SUM((tv(17:24,JPF) + tv(16:23,JPF))
     *                * DLP(16:23))
        PRED(3,JPF) = T_skin(JPF)
        PRED(4,JPF) = Kpc * 0.5 * SUM((hum(2:40,JPF) + hum(1:39,JPF))
     *                * DP(1:39))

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
      END SUBROUTINE GETPREDTL
