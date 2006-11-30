SUBROUTINE GETPRED(NX,KNPF,PAV,PSSV,PRED)
USE PARKIND1  ,ONLY : JPIM     ,JPRB 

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
!     CALL GETPRED(NX,KNPF,KLENPF,PAV,PSSV,PRED)

! INPUT.
! ------
!   NX        - Number of bias predictors used
!   KNPF      - Number of profile vectors
!   PAV       - Array of air variable profiles
!   PSSV      _ Array of surface skin variables

! OUTPUT.
! -------
!   PRED(1,:) -  1000-300 thickness for each input profile
!   PRED(2,:) -  200-50 thickness
!   PRED(3,:) -  T_skin
!   PRED(4,:) -  total column precipitable water
!   PRED(5,:) -  Stratosphere 1
!   PRED(6,:) -  Stratosphere 2

! AUTHOR.
! -------
!   Brett Harris (April 97)
!   Modified to accept multiple profile (Sept 97)
!   Modified for new interface by Rose Munro (Aug 98)

      USE PARAM_1DVAR
      USE CPLEVS

!  Dummy Variables
      IMPLICIT NONE

      INTEGER(KIND=JPIM), INTENT(IN)  :: NX, KNPF
      REAL(KIND=JPRB),    INTENT(IN)  :: PAV(JPRTLEV,JPRTAV,KNPF)
      REAL(KIND=JPRB),    INTENT(IN)  :: PSSV(JPRTSSV,KNPF)
      REAL(KIND=JPRB),    INTENT(OUT) :: PRED(JPRED,KNPF)

!  Common Blocks


!  Local Variables

      REAL(KIND=JPRB), ALLOCATABLE :: temp(:,:), T_skin(:)
      REAL(KIND=JPRB), ALLOCATABLE :: tv(:,:), hum(:,:)

      INTEGER(KIND=JPIM) :: JPF

! Start of Routine
! ----------------
      ALLOCATE(temp(JPRTLEV,KNPF))
      ALLOCATE(T_skin(KNPF))
      ALLOCATE(tv(JPRTLEV,KNPF))
      ALLOCATE(hum(JPRTLEV,KNPF))
      PRED(:,:)=0.0

!  Loop over profiles

      DO JPF=1, KNPF

!    Get model profile

        temp(1:JPRTLEV,JPF) = PAV(1:JPRTLEV,1,JPF)
        hum(1:JPRTLEV,JPF)  = PAV(1:JPRTLEV,2,JPF)
        T_skin(JPF) = PSSV(1,JPF)

!    Convert all temperatures to virtual temperatures

        tv(:,JPF) = temp(:,JPF)/(1.0 - 0.6*hum(:,JPF))

!    Construct averages for NESDIS thick layers

        pred(1,JPF) = Kth * 0.5 * SUM((tv(26:42,JPF) + tv(25:41,JPF))&
                     * DLP(25:41))
        pred(2,JPF) = Kth * 0.5 * SUM((tv(14:21,JPF) + tv(13:20,JPF))&
                     * DLP(13:20))
        pred(3,JPF) = T_skin(JPF)
        pred(4,JPF) = Kpc * 0.5 * SUM((hum(2:43,JPF) + hum(1:42,JPF))&
                     * DP(1:42))

        pred(5,JPF) = Kth * 0.5 * SUM((tv(5:8,JPF) + tv(4:7,JPF))&
                     * DLP(4:7))

        pred(6,JPF) = Kth * 0.5 * SUM((tv(8:13,JPF) + tv(7:12,JPF))&
                     * DLP(7:12))



      ENDDO

! End of Routine
! --------------

      DEALLOCATE(temp)
      DEALLOCATE(T_skin)
      DEALLOCATE(tv)
      DEALLOCATE(hum)

      RETURN
END SUBROUTINE GETPRED
