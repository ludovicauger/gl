!+ ECMWF interface to aeolus_l2bp_setup.

subroutine aeolus_l2bp_setup_ec(error_flag)
  !  #[

! Description:
! to interface ECMWF IFS to aeolus_l2bp_setup
! Method
! see: Aeolus L2BP software documentation (subroutine version)

! Current Code Owner: ECMWF/Aeolus L2BP Project

!  Written by:  David Tan/Paul Poli
!  Created:     12-Aug-2008

!  Modifications:
!     12-Aug-2008 Tan/Poli  Original code.
!     09-Aug-2008 Tan/Poli  Use DAS_JobOrderData

! Code Description:
!   Language:          Fortran 90.
!   Software Standards: "European Standards for Writing and
!     Documenting Exchangeable Fortran 90 Code".

!    Declarations from Aeolus project
  USE Logging,                ONLY: logmsg,log_error
  USE ErrorHandler,           ONLY: no_error
  USE Virtual_DAS,            ONLY: DAS_JobOrderData, DAS_RBC, DAS_L2BP_Settings
  USE L2BP_module,            ONLY: aeolus_l2bp_setup
  USE EE_CFI_Datatypes, only: IntAd ! For dt-debug9 only

!   Declarations from ECMWF IFS/IFSAUX
  USE ParKind1,      only: ! For compatability with ECMWF-IFS build.
!  USE PARKIND1,      ONLY: JPIM, JPRB
  USE YOMLUN_IFSAUX, ONLY: NULERR

  IMPLICIT NONE

  ! Input/output variables
  integer, intent(out) :: error_flag

  ! Local variables
  character(len=256)      :: filename_JobOrder
! not used
!  integer                 :: i ! debug loop counter

  ! initialization
  error_flag = no_error

  ! call setup inside Aeolus project
  call aeolus_l2bp_setup (filename_JobOrder, DAS_JobOrderData, &
                          DAS_L2BP_Settings, DAS_RBC, error_flag)
  IF (error_flag .ne. no_error) THEN
        call logmsg(log_error,"failed aeolus_l2bp_setup")
        return
  END IF

end subroutine aeolus_l2bp_setup_ec
  !  #]
