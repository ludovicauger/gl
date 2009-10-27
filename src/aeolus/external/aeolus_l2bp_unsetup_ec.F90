!+ ECMWF interface to aeolus_l2bp_unsetup.

subroutine aeolus_l2bp_unsetup_ec(error_flag)
  !  #[

! Description:
! to interface ECMWF IFS to aeolus_l2bp_unsetup
! Method
! see: Aeolus L2BP software documentation (subroutine version)

! Current Code Owner: ECMWF/Aeolus L2BP Project

!  Written by:  David Tan/Paul Poli
!  Created:     09-Sep-2008

!  Modifications:
!     09-Sep-2008 Tan/Poli   Original code.
!     14-Oct-2008 Tan        Pass error_flag to aeolus_l2bp_unsetup
!     13-Feb-2009 J. de Kloe add the now obliged standalone_version parameter
!                            to the aeolus_l2bp_unsetup call

! Code Description:
!   Language:          Fortran 90.
!   Software Standards: "European Standards for Writing and
!     Documenting Exchangeable Fortran 90 Code".

!    Declarations from Aeolus project
  USE Logging,                ONLY: logmsg,log_error
  USE ErrorHandler,           ONLY: no_error
  USE Virtual_DAS,            ONLY: DAS_JobOrderData, DAS_RBC, DAS_L2BP_Settings
  USE L2BP_module,            ONLY: aeolus_l2bp_unsetup

! Declarations from IFSAUX project
  USE ParKind1,               only: ! For compatability with ECMWF-IFS build.

  IMPLICIT NONE

  ! Input/output variables
  integer, intent(out) :: error_flag

  ! initialization
  error_flag = no_error

  ! call setup inside Aeolus project
  call aeolus_l2bp_unsetup(DAS_JobOrderData, &
                           DAS_L2BP_Settings, DAS_RBC, error_flag,&
                           standalone_version=.false.)
  IF (error_flag .ne. no_error) THEN
        call logmsg(log_error,"failed aeolus_l2bp_unsetup")
        return
  END IF

end subroutine aeolus_l2bp_unsetup_ec
  !  #]
