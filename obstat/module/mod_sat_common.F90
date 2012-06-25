! Module used for both netCDF creation and data plotting 
!-------------------------------------------------------------------------------

MODULE mod_sat_common

!-------------------------------------------------------------------------------
!
! Description:
!    The module contains parameters common to the programs that 
!    first create the netCDF files and those that plot the data. 
!
!    Subroutines :  none
!    
! Author : Jonathan Smith sts@ecmwf.int
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    20030429   Jonathan Smith :  parameters taken from mod_sat_monitor.F90
!
! Code Description:
! Language: Fortran 90.
! Software Standards: "European Standards for Writing and Documenting Exchangeable Fortran 90 Code".
!===============================================================================
!
! Declarations:

!-------------------------------------------------------------------------------
! Local declarations     ( variables needed by several module procedures )
!===============================================================================

IMPLICIT NONE

!-------------------------------------------------------------------------------
! Local parameters:
!--------------
  INTEGER, PARAMETER  :: airs_chan_num = 324       ! set to number of AIRS channels in ODB
  INTEGER, PARAMETER  :: iasi_chan_num = 366       ! set to number of IASI channels in ODB
  INTEGER, PARAMETER  :: maxchan = iasi_chan_num   ! maximal number of channels/levels for one single measurement at a certain lat/lon/time
  INTEGER, PARAMETER  :: maxflag = 26              ! maximum number of flags

  INTEGER  :: max_satqc

  TYPE qc_checks
    INTEGER, POINTER, DIMENSION(:)  :: nflag_qc
    LOGICAL, POINTER, DIMENSION(:)  :: l_qc
  END TYPE qc_checks

  TYPE(qc_checks), ALLOCATABLE   :: sat_qc(:)  ! QC results (apart from gross check)



! End of module
!-------------------------------------------------------------------------------
END MODULE mod_sat_common
