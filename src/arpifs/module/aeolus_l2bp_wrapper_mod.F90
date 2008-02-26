MODULE AEOLUS_L2BP_WRAPPER_MOD
CONTAINS
SUBROUTINE AEOLUS_L2BP_WRAPPER(KLEN) ! Placeholder for future development
!  #[ 

!     Purpose.
!     --------
!       Contains IFS-Aeolus interface routines

!     Author.
!     -------
!        David Tan *ECMWF*

!     Modifications.
!     --------------
!     2007-Mar-23   David Tan         Original
!     2007-May-30   David Tan         Lower rejection flag
!     2007-Jun-01   David Tan         Coding norm compliance
!     2007-Jun-12   David Tan         Set vertco_type@hdr
!     2007-Jul-04   David Tan         Prototype aeolus_getamd
!     2007-Jul-19   David Tan         Aeolus_getamd: tidy variable names
!                                     without skipping L2B obs
!     2007-Sep-25   David Tan         Make zhook_handle local to each routine
!     2007-Nov-04   T.Wilhelmsson
!                   O.Spaniel       removing of severe breaks of coding norms

!     ------------------------------------------------------------------
USE PARKIND1 , ONLY : JPIS, JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMDB

!     -------------------------------------------------------------------------
! Type and variable definitions
IMPLICIT NONE
SAVE


INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 

! local variables           

REAL(KIND=JPRB)    :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: imax_num_l2b_obs_classes ! TODO: make this a parameter?
INTEGER(KIND=JPIM) :: inum_l2b_obs_classes ! Might vary for each L1B obs
INTEGER(KIND=JPIM) :: ilen_step_l1b, inum_l1b_obs
INTEGER(KIND=JPIM) :: i_l1b, i_l2b     ! loops
INTEGER(KIND=JPIM) :: i_odb_l1b, i_odb_l2b ! indices for ODB arrays

! Aeolus variables
!    character(len=maxlen_IntAuc) :: str_value
!    integer(IntAuc)              :: value
!    integer(i_)                  :: error_flag
    character(len=4)   :: cl_str_value
    integer(kind=jpis) :: ivalue
    integer(kind=jpim) :: i_error_flag


#include "fcobs.h"
#include "openmp_obs.h"

  !  #[
       
  ! 1.0 Preliminaries

  IF (LHOOK) CALL DR_HOOK('AEOLUS_L2BP_WRAPPER_MOD:AEOLUS_L2BP_WRAPPER',0,ZHOOK_HANDLE)

  imax_num_l2b_obs_classes = 5
  ilen_step_l1b = 1 + imax_num_l2b_obs_classes
  if ( mod( klen, ilen_step_l1b ) /= 0 ) then
      WRITE (NULOUT,*) 'aeolus_l2bp_wrapper: inconsistent klen/ilen_step_l1b = ',&
                     & klen, ilen_step_l1b
      IF (LHOOK) CALL DR_HOOK('AEOLUS_L2BP_WRAPPER_MOD:AEOLUS_L2BP_WRAPPER',1,ZHOOK_HANDLE)
      RETURN
  endif

  inum_l1b_obs = klen / ilen_step_l1b

  !  #]

  !  #[
       
  ! 2.0 Interface to Aeolus Level-2B processor

    WRITE (NULOUT,*) ' aeolus_l2bp_wrapper: not yet implemented'

    ! 2.1 Aeolus setup

    ! Small test

    i_error_flag = 0 ! no_error

    cl_str_value='+255'
    !call GetIntAuc(str_value,value,error_flag)
    call aeolus_l2bp_primary_ec(cl_str_value,ivalue,i_error_flag)
    !IF (error_flag /= no_error) return
    !IF (error_flag /= no_error) THEN
    IF (i_error_flag /= 0) THEN
       write (NULOUT,*) 'aeolus_l2bp_wrapper: aeolus_l2bp_primary_ec i_error_flag = ', i_error_flag
    ELSE
       write (NULOUT,*) 'aeolus_l2bp_wrapper: aeolus_l2bp_primary_ec returns = ', ivalue
    ENDIF

    !call aeolus_l2bp_setup()

    !WRITE (NULOUT,*) 'aeolus_l2bp_wrapper: mdblat, mdblon = ',&
    !                   MDBLAT, MDBLON

    ! loop through each ob

    DO i_l1b = 1, inum_l1b_obs

      i_odb_l1b = ( i_l1b - 1 ) * ilen_step_l1b + 1

      ! Print lat of each location as stored in ODB

      !WRITE (NULOUT,*) 'aeolus_l2bp_wrapper: i_l1b, i_odb_l1b, robhdr(i_odb_l1b,mdblat) = ',&
      !                 i_l1b, i_odb_l1b, ROBHDR(i_odb_l1b,MDBLAT)

      !WRITE (NULOUT,*) 'aeolus_l2bp_wrapper: i_l1b, i_odb_l1b, mlnkh2b limits = ',&
      !                 i_l1b, i_odb_l1b, MLNKH2B(i_odb_l1b),MLNKH2B(i_odb_l1b+1) - 1

      ! Transfer values to ODB-L2B
      inum_l2b_obs_classes = imax_num_l2b_obs_classes ! TODO: replace with
                                                    ! actual number for this L1B obs.
      DO i_l2b = 1, inum_l2b_obs_classes
         i_odb_l2b = i_odb_l1b + i_l2b

         !WRITE (NULOUT,*) 'aeolus_l2bp_wrapper: i_odb_l1b, i_odb_l2b = ',&
         !                i_odb_l1b, i_odb_l2b

         !ROBHDR(i_odb_l2b,MDBLAT) = ROBHDR(i_odb_l1b,MDBLAT) + i_l2b * 0.2_JPRB  ! Placeholder ! Latitude
         !ROBHDR(i_odb_l2b,MDBLON) = ROBHDR(i_odb_l1b,MDBLON) - i_l2b * 0.2_JPRB  ! Placeholder ! Longitude
         ! TODO: Make ROBHDR writeable if above changes are needed in ODB.

         ! ROBODY(i_odb_l2b,MDBVNM) = ROBODY(i_odb_l1b,MDBVNM) ! Variable Number already set.
         ROBODY(i_odb_l2b,MDBVCO) = ROBODY(i_odb_l1b,MDBVCO) ! Vertical Coordinate.  TODO: NPRESVC or NHEIGVC.
         ROBODY(i_odb_l2b,MDBPPP) = ROBODY(i_odb_l1b,MDBPPP) + i_l2b * 10._JPRB ! Placeholder ! Pressure
         ROBODY(i_odb_l2b,MDBVAR) = ROBODY(i_odb_l1b,MDBVAR) + i_l2b * 0.1_JPRB ! Placeholder ! Obs Value
         ROBODY(i_odb_l2b,MDBOER) = 15._JPRB  ! Placeholder ! Obs Error
         ROBODY(i_odb_l2b,MDBFOE) = 25._JPRB  ! Placeholder ! Final Obs Error
                                              ! PersistenceErr is 20. for now!

         ! Datum previously rejected by dwlin because of missing ObsValue (or pressure)
         ! Lower the rejected flag now that ObsValue is set
         ROBODY(i_odb_l2b,MDBDSTA) = ZCHSTAT_UNREJECT( ROBODY(i_odb_l2b,MDBDSTA) )

      ENDDO ! i_l2b

      ! Trash varno for L1B observations - test
         ROBODY(i_odb_l1b,MDBVNM) = -999 ! 174 is AOD

    ENDDO ! i_l1b

  !  #]

  !  #[
       
  ! 3.0 Closing

  IF (LHOOK) CALL DR_HOOK('AEOLUS_L2BP_WRAPPER_MOD:AEOLUS_L2BP_WRAPPER',1,ZHOOK_HANDLE)

  !  #]
END SUBROUTINE AEOLUS_L2BP_WRAPPER
END MODULE AEOLUS_L2BP_WRAPPER_MOD
