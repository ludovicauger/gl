!**** *EMISKF_ALLOC_READ_INPUT*  - READ DYNAMIC EMISSIVITIES FROM ODB

!     Purpose.
!     --------
!     Reads dynamic emissivities from ODB, these will be used
!     later for updating Kalman Filter emissivity atlas

!**   Interface.
!     ----------
!        *CALL* *EMISKF_ALLOC_READ_INPUT (VIEW)

!        Explicit arguments :
!        --------------------
!          VIEW - name of ODB view

!        Implicit arguments :
!        --------------------
!          Module variables in MOD_EMISKF:
!            EMISKF_OBS(:,:) - stores results of ODB query (OUT)
!            EMISKF_OBS_NROWS - number of rows of EMISKF_OBS array (OUT)
!            EMISKF_OBS_NCOLS - number of columns of EMISKF_OBS array (OUT)

!     Method.
!     -------
!        - Get number of rows and columns of data (using ODB_SELECT)
!        - Allocate EMISKF_OBS(:,:) array
!        - Extract data from ODB and store it in EMISKF_OBS array

!     Externals.
!     ----------
!          ODB_INIT, ODB_OPEN, ODB_ADDVIEW,
!          ODB_SELECT, ODB_GET, ODB_CLOSE

!     Reference.
!     ----------

!     Author.
!     -------
!        Blazej KRZEMINSKI  *ECMWF*

!     Modifications.
!     --------------
!        Original : 08-02-10
!
!     28 Jan 2014  Niels Bormann    Revised Kalman Filter atlas
!
!     ------------------------------------------------------------------

SUBROUTINE EMISKF_ALLOC_READ_INPUT (VIEW, FIRST, LAST)

  USE PARKIND1, ONLY : JPIM, JPRB, JPRD
  USE ODB_MODULE
  USE MOD_EMISKF
  USE eda_rad_aux,  Only : data_frame, read_data_frame, dealloc_data_frame

  IMPLICIT NONE

#include "abor1.intfb.h"

  CHARACTER (LEN=*), INTENT(IN) :: VIEW
  LOGICAL, INTENT(IN)           :: FIRST
  LOGICAL, INTENT(IN)           :: LAST

  CHARACTER (LEN=25) :: SUB = "EMISKF_ALLOC_READ_INPUT()"
  INTEGER (KIND=JPIM) :: RC, NPOOLS, NROWS, NCOLS
  INTEGER (KIND=JPIM), SAVE :: H
  LOGICAL :: LLEXISTS
  TYPE(data_frame)   :: input
  INTEGER  :: II
#ifdef PARKIND1_SINGLE
  REAL(KIND=JPRD), ALLOCATABLE :: ZEMISKF_OBS(:,:)
#endif

  INQUIRE( FILE = TRIM(VIEW), EXIST = LLEXISTS)

  IF(LLEXISTS)THEN
    ! For offline use only - read ASCII column file
    CALL read_data_frame(VIEW, input)
    IF(ALLOCATED(EMISKF_OBS)) DEALLOCATE(EMISKF_OBS)
    ALLOCATE (EMISKF_OBS(input%nrow,input%ncol), STAT=RC)
    EMISKF_OBS_NROWS = input%nrow
    EMISKF_OBS_NCOLS = input%ncol
    DO II = 1, input%ncol
      EMISKF_OBS(:,II)=input%val(II,:)
    ENDDO
    CALL dealloc_data_frame(input)
  ELSE
    ! Read from ODB
    IF(FIRST)THEN
      RC = ODB_INIT ()
      IF (RC/=0) CALL ABOR1(SUB//": error in ODB_INIT()" )

      NPOOLS=0
      H = ODB_OPEN ('ECMA', 'READONLY', NPOOLS)
    ENDIF
    RC = ODB_ADDVIEW (H, VIEW)
    IF (RC<=0) CALL ABOR1(SUB//": error in ODB_ADDVIEW()")

    NROWS=0
    NCOLS=0
    RC = ODB_SELECT (H, VIEW, NROWS, NCOLS)
    IF (RC<0) CALL ABOR1(SUB//": error in ODB_SELECT")

    EMISKF_OBS_NROWS = NROWS
    EMISKF_OBS_NCOLS = NCOLS
    IF (NROWS>0 .AND. NCOLS>0) THEN
      IF(ALLOCATED(EMISKF_OBS)) DEALLOCATE(EMISKF_OBS)
      ALLOCATE (EMISKF_OBS(NROWS,0:NCOLS), STAT=RC)
      IF (RC/=0) CALL ABOR1(SUB//": allocation error")
#ifdef PARKIND1_SINGLE
      ALLOCATE (ZEMISKF_OBS(NROWS,0:NCOLS), STAT=RC)
      IF (RC/=0) CALL ABOR1(SUB//": allocation error")
      RC = ODB_GET (H, VIEW, ZEMISKF_OBS, NROWS, NCOLS)
      IF (RC<0) CALL ABOR1(SUB//": error in ODB_GET()")
      EMISKF_OBS(:,:) = ZEMISKF_OBS(:,:)
      DEALLOCATE(ZEMISKF_OBS)
#else
      RC = ODB_GET (H, VIEW, EMISKF_OBS, NROWS, NCOLS)
      IF (RC<0) CALL ABOR1(SUB//": error in ODB_GET()")
#endif
      RC = ODB_CANCEL(H, VIEW)
      RC = ODB_RELEASE(H)
    ENDIF

    IF(LAST)THEN
      RC = ODB_CLOSE (H)
      RC = ODB_END()
    ENDIF
  ENDIF
END SUBROUTINE
