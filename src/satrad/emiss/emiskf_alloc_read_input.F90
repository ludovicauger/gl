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
!     ------------------------------------------------------------------

SUBROUTINE EMISKF_ALLOC_READ_INPUT (VIEW)

  USE PARKIND1
  USE ODB_MODULE
  USE MOD_EMISKF

  IMPLICIT NONE

#include "abor1.intfb.h"

  CHARACTER (LEN=*), INTENT(IN) :: VIEW

  CHARACTER (LEN=25) :: SUB = "EMISKF_ALLOC_READ_INPUT()"
  INTEGER (KIND=4) :: RC, H, NPOOLS, NROWS, NCOLS

  RC = ODB_INIT ()
  IF (RC/=0) CALL ABOR1(SUB//": error in ODB_INIT()")

  NPOOLS=0
  H = ODB_OPEN ('ECMA', 'READONLY', NPOOLS)

  RC = ODB_ADDVIEW (H, VIEW)
  IF (RC<=0) CALL ABOR1(SUB//": error in ODB_ADDVIEW()")

  NROWS=0
  NCOLS=0
  RC = ODB_SELECT (H, VIEW, NROWS, NCOLS)
  IF (RC<0) CALL ABOR1(SUB//": error in ODB_SELECT")

  IF (NROWS>0 .AND. NCOLS>0) THEN
    ALLOCATE (EMISKF_OBS(NROWS,0:NCOLS), STAT=RC)
    EMISKF_OBS_NROWS = NROWS
    EMISKF_OBS_NCOLS = NCOLS
    IF (RC/=0) CALL ABOR1(SUB//": allocation error")
  ELSE
    RC = ODB_CLOSE (H)
    RETURN
  ENDIF

  RC = ODB_GET (H, VIEW, EMISKF_OBS, NROWS, NCOLS)
  IF (RC<0) CALL ABOR1(SUB//": error in ODB_GET()")

  RC = ODB_CLOSE (H)

END SUBROUTINE
