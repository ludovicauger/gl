MODULE YOMMSE

USE PARKIND1, ONLY : JPIM

! Store MSE parameters in this module

IMPLICIT NONE

LOGICAL :: LFMREAD = .TRUE.        ! Default is read from LFI
LOGICAL :: LFMWRIT = .TRUE.        ! Default is write to LFI
LOGICAL :: LFAPGD  = .FALSE.       ! Default is read PGD from LFI
LOGICAL :: LFAHIS  = .TRUE.        ! Default is read SURFEX historic data when LFMREAD is true
LOGICAL :: LPGDFWR = .FALSE.       ! Default is not write PGD
LOGICAL :: LHISFWR = .TRUE.        ! Default is write historical data
LOGICAL :: LFTZERO = .TRUE.        ! Force SURFEX fields to 0 in extension zone

INTEGER(KIND=JPIM), PARAMETER :: NSURFEXCTLMAX = 3_JPIM
INTEGER(KIND=JPIM) :: NSURFEXCTL = NSURFEXCTLMAX

CHARACTER(LEN=4), PARAMETER :: CPREFIX_SFX1 = 'SFX.', &
                             & CPREFIX_SFX2 = 'X'

SAVE

END MODULE YOMMSE
