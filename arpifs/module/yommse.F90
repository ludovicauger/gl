MODULE YOMMSE

USE PARKIND1, ONLY : JPIM, JPRB

!**** *YOMMSE*  - Store MSE parameters

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO FRANCE*
!      Original : 01-01-2011

!      Modifications :
!      P.Marguinaud : 11-09-2012 : New parameters


IMPLICIT NONE

TYPE TMSE

LOGICAL :: LFMREAD   = .TRUE.        ! Default is read from LFI
LOGICAL :: LFMWRIT   = .TRUE.        ! Default is write to LFI
LOGICAL :: LFAPGD    = .FALSE.       ! Default is read PGD from LFI
LOGICAL :: LFAHIS    = .TRUE.        ! Default is read SURFEX historic data when LFMREAD is true
LOGICAL :: LPGDFWR   = .FALSE.       ! Default is do not write PGD 
LOGICAL :: LHISFWR   = .TRUE.        ! Default is write SURFEX historic data 
LOGICAL :: LFTZERO   = .TRUE.        ! Force SURFEX fields to 0 in extension zone
LOGICAL :: LCHKCFA   = .TRUE.
LOGICAL :: LFP2SX1FA = .FALSE.

INTEGER(KIND=JPIM) :: NSURFEXCTLMAX = 3_JPIM
INTEGER(KIND=JPIM) :: NSURFEXCTL = NSURFEXCTLMAX

CHARACTER(LEN=4) :: CPREFIX_SFX1 = 'SFX.', &
                             & CPREFIX_SFX2 = 'X'

REAL (KIND=JPRB) :: XZSEPS = 1.E-2_JPRB ! Admitted relative difference between model and SURFEX orography

CHARACTER(LEN=128) :: CLSURFEX_FNAME
CHARACTER(LEN=128) :: CLPGD_FNAME

END TYPE TMSE

TYPE(TMSE), POINTER :: YRMSE => NULL()

SAVE

END MODULE YOMMSE
