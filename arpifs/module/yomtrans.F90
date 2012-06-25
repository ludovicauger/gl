MODULE YOMTRANS

USE PARKIND1  ,ONLY : JPIM, JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    SPECTRAL TRANSFORMS CONTROL VARIABLES

!     NPROMATR : max. number of fields to be transformed at each call in
!                arpege/ifs inverse transforms
!                = 0 : all fields
!                > 0 : such number of fields
!     NEPROMATR : max. number of fields to be transformed at each call in
!                aladin inverse transforms
!                = 0 : all fields
!                > 0 : such number of fields
!     RDISTR_E  : between 0. and 1. (debault 0.) part of E zone that will
!                 be distributed   
!     JPMAX_RESOL : maximum number of resolutions
!     NMAX_RESOL  : number of computed resolutions
!     LETRANS     : kind of transform (LAM or Global), for each resolution.
!                  .TRUE. if the current resolution is LAM, .FALSE. if Global

INTEGER(KIND=JPIM), PARAMETER :: JPMAX_RESOL=50
LOGICAL            :: LETRANS(JPMAX_RESOL)=.FALSE.
INTEGER(KIND=JPIM) :: NMAX_RESOL
INTEGER(KIND=JPIM) :: NPROMATR
INTEGER(KIND=JPIM) :: NEPROMATR
REAL(KIND=JPRB) :: RDISTR_E 
LOGICAL         :: LMONO_TRANS
!     ------------------------------------------------------------------
END MODULE YOMTRANS
