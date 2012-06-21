MODULE YOMALIM

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!*
!      YOMALIM - ANALYSIS NUMERICAL CONSTANTS
!                      DEFINED IN SUBROUTINE SUALIM

!        D. VASILJEVIC     ECMWF    06/03/1990

!     ANALYSIS NUMERICAL CONSTANTS
!     VARIABLE / TYPE /                   MEANING                      /
!     --------   ----                     -------
!      NFLLIM(0:3) I      FLAG LIMITS (0,1,2,3)

INTEGER(KIND=JPIM) :: NFLLIM(0:3)

!     ------------------------------------------------------------------

END MODULE YOMALIM
