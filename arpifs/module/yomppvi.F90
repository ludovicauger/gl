MODULE YOMPPVI

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!     Variables for vertical interpolator used for example in FULL-POS or
!     in the observation vertical interpolator.

!     LESCALE: use of ESCALE system in APACHE.
!     LRPPUV_CSTEXT: use of constant top extrapolation in PPUV
!     LRPPUV_CALLITPQ: call to PPITPQ required in PPUV
!     LPPVIVX: if true, limitation on maximum wind velocity 
!     RPPVIVX: maximum wind velocity (m/s)
!     RPPVIVP: pressure threshold (Pa) to limit maximum wind velocity
!     ------------------------------------------------------------------

LOGICAL :: LESCALE
LOGICAL :: LESCALE_T
LOGICAL :: LESCALE_Q
LOGICAL :: LESCALE_U
LOGICAL :: LESCALE_PD
LOGICAL :: LESCALE_GFL
LOGICAL :: LRPPUV_CSTEXT
LOGICAL :: LRPPUV_CALLITPQ
LOGICAL :: LPPVIVX
LOGICAL :: LNOTS_T
REAL(KIND=JPRB) :: RPPVIVX
REAL(KIND=JPRB) :: RPPVIVP

!     ------------------------------------------------------------------
END MODULE YOMPPVI
