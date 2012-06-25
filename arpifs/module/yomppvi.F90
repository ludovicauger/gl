MODULE YOMPPVI

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!     Variables for vertical interpolator used for example in FULL-POS or
!     in the observation vertical interpolator.

!     LESCALE: use of ESCALE system in APACHE.
!     LRPPUV_CSTEXT: use of constant top extrapolation in PPUV
!     LRPPUV_CALLITPQ: call to PPITPQ required in PPUV
!     ------------------------------------------------------------------

LOGICAL :: LESCALE
LOGICAL :: LRPPUV_CSTEXT
LOGICAL :: LRPPUV_CALLITPQ

!     ------------------------------------------------------------------
END MODULE YOMPPVI
