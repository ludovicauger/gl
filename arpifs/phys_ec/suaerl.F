      SUBROUTINE SUAERL

!**** *SUAERL*   - INITIALIZE COMMON YOEAER

!     PURPOSE.
!     --------
!           INITIALIZE YOEAER, THE COMMON THAT CONTAINS THE
!           RADIATIVE CHARACTERISTICS OF THE AEROSOLS

!**   INTERFACE.
!     ----------
!              -----        -----

!        EXPLICIT ARGUMENTS :
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        COMMON YOEAER

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE "IFS MODEL"

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 88-02-15
!     ------------------------------------------------------------------

      USE YOESW    , ONLY : RAER

!      ----------------------------------------------------------------

!*       1.    SHORTWAVE COEFFICIENTS
!              ----------------------

!      Initialised in SUAERSn depending on NSW number of SW spectral 
!      intervals

!      ----------------------------------------------------------------

!*       2.    LONGWAVE COEFFICIENTS
!              ---------------------

      RAER  = RESHAPE((/
     &          .038520, .037196, .040532, .054934, .038520
     &        , .12613 , .18313 , .10357 , .064106, .126130
     &        , .012579, .013649, .018652, .025181, .012579
     &        , .011890, .016142, .021105, .028908, .011890
     &        , .013792, .026810, .052203, .066338, .013792 /)
     & ,SHAPE=(/5,5/))

!      ----------------------------------------------------------------

      RETURN
      END SUBROUTINE SUAERL
