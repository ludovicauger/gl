      SUBROUTINE SUCLOP15

!**** *SUCLOP15*  - INITIALIZE COMMON YOMCLOP15
!****               FROZEN VERSION (CYCLE 15) OF SUCLOP

!     PURPOSE.
!     --------
!           INITIALIZE YOMCLOP15, WITH CLOUD OPTICAL PARAMETERS

!**   INTERFACE.
!     ----------
!        *CALL*  SUCLOP15
!     FROM *SUPHEC*

!        EXPLICIT ARGUMENTS :
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        COMMON YOMCLOP15

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        NONE

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE
!     "INTEGRATED FORECASTING SYSTEM"

!     AUTHOR.
!     -------
!        96-11: Ph. Dandin. Meteo-France
!        ORIGINAL : J.-J. MORCRETTE         *ECMWF*

!     MODIFICATIONS.
!     --------------

!     ------------------------------------------------------------------

      USE YOMCLOP15, ONLY : RYFWCA15 ,RYFWCB15 ,RYFWCC15 ,RYFWCD15 ,
     &            RYFWCE15 ,RYFWCF15 ,REBCUA15 ,REBCUB15 ,REBCUC15 ,
     &            REBCUD15 ,REBCUE15 ,REBCUF15 ,REBCUG15 ,REBCUH15 ,
     &            REFFIA15 ,REFFIB15 ,RTIW15   ,RRIW15

      IMPLICIT LOGICAL(L)

!      ----------------------------------------------------------------

!* Ice cloud properties - crystal: adapted from Ebert and Curry, 1992

! SW : 2 spectral intervals

      REBCUA15(1)= 3.448E-03
      REBCUA15(2)= 3.448E-03
      REBCUB15(1)= 2.431
      REBCUB15(2)= 2.431
      REBCUC15(1)= 0.99999
      REBCUC15(2)= 0.975634
      REBCUD15(1)= 0.
      REBCUD15(2)= 2.487E-04
      REBCUE15(1)= 0.7661
      REBCUE15(2)= 0.7866
      REBCUF15(1)= 5.851E-04
      REBCUF15(2)= 5.937E-04

! LW : spectrally averaged with reference Planck function at 257 K

      REBCUG15= 1.07677
      REBCUH15= 0.00267

! Ice particle Effective Radius as a function of LWC

      REFFIA15= 40.
      REFFIB15=  0.

!* Water cloud properties - from Fouquart (1987)

! SW : 2 spectral intervals: parameters as a function of Reff

      RYFWCA15(1)= 0.
      RYFWCA15(2)= 0.
      RYFWCB15(1)= 1.5
      RYFWCB15(2)= 1.5
      RYFWCC15(1)= 0.9999
      RYFWCC15(2)= 0.9988
      RYFWCD15(1)= 5.000E-04
      RYFWCD15(2)= 2.500E-03
      RYFWCE15(1)= 0.5
      RYFWCE15(2)= 0.05
      RYFWCF15(1)= 0.865
      RYFWCF15(2)= 0.910

!* Liquid/Solid water transition

      RTIW15= 263.
      RRIW15= 20.

!     ------------------------------------------------------------------

      END SUBROUTINE SUCLOP15
