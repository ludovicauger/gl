      SUBROUTINE SUCLOP

!**** *SUCLOP*  - INITIALIZE COMMON YOECLOP

!     PURPOSE.
!     --------
!           INITIALIZE YOMCLOP, WITH CLOUD OPTICAL PARAMETERS

!**   INTERFACE.
!     ----------
!        *CALL*  SUCLOP
!     FROM *SUECRAD*

!        EXPLICIT ARGUMENTS :
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        COMMON YOECLOP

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
!        JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 92-02-29
!     ------------------------------------------------------------------

      USE YOECLOP  , ONLY : RYFWCA   ,RYFWCB   ,RYFWCC   ,RYFWCD   ,
     &            RYFWCE   ,RYFWCF   ,REBCUA   ,REBCUB   ,REBCUC   ,
     &            REBCUD   ,REBCUE   ,REBCUF   ,REBCUG   ,REBCUH   ,
     &            REFFIA   ,REFFIB   ,RTIW     ,RRIW

      IMPLICIT LOGICAL(L)

!      ----------------------------------------------------------------

!* Ice cloud properties - crystal: adapted from Ebert and Curry, 1992

! SW : 2 spectral intervals

      REBCUA(1)= 3.448E-03
      REBCUA(2)= 3.448E-03
      REBCUB(1)= 2.431
      REBCUB(2)= 2.431
      REBCUC(1)= 0.99999
      REBCUC(2)= 0.975634
      REBCUD(1)= 0.
      REBCUD(2)= 2.487E-04
      REBCUE(1)= 0.7661
      REBCUE(2)= 0.7866
      REBCUF(1)= 5.851E-04
      REBCUF(2)= 5.937E-04

! LW : spectrally averaged with reference Planck function at 257 K

      REBCUG= 1.07677
      REBCUH= 0.00267

! Ice particle Effective Radius as a function of LWC

      REFFIA= 40.
      REFFIB=  0.

!* Water cloud properties - from Fouquart (1987)

! SW : 2 spectral intervals: parameters as a function of Reff

      RYFWCA(1)= 0.
      RYFWCA(2)= 0.
      RYFWCB(1)= 1.5
      RYFWCB(2)= 1.5
      RYFWCC(1)= 0.9999
      RYFWCC(2)= 0.9988
      RYFWCD(1)= 5.000E-04
      RYFWCD(2)= 2.500E-03
      RYFWCE(1)= 0.5
      RYFWCE(2)= 0.05
      RYFWCF(1)= 0.865
      RYFWCF(2)= 0.910

!* Liquid/Solid water transition

      RTIW= 263.
      RRIW= 20.

!     ------------------------------------------------------------------

      END SUBROUTINE SUCLOP
