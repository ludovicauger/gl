SUBROUTINE EWKSPB(KFLSUR,KFIRST,KLAST,KFTM,KM1,KM2,PSPEC,PFFT)
!
!**** *EWKSPB* - Interface between temporary working arrays of FFT and the
!                 spectral array
!
!     Purpose.
!     --------
!               TO DO AN INTERFACE BETWEEN THE TEMPORARY WORKING ARRAY
!               OF MERIDIONAL FFT AND THE SPECTRAL ARRAY
!
!
!**   Interface.
!     ----------
!       *CALL* *EWKSPB(KFLSUR,KFIRST,KLAST,,KFTM,KM1,KM2,PSPEC,PFFT)
!
!
!
!        Explicit arguments :
!        --------------------
!
!             KFLSUR - the first dimension of the spectral arrays
!      KFIRST,KLAST  - first field, last field
!             KM1    - the first  limit of multitasking
!             KM2    - the second limit of multitasking
!             KFTM   - 2*(KM2-KM1+1)
!  PFFT(NDGLSUR,KFLEV,NFTM) - temporary working array(input)
!  PSPEC(KFLSUR,NSEFRE)     - spectral array(output)
!
!        Implicit arguments :  None
!        --------------------
!
!     Method.
!     -------
!
!     Externals.
!     ----------
!
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation
!
!     Author.
!     -------
!            Sylvie Malardel and Andras Horanyi *COMPAS/GMAP MICECO*
!
!     Modifications.
!     --------------
!        Original : 92-02-06
!
!     ------------------------------------------------------------------
!
#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSEFRE
USE YEMDIM   , ONLY : NDGLSUR
!

IMPLICIT NONE
REAL_B :: PSPEC(KFLSUR,NSEFRE)
REAL_B :: PFFT(NDGLSUR,KLAST-KFIRST+1,KFTM)
!
END SUBROUTINE EWKSPB
