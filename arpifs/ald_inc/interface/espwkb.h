SUBROUTINE ESPWKB(KFLSUR,KFIRST,KLAST,KFTM,KM1,KM2,PSPEC,PFFT)
!
!**** *ESPWKB* - Interface between the temporary working array of FFT and
!                                   spectral array
!
!     Purpose.
!     --------
!               TO DO AN INTERFACE BETWEEN THE TEMPORARY WORKING ARRAY OF
!               MERIDIONAL FFT AND THE SPECTRAL ARRAYS
!
!
!**   Interface.
!     ----------
!       *CALL* *ESPWKB(KFLSUR,KFLEV,KFTM,KM1,KM2,PSPEC,PFFT)
!
!
!        Explicit arguments :  KFLSUR - the first dimension of spectral
!        --------------------                    fields
!                     KFIRST,KLAST    - first and last field
!                              KM1    - 1st limit of the multitasking
!                              KM2    - 2nd limit of the multitasking
!                              KFTM   - 2*(KM2-KM1+1)
!                 PSPEC(KFLSUR,NSEFRE)- the spectral array (input)
!             PFFT(NDGLSUR,KLAST-KFIRST+1,KFTM)- the temporary working array
!                                             (output)
!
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
END SUBROUTINE ESPWKB
