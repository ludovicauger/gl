SUBROUTINE EFINV(KM,KFC,PWORK,KWORK,PFFT)

!**** *EFINV* - Inverse Fourier transform

!     Purpose.
!     --------
!        INVERSE FOURIER TRANSFORM FROM SPECTRAL SPACE TO FOURIER SPACE


!**   Interface.
!     ----------
!        *CALL* *EFINV(KM,IFC,PWORK,KWORK,PFFT)

!        Explicit arguments :
!        --------------------
!                 PWORK(KWORK)    : working array for the FFT
!                 PFFT            : array to be transformed
!                 KM              : zonal wavenumber


!        Implicit arguments :
!        --------------------

!     Method.
!     -------



!     Externals.
!     ----------
!         FFT99 - from ECLIB (see ECLIB documentation)

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation


!     Author.
!     -------
!     Sylvie Malardel and Andras Horanyi *COMPAS/GMAP MICECO*

!     Modifications.
!     --------------
!        Original : 91-12-05
!        Modified  : 96-05-20  Patrick Le Moigne: rewrite transforms
!                              according to Arpege.
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG
USE YEMDIM   , ONLY : NDGLSUR
USE YEMFFT   , ONLY : TRIGSE   ,NFAXE


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFC
INTEGER_M :: KM
INTEGER_M :: KWORK




REAL_B :: PWORK(KWORK)
REAL_B :: PFFT(NDGLSUR,KFC)

!     ------------------------------------------------------------------

!*     1. CALL FFT-S
!      -------------


CALL FFT99(PFFT,PWORK,TRIGSE,NFAXE,1,NDGLSUR,NDGLG,KFC,1)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EFINV
