SUBROUTINE EFDIRAD(KM,KFC,PFFT,KDIM,PWORK,KWORK)

!**** *EFDIRAD* - Direct Fourier transform - adjoint

!     Purpose.
!     --------
!        THE SECOND DIRECT FOURIER TRANSFORM



!**   Interface.
!     ----------
!        *CALL* *EFDIRAD(KM,KFC,PFFT,PWORK,KWORK)

!        Explicit arguments :
!        --------------------
!                 KM                : meridional wavenumber
!                 KFC               : number of 3D fields to be transformed
!                 PFFT              : fields to be transfomed
!                 PWORK(KWORK)      : working area for FFT
!                 KWORK             : length of working array

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!         FFT99AD - interface to Cray or ECLIB FFT's

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation on TL and AD

!     Author.
!     -------
!     Andras Horanyi CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : 95-07-27
!        Modified : 96-08-07 A. Horanyi: rewrite transforms
!                            according to ARPEGE (based on EFDIR)
!        Modified : 99-11-15 H. HADDOUCH: rewrite transforms
!                            according to ARPEGE 

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG
USE YEMDIM   , ONLY : NDGLSUR
USE YEMFFT   , ONLY : TRIGSE   ,NFAXE


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDIM,KFC
INTEGER_M :: KM
INTEGER_M :: KWORK



REAL_B :: PWORK(KWORK)
REAL_B :: PFFT (KDIM,NDGLSUR)

!*    1. CALL THE FFT-S
!     -------------------


CALL FFT99AD(PFFT,PWORK,TRIGSE,NFAXE,KDIM,1,NDGLG,KFC,-1)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EFDIRAD
