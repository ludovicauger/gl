SUBROUTINE EFDIR(KM,KFC,PFFT,KDIM,PWORK,KWORK)

!**** *EFDIR* - Direct Fourier transform

!     Purpose.
!     --------
!        THE SECOND DIRECT FOURIER TRANSFORM



!**   Interface.
!     ----------
!        *CALL* *EFDIR(KFIELD,PWORK,KWORK,PFFT3,PFFT2,KFTM,KM1,KM2)

!        Explicit arguments :
!        --------------------
!                 KFC               : number of 3D fields to be transformed
!                 PWORK(KWORK)      : working area for FFT
!                 PFFT              : fields to be transfomed
!                 KM                : meridian wavenumber


!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!         FFT99- interface to Cray or ECLIB FFT's

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!     Sylvie Malardel and Andras Horanyi *COMPAS/GMAP MICECO*

!     Modifications.
!     --------------
!        Original : 91-12-05
!        Checked  : 95-06-07  F90-LD
!        Modified  : 96-05-20  Patrick Le Moigne: rewrite transforms
!                              according to Arpege.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG
USE YEMDIM   , ONLY : NDGLSUR
USE YEMFFT   , ONLY : TRIGSE   ,NFAXE


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDIM, KFC
INTEGER_M :: KM
INTEGER_M :: KWORK
!     LOCAL SCALARS
INTEGER_M :: IJUMP



REAL_B :: PWORK(KWORK)
REAL_B :: PFFT (KDIM,NDGLSUR)

!*    1. CALL THE FFT-S
!     -------------------

IJUMP=1
CALL FFT99(PFFT,PWORK,TRIGSE,NFAXE,KDIM,IJUMP,NDGLG,KFC,-1)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EFDIR
