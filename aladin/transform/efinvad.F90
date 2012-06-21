SUBROUTINE EFINVAD(KM,KFC,PWORK,KWORK,PFFT)

!**** *EFINVAD* - Inverse Fourier transform - adjoint

!     Purpose.
!     --------
!        INVERSE FOURIER TRANSFORM FROM SPECTRAL SPACE TO FOURIER SPACE


!**   Interface.
!     ----------
!        *CALL* *EFINVAD(KM,KFC,PWORK,KWORK,PFFT)

!        Explicit arguments :
!        --------------------

!                 KM              : zonal wavenumber
!                 KFC             : number of fields
!                 PWORK(KWORK)    : working array for the FFT
!                 KWORK           : the length of working array
!                 PFFT            : array to be transformed


!        Implicit arguments :
!        --------------------

!     Method.
!     -------



!     Externals.
!     ----------
!         FFT99AD - from ECLIB (see ECLIB documentation)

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
!                            according to ARPEGE (based on EFINV)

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


CALL FFT99AD(PFFT,PWORK,TRIGSE,NFAXE,1,NDGLSUR,NDGLG,KFC,1)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EFINVAD
