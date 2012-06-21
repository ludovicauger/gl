MODULE ELEINVAD_MOD
CONTAINS
SUBROUTINE ELEINVAD(KM,KFC,KF_OUT_LT,PIA)

!**** *ELEINVAD* - Inverse Legendre transform.

!     Purpose.
!     --------
!        Inverse Legendre tranform of all variables(kernel).

!**   Interface.
!     ----------
!        CALL ELEINVAD(...)

!        Explicit arguments :  KM - zonal wavenumber (input-c)
!        --------------------  KFC - number of fields to tranform (input-c)
!                              PIA - spectral fields
!                              for zonal wavenumber KM (input)
!                              PAOA1 - antisymmetric part of Fourier
!                              fields for zonal wavenumber KM (output)
!                              PSOA1 - symmetric part of Fourier
!                              fields for zonal wavenumber KM (output)
!                              PLEPO - Legendre polonomials for zonal
!                              wavenumber KM (input-c)

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   MXMAOP - calls SGEMVX (matrix multiply)
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 00-02-01 From LEINVAD in IFS CY22R1

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE TPM_DIM
USE TPM_GEOMETRY
USE TPM_TRANS

USE TPMALD_DIM
USE TPMALD_FFT

IMPLICIT NONE

INTEGER_M, INTENT(IN)    :: KM,KFC,KF_OUT_LT
REAL_B,    INTENT(OUT)   :: PIA(:,:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IA, IDGLU, IFC, ILA, ILS, IS, ISKIP, ISL, J1, JGL,IOAD1

INTEGER_M :: JJ, JF
REAL_B ZNORM


!     ------------------------------------------------------------------

CALL FFT992(PIA,TALD%TRIGSE,TALD%NFAXE,1,RALD%NDGLSUR,R%NDGL,KFC,-1)

ZNORM=_TWO_*REAL(R%NDGL,JPRB)
  DO JJ=1,1
    DO JF=1,KFC
      PIA(JJ,JF) = (ZNORM/_TWO_) * PIA(JJ,JF)
    ENDDO
  ENDDO

  DO JJ=3,R%NDGL+1
    DO JF=1,KFC
      PIA(JJ,JF) = ZNORM * PIA(JJ,JF)
    ENDDO
  ENDDO


!     ------------------------------------------------------------------


END SUBROUTINE ELEINVAD
END MODULE ELEINVAD_MOD
