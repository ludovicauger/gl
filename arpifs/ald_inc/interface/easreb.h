SUBROUTINE EASREB(LDIO,KFIELD,KSTAB,KLENB,KLENGPB,KM,KMLOC,&
                 &PFFT,PGPB,PBUF)
!
!**** *EASREB* - Interface between the Fourier buffers and the temporary
!                         working array of FFT
!     Purpose.
!     --------
!        To do the interface between the Fourier buffers and the
!        temporary working array of the meridional FFT
!
!**   Interface.
!     ----------
!     *CALL* *EASREB(...)*
!
!        Explicit arguments :
!        -------------------
!                              KSTAB   - start addresses in Fourier buffer
!                              KLENB   - first dimension of I/O buffer
!                              KLENGPB - length of Fourier buffer
!                              PGPB    - Fourier space buffer
!                              PFFT    - temporary working array of the
!                                           meridional FFT
!                              KM      - zonal wavenumber
!
!        Implicit arguments :  None
!        --------------------
!
!     Method.
!     -------
!
!     Externals.   None.
!     ----------
!
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation
!
!     Author.
!     -------
!        ALADIN/MICECO
!
!     Modifications.
!     --------------
!        Original : 92-04-29
!        Checked  : 95-06-07  F90-LD
!        Modified : 96-05-20  Patrick Le Moigne: rewrite transforms
!                             according to Arpege.
!     ------------------------------------------------------------------
!
#include "tsmbkind.h"

USE YEMDIM   , ONLY : NDGLSUR
USE YOMDIM   , ONLY : NDGLG
!

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFIELD
INTEGER_M :: KLENB
INTEGER_M :: KLENGPB
INTEGER_M :: KM
INTEGER_M :: KMLOC

!     DUMMY LOGICAL SCALARS
LOGICAL LDIO

REAL_B :: PGPB(:)
REAL_B :: PFFT(NDGLSUR,2*KFIELD)
INTEGER_M :: KM,KMLOC,KFIELD,KLENB
REAL_B :: PBUF(KLENB,NDGLG)
INTEGER_M :: KSTAB(:)
LOGICAL LDIO
END SUBROUTINE EASREB
