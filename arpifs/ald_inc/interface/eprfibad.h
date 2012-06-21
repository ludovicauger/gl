SUBROUTINE EPRFIBAD(LDIO,KFIELD,KSTAB,KLENB,KM,KMLOC,PFFT &
                  &,PGPB,PBUF)

!**** *EPRFIBAD* - Interface between the Fourier buffers and the temporary
!                         working array of FFT - adjoint
!     Purpose.
!     --------
!        To do the interface between the Fourier buffers and the
!        temporary working array of the meridional FFT

!**   Interface.
!     ----------
!     *CALL* *EPRFIBAD(LDIO,KFIELD,KSTAB,KLENB,KM,PFFT,PBUF)

!        Explicit arguments :
!        -------------------
!                 LDIO    : IO scheme or not
!                 KFIELD  : number of fields
!                 KSTAB   : start addresses in Fourier buffer
!                 KLENB   : first dimension of I/O buffer
!                 KM      : meridional wavenumber
!                 PFFT    : temporary working array of the meridional FFT
!                 PBUF    : IO buffer

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.   Fourier space buffers
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation on TL and AD

!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : 95-07-27
!        Modified : 96-08-12 A. Horanyi: rewrite transforms
!                            according to ARPEGE (based on EPRFIB)
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG    ,NSTALB   ,NSTAUB
USE YOMCT0   , ONLY : LMESSP
USE YOMMP    , ONLY : NPROCL
USE YOMGT0B  , ONLY : NSTAGT1B ,NPNTGTB1


IMPLICIT NONE




LOGICAL,INTENT(IN)  :: LDIO
INTEGER_M,INTENT(IN)  :: KFIELD,KLENB,KM,KMLOC
INTEGER_M,INTENT(IN)  :: KSTAB(NSTALB:NSTAUB)
REAL_B   ,INTENT(IN)  :: PFFT(:,:)
REAL_B   ,INTENT(IN)  :: PBUF(:,:)
REAL_B   ,INTENT(OUT) :: PGPB(:)

END SUBROUTINE EPRFIBAD
