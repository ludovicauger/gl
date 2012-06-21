SUBROUTINE EPRFIB(LDIO,KFIELD,KSTAB,KLENB,KM,KMLOC,PFFT &
                 &,PGPB,PBUF)

!**** *EPRFIB* - Interface between the Fourier buffers and the temporary
!                         working array of FFT
!     Purpose.
!     --------
!        To do the interface between the Fourier buffers and the
!        temporary working array of the meridional FFT

!**   Interface.
!     ----------
!     *CALL* *EPRFIB(KSTAB,KLENB,KLENGPB,KFLEV,PGPB,PFFT,KM1,KM2,KFTM)

!        Explicit arguments :
!        -------------------
!                 KFLDS   : number of fileds to extract
!                 PFFT    : temporary working array of the meridional FFT
!                 KM      : meridional wavenumber
!                 PBUF    : IO buffer

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        ALADIN/MICECO

!     Modifications.
!     --------------
!        Original : 92-04-29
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
REAL_B   ,INTENT(OUT) :: PFFT(:,:)
REAL_B   ,INTENT(IN) ::  PBUF(:,:)
REAL_B   ,INTENT(IN) ::  PGPB(:)

END SUBROUTINE EPRFIB
