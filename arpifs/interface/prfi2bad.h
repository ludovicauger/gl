SUBROUTINE PRFI2BAD(LDIO,KFIELD,KSTAB,KLENB,KLENGPB,KM,KMLOC,&
                    &PAIA,PSIA,PGPB,PBUF,KDIM)

!**** *PRFI2BAD* - Prepare input work arrays for direct transform

!     Purpose.
!     --------
!        To extract the Fourier fields for a specific zonal wavenumber
!        and put them in an order suitable for the direct Legendre
!        tranforms, i.e. split into symmetric and anti-symmetric part.

!**   Interface.
!     ----------
!     *CALL* *PRFI2BAD(..)*

!        Explicit arguments :  LDIO - IO scheme or not
!        -------------------   KFIELD - number of fields
!                              KSTAB  - addresse for rows in Fourier buffer
!                              KLENB  - first dimension of IO buffer
!                              KLENGPB - length of Fourier buffer
!                              KM - zonal wavenumber
!                              KMLOC - local zonal wavenumber
!                              PAOA - antisymmetric part of Fourier
!                              fields for zonal wavenumber KM
!                              PSOA - symmetric part of Fourier
!                              fields for zonal wavenumber KM
!                              PGPB - Fourier buffer
!                              PBUF  - IO buffer

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 90-07-01
!        L. Isaksen 96-02-20 - Adapted for Message Passing
!        Modified : 04/06/99 D.Salmond : change order of AIA and SIA
!        C. Temperton 99-06-15 - Bugfix for LMESSP=.FALSE.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG    ,NDGNH    ,NLED1    ,NLED2    ,&
            &NSTALB   ,NSTAUB
USE YOMGEM   , ONLY : NDGLU
USE YOMGT0B  , ONLY : NSTAGT1B ,NPNTGTB1
USE YOMCT0   , ONLY : LMESSP
USE YOMMP    , ONLY : NPROCL


IMPLICIT NONE

LOGICAL,INTENT(IN)  :: LDIO
INTEGER_M,INTENT(IN)  :: KFIELD,KLENB,KLENGPB,KM,KMLOC,KDIM
INTEGER_M,INTENT(IN)  :: KSTAB(NSTALB:NSTAUB)
REAL_B   ,INTENT(IN)  :: PAIA(KDIM,0:NLED1),PSIA(KDIM,0:NLED1)
REAL_B   ,INTENT(OUT) :: PGPB(:)
REAL_B   ,INTENT(OUT) :: PBUF(:,:)
END SUBROUTINE PRFI2BAD
