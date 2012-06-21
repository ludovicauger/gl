SUBROUTINE ASRE1FHD(LDIO,KFIELD,KFLD2,KSTAB,KLENB,KLENGPB,KM,&
 &KMLOC,PAOA,PSOA,PGPB,PBUF,KDIM)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG    ,NDGNH    ,NFLEVL   ,NLEI2,   NLEI3    ,&
            &NSTALB   ,NSTAUB
USE YOMCT0   , ONLY : LMESSP
USE YOMGEM   , ONLY : NDGLU
USE YOMGT0B  , ONLY : NPNTGTB1
USE YOMMP    , ONLY : NPROCL   ,NPSP

#ifdef DOC

!**** *ASRE1FHD* - Recombine antisymmetric and symmetric parts,
!                  perform horizontal diffusion in Fourier space


!     Purpose.
!     --------
!        To recombine the antisymmetric and symmetric parts of the
!        Fourier arrays, perform horizontal diffusion in Fourier space 
!        and update the correct parts of the state  variables.

!**   Interface.
!     ----------
!        *CALL* *ASRE1FHD(..)

!        Explicit arguments :  LDIO - IO scheme or not
!        -------------------   KFIELD - number of fields
!                              KFLD2 - maximal number of fields 
!                              KSTAB  - start adresses in Fourier buffer
!                              KLENB  - first dimension of IO buffer
!                              KLENGPB - length of fourier buffer
!                              KM - zonal wavenumber
!                              KMLOC - local version of KM
!                              PAOA - antisymmetric part of Fourier
!                              fields for zonal wavenumber KM
!                              PSOA - symmetric part of Fourier
!                              fields for zonal wavenumber KM
!                              PGPB - Fourier buffer
!                              PBUF  - IO buffer
!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.   FGPHD, BRPTOBL
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        Mikhail TOLSTYKH (recombination derived from ASRE1B)

!     Modifications.
!     --------------
!        Original : 24-10-96
!        Modified : 04/06/99 D.Salmond : change order of AOA1 and SOA1

!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFIELD
INTEGER_M :: KFLD2
INTEGER_M :: KLENB
INTEGER_M :: KLENGPB
INTEGER_M :: KM
INTEGER_M :: KMLOC
INTEGER_M :: KDIM

!     DUMMY LOGICAL SCALARS
LOGICAL LDIO



REAL_B :: PSOA(KDIM,0:NLEI3),      PAOA(KDIM,0:NLEI3)
REAL_B :: PGPB(:)
REAL_B :: PBUF(KLENB,NDGLG)
INTEGER_M :: KSTAB(NSTALB:NSTAUB)

END SUBROUTINE ASRE1FHD
