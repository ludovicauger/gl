SUBROUTINE ASRETC1(LDIO,KM,KSTAB,KLENB,KLENGPB,PAOA1,PSOA1,PGPB,PBUF)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGNH    ,NDGSA    ,NDGEN    ,&
            &NGTC     ,NLEI3    ,NLEITC2
USE YOMGEM   , ONLY : NDGLU

#ifdef DOC

!**** *ASRETC1* - Recombine antisymmetric and symmetric parts
!                 Variables treated here are transmission coefficients.
!                 No meridian derivatives are computed.

!     Purpose.
!     --------
!        To recombine the antisymmetric and symmetric parts of the Fourier
!        arrays and update the correct parts of the transformed variables.

!**   Interface.
!     ----------
!       *CALL* *ASRETC1(...)

!        Explicit arguments :
!        --------------------

!          INPUT:
!            LDIO        - IO scheme or not.
!            KM          - zonal wavenumber.
!            KSTAB       - start adresses in fourier buffer.
!            KLENB       - first dimension of IO buffer.
!            KLENGPB     - length of fourier buffer.
!            PAOA1       - antisymmetric part of Fourier
!                          fields for zonal wavenumber KM.
!            PSOA1       - symmetric part of Fourier
!                          fields for zonal wavenumber KM.

!          OUTPUT:
!            PGPB        - fourier buffer.
!            PBUF        - IO buffer.

!        Implicit arguments :
!        --------------------

!          INPUT:
!            * yomdim:
!            NLEITC2     - number of 2D spectral fields to be transformed
!                          for transmission coefficients.
!            NDGL        - number of Gaussian/Lobatto latitudes (not
!                          including extra-polar latitudes).
!            NDGNH       - half of the even integer > or = the number
!                          of Gaussian/Lobatto latitudes.
!            NDGSA       - lower bound for Gaussian/Lobatto latitudes.
!                          KNDGSA < or = 1.
!            NDGEN       - upper bound for Gaussian/Lobatto latitudes.
!                          KNDGEN > or = KNDGL.
!            NLEI3       - first dimension of PAOA and PSOA.
!                          currently equal to kndgnh+mod(kndgnh,2).
!            * yomgem:
!            NDGLU       - Array of dimension (0:Max(NSMAX,NMSMAX)).
!                          Number of "north hemisphere" Gaussian/Lobatto
!                          latitudes where the zonal wavenumber KM is
!                          represented.
!            * yomios:   - NIOFOUTC1,NTABITTC to be introduced later when
!                          coding IO scheme.

!     Method.
!     -------

!     Externals.
!     ----------
!       Calls ASRETC1B.
!       Is called by LTINV.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about spectral transforms.

!     Author.
!     -------
!        K. YESSAD (METEO-FRANCE/CNRM/GMAP).

!     Modifications.
!     --------------
!        Original : 96-08-30
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of obsolete comments about poles.
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLENB
INTEGER_M :: KLENGPB
INTEGER_M :: KM

!     DUMMY LOGICAL SCALARS
LOGICAL LDIO




!     INPUT:
INTEGER_M,INTENT(IN) :: KSTAB(NDGSA:NDGEN)
REAL_B,INTENT(IN) :: PAOA1(0:NLEI3,NLEITC2)
REAL_B,INTENT(IN) :: PSOA1(0:NLEI3,NLEITC2)
!     OUTPUT:
REAL_B,INTENT(OUT) :: PGPB(KLENGPB)
REAL_B,INTENT(OUT) :: PBUF(KLENB,NDGL)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFLDS

!     Interface not yet coded.

!     ------------------------------------------------------------------

!*       1.    ALL TRANSMISSION COEFFICIENTS.
!              ------------------------------

IFLDS=NGTC
CALL ASRETC1B(KM,LDIO,IFLDS,NDGL,NDGNH,NDGSA,NDGEN &
             &,NDGLU(KM),NLEI3,KSTAB,KLENB,KLENGPB &
             &,PAOA1(0,1),PSOA1(0,1),PGPB,PBUF)

!     ------------------------------------------------------------------

!*       2.   WRITE OUT BUFFER.
!             -----------------

!     Not yet coded.
!     unit NIOFOUTC1 for transm coef equivalent to NIOFOU1 for state var.

!C    IF(LDIO) THEN
!C       CALL MIOCWRIT(NIOFOUTC1,NTABITTC(1,KM),ITBLEN,PBUF)
!C    ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ASRETC1
