SUBROUTINE PRFITC2(LDIO,KM,KSTAB,KLENB,KLENGPB,PGPB,PBUF,PAIA,PSIA)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGNH    ,NDGSA    ,NDGEN    ,&
            &NGTC     ,NLED1    ,NLEDTC2
USE YOMGEM   , ONLY : NDGLU

#ifdef DOC

!**** *PRFITC2* - Prepare input work arrays for direct transform
!                 Variables treated here are transmission coefficients.

!     Purpose.
!     --------
!        To extract the Fourier fields for a specific zonal wavenumber
!        and put them in an order suitable for the direct Legendre
!        tranforms, i.e. split into symmetric and anti-symmetric part.

!**   Interface.
!     ----------
!        *CALL* *PRFITC2(...)

!        Explicit arguments : 
!        --------------------
!          INPUT:
!            LDIO        - IO scheme or not.
!            KM          - zonal wavenumber.
!            KSTAB       - start adresses in fourier buffer.
!            KLENB       - first dimension of IO buffer.
!            KLENGPB     - length of fourier buffer.
!            PGPB        - fourier buffer.
!            PBUF        - IO buffer.

!          OUTPUT:
!            PAIA1       - antisymmetric part of Fourier
!                          fields for zonal wavenumber KM.
!            PSIA1       - symmetric part of Fourier
!                          fields for zonal wavenumber KM.

!        Implicit arguments :
!        --------------------

!          INPUT:
!            * yomdim:
!            NLEDTC2     - number of 2D spectral fields to be transformed
!                          for transmission coefficients.
!            NDGL        - number of Gaussian/Lobatto latitudes (not
!                          including extra-polar latitudes).
!            NDGNH       - half of the even integer > or = the number
!                          of Gaussian/Lobatto latitudes.
!            NDGSA       - lower bound for Gaussian/Lobatto latitudes.
!                          KNDGSA < or = 1.
!            NDGEN       - upper bound for Gaussian/Lobatto latitudes.
!                          KNDGEN > or = KNDGL.
!            NLED1       - first dimension of PAIA and PSIA.
!                          currently equal to kndgnh+mod(kndgnh,2).
!            * yomgem:
!            NDGLU       - Array of dimension (0:Max(NSMAX,NMSMAX)).
!                          Number of "north hemisphere" Gaussian/Lobatto
!                          latitudes where the zonal wavenumber KM is
!                          represented.
!            * yomios:   - NIOFOUTC1,NTABDTCATC to be introduced later when
!                          coding IO scheme.

!     Method.
!     -------
!     Externals.
!     ----------
!       Calls MIOCREAD,PRFITC2B.
!       Is called by LTDIR.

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
REAL_B,INTENT(IN) :: PGPB(KLENGPB)
REAL_B,INTENT(IN) :: PBUF(KLENB,NDGL)
!     OUTPUT:
REAL_B,INTENT(OUT) :: PAIA(0:NLED1,NLEDTC2)
REAL_B,INTENT(OUT) :: PSIA(0:NLED1,NLEDTC2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFLDS

!     Interface not yet coded.

!     ------------------------------------------------------------------

!*       1.   READ IN BUFFER.
!             -----------------

!     Not yet coded.
!     unit NIOFOUTC1 for transm coef equivalent to NIOFOU1 for state var.

!C    IF(LDIO) THEN
!C       ITBLEN=NBLFOUTC*NDGL
!C       CALL MIOCREAD(NIOFOUTC1,NTABDTCATC(1,KM),ITBLEN,PBUF)
!C    ENDIF

!     ------------------------------------------------------------------

!*       2.    EXTRACT SYM./ANTISYM. FIELDS FROM TIME T+1.
!              -------------------------------------------

IFLDS=NGTC
CALL PRFITC2B(KM,LDIO,IFLDS,NDGL,NDGNH,NDGSA,NDGEN &
             &,NDGLU(KM),NLED1,NLEDTC2,KSTAB,KLENB,KLENGPB &
             &,PGPB,PBUF,PAIA,PSIA)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE PRFITC2
