SUBROUTINE PRFI1(KM,PIA,PSPVOR,PSPDIV,PSPHV,PSPSV,PSPSP)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFTHER   ,NFPASS   ,NLEI1    ,NLEI2
USE YOMLAP   , ONLY : NASM0
USE YOMMP    , ONLY : NPSP

#ifdef DOC

!**** *PRFI1* - Prepare spectral fields for inverse Legendre transform

!     Purpose.
!     --------
!        To extract the spectral fields for a specific zonal wavenumber
!        and put them in an order suitable for the inverse Legendre           .
!        tranforms.The ordering is from NSMAX to KM for better conditioning.
!        Elements 1,2 and NLCM(KM)+1 are zeroed in preparation for computing
!        u,v and derivatives in spectral space.

!**   Interface.
!     ----------
!        *CALL* *PRFI1(KM,PIA,PSPVOR,PSPDIV,PSPHV,
!                      PSPSV,PSPSP)

!        Explicit arguments :  KM     - zonal wavenumber
!        ------------------    PIA    - spectral components for transform
!                              PSPVOR - vorticity
!                              PSPDIV - divergence
!                              PSPHV  - thermodynamic variables
!                              PSPSV  - passiv scalar variables
!                              PSPSP  - surface pressure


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
!        Original : 87-11-25
!        Modified : 91-07-01 Philippe Courtier/Mats Hamrud - Rewrite
!                            for uv formulation
!        Modified : 94-08-02 R. El Khatib - interface to PRFI1B
!        MPP Group: 95-10-01 Support for Distributed Memory version
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER_M,INTENT(IN) :: KM
REAL_B :: PIA(NLEI1,NLEI2)
REAL_B :: PSPVOR(:,:)  ,PSPDIV(:,:)
REAL_B :: PSPHV (:,:,:),PSPSV (:,:,:)
REAL_B :: PSPSP (:)
! === END OF INTERFACE BLOCK ===

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDIV, IFIRST, ILAST, IPASS, IPS, ITHER, IVOR, JLEV, JV


INTERFACE
#include "prfi1b.h"
#include "prfi1b1.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       1.    EXTRACT FIELDS FROM SPECTRAL ARRAYS.
!              --------------------------------------------------

IFIRST=1
ILAST=NFLEVL

!*       1.1      VORTICITY AND DIVERGENCE.

IF(NFLEVL > 0)THEN
  IF(KM == 0)THEN
    DO JLEV=1,NFLEVL
      PSPVOR(JLEV,NASM0(0))=_ZERO_
      PSPDIV(JLEV,NASM0(0))=_ZERO_
    ENDDO
  ENDIF
  IVOR=1
  CALL PRFI1B(KM,PIA(1,IVOR),PSPVOR,IFIRST,ILAST)
  IDIV=2*NFLEVL+1
  CALL PRFI1B(KM,PIA(1,IDIV),PSPDIV,IFIRST,ILAST)
ENDIF

!*       1.2   SURFACE PRESSURE.

IF(NPSP == 1)THEN
  IPS=8*NFLEVL+1
  CALL PRFI1B1(KM,PIA(1,IPS),PSPSP)
ENDIF

!*       1.3   PASSIV SCALAR VARIABLES.

IF(NFLEVL > 0)THEN
  DO JV=1,NFPASS
    IPASS=2*NPSP+8*NFLEVL+2*NFLEVL*(JV-1)+1
    CALL PRFI1B(KM,PIA(1,IPASS),PSPSV(:,:,JV),IFIRST,ILAST)
  ENDDO

!*       1.4   THERMO-DYNAMIC VARIABLES.

  DO JV=1,NFTHER
    ITHER=2*NPSP+8*NFLEVL+2*NFLEVL*NFPASS+2*NFLEVL*(JV-1)+1
    CALL PRFI1B(KM,PIA(1,ITHER),PSPHV(:,:,JV),IFIRST,ILAST)
  ENDDO
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE PRFI1
