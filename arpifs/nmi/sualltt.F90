SUBROUTINE SUALLTT


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFTHER   ,NTPEC2
USE YOMSPTT  , ONLY : SPTVOR   ,SPTDIV   ,SPTT     ,SPTSP
USE YOMLUN   , ONLY : NULOUT

#ifdef DOC

!**** *SUALLTT * - Allocate additional space for spectral tendencies,
!                           in case of stretching.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SUALLTT*

!     Explicit arguments :  None
!     --------------------


!     Implicit arguments :
!     --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        D. Giard * METEO-FRANCE * , from SUALLPT

!     Modifications.
!     --------------
!        Original : 93-03-19
!        D. Giard : 93-05-24  fields set to 0.
!        L. Isaksen : 95-06-06  Reordering of spectral arrays
!        L. Isaksen : 96-02-20  Adapted for Message Passing
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!     ------------------------------------------------------------------

!*       1.    PREAMBLE.
!              ---------

WRITE(NULOUT,FMT='(''  ALLOCATE SPACE FOR SPECTRAL TENDENCIES'')')

!*       2.    ALLOCATION.
!              -----------

!** VORTICITY
ALLOCATE(SPTVOR(NFLEVL,NTPEC2))
WRITE(NULOUT,999) 'SPTVOR   ', SIZE(SPTVOR), SHAPE(SPTVOR)
!** DIVERGENCE
ALLOCATE(SPTDIV(NFLEVL,NTPEC2))
WRITE(NULOUT,999) 'SPTDIV   ', SIZE(SPTDIV), SHAPE(SPTDIV)
!** TEMPERATURE
ALLOCATE(SPTT(NFLEVL,NTPEC2))
WRITE(NULOUT,999) 'SPTT     ', SIZE(SPTT  ), SHAPE(SPTT  )
!** SURFACE PRESSURE
ALLOCATE(SPTSP(NTPEC2))
WRITE(NULOUT,999) 'SPTSP    ', SIZE(SPTSP ), SHAPE(SPTSP )

999 FORMAT(' ARRAY ',A10,' ALLOCATED ',8I8)

!*       3.    EVERYTHING SET TO 0.
!              --------------------

SPTVOR(:,:)= _ZERO_
SPTDIV(:,:)= _ZERO_
IF (NFTHER >= 1) SPTT(:,:)= _ZERO_

SPTSP(:)= _ZERO_

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUALLTT
