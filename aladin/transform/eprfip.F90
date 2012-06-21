SUBROUTINE EPRFIP(KM,PFFT)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NLEI2
USE YEMDIM   , ONLY : NDGLSUR
USE YOMFPSP  , ONLY : SPAFP    ,SPBFP
USE YOMFP4   , ONLY : NSPAFP   ,NSPBFP   ,NGT0FPB  ,NGT03FP
USE YOMVPOS  , ONLY : NLEVUMOM ,LFIT3

#ifdef DOC

!**** *EPRFIP*  - Prepare post-processed spectral fields for inverse FFT

!     PURPOSE.
!     --------
!        To extract the post-processed spectral fields for a specific zonal
!        wavenumber and put them in an order suitable for the inverse Legendre
!        tranforms.The ordering is from NSMAX to KM for better conditioning.
!        Elements 1 of Vorticities and Divergences are zeroed for safety.

!**   INTERFACE.
!     ----------
!       *CALL* *PRFIP*

!        EXPLICIT ARGUMENTS
!        --------------------
!        KM - zonal wave-number                                (input)
!        PFFT - spectral components for transform              (output)

!        IMPLICIT ARGUMENTS   : The spectral arrays of post-processed fields
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.  EPRFI1B
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        Patrick Le Moigne *METEO-FRANCE* from PRFIB

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 96-09-19
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KM



!     ISPA3FP : number of 3D underived post-processed fields
!     ISPA2FP : number of 2D post-processed fields

REAL_B :: PFFT(NLEI2,NDGLSUR)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, IFIELDS, IFIRST, ILAST, ILEV, ISPA2FP, ISPA3FP, IST


INTERFACE
#include "eprfi1b.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       1.    EXTRACT UNDERIVED 3D FIELDS FROM SPECTRAL ARRAY
!              -----------------------------------------------

ISPA2FP=NGT0FPB-NGT03FP
ISPA3FP=NSPAFP-ISPA2FP
IST=1

!*       1.1   WIND, HERE AS VORTICITY AND DIVERGENCE

IF (NLEVUMOM > 0.AND.LFIT3) THEN
  ILEV=2*NLEVUMOM
  CALL EPRFI1B(KM,PFFT,IST,NLEI2,SPAFP,1,ILEV)
  IST=IST+2*(2*ILEV)  ! keep space for wind components
ENDIF

!*       1.2   OTHER 3D VARIABLES

IF (NLEVUMOM > 0.AND.LFIT3) THEN
  IFIELDS=ISPA3FP-2*NLEVUMOM
ELSE
  IFIELDS=ISPA3FP
ENDIF
IF (IFIELDS > 0) THEN
  IFIRST=ISPA3FP-IFIELDS+1
  ILAST=ISPA3FP
  CALL EPRFI1B(KM,PFFT,IST,NLEI2,SPAFP,IFIRST,ILAST)
ENDIF
IST=IST+2*IFIELDS

!*       2.    EXTRACT DERIVATIVES FROM SPECTRAL ARRAY
!              ---------------------------------------

IF (NSPBFP > 0) THEN
  IEND=NSPBFP+1
  CALL EPRFI1B(KM,PFFT,IST,NLEI2,SPBFP,1,NSPBFP)
  IST=IST+2*NSPBFP
ENDIF


!*       3.    EXTRACT 2D FIELDS FROM SPECTRAL ARRAY
!              -------------------------------------

IFIELDS=ISPA2FP
IF (IFIELDS > 0) THEN
  IFIRST=NSPAFP-IFIELDS+1
  ILAST=NSPAFP
  CALL EPRFI1B(KM,PFFT,IST,NLEI2,SPAFP,IFIRST,ILAST)
ENDIF

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE EPRFIP
