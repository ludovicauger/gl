      SUBROUTINE EPRFIP(KM,PFFT)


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

      IMPLICIT LOGICAL(L)

!     ISPA3FP : number of 3D underived post-processed fields
!     ISPA2FP : number of 2D post-processed fields

      REAL PFFT(NDGLSUR,NLEI2)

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

      IF (NLEVUMOM.GT.0.AND.LFIT3) THEN
        ILEV=2*NLEVUMOM
        CALL EPRFI1B(KM,PFFT(1,IST),SPAFP,1,ILEV)
        IST=IST+2*(2*ILEV)  ! keep space for wind components
      ENDIF

!*       1.2   OTHER 3D VARIABLES

      IF (NLEVUMOM.GT.0.AND.LFIT3) THEN
        IFIELDS=ISPA3FP-2*NLEVUMOM
      ELSE
        IFIELDS=ISPA3FP
      ENDIF
      IF (IFIELDS.GT.0) THEN
        IFIRST=ISPA3FP-IFIELDS+1
        ILAST=ISPA3FP
        CALL EPRFI1B(KM,PFFT(1,IST),SPAFP,IFIRST,ILAST)
      ENDIF
      IST=IST+2*IFIELDS

!*       2.    EXTRACT DERIVATIVES FROM SPECTRAL ARRAY
!              ---------------------------------------

      IF (NSPBFP.GT.0) THEN
        IEND=NSPBFP+1
        CALL EPRFI1B(KM,PFFT(1,IST),SPBFP,1,NSPBFP)
        IST=IST+2*NSPBFP
      ENDIF


!*       3.    EXTRACT 2D FIELDS FROM SPECTRAL ARRAY
!              -------------------------------------

      IFIELDS=ISPA2FP
      IF (IFIELDS.GT.0) THEN
        IFIRST=NSPAFP-IFIELDS+1
        ILAST=NSPAFP
        CALL EPRFI1B(KM,PFFT(1,IST),SPAFP,IFIRST,ILAST)
      ENDIF

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE EPRFIP
