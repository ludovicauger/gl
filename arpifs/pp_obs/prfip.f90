      SUBROUTINE PRFIP(KM,PIA)


      USE YOMDIM   , ONLY : NLEI1    ,NLEI2
      USE YOMFPSP  , ONLY : SPAFP    ,SPBFP
      USE YOMFPC   , ONLY : NFPDOM
      USE YOMFP4   , ONLY : NSPAFP   ,NSPBFP   ,NGT0FPB  ,NGT03FP
      USE YOMVPOS  , ONLY : NLEVUMOM ,NLEVDIVE ,NLEVABSV ,NLEVVORT ,
     &            LFIT3

#ifdef DOC

!**** *PRFIP*  - Prepare post-processed spectral fields for inverse Legendre
!                transform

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
!        PIA - spectral components for transform              (output)

!        IMPLICIT ARGUMENTS   : The spectral arrays of post-processed fields
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.  PRFI1B
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

!     ISPA3FP : number of 3D underived post-processed fields
!     ISPA2FP : number of 2D post-processed fields

      REAL PIA(NLEI1,NLEI2)

      INTERFACE
#include "prfi1b.h"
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
        IF (KM.EQ.0) THEN  ! Reset 1st wavenumber to 0. for div. and vort.
          DO JLEV=1,ILEV
            SPAFP(JLEV,1)=0.
          ENDDO
        ENDIF
        CALL PRFI1B(KM,PIA(1,IST),SPAFP,1,ILEV)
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
        CALL PRFI1B(KM,PIA(1,IST),SPAFP,IFIRST,ILAST)
      ENDIF
      IST=IST+2*IFIELDS

!*       2.    EXTRACT DERIVATIVES FROM SPECTRAL ARRAY
!              ---------------------------------------

      IF (NSPBFP.GT.0) THEN
        IEND=NSPBFP+1

!*       2.1   RESET FIRST WAVENUMBER TO ZERO FOR DIVERGENCE AND VORTICITY

        IF (KM.EQ.0) THEN

!*          2.1.1 DIVERGENCE

          IF (NLEVDIVE.GT.0.AND.LFIT3) THEN
            IFLDS=NLEVDIVE*NFPDOM
            IDIV=IEND-IFLDS
            IEND=IDIV
            DO JFLD=1,IFLDS
              SPBFP(IDIV-1+JFLD,1)=0.
            ENDDO
          ENDIF

!*          2.1.2 RELATIVE VORTICITY

          IF (NLEVVORT.GT.0.AND.LFIT3) THEN
            IFLDS=NLEVVORT*NFPDOM
            IVOR=IEND-IFLDS
            IEND=IVOR
            DO JFLD=1,IFLDS
              SPBFP(IVOR-1+JFLD,1)=0.
            ENDDO
          ENDIF

!*          2.1.3 ABSOLUTE VORTICITY

          IF (NLEVABSV.GT.0.AND.LFIT3) THEN
            IFLDS=NLEVABSV*NFPDOM
            IABS=IEND-IFLDS
            IEND=IABS
            DO JFLD=1,IFLDS
              SPBFP(IABS-1+JFLD,1)=0.
            ENDDO
          ENDIF

        ENDIF

!*       2.2   EXTRACT ALL FIELDS

        CALL PRFI1B(KM,PIA(1,IST),SPBFP,1,NSPBFP)

        IST=IST+2*NSPBFP
      ENDIF


!*       3.    EXTRACT 2D FIELDS FROM SPECTRAL ARRAY
!              -------------------------------------

      IFIELDS=ISPA2FP
      IF (IFIELDS.GT.0) THEN
        IFIRST=NSPAFP-IFIELDS+1
        ILAST=NSPAFP
        CALL PRFI1B(KM,PIA(1,IST),SPAFP,IFIRST,ILAST)
      ENDIF

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE PRFIP
