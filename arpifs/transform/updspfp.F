      SUBROUTINE UPDSPFP(KM,POA1,POA2)


      USE YOMDIM   , ONLY : NSMAX    ,NLED2    ,NLED4    ,NLED5
      USE YOMLAP   , ONLY : NLTN     ,NASM0    ,RLAPIN
      USE YOMFPSP  , ONLY : SPAFP    ,SPDFP
      USE YOMFPC   , ONLY : LFPUVDZ  ,LFPUVKP
      USE YOMFP4   , ONLY : NGT1FP   ,NSPAFP   ,NSPDFP   ,NGT0FPB  ,
     &            NLEDFP   ,NGT03FP
      USE YOMVPOS  , ONLY : NLEVUMOM ,NLEVDIVE ,NLEVPSI  ,NLEVABSV ,
     &            NLEVVORT ,LFIT3

#ifdef DOC

!**** *UPDSPFP*  - Update post-processing spectral arrays after direct
!                  Legendre transform

!     PURPOSE.
!     --------
!        To update the spectral arrays for a fixed zonal wave-number
!        from values in POA1 and POA2.
!        Wind components are stored as vorticity and divergence
!        Stream function and Potential velocity are first stored as
!        Vorticity and Divergence, then are converted.

!**   INTERFACE.
!     ----------
!       *CALL* *UPDSPFP*

!        EXPLICIT ARGUMENTS
!        --------------------
!        KM - zonal wave-number                                (input)
!        POA1 - spectral fields for zonal                      (input)
!                wavenumber KM (basic var.)                    (input)
!        POA2 - spectral fields for zonal                      (input)
!                wavenumber KM (vor. div.)                     (input)

!        IMPLICIT ARGUMENTS   : The spectral arrays of post-processed fields
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.  UPDSPB - basic transfer routine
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
!        Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      REAL POA1(NLED4,NLED2),       POA2(NLED4,NLED5)

      INTERFACE
#include "updspb.h"
      END INTERFACE

!     ISTART  : adress in (POA1,POA2) of the first field to be extracted
!     IFIRST  : adress in (SPAFP,SPDFP) of the first field to be stored
!     ILAST   : adress in (SPAFP,SPDFP) of the last field to be stored
!     IENDLED2: adress in (POA2) of the last field to be extracted
!     IENDLED1: adress in (POA1) of the last field to be extracted
!     ISPA3FP : number of 3D underived post-processed fields
!     ISPA2FP : number of 2D post-processed fields
!     ------------------------------------------------------------------

!*       1.    UNDERIVED POST-PROCESSED FIELDS
!              -------------------------------

      ISPA2FP=NGT0FPB-NGT03FP
      ISPA3FP=NSPAFP-ISPA2FP
      ILAST=0

!*       1.1   WIND here as vorticity and divergence

      IF (NLEVUMOM.GT.0.AND.LFIT3) THEN
        ISTART=2*ILAST+1
        IFIRST=ILAST+1
        ILAST=ILAST+2*NLEVUMOM
        CALL UPDSPB(KM,IFIRST,ILAST,POA2(1,ISTART),SPAFP)
      ENDIF

!*       1.2   PSI AND KHI


      IF (NLEVPSI.GT.0.AND.LFIT3) THEN
        ISTART=2*ILAST+1
        IFIRST=ILAST+1
        ILAST=ILAST+2*NLEVPSI
        IF (LFPUVKP) THEN
          CALL UPDSPB(KM,IFIRST,ILAST,POA2(1,ISTART),SPAFP)
        ELSE
          CALL UPDSPB(KM,IFIRST,ILAST,POA1(1,ISTART),SPAFP)
        ENDIF
        IF (KM.EQ.0) THEN
          DO JN=NLTN(NSMAX),NLTN(KM)
            INM=NASM0(0)+NLTN(JN)*2
!DIR$ IVDEP
!OCL NOVREC
            DO JLEV=IFIRST,ILAST
              SPAFP(JLEV,INM)=SPAFP(JLEV,INM)*RLAPIN(NLTN(JN))
              SPAFP(JLEV,INM+1)=0.0
            ENDDO
          ENDDO
        ELSE
          DO JN=NLTN(NSMAX),NLTN(KM)
            INM=NASM0(KM)+(NLTN(JN)-KM)*2
!DIR$ IVDEP
!OCL NOVREC
            DO JLEV=IFIRST,ILAST
              SPAFP(JLEV,INM)=SPAFP(JLEV,INM)*RLAPIN(NLTN(JN))
              SPAFP(JLEV,INM+1)=SPAFP(JLEV,INM+1)*RLAPIN(NLTN(JN))
            ENDDO
          ENDDO
        ENDIF
      ENDIF


!*       1.3   OTHER 3D FIELDS

      IF (ILAST.LT.ISPA3FP) THEN
        ISTART=2*ILAST+1
        IFIRST=ILAST+1
        ILAST=ISPA3FP
        CALL UPDSPB(KM,IFIRST,ILAST,POA1(1,ISTART),SPAFP)
      ENDIF


!*       1.4   2D FIELDS

      IF (ILAST.LT.NSPAFP) THEN
        ISTART=2*(NGT1FP-ISPA2FP)+1
        IFIRST=ILAST+1
        ILAST=NSPAFP
        CALL UPDSPB(KM,IFIRST,ILAST,POA1(1,ISTART),SPAFP)
      ENDIF


!*       2.    DERIVED POST-PROCESSED FIELDS
!              -----------------------------

      IENDLED2=NLEDFP
      IENDLED1=2*(NGT1FP-ISPA2FP)
      ILAST=NSPDFP

!*       2.1   DIVERGENCE


      IF (NLEVDIVE.GT.0.AND.LFIT3) THEN
        IFIRST=ILAST-NLEVDIVE+1
        IF (LFPUVDZ) THEN
          IVOR=IENDLED2-4*NLEVDIVE+1
          IDIV=IENDLED2-2*NLEVDIVE+1
          CALL UPDSPB(KM,IFIRST,ILAST,POA2(1,IDIV),SPDFP)
          IENDLED2=IENDLED2-4*NLEVDIVE
        ELSE
          IDIV=IENDLED1-2*NLEVDIVE+1
          CALL UPDSPB(KM,IFIRST,ILAST,POA1(1,IDIV),SPDFP)
          IENDLED1=IDIV-1
        ENDIF
        ILAST=ILAST-NLEVDIVE
      ENDIF

!*       2.2   RELATIVE VORTICITY


      IF (NLEVVORT.GT.0.AND.LFIT3) THEN
        IFIRST=ILAST-NLEVVORT+1
        IF (LFPUVDZ) THEN
          IVOR=IENDLED2-4*NLEVVORT+1
          IDIV=IENDLED2-2*NLEVVORT+1
          CALL UPDSPB(KM,IFIRST,ILAST,POA2(1,IVOR),SPDFP)
          IENDLED2=IENDLED2-4*NLEVVORT
        ELSE
          IVOR=IENDLED1-2*NLEVVORT+1
          CALL UPDSPB(KM,IFIRST,ILAST,POA1(1,IVOR),SPDFP)
          IENDLED1=IVOR-1
        ENDIF
        ILAST=ILAST-NLEVVORT
      ENDIF

!*       2.3   ABSOLUTE VORTICITY


      IF (NLEVABSV.GT.0.AND.LFIT3) THEN
        IFIRST=ILAST-NLEVABSV+1
        IF (LFPUVDZ) THEN
          IVOR=IENDLED2-4*NLEVABSV+1
          IDIV=IENDLED2-2*NLEVABSV+1
          CALL UPDSPB(KM,IFIRST,ILAST,POA2(1,IVOR),SPDFP)
          IENDLED2=IENDLED2-4*NLEVABSV
        ELSE
          IABS=IENDLED1-2*NLEVABSV+1
          CALL UPDSPB(KM,IFIRST,ILAST,POA1(1,IABS),SPDFP)
          IENDLED1=IABS-1
        ENDIF
        ILAST=ILAST-NLEVABSV
      ENDIF

!*       2.4   OTHER FIELDS


      IF (ILAST.GT.0)  THEN
        IFIRST=1
        ISTART=2*ISPA3FP+1
        CALL UPDSPB(KM,IFIRST,ILAST,POA1(1,ISTART),SPDFP)
      ENDIF

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE UPDSPFP
