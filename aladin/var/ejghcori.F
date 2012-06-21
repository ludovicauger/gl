      SUBROUTINE EJGHCORI(LDTOUQ,PSPVOR,PSPDIV,PSPT,PSPQ,PSPSP,
     &                   KSPSTA,KSPEND,KNVALUE)

!**** *EJGHCORI*   - DIVISION OF NORMALISED BACKGROUND ERRORS
!                   IN SPECTRAL SPACE, FOR A GIVEN ZONAL WAVENUMBER,
!                   BY SQRT OF HORIZONTAL INVERSE CORRELATION MATRIX.

!     PURPOSE.
!     --------

!        Multitasked multiplication by background covariance matrix

!**   INTERFACE.
!     ----------

!        *CALL* *EJGHCORI(...)*

!        INPUT:
!               LDTOUQ : .TRUE. The Q field may be modified
!                        .FALSE. The Q field is not touched
!               PSPVOR : Vorticity
!               PSPDIV : Divergence 
!               PSPT   : Temperature
!               PSPQ   : Humidity
!               PSPSP  : Surface Pressure
!               KSPSTA : First spectral coefficient treated
!               KSPEND : Last spectral coefficient treated
!               KNVALUE: JN-values for each spectral coefficient

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------


!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        S. ISSARA     *CNRM/GMAP/EXT*  (based on JGHCORI)


!     MODIFICATIONS.
!     --------------

!        ORIGINAL    97-05-20
!        Modified    97-11-13  A. Horanyi:  Phasing with ARPEGE

!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NSMAX   ,NMSMAX
      USE YOMJG    , ONLY : LNOQ     ,LSTABAL  ,FGSCNM
      USE YOMMP    , ONLY : MYLEVS
      USE YEMLAP   , ONLY : MVALUE

      IMPLICIT LOGICAL (L)

      LOGICAL,INTENT(IN) :: LDTOUQ
      INTEGER,INTENT(IN) :: KSPSTA,KSPEND,KNVALUE(:)
      REAL,INTENT(INOUT) :: PSPVOR(:,:),PSPDIV(:,:)
      REAL,INTENT(INOUT) :: PSPT(:,:),PSPQ(:,:),PSPSP(:)
! === END OF INTERFACE BLOCK ===

#include "fkstar.h"

!-----------------------------------------------------------------

!*    1.    DIVISION BY SQRT OF HORIZONTAL INVERSE CORRELATIONS
!           ---------------------------------------------------

      DO JLV=1,NFLEVL
        ILV=MYLEVS(JLV)
        DO JNM=KSPSTA,KSPEND
          IN=KNVALUE(JNM)
          IM= MVALUE(JNM)
          IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
          PSPVOR(JLV,JNM) = PSPVOR(JLV,JNM)/FGSCNM(ILV,IKSTAR)
          PSPDIV(JLV,JNM) = PSPDIV(JLV,JNM)/FGSCNM(ILV+NFLEVG,IKSTAR)
          PSPT(JLV,JNM)   = PSPT(JLV,JNM)  /FGSCNM(ILV+2*NFLEVG,IKSTAR)
          IF (LDTOUQ .AND. .NOT.LNOQ) THEN
            PSPQ(JLV,JNM) = PSPQ(JLV,JNM)/FGSCNM(ILV+3*NFLEVG,IKSTAR)
          ENDIF  
        ENDDO
      ENDDO

      IF (LSTABAL) THEN
        DO JNM=KSPSTA,KSPEND
          IN= KNVALUE(JNM)
          IM= MVALUE(JNM)
          IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
          PSPSP(JNM) = PSPSP(JNM)/FGSCNM(1+5*NFLEVG,IKSTAR)
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EJGHCORI
