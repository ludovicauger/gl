      SUBROUTINE EJGHCORI(LDTOUQ,PSPVOR,PSPDIV,PSPT,PSPQ,PSPSP,
     &                    KSPSTA,KSPEND,KNVALUE)

!**** *EJGHCORI*   - DIVISION OF NORMALISED BACKGROUND ERRORS
!                   IN SPECTRAL SPACE, FOR A GIVEN ZONAL WAVENUMBER,
!                   BY SQRT OF HORIZONTAL INVERSE CORRELATION MATRIX.

!     PURPOSE.
!     --------

!        Multitasked multiplication by background covariance matrix

!**   INTERFACE.
!     ----------

!        *CALL* *EJGHCORI(LDTOUQ,....)*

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

!        S. ISSARA         *CNRM/GMAP/EXT*     (based on jghcori.F)

!     MODIFICATIONS.
!     --------------

!        ORIGINAL 97-05-20.
!        Modified:97-06-16 G.Gregoric phasing
!        Modified:98-05-04 M.Siroka : phasing with CY18T1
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
      END SUBROUTINE EJGHCORI

