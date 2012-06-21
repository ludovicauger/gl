SUBROUTINE EJGHCORI(LDTOUQ,PSPVOR,PSPDIV,PSPT,PSPGFL,PSPSP,&
                  &KSPSTA,KSPEND,KNVALUE)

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
!               PSPGFL : GFL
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
!        C. Fischer  99-11-04  Phase with CY21T2_r5 (remove lstabal)
!        C. Fischer  01-03-16  fgscnm now a f90 structure
!        C. Fischer  03-04-08  for cy26 - revert do-loops ... in a scalar way
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NSMAX   ,NMSMAX
USE YOMJG    , ONLY : FGSCNM
USE YOMMP    , ONLY : MYLEVS, NPSP
USE YEMLAP   , ONLY : MVALUE
USE YOM_YGFL , ONLY : YQ

IMPLICIT NONE


LOGICAL,INTENT(IN) :: LDTOUQ
INTEGER(KIND=JPIM),INTENT(IN) :: KSPSTA,KSPEND,KNVALUE(:)
REAL(KIND=JPRB),INTENT(INOUT) :: PSPVOR(:,:),PSPDIV(:,:)
REAL(KIND=JPRB),INTENT(INOUT) :: PSPT(:,:),PSPGFL(:,:,:),PSPSP(:)
END SUBROUTINE EJGHCORI
