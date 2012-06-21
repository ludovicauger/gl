SUBROUTINE EJGHCOR(LDTOUQ,PSPVOR,PSPDIV,PSPT,PSPGFL,PSPSP,&
                 &KSPSTA,KSPEND,KNVALUE)

!**** *EJGHCOR*    - MULTIPLICATION OF NORMALISED BACKGROUND ERRORS
!                   IN SPECTRAL SPACE,
!                   BY SQRT OF HORIZONTAL INVERSE CORRELATION MATRIX.

!     PURPOSE.
!     --------

!        Division by background covariance matrix

!**   INTERFACE.
!     ----------

!        *CALL* *EJGHCOR(...)*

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
!               KNVALUE : JN-values for each spectral coefficient

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------


!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        S. ISSARA    *CNRM/GMAP/EXT*

!     MODIFICATIONS.
!     --------------

!        ORIGINAL 97-05-09
!        Modified: 97-11-12 A. Horanyi   phasing with ARPEGE
!        C. Fischer 99-11-04 Phase with CY21T2_r5 (remove lstabal)
!        C. Fischer 01-03-16 fgscnm now a f90 structure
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
END SUBROUTINE EJGHCOR
