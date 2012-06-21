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

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NSMAX   ,NMSMAX
USE YOMJG    , ONLY : FGSCNM
USE YOMMP    , ONLY : MYLEVS, NPSP
USE YEMLAP   , ONLY : MVALUE
USE YOM_YGFL , ONLY : YQ

IMPLICIT NONE

LOGICAL,INTENT(IN) :: LDTOUQ
INTEGER_M,INTENT(IN) :: KSPSTA,KSPEND,KNVALUE(:)
REAL_B,INTENT(INOUT) :: PSPVOR(:,:),PSPDIV(:,:)
REAL_B,INTENT(INOUT) :: PSPT(:,:),PSPGFL(:,:,:),PSPSP(:)
! === END OF INTERFACE BLOCK ===

!     LOCAL INTEGER SCALARS
INTEGER_M :: IKSTAR, ILV, IM, IN, JLV, JNM


#include "fkstar.h"

!     ------------------------------------------------------------------

!*    1.    MULTIPLICATION BY SQRT OF HORIZONTAL INVERSE CORRELATIONS
!           ---------------------------------------------------------

DO JLV=1,NFLEVL
  DO JNM=KSPSTA,KSPEND
    IN=KNVALUE(JNM)
    IM=MVALUE(JNM)
    IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
    ILV=MYLEVS(JLV)
    PSPVOR(JLV,JNM) = PSPVOR(JLV,JNM)*FGSCNM%VOR(ILV,IKSTAR)
    PSPDIV(JLV,JNM) = PSPDIV(JLV,JNM)*FGSCNM%DIV(ILV,IKSTAR)
    PSPT(JLV,JNM)   = PSPT(JLV,JNM)  *FGSCNM%TU (ILV,IKSTAR)
    IF (LDTOUQ .AND. YQ%LSP ) THEN
      PSPGFL(JLV,JNM,YQ%MPSP) = PSPGFL(JLV,JNM,YQ%MPSP)*FGSCNM%Q(ILV,IKSTAR)
    ENDIF
  ENDDO
ENDDO

IF (NPSP==1) THEN
  DO JNM=KSPSTA,KSPEND
    IN=KNVALUE(JNM)
    IM=MVALUE(JNM)
    IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
    PSPSP(JNM) = PSPSP(JNM)*FGSCNM%PSU(IKSTAR)
  ENDDO
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EJGHCOR
