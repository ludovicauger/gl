SUBROUTINE JGHCOR(LDTOUQ,PSPVOR,PSPDIV,PSPT,PSPGFL,PSPSP,&
                  &KSPSTA,KSPEND,KVALUE)

!**** *JGHCOR*    - MULTIPLICATION OF NORMALISED BACKGROUND ERRORS
!                   IN SPECTRAL SPACE, 
!                   BY SQRT OF HORIZONTAL INVERSE CORRELATION MATRIX.

!     PURPOSE.
!     --------

!        Division by background covariance matrix

!**   INTERFACE.
!     ----------

!        *CALL* *JGHCOR(...)*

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
!               KVALUE : JN-values for each spectral coefficient

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------


!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        W. HECKLEY    *ECMWF*

!     MODIFICATIONS.
!     --------------

!        ORIGINAL 93-03-04.
!        94-03-03 E Andersson  Multitasking of spectral JG comp.
!        94-10-10 F Bouttier   Multitasking on M, split JGHCORI
!        95-06-06 L Isaksen    Reordering of spectral arrays
!        95-12-15 Mats Hamrud  Remove NFGM .ne. 1, cleaning
!        96-05-05 L Isaksen    Adapted for Message Passing
!        97-08-20 E Holm       Included ozone
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG
USE YOMJG    , ONLY : FGSCNM
USE YOMMP    , ONLY : MYLEVS, NPSP
USE YOM_YGFL , ONLY : YQ,YO3

IMPLICIT NONE

LOGICAL,INTENT(IN) :: LDTOUQ
INTEGER_M,INTENT(IN) :: KSPSTA,KSPEND,KVALUE(:)
REAL_B,INTENT(INOUT) :: PSPVOR(:,:),PSPDIV(:,:)
REAL_B,INTENT(INOUT) :: PSPT(:,:),PSPGFL(:,:,:),PSPSP(:)
! === END OF INTERFACE BLOCK ===

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILV, IN, JLV, JNM



!     ------------------------------------------------------------------

!*    1.    MULTIPLICATION BY SQRT OF HORIZONTAL INVERSE CORRELATIONS
!           ---------------------------------------------------------

DO JLV=1,NFLEVL
  DO JNM=KSPSTA,KSPEND
    IN=KVALUE(JNM)
    ILV=MYLEVS(JLV)
    PSPVOR(JLV,JNM) = PSPVOR(JLV,JNM)*FGSCNM%VOR(ILV,IN)
    PSPDIV(JLV,JNM) = PSPDIV(JLV,JNM)*FGSCNM%DIV(ILV,IN)
    PSPT(JLV,JNM)   = PSPT(JLV,JNM)  *FGSCNM%TU (ILV,IN)
    IF (LDTOUQ .AND. YQ%LSP ) THEN
      PSPGFL(JLV,JNM,YQ%MPSP) = PSPGFL(JLV,JNM,YQ%MPSP)*FGSCNM%Q(ILV,IN)
    ENDIF
    IF (YO3%LSP) THEN
      PSPGFL(JLV,JNM,YO3%MPSP) = PSPGFL(JLV,JNM,YO3%MPSP)*FGSCNM%O3(ILV,IN)
    ENDIF
  ENDDO
ENDDO

IF (NPSP==1) THEN
  DO JNM=KSPSTA,KSPEND
    IN=KVALUE(JNM)
    PSPSP(JNM) = PSPSP(JNM)*FGSCNM%PSU(IN)
  ENDDO
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE JGHCOR
