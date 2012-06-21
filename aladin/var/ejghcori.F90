SUBROUTINE EJGHCORI(LDTOUQ,PSPVOR,PSPDIV,PSPT,PSPGFL,PSPSP,&
 & KSPSTA,KSPEND,KNVALUE)  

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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!        ORIGINAL    97-05-20
!        Modified    97-11-13  A. Horanyi:  Phasing with ARPEGE
!        C. Fischer  99-11-04  Phase with CY21T2_r5 (remove lstabal)
!        C. Fischer  01-03-16  fgscnm now a f90 structure
!        C. Fischer  03-04-08  for cy26 - revert do-loops ... in a scalar way
!        C. Soci     04-10-08  CY29 phasing - (LSYNCSTATS added) 
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVL   ,NSMAX   ,NMSMAX
USE YOMJG    , ONLY : FGSCNM
USE YOMMP    , ONLY : MYLEVS, NPSP
USE YEMLAP   , ONLY : MVALUE
USE YOM_YGFL , ONLY : YQ
USE YOMGSTATS, ONLY : LSYNCSTATS

IMPLICIT NONE

LOGICAL           ,INTENT(IN)    :: LDTOUQ 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPVOR(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDIV(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPGFL(:,:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSP(:) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSPSTA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSPEND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNVALUE(:) 
! === END OF INTERFACE BLOCK ===

INTEGER(KIND=JPIM) :: IKSTAR, ILV, IM, IN, JLV, JNM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fkstar.h"

!-----------------------------------------------------------------

!*    1.    DIVISION BY SQRT OF HORIZONTAL INVERSE CORRELATIONS
!           ---------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EJGHCORI',0,ZHOOK_HANDLE)
IF (.NOT.LSYNCSTATS) CALL GSTATS(1096,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JNM,IN,IM,IKSTAR,JLV,ILV)
DO JNM=KSPSTA,KSPEND
  IN=KNVALUE(JNM)
  IM= MVALUE(JNM)
  IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
  DO JLV=1,NFLEVL
    ILV=MYLEVS(JLV)
    PSPVOR(JLV,JNM) = PSPVOR(JLV,JNM)/FGSCNM%VOR(ILV,IKSTAR)
    PSPDIV(JLV,JNM) = PSPDIV(JLV,JNM)/FGSCNM%DIV(ILV,IKSTAR)
    PSPT(JLV,JNM)   = PSPT(JLV,JNM)  /FGSCNM%TU (ILV,IKSTAR)
    IF (LDTOUQ .AND. YQ%LSPJB) THEN
      PSPGFL(JLV,JNM,YQ%MPSPJB) = PSPGFL(JLV,JNM,YQ%MPSPJB)/FGSCNM%Q(ILV,IKSTAR)
    ENDIF
  ENDDO
  IF(NPSP == 1) THEN
    PSPSP(JNM) = PSPSP(JNM)/FGSCNM%PSU(IKSTAR)
  ENDIF
ENDDO
!$OMP END PARALLEL DO
IF (.NOT.LSYNCSTATS) CALL GSTATS(1096,1)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EJGHCORI',1,ZHOOK_HANDLE)
END SUBROUTINE EJGHCORI
