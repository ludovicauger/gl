SUBROUTINE JGHCOR(LDTOUQ,PSPVOR,PSPDIV,PSPT,PSPGFL,PSPSP,&
 & KSPSTA,KSPEND,KVALUE)  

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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!        ORIGINAL 93-03-04.
!        94-03-03 E Andersson  Multitasking of spectral JG comp.
!        94-10-10 F Bouttier   Multitasking on M, split JGHCORI
!        95-06-06 L Isaksen    Reordering of spectral arrays
!        95-12-15 Mats Hamrud  Remove NFGM .ne. 1, cleaning
!        96-05-05 L Isaksen    Adapted for Message Passing
!        97-08-20 E Holm       Included ozone
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVL   
USE YOMJG    , ONLY : FGSCNM
USE YOMMP    , ONLY : MYLEVS, NPSP
USE YOM_YGFL , ONLY : YQ,YO3

IMPLICIT NONE

LOGICAL           ,INTENT(IN)    :: LDTOUQ 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPVOR(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDIV(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPGFL(:,:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSP(:) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSPSTA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSPEND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVALUE(:) 
! === END OF INTERFACE BLOCK ===

INTEGER(KIND=JPIM) :: ILV, IN, JLV, JNM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*    1.    MULTIPLICATION BY SQRT OF HORIZONTAL INVERSE CORRELATIONS
!           ---------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('JGHCOR',0,ZHOOK_HANDLE)
DO JLV=1,NFLEVL
  DO JNM=KSPSTA,KSPEND
    IN=KVALUE(JNM)
    ILV=MYLEVS(JLV)
    PSPVOR(JLV,JNM) = PSPVOR(JLV,JNM)*FGSCNM%VOR(ILV,IN)
    PSPDIV(JLV,JNM) = PSPDIV(JLV,JNM)*FGSCNM%DIV(ILV,IN)
    PSPT(JLV,JNM)   = PSPT(JLV,JNM)  *FGSCNM%TU (ILV,IN)
    IF (LDTOUQ .AND. YQ%LSPJB ) THEN
      PSPGFL(JLV,JNM,YQ%MPSPJB) = PSPGFL(JLV,JNM,YQ%MPSPJB)*FGSCNM%Q(ILV,IN)
    ENDIF
    IF (YO3%LSPJB) THEN
      PSPGFL(JLV,JNM,YO3%MPSPJB) = PSPGFL(JLV,JNM,YO3%MPSPJB)*FGSCNM%O3(ILV,IN)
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

IF (LHOOK) CALL DR_HOOK('JGHCOR',1,ZHOOK_HANDLE)
END SUBROUTINE JGHCOR
