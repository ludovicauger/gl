SUBROUTINE JGHCORI(LDTOUQ,PSPVOR,PSPDIV,PSPT,PSPGFL,PSPSP,&
 & KSPSTA,KSPEND,KVALUE)  

!**** *JGHCORI*   - DIVISION OF NORMALISED BACKGROUND ERRORS
!                   IN SPECTRAL SPACE, FOR A GIVEN ZONAL WAVENUMBER,
!                   BY SQRT OF HORIZONTAL INVERSE CORRELATION MATRIX.

!     PURPOSE.
!     --------

!        Multitasked multiplication by background covariance matrix

!**   INTERFACE.
!     ----------

!        *CALL* *JGHCORI(...)*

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

!        F. Bouttier Meteo-France, using JGHCOR written by
!        W. HECKLEY    *ECMWF*

!     MODIFICATIONS.
!     --------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!        ORIGINAL    94-10-10.
!        L.Isaksen   95-06-06  Reordering of spectral arrays
!        Mats Hamrud 95-12-15  Remove NFGM .ne. 1, cleaning
!        L.Isaksen   96-05-05  Adapted for Message Passing
!        E. Holm     97-09-05  Ozone included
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

!-----------------------------------------------------------------

!*    1.    DIVISION BY SQRT OF HORIZONTAL INVERSE CORRELATIONS
!           ---------------------------------------------------
IF (LHOOK) CALL DR_HOOK('JGHCORI',0,ZHOOK_HANDLE)
CALL GSTATS(1096,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JNM,IN,JLV,ILV)
DO JNM=KSPSTA,KSPEND
  IN=KVALUE(JNM)
  DO JLV=1,NFLEVL
    ILV=MYLEVS(JLV)
    PSPVOR(JLV,JNM) = PSPVOR(JLV,JNM)/FGSCNM%VOR(ILV,IN)
    PSPDIV(JLV,JNM) = PSPDIV(JLV,JNM)/FGSCNM%DIV(ILV,IN)
    PSPT(JLV,JNM)   = PSPT(JLV,JNM)  /FGSCNM%TU (ILV,IN)
    IF (LDTOUQ .AND. YQ%LSPJB) THEN
      PSPGFL(JLV,JNM,YQ%MPSPJB) = PSPGFL(JLV,JNM,YQ%MPSPJB)/FGSCNM%Q(ILV,IN)
    ENDIF
    IF (YO3%LSPJB) THEN
      PSPGFL(JLV,JNM,YO3%MPSPJB) = PSPGFL(JLV,JNM,YO3%MPSPJB)/FGSCNM%O3(ILV,IN)
    ENDIF
  ENDDO
  IF(NPSP == 1) THEN
    PSPSP(JNM) = PSPSP(JNM)/FGSCNM%PSU(IN)
  ENDIF
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1096,1)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('JGHCORI',1,ZHOOK_HANDLE)
END SUBROUTINE JGHCORI
