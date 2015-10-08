SUBROUTINE JGHCORI(YDGEOMETRY,LDTOUQ,PSP3D,PSP2D,KSPSTA,KSPEND,KVALUE,YD_JB_STRUCT)  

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
!               PSP3D  : 3d fields
!               PSP2D  : Surface Pressure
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
!      F. Bouttier Meteo-France, using JGHCOR written by W. HECKLEY    *ECMWF*
!      ORIGINAL    94-10-10.

!     MODIFICATIONS.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMJG    , ONLY : TYPE_JB_STRUCT

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
LOGICAL           ,INTENT(IN)    :: LDTOUQ 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSP3D(:,:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSP2D(:,:) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSPSTA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSPEND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVALUE(:) 
TYPE(TYPE_JB_STRUCT), INTENT(IN) :: YD_JB_STRUCT

INTEGER(KIND=JPIM) :: ILV, IN, JLV, JNM, JFIELD, IPTJB
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------

!*    1.    DIVISION BY SQRT OF HORIZONTAL INVERSE CORRELATIONS
!           ---------------------------------------------------
IF (LHOOK) CALL DR_HOOK('JGHCORI',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NFLEVL=>YDDIMV%NFLEVL, &
 & MYLEVS=>YDMP%MYLEVS, NPSP=>YDMP%NPSP)
CALL GSTATS(1096,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JFIELD,IPTJB,JNM,IN,JLV,ILV)
DO JNM=KSPSTA,KSPEND
  IN=KVALUE(JNM)

  DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
    IPTJB=YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB

    IF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
      IF (NPSP==1) THEN
        PSP2D(JNM,IPTJB) = PSP2D(JNM,IPTJB)/YD_JB_STRUCT%JB_DATA%FGSCNM2D(IN,IPTJB)
      ENDIF
    ELSE
      DO JLV=1,NFLEVL
        ILV=MYLEVS(JLV)
        PSP3D(JLV,JNM,IPTJB) = PSP3D(JLV,JNM,IPTJB)/ &
                             & YD_JB_STRUCT%JB_DATA%FGSCNM3D(ILV,IN,IPTJB)
      ENDDO
    ENDIF
  ENDDO
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1096,1)

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('JGHCORI',1,ZHOOK_HANDLE)
END SUBROUTINE JGHCORI
