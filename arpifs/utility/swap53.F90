SUBROUTINE SWAP53(YDGEOMETRY)

!**** *SWAP53* - ROUTINE TO SWAP SP3 AND SP5 SPECTRAL ARRAYS

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!        *CALL* *SWAP53*

!        IMPLICIT ARGUMENTS :  SP5Ax and SPAx
!        --------------------

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      P. COURTIER *ECMWF*
!      ORIGINAL : 91-09-24

!     MODIFICATIONS.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMF  , ONLY : YRDIMF
USE YOMSP    , ONLY : SPA3
USE YOMSP5   , ONLY : SPA5
USE YOMCT0   , ONLY : LELAM
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)   :: YDGEOMETRY
INTEGER(KIND=JPIM) :: JLEV, JVAR,JNM
REAL(KIND=JPRB) :: ZZ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SWAP53',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NSPEC2=>YDDIM%NSPEC2, &
 & NS2D=>YRDIMF%NS2D, NS3D=>YRDIMF%NS3D, &
 & NFLEVL=>YDDIMV%NFLEVL, &
 & NPSP=>YDMP%NPSP)
!     ------------------------------------------------------------------

!*    1.    COPY SPAx INTO SP5Ax.
!           ---------------------

DO JVAR=1,NS3D
  DO JNM=1,NSPEC2
    DO JLEV=1,NFLEVL
      ZZ                   = SPA3%SP3D(JLEV,JNM,JVAR)
      SPA3%SP3D(JLEV,JNM,JVAR) = SPA5%SP3D(JLEV,JNM,JVAR)
      SPA5%SP3D(JLEV,JNM,JVAR) = ZZ
    ENDDO
  ENDDO
ENDDO

IF (NPSP == 1) THEN
  DO JVAR=1,NS2D
    DO JNM=1,NSPEC2
      ZZ              = SPA3%SP2D(JNM,JVAR)
      SPA3%SP2D(JNM,JVAR) = SPA5%SP2D(JNM,JVAR)
      SPA5%SP2D(JNM,JVAR) = ZZ
    ENDDO
  ENDDO
ENDIF

IF (LELAM) THEN
  DO JVAR=1,2
    DO JLEV=1,NFLEVL
      ZZ               = SPA3%SP1D (JLEV,JVAR)
      SPA3%SP1D (JLEV,JVAR) = SPA5%SP1D(JLEV,JVAR)
      SPA5%SP1D(JLEV,JVAR) = ZZ
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SWAP53',1,ZHOOK_HANDLE)
END SUBROUTINE SWAP53
