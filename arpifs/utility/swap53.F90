SUBROUTINE SWAP53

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
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : NS3D, NS2D
USE YOMSP    , ONLY : SPA3, SPA2, SPA1
USE YOMSP5   , ONLY : SP5A3, SP5A2, SP5A1  
USE YOMMP    , ONLY : YRMP
USE YOMCT0   , ONLY : LELAM

IMPLICIT NONE

INTEGER(KIND=JPIM) :: JLEV, JVAR,JNM
REAL(KIND=JPRB) :: ZZ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
ASSOCIATE(NFLEVL=>YRDIMV%NFLEVL, &
 & NSPEC2=>YRDIM%NSPEC2, &
 & NPSP=>YRMP%NPSP)
IF (LHOOK) CALL DR_HOOK('SWAP53',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*    1.    COPY SPAx INTO SP5Ax.
!           ---------------------

DO JVAR=1,NS3D
  DO JNM=1,NSPEC2
    DO JLEV=1,NFLEVL
      ZZ                   = SPA3 (JLEV,JNM,JVAR)
      SPA3 (JLEV,JNM,JVAR) = SP5A3(JLEV,JNM,JVAR)
      SP5A3(JLEV,JNM,JVAR) = ZZ
    ENDDO
  ENDDO
ENDDO

IF (NPSP == 1) THEN
  DO JVAR=1,NS2D
    DO JNM=1,NSPEC2
      ZZ              = SPA2 (JNM,JVAR)
      SPA2 (JNM,JVAR) = SP5A2(JNM,JVAR)
      SP5A2(JNM,JVAR) = ZZ
    ENDDO
  ENDDO
ENDIF

IF (LELAM) THEN
  DO JVAR=1,2
    DO JLEV=1,NFLEVL
      ZZ               = SPA1 (JLEV,JVAR)
      SPA1 (JLEV,JVAR) = SP5A1(JLEV,JVAR)
      SP5A1(JLEV,JVAR) = ZZ
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SWAP53',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SWAP53
