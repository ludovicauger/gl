SUBROUTINE SWAP73

!**** *SWAP73* - ROUTINE TO SWAP SP3 AND SP7 SPECTRAL ARRAYS

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!        *CALL* *SWAP73*

!        IMPLICIT ARGUMENTS :  SP7Ax and SPAx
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
!        W. HECKLEY *ECMWF*  (based on SWAP53)

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 91-11-22
!        Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!        Modified : 96-05-05 L. Isaksen - Adapted for Message Passing
!        Modified : 97-05-26 L. Dragulanescu - 3DVAR ALADIN
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVL   ,NFD2D    ,NSPEC2   ,NS3D
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SP7A3    ,SP7A2    ,&
 & SPA1     ,SP7A1  
USE YOMCT0   , ONLY : LELAM
USE YOMMP    , ONLY : NPSP

IMPLICIT NONE

INTEGER(KIND=JPIM) :: J, JLEV, JVAR,JNM
REAL(KIND=JPRB) :: ZZ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*    1.    COPY SPAx INTO SP7Ax.
!           ---------------------

IF (LHOOK) CALL DR_HOOK('SWAP73',0,ZHOOK_HANDLE)
DO JVAR=1,NS3D
  DO JNM=1,NSPEC2
    DO JLEV=1,NFLEVL
      ZZ                   = SPA3 (JLEV,JNM,JVAR)
      SPA3 (JLEV,JNM,JVAR) = SP7A3(JLEV,JNM,JVAR)
      SP7A3(JLEV,JNM,JVAR) = ZZ
    ENDDO
  ENDDO
ENDDO

IF (NPSP == 1) THEN
  DO JVAR=1,NFD2D
    DO JNM=1,NSPEC2
      ZZ              = SPA2 (JNM,JVAR)
      SPA2 (JNM,JVAR) = SP7A2(JNM,JVAR)
      SP7A2(JNM,JVAR) = ZZ
    ENDDO
  ENDDO
ENDIF

IF (LELAM) THEN
  DO J=1,2
    DO JLEV=1,NFLEVL
      ZZ            = SPA1(JLEV,J)
      SPA1(JLEV,J)  = SP7A1(JLEV,J)
      SP7A1(JLEV,J) = ZZ
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SWAP73',1,ZHOOK_HANDLE)
END SUBROUTINE SWAP73

