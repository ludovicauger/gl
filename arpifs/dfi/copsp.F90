SUBROUTINE COPSP(PSPA3,PSPA2,PSPA1,PSPB3,PSPB2,PSPB1)

!     PURPOSE :  Copy spectral arrays : A <- B
!     -------

!     INTERFACE :
!     ---------
!       *CALL* *COPSP(...)*

!       Explicit arguments :
!       ------------------
!         PASPx : output (copy of spectral arrays)
!         PBSPx : input (spectral arrays to be copied)
!         PSPx3 : 3d fields
!         PSPx2 : 2d dynamical fields
!         PSPx1 : 1d fields (mean U,V)  (for ALADIN)

!       Implicit arguments : YOMCT0 (LELAM)
!       ------------------

!     EXTERNALS : None
!     ----------

!     REFERENCE : ARPEGE/ALADIN documentation
!     ---------

!     AUTHOR : D. Giard  *CNRM/GMAP*
!     ------
!      Original : 93-07-26

!     MODIFICATIONS :
!     -------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : YRDIMF
USE YOMCT0   , ONLY : LELAM
USE YOMMP0   , ONLY : MYSETV
USE YOMMP    , ONLY : YRMP

IMPLICIT NONE

REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPA3(YRDIMV%NFLSUR,YRDIM%NSPEC2,YRDIMF%NS3D) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPA2(YRDIM%NSPEC2,YRDIMF%NFD2D) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPA1(YRDIMV%NFLEVL,2) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPB3(YRDIMV%NFLSUR,YRDIM%NSPEC2,YRDIMF%NS3D) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPB2(YRDIM%NSPEC2,YRDIMF%NFD2D) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPB1(YRDIMV%NFLEVL,2) 
INTEGER(KIND=JPIM) :: J, JF, JK
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('COPSP',0,ZHOOK_HANDLE)
ASSOCIATE(NSPEC2=>YRDIM%NSPEC2, &
 & NFD2D=>YRDIMF%NFD2D, NS3D=>YRDIMF%NS3D, &
 & NFLEVL=>YRDIMV%NFLEVL, NFLSUR=>YRDIMV%NFLSUR, &
 & NBSETSP=>YRMP%NBSETSP)
IF (LELAM) THEN
  DO JK=1,NFLEVL
    PSPA1(JK,1) = PSPB1(JK,1)
    PSPA1(JK,2) = PSPB1(JK,2)
  ENDDO
ENDIF

IF (MYSETV  ==  NBSETSP) THEN
  DO JF=1,NFD2D
    DO J=1,NSPEC2
      PSPA2(J,JF)= PSPB2(J,JF)
    ENDDO
  ENDDO
ENDIF

DO JF=1,NS3D
  DO J=1,NSPEC2
    DO JK=1,NFLEVL
      PSPA3(JK,J,JF)= PSPB3(JK,J,JF)
    ENDDO
  ENDDO
ENDDO

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('COPSP',1,ZHOOK_HANDLE)
END SUBROUTINE COPSP
