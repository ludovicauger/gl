SUBROUTINE CORSP(PSPA3,PSPA2,PSPA1,PSPB3,PSPB2,PSPB1)

!     PURPOSE :  Difference between spectral arrays : A <- B-A
!     -------

!     INTERFACE :
!     ---------
!       *CALL* *CORSP(PSPA3,PSPA2,PSPA1,PSPB3,PSPB2,PSPB1)*

!       Explicit arguments :
!       ------------------
!         PASPx : input/output
!         PBSPx : input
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

!     MODIFICATIONS :
!     -------------
!       Original : 97-02-10 from DIFSP
!       M.Hamrud   01-Oct-2003 CY28 Cleaning
!------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : NSPEC2
USE YOMDIMV  , ONLY : NFLEVL, NFLSUR
USE YOMDIMF  , ONLY : NFD2D, NS3D
USE YOMCT0   , ONLY : LELAM
USE YOMMP0   , ONLY : MYSETV
USE YOMMP    , ONLY : NBSETSP

IMPLICIT NONE

REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPA3(NFLSUR,NSPEC2,NS3D) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPA2(NSPEC2,NFD2D) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPA1(NFLEVL,2) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPB3(NFLSUR,NSPEC2,NS3D) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPB2(NSPEC2,NFD2D) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPB1(NFLEVL,2) 
INTEGER(KIND=JPIM) :: J, JF, JK
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('CORSP',0,ZHOOK_HANDLE)
IF (LELAM) THEN
  DO JK=1,NFLEVL
    PSPA1(JK,1) = PSPB1(JK,1) - PSPA1(JK,1)
    PSPA1(JK,2) = PSPB1(JK,2) - PSPA1(JK,2)
  ENDDO
ENDIF

IF (MYSETV  ==  NBSETSP) THEN
  DO JF=1,NFD2D
    DO J=1,NSPEC2
      PSPA2(J,JF)= PSPB2(J,JF) - PSPA2(J,JF)
    ENDDO
  ENDDO
ENDIF

DO JF=1,NS3D
  DO J=1,NSPEC2
    DO JK=1,NFLEVL
      PSPA3(JK,J,JF)= PSPB3(JK,J,JF) - PSPA3(JK,J,JF)
    ENDDO
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('CORSP',1,ZHOOK_HANDLE)
END SUBROUTINE CORSP
