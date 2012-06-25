SUBROUTINE MULTQNORM(PSPA3,PSPA2,PSPA1)

!     Purpose.
!     --------
!      Multiply spectral arrays PSPA1 (resp. PSPA2,PSPA3) by
!       QNORM1 (resp. QNORM2,QNORM3).

!**   Interface.
!     ----------
!        *CALL* *MULTQNORM

!        Explicit arguments :
!        --------------------
!        PSPA3, PSPA2 and PSPA1: difference between the DFI-filtered
!     ----------

!     Reference.
!     ----------
!     Author.
!     -------
!        P. Gauthier   *CNRM/GMAP*

!     Modifications.
!     --------------
!        Original : 98-10-21
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        B.Chapnik:2-sep-2008  loop over wavenumber for lelam case.
!        K. Yessad (Dec 2008): add comments + cleanings
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVL, NFD2D, NFLSUR, NSPEC2, NS3D,NUMP,NSMAX
USE YOMCT0   , ONLY : LELAM
USE YOMMP    , ONLY : MYSETV   ,NBSETSP
USE YOMLAP   , ONLY : NASM0, MYMS
USE YEMLAP   , ONLY : NESM0
USE YEMDIM   , ONLY : NISMAX
USE YOMJCDFI , ONLY : QNORM1, QNORM2, QNORM3

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPA3(NFLSUR,NSPEC2,NS3D) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPA2(NSPEC2,NFD2D) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPA1(NFLEVL,2) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IM,JF,JK,JIR,JN,INM, JMLOC
REAL(KIND=JPRB) :: ZFM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MULTQNORM',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!! lelam case
IF (LELAM) THEN

  ! * 3D fields:
  DO JMLOC = 1, NUMP
    IM = MYMS(JMLOC)
    ZFM = 1.0_JPRB
    DO JN = 0, NISMAX(IM)
      DO JIR = 1,4
        INM=NESM0(IM)+4*JN+JIR - 1
        DO JF = 1, NS3D
          DO JK = 1, NFLEVL
            PSPA3(JK,INM,JF) = ZFM*QNORM3(JK,JN,JF)*PSPA3(JK,INM,JF)
          ENDDO
        ENDDO
      ENDDO
    ENDDO
  ENDDO

  ! * 2D fields:
  IF (MYSETV  ==  NBSETSP) THEN
    DO JMLOC = 1, NUMP
      IM = MYMS(JMLOC)
      ZFM = 1.0_JPRB
      DO JN = 0, NISMAX(IM)
        DO JIR = 1, 4
          INM=NESM0(IM)+4*JN+JIR - 1
          DO JF = 1, NFD2D
            PSPA2(INM,JF) = ZFM*QNORM2(JN,JF)*PSPA2(INM,JF)
          ENDDO
        ENDDO
      ENDDO
    ENDDO
  ENDIF

  ! * 1D fields (mean wind components for aladin)
  DO JK=1,NFLEVL
    PSPA1(JK,1) = QNORM1(JK,1)*PSPA1(JK,1)
    PSPA1(JK,2) = QNORM1(JK,2)*PSPA1(JK,2)
  ENDDO

ELSE !! GLOBAL CASE

  ! * 3D fields:
  DO JMLOC = 1, NUMP
    IM = MYMS(JMLOC)
    ZFM = 1.0_JPRB
    DO JN = IM, NSMAX
      DO JIR = 0, MIN(1,IM)
        INM = NASM0(IM) + (JN-IM)*2 + JIR
        DO JF = 1, NS3D
          DO JK = 1, NFLEVL
            PSPA3(JK,INM,JF) = ZFM*QNORM3(JK,JN,JF)*PSPA3(JK,INM,JF)
          ENDDO
        ENDDO
      ENDDO
    ENDDO
  ENDDO

  ! * 2D fields
  IF (MYSETV  ==  NBSETSP) THEN
    DO JMLOC = 1, NUMP
      IM = MYMS(JMLOC)
      ZFM = 1.0_JPRB 
      DO JN = IM, NSMAX
        DO JIR = 0, MIN(1,IM)
          INM = NASM0(IM) + (JN-IM)*2 + JIR
          DO JF = 1, NFD2D
            PSPA2(INM,JF) = ZFM*QNORM2(JN,JF)*PSPA2(INM,JF)
          ENDDO
        ENDDO
      ENDDO
    ENDDO
  ENDIF

ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MULTQNORM',1,ZHOOK_HANDLE)
END SUBROUTINE MULTQNORM
