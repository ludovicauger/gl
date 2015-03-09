SUBROUTINE WAVXFORM (KSCALE,PSPA3,PSPA2)

!     *WAVXFORM*      - Multiscale ("wavelet") decomposition

!     Purpose.
!     --------
!           Perform the spectral-space part of the wavelet transform

!**   Interface.
!     ----------
!        *CALL* *WAVXFORM (KSCALE,PSPA3,PSPA2)

!        Explicit arguments :
!        --------------------
!               KSCALE : "scale" index
!               PSPA3  : input and output - organized like SPA3
!               PSPA2  : input and output - organized like SPA2

!           For KSCALE.LE.N_WAVELET_SCALES, PSPA3 and PSPA2 are
!           converted to spectral-space detail coefficients.

!           For KSCALE.GT.N_WAVELET_SCALES, PSPA3 and PSPA2 are
!           converted to spectral-space structure coefficients for the
!           coarsest scale.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        Mike Fisher *ECMWF*

!     Modifications.
!     --------------
!        Original : 1998/05/12
!        Modified : 
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Fisher 15-Feb-2013 CVA_DATA
!        K. Yessad (July 2014): Move some variables.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMCVA   , ONLY : CVA_DATA
USE YOMMP    , ONLY : YRMP
USE YOMLAP   , ONLY : YRLAP
USE YOMJG    , ONLY : JB_STRUCT
USE YOMMP0   , ONLY : LOPT_SCALAR

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSCALE 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPA3(YRDIMV%NFLSUR,YRDIM%NSPEC2,CVA_DATA%NVA3D) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPA2(YRDIM%NSPEC2,CVA_DATA%NVA2D) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JN,JFIE,JLEV,JMLOC,JIR,IM,ISP
REAL(KIND=JPRB) :: ZFILT(0:YRDIM%NSMAX)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WAVXFORM',0,ZHOOK_HANDLE)
ASSOCIATE(NSMAX=>YRDIM%NSMAX, NSPEC2=>YRDIM%NSPEC2, NUMP=>YRDIM%NUMP, &
 & NFLEVL=>YRDIMV%NFLEVL, NFLSUR=>YRDIMV%NFLSUR, &
 & MYMS=>YRLAP%MYMS, NASM0=>YRLAP%NASM0, &
 & NPSP=>YRMP%NPSP)
!     ------------------------------------------------------------------

!     1.    Calculate the filter coefficients
!           ---------------------------------

CALL GSTATS(2000,0)
IF (KSCALE > JB_STRUCT%WJBCONF%N_WAVELET_SCALES) THEN
  DO JN=0,NSMAX
    ZFILT(JN) = SQRT(JB_STRUCT%WJBDATA%WAVELET_FILTERS(JN,JB_STRUCT%WJBCONF%N_WAVELET_SCALES)) ! s_L
  ENDDO
ELSEIF (KSCALE == 1) THEN
  DO JN=0,NSMAX
    ZFILT(JN) = SQRT( (1.0_JPRB-JB_STRUCT%WJBDATA%WAVELET_FILTERS(JN,KSCALE)) )   ! d_1
  ENDDO
ELSE
  DO JN=0,NSMAX
    ZFILT(JN) = SQRT( (1.0_JPRB-JB_STRUCT%WJBDATA%WAVELET_FILTERS(JN,KSCALE))&
     & *JB_STRUCT%WJBDATA%WAVELET_FILTERS(JN,KSCALE-1))        ! d_p  
  ENDDO
ENDIF
CALL GSTATS(2000,1)

!     2.    Apply the Filter
!           ----------------

IF( LOPT_SCALAR )THEN
  CALL GSTATS(1443,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JFIE,JMLOC,IM,JIR,JN,ISP,JLEV)
  DO JFIE=1,CVA_DATA%NVA3D
    DO JMLOC=1,NUMP
      IM=MYMS(JMLOC)
      DO JIR=0,1
        DO JN=IM,NSMAX
          ISP =NASM0 (IM)+(JN-IM)*2+JIR
          DO JLEV=1,NFLEVL
            PSPA3(JLEV,ISP,JFIE) = PSPA3(JLEV,ISP,JFIE)*ZFILT(JN)
          ENDDO
        ENDDO
      ENDDO
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
  IF (NPSP == 1) THEN
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JMLOC,JFIE,IM,JIR,JN,ISP)
    DO JMLOC=1,NUMP
      DO JFIE=1,CVA_DATA%NVA2D
        IM=MYMS(JMLOC)
        DO JIR=0,1
          DO JN=IM,NSMAX
            ISP =NASM0 (IM)+(JN-IM)*2+JIR
            PSPA2(ISP,JFIE) = PSPA2(ISP,JFIE)*ZFILT(JN)
          ENDDO
        ENDDO
      ENDDO
    ENDDO
!$OMP END PARALLEL DO
  ENDIF
  CALL GSTATS(1443,1)
ELSE
  CALL GSTATS(2006,0)
  DO JFIE=1,CVA_DATA%NVA3D
    DO JLEV=1,NFLEVL
      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        DO JIR=0,1
          DO JN=IM,NSMAX
            ISP =NASM0 (IM)+(JN-IM)*2+JIR
            PSPA3(JLEV,ISP,JFIE) = PSPA3(JLEV,ISP,JFIE)*ZFILT(JN)
          ENDDO
        ENDDO
      ENDDO
    ENDDO
  ENDDO
  IF (NPSP == 1) THEN
    DO JFIE=1,CVA_DATA%NVA2D
      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        DO JIR=0,1
          DO JN=IM,NSMAX
            ISP =NASM0 (IM)+(JN-IM)*2+JIR
            PSPA2(ISP,JFIE) = PSPA2(ISP,JFIE)*ZFILT(JN)
          ENDDO
        ENDDO
      ENDDO
    ENDDO
  ENDIF
  CALL GSTATS(2006,1)
ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('WAVXFORM',1,ZHOOK_HANDLE)
END SUBROUTINE WAVXFORM
