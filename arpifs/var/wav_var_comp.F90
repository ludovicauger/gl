SUBROUTINE WAV_VAR_COMP(YDGEOMETRY,KSCALE,PSPA3,PSPA2,YD_JB_STRUCT)

!     *WAV_VAR_COMP*      - Multiscale ("wavelet") decomposition

!     Purpose.
!     --------
!           Perform the spectral-space part of the wavelet transform

!**   Interface.
!     ----------
!        *CALL* *WAV_VAR_COMP (YDGEOMETRY,KSCALE,PSPA3,PSPA2,YD_JB_STRUCT)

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

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCVA   , ONLY : CVA_DATA
USE YOMJG    , ONLY : TYPE_JB_STRUCT
USE YOMMP0   , ONLY : LOPT_SCALAR

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KSCALE 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPA3(YDGEOMETRY%YRDIMV%NFLSUR,YDGEOMETRY%YRDIM%NSPEC2,CVA_DATA%NVA3D) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPA2(YDGEOMETRY%YRDIM%NSPEC2,CVA_DATA%NVA2D) 
TYPE(TYPE_JB_STRUCT), INTENT(IN) :: YD_JB_STRUCT

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JN,JFIE,JLEV,JMLOC,JIR,IM,ISP
REAL(KIND=JPRB) :: ZFILT(0:YDGEOMETRY%YRDIM%NSMAX),Z_SQ_FILT(0:YDGEOMETRY%YRDIM%NSMAX)
REAL(KIND=JPRB) :: ZHOOK_HANDLE


#include "jbftosqf.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WAV_VAR_COMP',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, &
  & YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDLAP=>YDGEOMETRY%YRLAP)
ASSOCIATE(NSMAX=>YDDIM%NSMAX, NSPEC2=>YDDIM%NSPEC2, NUMP=>YDDIM%NUMP, &
 & NFLEVL=>YDDIMV%NFLEVL, NFLSUR=>YDDIMV%NFLSUR, &
 & MYMS=>YDLAP%MYMS, NASM0=>YDLAP%NASM0, &
 & NPSP=>YDMP%NPSP)
!     ------------------------------------------------------------------

!     1.    Calculate the filter coefficients
!           ---------------------------------

CALL GSTATS(2000,0)
IF (KSCALE > YD_JB_STRUCT%WJBCONF%N_WAVELET_SCALES) THEN
  DO JN=0,NSMAX
    ZFILT(JN) = SQRT(YD_JB_STRUCT%WJBDATA%WAVELET_FILTERS(JN,YD_JB_STRUCT%WJBCONF%N_WAVELET_SCALES)) ! s_L
  ENDDO
ELSEIF (KSCALE == 1) THEN
  DO JN=0,NSMAX
    ZFILT(JN) = SQRT( (1.0_JPRB-YD_JB_STRUCT%WJBDATA%WAVELET_FILTERS(JN,KSCALE)) )   ! d_1
  ENDDO
ELSE
  DO JN=0,NSMAX
    ZFILT(JN) = SQRT( (1.0_JPRB-YD_JB_STRUCT%WJBDATA%WAVELET_FILTERS(JN,KSCALE))&
     & *YD_JB_STRUCT%WJBDATA%WAVELET_FILTERS(JN,KSCALE-1))        ! d_p  
  ENDDO
ENDIF
CALL GSTATS(2000,1)


! Take the image of the square filter
CALL JBFTOSQF(YDGEOMETRY,ZFILT,Z_SQ_FILT)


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
            PSPA3(JLEV,ISP,JFIE) = PSPA3(JLEV,ISP,JFIE)*Z_SQ_FILT(JN)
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
            PSPA2(ISP,JFIE) = PSPA2(ISP,JFIE)*Z_SQ_FILT(JN)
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
            PSPA3(JLEV,ISP,JFIE) = PSPA3(JLEV,ISP,JFIE)*Z_SQ_FILT(JN)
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
            PSPA2(ISP,JFIE) = PSPA2(ISP,JFIE)*Z_SQ_FILT(JN)
          ENDDO
        ENDDO
      ENDDO
    ENDDO
  ENDIF
  CALL GSTATS(2006,1)
ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('WAV_VAR_COMP',1,ZHOOK_HANDLE)
END SUBROUTINE WAV_VAR_COMP
