      SUBROUTINE CAINAD_SCALE_HELPER (PVAZG,KSTART,KEND,KSCALE,PCALP)

!**** *CAINAD_SCALE_HELPER*    - ADJOINT CANONICAL INJECTION

!     Purpose.
!     --------
!           Adjoint canonical injection. NB: CAINAD_SCALE_HELPER should not
!           be called directly. Use CAINAD instead.

!**   Interface.
!     ----------
!        *CALL* *CAINAD_SCALE_HELPER (PVAZG,KSTART,KEND,KSCALE,PCALP)

!        Explicit arguments :
!        --------------------
!        PVAZG(KSTART:KEND) : PART OF CONTROL VARIABLE (INPUT)
!        KSTART             : First index of PVAZG (INPUT)
!        KEND               : Last index of PVAZG (INPUT)
!        KSCALE             : wavelet scale if wavelet Jb, zero otherwise (IN)
!        PCALP              : Part of SCALP array

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        Modified : 92-09-10 F.Bouttier reset to 0 outside control variable
!        Modified : 93-04-19 L.Labbe NCONF=821 : 2D model
!        Modified ; 95-06-06 L.Isaksen : Reordering of spectral arrays
!        Modified : 96-02-02 L.Isaksen : Message passing option added
!        Modified : 97-12-12 M.Fisher  : Collected routines into a module
!        Modified : 98-07-03 E.Andersson TOVS control variable
!        01-10-31 : C. Fischer - merge with Aladin injections
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIMO  , ONLY : NOBTOVG  ,NOBTOV
USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NSMAX    ,NSPEC2G  ,&
            &NSPEC2   ,NS3D     ,NS2D    ,NMSMAX
USE YOMCT0   , ONLY : NCONF    ,NPROC    ,LELAM
USE YOMMP    , ONLY : MYLEVS   ,NPSP     ,MYSETW   ,NPROCM   ,MYPROC
USE YOMCVA   , ONLY : NVAFRE   ,NVADIM   ,NVA3D    ,NVA2D    ,&
                      &NVATRU   ,SCALP    ,SCALP_DV ,NVAFIE   ,&
                      &NVATOV   ,NVATOVV
USE YEMCVA   , ONLY : NVA1D
USE YOMLAP   , ONLY : NSPINDXG ,NVAINDX  ,NSPZERO
USE YEMLAP   , ONLY : NESPZERO
USE YOMLUN   , ONLY : NULOUT
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPVOR  ,SPDIV
USE YEMSP    , ONLY : SPA1
USE YOMWAVELET,ONLY : N_WAVELET_SCALES   ,N_WAVELET_CUTOFFS
USE YOMTVRAD , ONLY : TOVSCVX  ,NVATOVINDX,NVATOVOFF
USE YOM_DISTRIBUTED_VECTORS
USE YOMVAR   , ONLY : LTOVSCV


IMPLICIT NONE


INTEGER_M, INTENT(IN)    :: KSTART,KEND,KSCALE
REAL_B,    INTENT(INOUT) :: PVAZG(KSTART:KEND)
REAL_B,    INTENT(IN)    :: PCALP(KSTART:KEND)
REAL_B :: ZMULM(NVAFRE)
REAL_B :: ZSPA3(NFLEVG,NSPEC2G,NS3D), ZSPA2(NSPEC2G,NS2D)
REAL_B :: ZSPA1(NFLEVG,2)
REAL_B, ALLOCATABLE :: ZTOVSCVX(:,:)
INTEGER_M :: I, JN, JM, IOFF, JFIE, IST, JLEV, JNM,&
 &INPM1, INPP1, IFRE, INM, JSCALE, IT

!     ------------------------------------------------------------------

!     1.    GATHER GLOBAL SPECTRAL FIELDS ON EACH PE
!           ----------------------------------------
IF(LTOVSCV) THEN
  ALLOCATE(ZTOVSCVX(NOBTOVG,NVATOVV))
ELSE
  ALLOCATE(ZTOVSCVX(0,0))
ENDIF

IF (NPROC > 1) THEN
  IF (LELAM) THEN
    CALL EGATHERSPA(ZSPA3,ZSPA2,ZSPA1,ZTOVSCVX)
  ELSE
    CALL GATHERSPA(ZSPA3,ZSPA2,ZTOVSCVX)
  ENDIF
ELSE
  ZSPA3(:,:,:)=SPA3(:,:,:)
  ZSPA2(:,:)=SPA2(:,:)
  IF(LELAM) ZSPA1(:,:)=SPA1(:,:)
  IF(LTOVSCV) ZTOVSCVX(:,:)=TOVSCVX(:,:)
ENDIF
!     ------------------------------------------------------------------

I=0
IF (.NOT.LELAM) THEN
  DO JN=0,NVATRU
    DO JM=-JN,JN
      I=I+1
      ZMULM(I)=(_ONE_+REAL(MIN(1,ABS(JM)),JPRB) )
    ENDDO
  ENDDO
ELSE
! LAM case - no filtering of coefficients
  ZMULM(:)=_ONE_
ENDIF


IF (KSCALE == 0) THEN
  IOFF=0
  IFRE=NVAFRE
  INPP1=-1
ELSE
  IOFF=0
  IFRE=0
  DO JSCALE=1,KSCALE
    IOFF = IOFF + IFRE*NVAFIE

    IF (JSCALE == 1) THEN
      INPM1=NSMAX
    ELSE
      INPM1=N_WAVELET_CUTOFFS(JSCALE-1)
    ENDIF
    IF (JSCALE >= N_WAVELET_SCALES) THEN
      INPP1=-1
    ELSE
      INPP1=N_WAVELET_CUTOFFS(JSCALE+1)
    ENDIF

    IFRE = (INPM1+1)*(INPM1+1) - (INPP1+1)*(INPP1+1)
  ENDDO
ENDIF

!     2.    3-D FIELDS.
!           -----------
DO JFIE=1,NS3D
  IF(NVA3D(JFIE) == 1)THEN
    IST   = IOFF
    IOFF  = IOFF+NFLEVG*IFRE
    DO JLEV=1,NFLEVG
      IST = IST+1
!OCL VCT(LIST)
      DO JNM=1,IFRE
        I=IST+(JNM-1)*NFLEVG
        INM = JNM + (INPP1+1)*(INPP1+1)
        IF (I >= KSTART .AND. I <= KEND) THEN
          IF (PCALP(I) /= _ZERO_)&
           &PVAZG(I)=  PVAZG(I)&
           &+ ZSPA3(JLEV,NSPINDXG(INM),JFIE)&
           &*ZMULM(INM)/PCALP(I)
        ENDIF
      ENDDO
    ENDDO
  ENDIF
ENDDO

!     ------------------------------------------------------------------

!     3.    2-D FIELDS.
!           -----------
I=IOFF
DO JFIE=1,NS2D
  IF(NVA2D(JFIE) == 1)THEN
!OCL VCT(LIST)
    DO JNM=1,IFRE
      I=I+1
      INM = JNM + (INPP1+1)*(INPP1+1)
      IF (I >= KSTART .AND. I <= KEND) THEN
        IF (PCALP(I) /= _ZERO_)&
         &PVAZG(I)=  PVAZG(I)&
         &+ ZSPA2(NSPINDXG(INM),JFIE)&
         &*ZMULM(INM)/PCALP(I)
      ENDIF
    ENDDO
  ENDIF
ENDDO

!     3.05  MEAN WIND (LAM)

IF (LELAM) THEN
  DO JFIE=1,2
    DO JLEV=1,NFLEVG
      IF(NVA1D(JFIE,JLEV) == 1)THEN
        I=I+1
        IF (I >= KSTART .AND. I <= KEND) THEN
          IF (PCALP(I) /= _ZERO_)&
           &PVAZG(I)=  PVAZG(I)&
           &+ ZSPA1(JLEV,JFIE)&
           &/PCALP(I)
        ENDIF
      ENDIF
    ENDDO
  ENDDO
ENDIF

!     3.1   TOVS CONTROL VARIABLE
IF(LTOVSCV .AND. (KSCALE==0 .OR. KSCALE==N_WAVELET_SCALES+1)) THEN
  DO JFIE=1,NVATOVV
    IOFF=I
!OCL VCT(LIST)
    DO JNM=1,NOBTOVG
      I=I+1
      IT=IOFF+NVATOVINDX(JNM)
      IF (IT >= KSTART .AND. IT <= KEND) THEN
        PVAZG(IT) = PVAZG(IT) + ZTOVSCVX(JNM,JFIE)
      ENDIF
    ENDDO
  ENDDO
ENDIF

IF ((KSCALE==0 .OR. KSCALE==N_WAVELET_SCALES+1) .AND. I /= NVADIM) THEN
  WRITE(NULOUT,*) 'ERROR IN CAINAD_SCALE ',I,NVADIM
  CALL ABOR1('CAINAD_SCALE: ABOR1 CALLED')
ENDIF

DEALLOCATE (ZTOVSCVX)

RETURN
END SUBROUTINE CAINAD_SCALE_HELPER
