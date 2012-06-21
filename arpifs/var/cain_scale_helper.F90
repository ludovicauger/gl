SUBROUTINE CAIN_SCALE_HELPER (PVAZX,KSCALE)

!**** *CAIN_SCALE_HELPER*      - CANONICAL INJECTION (WAVELET JB)

!     Purpose.
!     --------
!           Canonical injection. NB: CAIN_SCALE_HELPER should not be called
!           directly. Use CAIN instead.

!**   Interface.
!     ----------
!        *CALL* *CAIN_SCALE_HELPER (PVAZX,KSCALE)

!        Explicit arguments :
!        --------------------
!        PVAZX(NVADIM) : CONTROL VARIABLE (INPUT)
!        KSCALE        : Wavelet scale, or zero if wavelet Jb is not used.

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
!        Mike Fisher *ECMWF*

!     Modifications.
!     --------------
!        Original : 2001-02-27 (Split off from YOMCAIN)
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
USE YOMWAVELET,ONLY : LJBWAVELET, N_WAVELET_SCALES, N_WAVELET_CUTOFFS
USE YOMTVRAD , ONLY : TOVSCVX  ,NVATOVINDX,NVATOVOFF
USE YOM_DISTRIBUTED_VECTORS
USE YOMVAR   , ONLY : LTOVSCV


IMPLICIT NONE

REAL_B, INTENT(IN)    :: PVAZX(NVADIM)
INTEGER_M, INTENT(IN) :: KSCALE
REAL_B :: ZSPA3(NFLEVG,NSPEC2G,NS3D)
REAL_B :: ZSPA2(NSPEC2G,NS2D)
REAL_B :: ZSPA1(NFLEVG,2)
REAL_B, ALLOCATABLE :: ZTOVSCVX(:,:)
INTEGER_M :: IOFF, JFIE, IST, JLEV, JNM, JN, I, JLLOC, ILEV, JSP,&
 &INPM1, INPP1, IFRE, INM,  JSCALE
LOGICAL LL2DIMO
!     ------------------------------------------------------------------

!     1.    GATHER GLOBAL SPECTRAL FIELDS ON EACH PE
!           ----------------------------------------

IF(LTOVSCV) THEN
  ALLOCATE(ZTOVSCVX(NOBTOVG,NVATOVV))
ELSE
  ALLOCATE(ZTOVSCVX(0,0))
ENDIF

IF (KSCALE /= 0) THEN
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
ENDIF
!     ------------------------------------------------------------------

!     2.2   PARTICULAR CASE FOR 2D MODELS
!           -----------------------------
IF (NCONF/100 == 2.OR.NCONF/10 == 42.OR.NCONF/10 == 52) THEN
  LL2DIMO=.TRUE.
ELSE
  LL2DIMO=.FALSE.
ENDIF
!     ------------------------------------------------------------------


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

!     3.    3-D FIELDS.
!           -----------

IF (KSCALE /= 0) THEN
  ZSPA3(:,:,:) = 0.0_JPRB
ENDIF

DO JFIE=1,NS3D
  IF(NVA3D(JFIE) == 1)THEN
    IST   = IOFF
    IOFF  = IOFF+NFLEVG*IFRE
    DO JLEV=1,NFLEVG
      IST = IST+1
      DO JNM=1,IFRE
        I = IST+(JNM-1)*NFLEVG
        INM = JNM + (INPP1+1)*(INPP1+1)
        ZSPA3(JLEV,NSPINDXG(INM),JFIE) = PVAZX(I)
      ENDDO
    ENDDO
  ELSEIF (LL2DIMO) THEN
    DO JNM=1,IFRE
      INM = JNM + (INPP1+1)*(INPP1+1)
      ZSPA3(1,NSPINDXG(INM),JFIE)=_ZERO_
    ENDDO
  ENDIF
ENDDO
!     ------------------------------------------------------------------

!     4.    2-D FIELDS.
!           -----------

IF (KSCALE /= 0) THEN
  ZSPA2(:,:) = 0.0_JPRB
ENDIF

I=IOFF
DO JFIE=1,NS2D
  IF (NVA2D(JFIE) == 1) THEN
    DO JNM=1,IFRE
      INM = JNM + (INPP1+1)*(INPP1+1)
      I=I+1
      ZSPA2(NSPINDXG(INM),JFIE) = PVAZX(I)
    ENDDO
  ELSE
    IF (LL2DIMO) THEN
      DO JNM=1,IFRE
        INM = JNM + (INPP1+1)*(INPP1+1)
        ZSPA2(NSPINDXG(INM),JFIE)=_ZERO_
      ENDDO
    ENDIF
  ENDIF
ENDDO

!     4.05  MEAN WIND (LAM)

IF (LELAM) THEN
  DO JFIE=1,2
    DO JLEV=1,NFLEVG
      IF(NVA1D(JFIE,JLEV) == 1) THEN
        I=I+1
        ZSPA1(JLEV,JFIE)=PVAZX(I)
      ELSE
        IF (LL2DIMO) THEN
          ZSPA1(JLEV,JFIE)=_ZERO_
        ENDIF
      ENDIF
    ENDDO
  ENDDO
ENDIF

!     4.1   TOVS CONTROL VARIABLE
IF(LTOVSCV .AND. (KSCALE==0 .OR. KSCALE==N_WAVELET_SCALES+1)) THEN
  DO JFIE=1,NVATOVV
    IOFF=I
    DO JNM=1,NOBTOVG
      I=I+1
      ZTOVSCVX(JNM,JFIE)=PVAZX(IOFF+NVATOVINDX(JNM))
    ENDDO
  ENDDO
ENDIF

IF (LJBWAVELET .AND. KSCALE==0) THEN
  IF (I /= NVAFRE*NVAFIE + NVATOV) THEN
    WRITE(NULOUT,*) 'ERROR IN CAIN_SCALE ',I, NVAFRE*NVAFIE+NVATOV
    CALL ABOR1('CAIN_SCALE: ABOR1 CALLED')
  ENDIF
ELSE IF (KSCALE==0 .OR. KSCALE==N_WAVELET_SCALES+1) THEN
  IF (I /= NVADIM) THEN
    WRITE(NULOUT,*) 'ERROR IN CAIN_SCALE ',I,NVADIM
    CALL ABOR1('CAIN_SCALE: ABOR1 CALLED')
  ENDIF
ENDIF

IF (LELAM) THEN

  DO JFIE=1,NS3D
    DO JLEV=1,NFLEVG
      DO JNM=0,2*(NSMAX+NMSMAX+1)
        ZSPA3(JLEV,NESPZERO(JNM),JFIE)=_ZERO_
      ENDDO
    ENDDO
  ENDDO

  DO JFIE=1,NS2D
    DO JNM=0,2*(NSMAX+NMSMAX+1)
      ZSPA2(NESPZERO(JNM),JFIE)=_ZERO_
    ENDDO
  ENDDO

ELSE

  DO JFIE=1,NS3D
    DO JLEV=1,NFLEVG
      DO JN=0,NSMAX
        ZSPA3(JLEV,NSPZERO(JN),JFIE)=_ZERO_
      ENDDO
    ENDDO
  ENDDO

  DO JFIE=1,NS2D
    DO JN=0,NSMAX
      ZSPA2(NSPZERO(JN),JFIE)=_ZERO_
    ENDDO
  ENDDO

ENDIF
!     ------------------------------------------------------------------

!     5.    EXTRACT AND SAVE LOCAL SPA ARRAYS FOR THIS PE (MESSAGE P).
!           ----------------------------------------------------------
IF (NPROC > 0) THEN
  DO JFIE=1,NS3D
    IF(NVA3D(JFIE) == 1)THEN
      DO JLLOC=1,NFLEVL
        ILEV=MYLEVS(JLLOC)
        DO JSP=1,NSPEC2
          SPA3(JLLOC,JSP,JFIE)=ZSPA3(ILEV,NVAINDX(JSP),JFIE)
        ENDDO
      ENDDO
    ELSEIF (LL2DIMO) THEN
      DO JLLOC=1,NFLEVL
        DO JSP=1,NSPEC2
          SPA3(JLLOC,JSP,JFIE)=_ZERO_
        ENDDO
      ENDDO
    ENDIF
  ENDDO

  IF (NPSP == 1) THEN
    DO JFIE=1,NS2D
      IF (NVA2D(JFIE) == 1) THEN
        DO JSP=1,NSPEC2
          SPA2(JSP,JFIE)=ZSPA2(NVAINDX(JSP),JFIE)
        ENDDO
      ENDIF
    ENDDO
  ENDIF

  IF (LELAM) THEN
    DO JFIE=1,2
      DO JLLOC=1,NFLEVL
        ILEV=MYLEVS(JLLOC)
        IF(NVA1D(JFIE,ILEV) == 1)THEN
          SPA1(JLLOC,JFIE)=ZSPA1(ILEV,JFIE)
        ELSEIF (LL2DIMO) THEN
          SPA1(JLLOC,JFIE)=_ZERO_
        ENDIF
      ENDDO
    ENDDO
  ENDIF

  IF (LTOVSCV .AND. (KSCALE==0 .OR. KSCALE==N_WAVELET_SCALES+1)) THEN
    DO JFIE=1,NVATOVV
      DO JSP=1,NOBTOV
        TOVSCVX(JSP,JFIE)=ZTOVSCVX(JSP+NVATOVOFF(MYPROC),JFIE)
      ENDDO
    ENDDO
  ENDIF
ENDIF

DEALLOCATE(ZTOVSCVX)
RETURN
END SUBROUTINE CAIN_SCALE_HELPER
