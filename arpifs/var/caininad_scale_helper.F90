SUBROUTINE CAININAD_SCALE_HELPER (PVAZG,KSCALE)

!**** *CAININAD_SCALE_HELPER*  - INVERSE ADJOINT CANONICAL INJECTION 

!     Purpose.
!     --------
!           Inverse adjoint canonical injection.
!           NB: CAININAD_SCALE_HELPER should not be called directly.
!           Use CAININAD instead.

!**   Interface.
!     ----------
!        *CALL* *CAININAD_SCALE_HELPER (PVAZG,KSCALE)

!        Explicit arguments :
!        --------------------
!        PVAZX(NVADIM) : CONTROL VARIABLE (INPUT)
!        KSCALE        : Wavelet scale if wavelet Jb, otherwise zero (INPUT)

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
!        Original : 2001-02-27
!        01-10-31 : C. Fischer - merge with Aladin injections
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIMO  , ONLY : NOBTOVG  ,NOBTOV
USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NSMAX    ,NSPEC2G  ,&
            &NSPEC2   ,NS3D     ,NS2D    ,NMSMAX
USE YOMCT0   , ONLY : NCONF    ,NPROC    ,LELAM
USE YOMMP    , ONLY : MYLEVS   ,NPSP     ,MYSETW   ,NPROCM   ,MYPROC
USE YOMCVA   , ONLY : NVAFRE   ,NVADIM   ,NVA3D    ,NVA2D    ,&
                      &NVATRU   ,NVAFIE   ,NVATOV   ,NVATOVV ,SCALP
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


REAL_B,    INTENT(IN) :: PVAZG(NVADIM)
INTEGER_M, INTENT(IN) :: KSCALE
REAL_B :: ZMULM(NVAFRE)
REAL_B :: ZSPA3(NFLEVG,NSPEC2G,NS3D), ZSPA2(NSPEC2G,NS2D)
REAL_B :: ZSPA1(NFLEVG,2)
REAL_B, ALLOCATABLE :: ZTOVSCVX(:,:)
LOGICAL LL2DIMO
INTEGER_M :: I, JN, JM, JFIE, JNM, JLEV, JLLOC, ILEV, JSP, IOFF,&
 &IST, INPM1, INPP1, IFRE, INM,  JSCALE
!     ------------------------------------------------------------------

IF(LTOVSCV) ALLOCATE(ZTOVSCVX(NOBTOVG,NVATOVV))

!     1.2   PARTICULAR CASE FOR 2D MODELS
!           -----------------------------
IF(NCONF/100 == 2.OR.NCONF/10 == 42.OR.NCONF/10 == 52)THEN
  LL2DIMO=.TRUE.
ELSE
  LL2DIMO=.FALSE.
ENDIF

!     ------------------------------------------------------------------

I=0
IF (.NOT.LELAM) THEN
  DO JN=0,NVATRU
    DO JM=-JN,JN
      I=I+1
      ZMULM(I)=_ONE_/(_ONE_+REAL(MIN(1,ABS(JM)),JPRB) )
    ENDDO
  ENDDO
ELSE
! LAM case - no filtering of coefficients
  ZMULM(:)=_ONE_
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

!     1.    3-D FIELDS.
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
!DIR$ IVDEP
      DO JNM=1,IFRE
        I=IST+(JNM-1)*NFLEVG
        INM = JNM + (INPP1+1)*(INPP1+1)
        ZSPA3(JLEV,NSPINDXG(INM),JFIE)=PVAZG(I)*ZMULM(INM)*SCALP(I)
      ENDDO
    ENDDO
  ELSEIF(LL2DIMO) THEN
    DO JNM=1,IFRE
      INM = JNM + (INPP1+1)*(INPP1+1)
      DO JLEV=1,NFLEVG
        ZSPA3(JLEV,NSPINDXG(INM),JFIE)=0.0_JPRB
      ENDDO
    ENDDO
  ENDIF
ENDDO
!     ------------------------------------------------------------------

!     2.    2-D FIELDS.
!           -----------

IF (KSCALE /= 0) THEN
  ZSPA2(:,:) = 0.0_JPRB
ENDIF

I=IOFF
DO JFIE=1,NS2D
  IF(NVA2D(JFIE) == 1)THEN
    DO JNM=1,IFRE
      INM = JNM + (INPP1+1)*(INPP1+1)
      I=I+1
      ZSPA2(NSPINDXG(INM),JFIE) = PVAZG(I)*ZMULM(INM)*SCALP(I)
    ENDDO
  ELSE
    IF (LL2DIMO) THEN
      DO JNM=1,IFRE
        INM = JNM + (INPP1+1)*(INPP1+1)
        ZSPA2(NSPINDXG(INM),JFIE)=0.0_JPRB
      ENDDO
    ENDIF
  ENDIF
ENDDO

!     4.05  MEAN WIND (LAM)

IF (LELAM) THEN
  DO JFIE=1,2
    DO JLEV=1,NFLEVG
      IF(NVA1D(JFIE,JLEV) == 1)THEN
        I=I+1
        ZSPA1(JLEV,JFIE)=PVAZG(I)*SCALP(I)
      ELSE
        IF (LL2DIMO) THEN
          ZSPA1(JLEV,JFIE)=0.0_JPRB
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
      ZTOVSCVX(JNM,JFIE)=PVAZG(IOFF+NVATOVINDX(JNM))
    ENDDO
  ENDDO
ENDIF

IF ((KSCALE==0 .OR. KSCALE==N_WAVELET_SCALES+1) .AND. I /= NVADIM) THEN
  WRITE (NULOUT,*) 'ERROR IN CAININAD_SCALE ',I,NVADIM
  CALL ABOR1('CAININAD_SCALE: ABOR1 CALLED')
ENDIF

IF (LELAM) THEN

  DO JFIE=1,NS3D
    DO JLEV=1,NFLEVG
      DO JNM=0,2*(NSMAX+NMSMAX+1)
        ZSPA3(JLEV,NESPZERO(JNM),JFIE)=0.0_JPRB
      ENDDO
    ENDDO
  ENDDO

  DO JFIE=1,NS2D
    DO JNM=0,2*(NSMAX+NMSMAX+1)
      ZSPA2(NESPZERO(JNM),JFIE)=0.0_JPRB
    ENDDO
  ENDDO

ELSE

  DO JFIE=1,NS3D
    DO JLEV=1,NFLEVG
      DO JN=0,NSMAX
        ZSPA3(JLEV,NSPZERO(JN),JFIE)=0.0_JPRB
      ENDDO
    ENDDO
  ENDDO

  DO JFIE=1,NS2D
    DO JN=0,NSMAX
      ZSPA2(NSPZERO(JN),JFIE)=0.0_JPRB
    ENDDO
  ENDDO

ENDIF
!     ------------------------------------------------------------------

!     3.    EXTRACT AND SAVE LOCAL SPA ARRAYS FOR THIS PE (MESSAGE P).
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
    ENDIF
  ENDDO

  IF (NPSP == 1) THEN
    DO JFIE=1,NS2D
      IF(NVA2D(JFIE) == 1)THEN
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
        ENDIF
      ENDDO
    ENDDO
  ENDIF

  IF(LTOVSCV .AND. (KSCALE==0 .OR. KSCALE==N_WAVELET_SCALES+1)) THEN
    DO JFIE=1,NVATOVV
      DO JSP=1,NOBTOV
        TOVSCVX(JSP,JFIE)=ZTOVSCVX(JSP+NVATOVOFF(MYPROC),JFIE)
      ENDDO
    ENDDO
  ENDIF
ENDIF

IF (LTOVSCV) DEALLOCATE (ZTOVSCVX)
RETURN
END SUBROUTINE CAININAD_SCALE_HELPER
