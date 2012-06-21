MODULE YOMCAIN

!**** *CAIN*      - CANONICAL INJECTION
!**** *CAININ*    - INVERSE CANONICAL INJECTION
!**** *CAINAD*    - ADJOINT CANONICAL INJECTION
!**** *CAININAD*  - INVERSE ADJOINT CANONICAL INJECTION

!     Purpose.
!     --------
!           CANONICAL INJECTION

!**   Interface.
!     ----------
!        *CALL* *CAIN(PVAZX)

!        Explicit arguments :
!        --------------------
!        PVAZX(NVADIM) : CONTROL VARIABLE (INPUT)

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
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIMO  , ONLY : NOBTOVG  ,NOBTOV
USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NSMAX    ,NSPEC2G  ,&
            &NSPEC2   ,NS3D     ,NS2D
USE YOMCT0   , ONLY : NCONF    ,NPROC
USE YOMMP    , ONLY : MYLEVS   ,NPSP     ,MYSETW   ,NPROCM   ,MYPROC
USE YOMCVA   , ONLY : NVAFRE   ,NVADIM   ,NVA3D    ,NVA2D    ,&
                      &NVATRU   ,SCALP    ,SCALP_DV ,NVAFIE   ,&
                      &NVATOV   ,NVATOVV
USE YOMLAP   , ONLY : NSPINDXG ,NVAINDX  ,NSPZERO,NASM0
USE YOMLUN   , ONLY : NULOUT
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPVOR  ,SPDIV
USE YOMWAVELET,ONLY : N_WAVELET_SCALES   ,N_WAVELET_CUTOFFS
USE YOMTVRAD , ONLY : TOVSCVX  ,NVATOVINDX,NVATOVOFF
USE YOM_DISTRIBUTED_VECTORS
USE YOMVAR   , ONLY : LTOVSCV


IMPLICIT NONE


PRIVATE
PUBLIC CAIN, CAININ, CAINAD, CAININAD

INTERFACE CAIN
MODULE PROCEDURE CAIN_ARRAY, CAIN_DISTVEC,CAIN_SCALE_DISTVEC
END INTERFACE

INTERFACE CAININ
MODULE PROCEDURE CAININ_ARRAY, CAININ_DISTVEC,CAININ_SCALE_DISTVEC
END INTERFACE

INTERFACE CAINAD
MODULE PROCEDURE CAINAD_ARRAY, CAINAD_DISTVEC,CAINAD_SCALE_DISTVEC
END INTERFACE

INTERFACE CAININAD
MODULE PROCEDURE CAININAD_ARRAY, CAININAD_DISTVEC,CAININAD_SCALE_DISTVEC
END INTERFACE

CONTAINS

SUBROUTINE CAIN_DISTVEC (PVAZX)
TYPE (distributed_vector), INTENT(INOUT) :: PVAZX
REAL_B :: ZVAZX(NVAFIE*NVAFRE+NVATOV)

IF (PVAZX%global_length  /=  NVAFIE*NVAFRE+NVATOV) THEN
  WRITE (NULOUT,*) 'PVAZX%global_length=',PVAZX%global_length,&
   &' NVADIM=',NVADIM,' NVAFIE=',NVAFIE,' NVAFRE=',NVAFRE,' NVATOV=',NVATOV
  CALL ABOR1 ('CAIN CALLED WITH VECTOR OF WRONG LENGTH')
ENDIF

!     2.1   ADJOINT OF CAINAD IF SCALP=0.
!           -----------------------------

IF (NCONF/100 /= 1.AND.NCONF /= 801) THEN
  WHERE(SCALP_DV%LOCAL(:) == _ZERO_) PVAZX%LOCAL(:)=0
  ENDIF

  ZVAZX(:) = PVAZX
  CALL CAIN_HELPER (ZVAZX)

  RETURN
  END SUBROUTINE CAIN_DISTVEC

  SUBROUTINE CAIN_ARRAY (PVAZX)
  REAL_B, INTENT(INOUT) :: PVAZX(NVAFIE*NVAFRE+NVATOV)

!     2.1   ADJOINT OF CAINAD IF SCALP=0.
!           -----------------------------

  IF (NCONF/100 /= 1.AND.NCONF /= 801) THEN
    WHERE (SCALP(:) == _ZERO_) PVAZX(:)=_ZERO_
    ENDIF

    CALL CAIN_HELPER (PVAZX)

    RETURN
    END SUBROUTINE CAIN_ARRAY

    SUBROUTINE CAIN_HELPER (PVAZX)
    REAL_B, INTENT(IN) :: PVAZX(NVAFIE*NVAFRE+NVATOV)
    REAL_B :: ZSPA3(NFLEVG,NSPEC2G,NS3D)
    REAL_B :: ZSPA2(NSPEC2G,NS2D)
    REAL_B, ALLOCATABLE :: ZTOVSCVX(:,:)
    INTEGER_M :: IOFF, JFIE, IST, JLEV, JNM, JN, I, JLLOC, ILEV, JSP, J
    LOGICAL LL2DIMO
!     ------------------------------------------------------------------


    IF(LTOVSCV) ALLOCATE(ZTOVSCVX(NOBTOVG,NVATOVV))

!     2.2   PARTICULAR CASE FOR 2D MODELS
!           -----------------------------
    IF (NCONF/100 == 2.OR.NCONF/10 == 12.OR.&
     &NCONF/10 == 32.OR.NCONF/10 == 42.OR.NCONF/10 == 52 &
     &.OR.NCONF/10 == 62.OR.NCONF/10 == 82) THEN
      LL2DIMO=.TRUE.
    ELSE
      LL2DIMO=.FALSE.
    ENDIF
!     ------------------------------------------------------------------

!     3.    3-D FIELDS.
!           -----------
    IOFF=0
    DO JFIE=1,NS3D
      IF(NVA3D(JFIE) == 1)THEN
        IST   = IOFF
        IOFF  = IOFF+NFLEVG*NVAFRE
        DO JLEV=1,NFLEVG
          IST = IST+1
          DO JNM=1,NVAFRE
            ZSPA3(JLEV,NSPINDXG(JNM),JFIE)=PVAZX(IST+(JNM-1)*NFLEVG)
          ENDDO
        ENDDO
      ELSEIF (LL2DIMO) THEN
        DO JNM=1,NVAFRE
          ZSPA3(1,NSPINDXG(JNM),JFIE)=_ZERO_
        ENDDO
      ENDIF
    ENDDO

    DO JFIE=1,NS3D
      DO JLEV=1,NFLEVG
        DO JN=0,NSMAX
          ZSPA3(JLEV,NSPZERO(JN),JFIE)=_ZERO_
        ENDDO
      ENDDO
    ENDDO
!     ------------------------------------------------------------------

!     4.    2-D FIELDS.
!           -----------
    I=IOFF
    DO JFIE=1,NS2D
      IF (NVA2D(JFIE) == 1) THEN
        DO JNM=1,NVAFRE
          I=I+1
          ZSPA2(NSPINDXG(JNM),JFIE)=PVAZX(I)
        ENDDO
      ELSE
        IF (LL2DIMO) THEN
          DO JNM=1,NVAFRE
            ZSPA2(NSPINDXG(JNM),JFIE)=_ZERO_
          ENDDO
        ENDIF
      ENDIF
    ENDDO

    DO JFIE=1,NS2D
      DO JN=0,NSMAX
        ZSPA2(NSPZERO(JN),JFIE)=_ZERO_
      ENDDO
    ENDDO

!     4.1   TOVS CONTROL VARIABLE
    IF(LTOVSCV) THEN
      DO JFIE=1,NVATOVV
        IOFF=I
        DO J=1,NOBTOVG
          I=I+1
          ZTOVSCVX(J,JFIE)=PVAZX(IOFF+NVATOVINDX(J))
        ENDDO
      ENDDO
    ENDIF

!     4.2   CHECK NVADIM
    IF(I /= NVAFRE*NVAFIE+NVATOV)THEN
      WRITE(NULOUT,FMT='('' ERROR CAIN'',4(1X,I6))')&
        & I,NVADIM,NVAFRE,NVAFIE,NVATOV
      CALL ABOR1('CAIN: ABOR1 CALLED')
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

      IF(LTOVSCV) THEN
        DO JFIE=1,NVATOVV
          DO J=1,NOBTOV
            TOVSCVX(J,JFIE)=ZTOVSCVX(J+NVATOVOFF(MYPROC),JFIE)
          ENDDO
        ENDDO
      ENDIF
    ENDIF

!     Security
    IF (MYSETW == NPROCM(0)) THEN
      SPVOR(1:NFLEVL,NASM0(0))=_ZERO_
      SPDIV(1:NFLEVL,NASM0(0))=_ZERO_
    ENDIF
    IF(LTOVSCV) DEALLOCATE(ZTOVSCVX)
    RETURN
    END SUBROUTINE CAIN_HELPER

    SUBROUTINE CAIN_SCALE_DISTVEC (PVAZX,KSCALE)
    TYPE (distributed_vector), INTENT(INOUT) :: PVAZX
    INTEGER_M,                   INTENT(IN)    :: KSCALE
    REAL_B :: ZVAZX(NVADIM)

    IF (PVAZX%global_length  /=  NVADIM) THEN
      WRITE (NULOUT,*) 'PVAZX%global_length=',PVAZX%global_length,&
       &' NVADIM=',NVADIM
      CALL ABOR1 ('CAIN CALLED WITH VECTOR OF WRONG LENGTH')
    ENDIF

!     2.1   ADJOINT OF CAINAD IF SCALP=0.
!           -----------------------------

    IF (NCONF/100 /= 1.AND.NCONF /= 801) THEN
      WHERE(SCALP_DV%LOCAL(:) == _ZERO_) PVAZX%LOCAL(:)=0
      ENDIF

      ZVAZX(:) = PVAZX
      CALL CAIN_SCALE_HELPER (ZVAZX,KSCALE)

      RETURN
      END SUBROUTINE CAIN_SCALE_DISTVEC

      SUBROUTINE CAIN_SCALE_HELPER (PVAZX,KSCALE)
      REAL_B, INTENT(IN)    :: PVAZX(NVADIM)
      INTEGER_M, INTENT(IN) :: KSCALE
      REAL_B :: ZSPA3(NFLEVG,NSPEC2G,NS3D)
      REAL_B :: ZSPA2(NSPEC2G,NS2D)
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

      IF (NPROC > 1) THEN
        CALL GATHERSPA(ZSPA3,ZSPA2,ZTOVSCVX)
      ELSE
        ZSPA3(:,:,:)=SPA3(:,:,:)
        ZSPA2(:,:)=SPA2(:,:)
        IF(LTOVSCV) ZTOVSCVX(:,:)=TOVSCVX(:,:)
      ENDIF
!     ------------------------------------------------------------------

!     2.2   PARTICULAR CASE FOR 2D MODELS
!           -----------------------------
      IF (NCONF/100 == 2.OR.NCONF/10 == 12.OR.&
       &NCONF/10 == 32.OR.NCONF/10 == 42.OR.NCONF/10 == 52 &
       &.OR.NCONF/10 == 62.OR.NCONF/10 == 82) THEN
        LL2DIMO=.TRUE.
      ELSE
        LL2DIMO=.FALSE.
      ENDIF
!     ------------------------------------------------------------------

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

!     3.    3-D FIELDS.
!           -----------
      DO JFIE=1,NS3D
        IF(NVA3D(JFIE) == 1)THEN
          IST   = IOFF
          IOFF  = IOFF+NFLEVG*IFRE
          DO JLEV=1,NFLEVG
            IST = IST+1
!DIR$ IVDEP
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
      I=IOFF
      DO JFIE=1,NS2D
        IF (NVA2D(JFIE) == 1) THEN
!DIR$ IVDEP
!OCL NOVREC
          DO JNM=1,IFRE
            INM = JNM + (INPP1+1)*(INPP1+1)
            I=I+1
            ZSPA2(NSPINDXG(INM),JFIE) = PVAZX(I)
          ENDDO
        ELSE
          IF (LL2DIMO) THEN
!DIR$ IVDEP
!OCL NOVREC
            DO JNM=1,IFRE
              INM = JNM + (INPP1+1)*(INPP1+1)
              ZSPA2(NSPINDXG(INM),JFIE)=_ZERO_
            ENDDO
          ENDIF
        ENDIF
      ENDDO

!     4.1   TOVS CONTROL VARIABLE
      IF(LTOVSCV .AND. KSCALE == N_WAVELET_SCALES+1) THEN
        DO JFIE=1,NVATOVV
          IOFF=I
          DO JNM=1,NOBTOVG
            I=I+1
            ZTOVSCVX(JNM,JFIE)=PVAZX(IOFF+NVATOVINDX(JNM))
          ENDDO
        ENDDO
      ENDIF

      IF (KSCALE == N_WAVELET_SCALES+1.AND. I /= NVADIM) THEN
        WRITE(NULOUT,FMT='('' ERROR CAIN_SCALE '',2I6)')I,NVADIM
        CALL ABOR1('CAIN_SCALE: ABOR1 CALLED')
      ENDIF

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
!     ------------------------------------------------------------------

!     5.    EXTRACT AND SAVE LOCAL SPA ARRAYS FOR THIS PE (MESSAGE P).
!           ----------------------------------------------------------
      IF (NPROC > 0) THEN
        DO JFIE=1,NS3D
          IF(NVA3D(JFIE) == 1)THEN
            DO JLLOC=1,NFLEVL
              ILEV=MYLEVS(JLLOC)
!OCL NOALIAS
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
!OCL NOALIAS
              DO JSP=1,NSPEC2
                SPA2(JSP,JFIE)=ZSPA2(NVAINDX(JSP),JFIE)
              ENDDO
            ENDIF
          ENDDO
        ENDIF

        IF(LTOVSCV .AND. KSCALE == N_WAVELET_SCALES+1) THEN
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

      SUBROUTINE CAININ_DISTVEC (PVAZX)
      TYPE (distributed_vector), INTENT(INOUT) :: PVAZX

      IF (PVAZX%global_length  /=  NVAFIE*NVAFRE+NVATOV) THEN
        WRITE (NULOUT,*) 'PVAZX%global_length=',PVAZX%global_length,&
         &' NVADIM=',NVADIM,' NVAFIE=',NVAFIE,' NVAFRE=',NVAFRE,&
         &' NVATOV=',NVATOV
        CALL ABOR1 ('CAININ CALLED WITH VECTOR OF WRONG LENGTH')
      ENDIF

      CALL CAININ_HELPER (PVAZX%local,PVAZX%local_start,PVAZX%local_end)
      RETURN
      END SUBROUTINE CAININ_DISTVEC

      SUBROUTINE CAININ_ARRAY (PVAZX)
      REAL_B,    INTENT(OUT) :: PVAZX(NVAFIE*NVAFRE+NVATOV)
      CALL CAININ_HELPER (PVAZX,1,NVAFIE*NVAFRE+NVATOV)
      RETURN
      END SUBROUTINE CAININ_ARRAY

      SUBROUTINE CAININ_HELPER (PVAZX,KSTART,KEND)

      REAL_B,    INTENT(OUT) :: PVAZX(KSTART:KEND)
      INTEGER_M, INTENT(IN)  :: KSTART,KEND
      REAL_B :: ZSPA3(NFLEVG,NSPEC2G,NS3D)
      REAL_B :: ZSPA2(NSPEC2G,NS2D)
      REAL_B, ALLOCATABLE :: ZTOVSCVX(:,:)
      INTEGER_M :: IOFF,JFIE,IST,JLEV,JNM,I,J,IT
!     ------------------------------------------------------------------

!     1.    GATHER GLOBAL SPECTRAL FIELDS ON EACH PE
!           ----------------------------------------
      IF(LTOVSCV) THEN
        ALLOCATE(ZTOVSCVX(NOBTOVG,NVATOVV))
      ELSE
        ALLOCATE(ZTOVSCVX(0,0))
      ENDIF

      IF (NPROC > 1) THEN
        CALL GATHERSPA(ZSPA3,ZSPA2,ZTOVSCVX)
      ELSE
        ZSPA3(:,:,:)=SPA3(:,:,:)
        ZSPA2(:,:)=SPA2(:,:)
        IF(LTOVSCV) ZTOVSCVX(:,:)=TOVSCVX(:,:)
      ENDIF
!     ------------------------------------------------------------------

!     2.    3-D FIELDS.
!           -----------
      IOFF=0
      DO JFIE=1,NS3D
        IF(NVA3D(JFIE) == 1)THEN
          IST   = IOFF
          IOFF  = IOFF+NFLEVG*NVAFRE
          IF(KSTART<=IOFF.OR.KEND>=IST+1) THEN
            DO JLEV=1,NFLEVG
              IST = IST+1
!OCL VCT(LIST)
              DO JNM=1,NVAFRE
                I = IST+(JNM-1)*NFLEVG
                IF (I >= KSTART .AND. I <= KEND)&
                 &PVAZX(I) = ZSPA3(JLEV,NSPINDXG(JNM),JFIE)
              ENDDO
            ENDDO
          ENDIF
        ENDIF
      ENDDO
!     ------------------------------------------------------------------

!     3.    2-D FIELDS.
!           -----------
      I = IOFF
      DO JFIE=1,NS2D
        IF(NVA2D(JFIE) == 1)THEN
!OCL VCT(LIST)
          DO JNM=1,NVAFRE
            I=I+1
            IF (I >= KSTART .AND. I <= KEND)PVAZX(I)=ZSPA2(NSPINDXG(JNM),JFIE)
          ENDDO
        ENDIF
      ENDDO

!     3.1   TOVS CONTROL VARIABLE
      IF(LTOVSCV) THEN
        DO JFIE=1,NVATOVV
          IOFF=I
!OCL VCT(LIST)
          DO J=1,NOBTOVG
            I=I+1
            IT=IOFF+NVATOVINDX(J)
            IF (IT >= KSTART .AND. IT <= KEND)PVAZX(IT)=ZTOVSCVX(J,JFIE)
          ENDDO
        ENDDO
      ENDIF

!     3.2   CHECK NVADIM

      IF(I /= NVAFIE*NVAFRE+NVATOV)THEN
        WRITE(NULOUT,FMT='('' ERROR CAININ '',4(1X,I6))')I,NVADIM,NVAFIE, &
         &NVAFRE,NVATOV
        CALL ABOR1('CAININ: ABOR1 CALLED')
      ENDIF

      DEALLOCATE(ZTOVSCVX)
      RETURN
      END SUBROUTINE CAININ_HELPER

      SUBROUTINE CAININ_SCALE_DISTVEC (PVAZX,KSCALE)
      TYPE (distributed_vector), INTENT(INOUT) :: PVAZX
      INTEGER_M                  , INTENT(IN)    :: KSCALE

      IF (PVAZX%global_length  /=  NVADIM) THEN
        WRITE (NULOUT,*) 'PVAZX%global_length=',PVAZX%global_length,&
         &' NVADIM=',NVADIM
        CALL ABOR1 ('CAININ_SCALE CALLED WITH WRONG LENGTH VECTOR')
      ENDIF

      CALL CAININ_SCALE_HELPER (PVAZX%local,PVAZX%local_start,&
       &PVAZX%local_end,KSCALE)
      RETURN
      END SUBROUTINE CAININ_SCALE_DISTVEC

      SUBROUTINE CAININ_SCALE_HELPER (PVAZX,KSTART,KEND,KSCALE)

      REAL_B,    INTENT(OUT) :: PVAZX(KSTART:KEND)
      INTEGER_M, INTENT(IN)  :: KSTART,KEND,KSCALE
      REAL_B :: ZSPA3(NFLEVG,NSPEC2G,NS3D)
      REAL_B :: ZSPA2(NSPEC2G,NS2D)
      REAL_B, ALLOCATABLE :: ZTOVSCVX(:,:)
      INTEGER_M :: IOFF, JFIE, IST, JLEV, JNM, I, INPM1, INPP1, IFRE,&
       &INM,  JSCALE, IT
!     ------------------------------------------------------------------

!     1.    GATHER GLOBAL SPECTRAL FIELDS ON EACH PE
!           ----------------------------------------
      IF(LTOVSCV) THEN
        ALLOCATE(ZTOVSCVX(NOBTOVG,NVATOVV))
      ELSE
        ALLOCATE(ZTOVSCVX(0,0))
      ENDIF

      IF (NPROC > 1) THEN
        CALL GATHERSPA(ZSPA3,ZSPA2,ZTOVSCVX)
      ELSE
        ZSPA3(:,:,:)=SPA3(:,:,:)
        ZSPA2(:,:)=SPA2(:,:)
        IF(LTOVSCV) ZTOVSCVX(:,:)=TOVSCVX(:,:)
      ENDIF
!     ------------------------------------------------------------------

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
              I = IST+(JNM-1)*NFLEVG
              INM = JNM + (INPP1+1)*(INPP1+1)
              IF (I >= KSTART .AND. I <= KEND)&
               &PVAZX(I) = ZSPA3(JLEV,NSPINDXG(INM),JFIE)
            ENDDO
          ENDDO
        ENDIF
      ENDDO
!     ------------------------------------------------------------------

!     3.    2-D FIELDS.
!           -----------
      I = IOFF
      DO JFIE=1,NS2D
        IF(NVA2D(JFIE) == 1)THEN
!OCL VCT(LIST)
          DO JNM=1,IFRE
            I=I+1
            INM = JNM + (INPP1+1)*(INPP1+1)
            IF (I >= KSTART .AND. I <= KEND)PVAZX(I)=ZSPA2(NSPINDXG(INM),JFIE)
          ENDDO
        ENDIF
      ENDDO

!     3.1   TOVS CONTROL VARIABLE
      IF(LTOVSCV .AND. KSCALE == N_WAVELET_SCALES+1) THEN
        DO JFIE=1,NVATOVV
          IOFF=I
!OCL VCT(LIST)
          DO JNM=1,NOBTOVG
            I=I+1
            IT=IOFF+NVATOVINDX(JNM)
            IF (IT >= KSTART .AND. IT <= KEND)PVAZX(IT)=ZTOVSCVX(JNM,JFIE)
          ENDDO
        ENDDO
      ENDIF

      IF(KSCALE == N_WAVELET_SCALES+1.AND. I /= NVADIM)THEN
        WRITE(NULOUT,FMT='('' ERROR CAININ_SCALE '',2I6)')I,NVADIM
        CALL ABOR1('CAININ_SCALE: ABOR1 CALLED')
      ENDIF

      DEALLOCATE (ZTOVSCVX)
      RETURN
      END SUBROUTINE CAININ_SCALE_HELPER

      SUBROUTINE CAINAD_DISTVEC (PVAZG)
      TYPE (distributed_vector), INTENT(INOUT) :: PVAZG

      IF (PVAZG%global_length  /=  NVAFIE*NVAFRE+NVATOV) THEN
        WRITE (NULOUT,*) 'PVAZG%global_length=',PVAZG%global_length,&
         &' NVADIM=',NVADIM,' NVAFIE=',NVAFIE,' NVAFRE=',NVAFRE,&
         &' NVATOV=',NVATOV
        CALL ABOR1 ('CAINAD CALLED WITH VECTOR OF WRONG LENGTH')
      ENDIF

      CALL CAINAD_HELPER (PVAZG%local,PVAZG%local_start,PVAZG%local_end)
      RETURN
      END SUBROUTINE CAINAD_DISTVEC

      SUBROUTINE CAINAD_ARRAY (PVAZG)
      REAL_B,    INTENT(INOUT) :: PVAZG(NVAFIE*NVAFRE+NVATOV)
      CALL CAINAD_HELPER (PVAZG,1,NVAFIE*NVAFRE+NVATOV)
      RETURN
      END SUBROUTINE CAINAD_ARRAY

      SUBROUTINE CAINAD_HELPER (PVAZG,KSTART,KEND)

      INTEGER_M, INTENT(IN)   :: KSTART,KEND
      REAL_B,   INTENT(INOUT) :: PVAZG(KSTART:KEND)
      REAL_B :: ZMULM(NVAFRE)
      REAL_B :: ZSPA3(NFLEVG,NSPEC2G,NS3D), ZSPA2(NSPEC2G,NS2D)
      REAL_B :: ZVAZG(KSTART:KEND)
      REAL_B, ALLOCATABLE :: ZTOVSCVX(:,:)
      INTEGER_M :: I,JN,JM,IOFF,JFIE,IST,JLEV,JNM,J,IT
!     ------------------------------------------------------------------

!     1.    GATHER GLOBAL SPECTRAL FIELDS ON EACH PE
!           ----------------------------------------
      IF(LTOVSCV) THEN
        ALLOCATE(ZTOVSCVX(NOBTOVG,NVATOVV))
      ELSE
        ALLOCATE(ZTOVSCVX(0,0))
      ENDIF

      IF (NPROC > 1) THEN
        CALL GATHERSPA(ZSPA3,ZSPA2,ZTOVSCVX)
      ELSE
        ZSPA3(:,:,:)=SPA3(:,:,:)
        ZSPA2(:,:)=SPA2(:,:)
        IF(LTOVSCV) ZTOVSCVX(:,:)=TOVSCVX(:,:)
      ENDIF
!     ------------------------------------------------------------------

!     2.    3-D FIELDS.
!           -----------
      I=0
      DO JN=0,NVATRU
        DO JM=-JN,JN
          I=I+1
          ZMULM(I)=(_ONE_+REAL(MIN(1,ABS(JM)),JPRB) )
        ENDDO
      ENDDO

      IOFF=0
      DO JFIE=1,NS3D
        IF(NVA3D(JFIE) == 1)THEN
          IST   = IOFF
          IOFF  = IOFF+NFLEVG*NVAFRE
          DO JLEV=1,NFLEVG
            IST = IST+1
!OCL VCT(LIST)
            DO JNM=1,NVAFRE
              I=IST+(JNM-1)*NFLEVG
              IF (I >= KSTART .AND. I <= KEND) THEN
!               Below, Z stands for the cont.var. space inner product
!               while (1+min(1,abs(jm))) stands for the spectral space
!               inner product (because m.ne.0 coeffs are there twice)
                ZVAZG(I)=ZSPA3(JLEV,NSPINDXG(JNM),JFIE)*ZMULM(JNM)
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
          DO JNM=1,NVAFRE
            I=I+1
            IF (I >= KSTART .AND. I <= KEND) THEN
              ZVAZG(I)= ZSPA2(NSPINDXG(JNM),JFIE)*ZMULM(JNM)
            ENDIF
          ENDDO
        ENDIF
      ENDDO

!     3.1   TOVS CONTROL VARIABLE
      IF(LTOVSCV) THEN
        DO JFIE=1,NVATOVV
          IOFF=I
!OCL VCT(LIST)
          DO J=1,NOBTOVG
            I=I+1
            IT=IOFF+NVATOVINDX(J)
            IF (IT >= KSTART .AND. IT <= KEND) THEN
              ZVAZG(IT)=ZTOVSCVX(J,JFIE)
            ENDIF
          ENDDO
        ENDDO
      ENDIF

!     3.2   CHECK NVADIM

      IF (I /= NVAFIE*NVAFRE+NVATOV) THEN
        WRITE(NULOUT,FMT='('' ERROR CAINAD '',4(1X,I6))')I,NVADIM,NVAFIE, &
         &NVAFRE,NVATOV
        CALL ABOR1('CAINAD: ABOR1 CALLED')
      ENDIF

!      APPLY CONTROL VARIABLE SPACE INNER PRODUCT

      DO J=KSTART,KEND
        IF(SCALP(J) /= _ZERO_) THEN
          PVAZG(J)=PVAZG(J)+ZVAZG(J)/SCALP(J)
        ENDIF
      ENDDO
      DEALLOCATE(ZTOVSCVX)

      RETURN
      END SUBROUTINE CAINAD_HELPER

      SUBROUTINE CAINAD_SCALE_DISTVEC (PVAZG,KSCALE)
      TYPE (distributed_vector), INTENT(INOUT) :: PVAZG
      INTEGER_M                  , INTENT(IN)    :: KSCALE

      IF (PVAZG%global_length  /=  NVADIM) THEN
        WRITE (NULOUT,*) 'PVAZG%global_length=',PVAZG%global_length,&
         &' NVADIM=',NVADIM
        CALL ABOR1 ('CAINAD_SCALE CALLED WITH WRONG LENGTH VECTOR')
      ENDIF

      CALL CAINAD_SCALE_HELPER (PVAZG%local,PVAZG%local_start,&
       &PVAZG%local_end,KSCALE,&
       &SCALP_DV%local)

      RETURN
      END SUBROUTINE CAINAD_SCALE_DISTVEC

      SUBROUTINE CAINAD_SCALE_HELPER (PVAZG,KSTART,KEND,KSCALE,ZCALP)

      INTEGER_M, INTENT(IN)    :: KSTART,KEND,KSCALE
      REAL_B,    INTENT(INOUT) :: PVAZG(KSTART:KEND)
      REAL_B,    INTENT(IN)    :: ZCALP(KSTART:KEND)
      REAL_B :: ZMULM(NVAFRE)
      REAL_B :: ZSPA3(NFLEVG,NSPEC2G,NS3D), ZSPA2(NSPEC2G,NS2D)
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
        CALL GATHERSPA(ZSPA3,ZSPA2,ZTOVSCVX)
      ELSE
        ZSPA3(:,:,:)=SPA3(:,:,:)
        ZSPA2(:,:)=SPA2(:,:)
        IF(LTOVSCV) ZTOVSCVX(:,:)=TOVSCVX(:,:)
      ENDIF
!     ------------------------------------------------------------------

      I=0
      DO JN=0,NVATRU
        DO JM=-JN,JN
          I=I+1
          ZMULM(I)=(_ONE_+REAL(MIN(1,ABS(JM)),JPRB) )
        ENDDO
      ENDDO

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
                IF (ZCALP(I) /= _ZERO_)&
                 &PVAZG(I)=  PVAZG(I)&
                 &+ ZSPA3(JLEV,NSPINDXG(INM),JFIE)&
                 &*ZMULM(INM)/ZCALP(I)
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
              IF (ZCALP(I) /= _ZERO_)&
               &PVAZG(I)=  PVAZG(I)&
               &+ ZSPA2(NSPINDXG(INM),JFIE)&
               &*ZMULM(INM)/ZCALP(I)
            ENDIF
          ENDDO
        ENDIF
      ENDDO

!     3.1   TOVS CONTROL VARIABLE
      IF(LTOVSCV .AND. KSCALE == N_WAVELET_SCALES+1) THEN
        DO JFIE=1,NVATOVV
          IOFF=I
!OCL VCT(LIST)
          DO JNM=1,NOBTOVG
            I=I+1
            IT=IOFF+NVATOVINDX(JNM)
            IF (IT >= KSTART .AND. IT <= KEND) THEN
              PVAZG(IT)=ZTOVSCVX(JNM,JFIE)
            ENDIF
          ENDDO
        ENDDO
      ENDIF

      IF (KSCALE == N_WAVELET_SCALES+1.AND. I /= NVADIM) THEN
        WRITE(NULOUT,FMT='('' ERROR CAINAD_SCALE '',2I6)')I,NVADIM
        CALL ABOR1('CAINAD_SCALE: ABOR1 CALLED')
      ENDIF

      DEALLOCATE (ZTOVSCVX)

      RETURN
      END SUBROUTINE CAINAD_SCALE_HELPER

      SUBROUTINE CAININAD_DISTVEC (PVAZG)
      TYPE (distributed_vector), INTENT(IN) :: PVAZG
      REAL_B :: ZVAZG(NVAFIE*NVAFRE+NVATOV)

      IF (PVAZG%global_length  /=  NVAFIE*NVAFRE+NVATOV) THEN
        WRITE (NULOUT,*) 'PVAZG%global_length=',PVAZG%global_length,&
         &' NVADIM=',NVADIM,' NVAFIE=',NVAFIE,' NVAFRE=',NVAFRE,&
         &' NVATOV=',NVATOV
        CALL ABOR1 ('CAININAD CALLED WITH VECTOR OF WRONG LENGTH')
      ENDIF

      ZVAZG(:) = PVAZG
      CALL CAININAD_ARRAY (ZVAZG)
      RETURN
      END SUBROUTINE CAININAD_DISTVEC

      SUBROUTINE CAININAD_ARRAY (PVAZG)

      REAL_B,    INTENT(IN) :: PVAZG(NVAFIE*NVAFRE+NVATOV)
      REAL_B :: ZMULM(NVAFRE)
      REAL_B :: ZSPA3(NFLEVG,NSPEC2G,NS3D), ZSPA2(NSPEC2G,NS2D)
      REAL_B, ALLOCATABLE :: ZTOVSCVX(:,:)
      LOGICAL LL2DIMO
      INTEGER_M :: I,JN,JM,JFIE,JNM,JLEV,JLLOC,ILEV,JSP,J,IOFF
      REAL_B :: Z
!     ------------------------------------------------------------------

      IF(LTOVSCV) ALLOCATE(ZTOVSCVX(NOBTOVG,NVATOVV))

!     0.2   PARTICULAR CASE FOR 2D MODELS
!           -----------------------------
      IF(NCONF/100 == 2.OR.NCONF/10 == 12.OR.&
       &NCONF/10 == 32.OR.NCONF/10 == 42.OR.NCONF/10 == 52 &
       &.OR.NCONF/10 == 62)THEN
        LL2DIMO=.TRUE.
      ELSE
        LL2DIMO=.FALSE.
      ENDIF

!     ------------------------------------------------------------------

!     1.    3-D FIELDS.
!           -----------
      I=0
      DO JN=0,NVATRU
        DO JM=-JN,JN
          I=I+1
          ZMULM(I)=_ONE_/(_ONE_+REAL(MIN(1,ABS(JM)),JPRB) )
        ENDDO
      ENDDO

      I=0
      DO JFIE=1,NS3D
        IF(NVA3D(JFIE) == 1)THEN
          DO JNM=1,NVAFRE
            DO JLEV=1,NFLEVG
              I=I+1
              Z = SCALP(I)
!               Below, Z stands for the cont.var. space inner product
!               while (1+min(1,abs(jm))) stands for the spectral space
!               inner product (because m.ne.0 coeffs are there twice)
              ZSPA3(JLEV,NSPINDXG(JNM),JFIE)=PVAZG(I)*ZMULM(JNM)*Z
            ENDDO
          ENDDO
        ELSEIF(LL2DIMO) THEN
          DO JNM=1,NVAFRE
            ZSPA3(1,NSPINDXG(JNM),JFIE)=_ZERO_
          ENDDO
        ENDIF
      ENDDO

      DO JFIE=1,NS3D
        DO JLEV=1,NFLEVG
          DO JN=0,NSMAX
            ZSPA3(JLEV,NSPZERO(JN),JFIE)=_ZERO_
          ENDDO
        ENDDO
      ENDDO
!     ------------------------------------------------------------------

!     2.    2-D FIELDS.
!           -----------
      DO JFIE=1,NS2D
        IF(NVA2D(JFIE) == 1)THEN
          DO JNM=1,NVAFRE
            I=I+1
            Z = SCALP(I)
            ZSPA2(NSPINDXG(JNM),JFIE)=PVAZG(I)*ZMULM(JNM)*Z
          ENDDO
        ELSE
          IF (LL2DIMO) THEN
            DO JNM=1,NVAFRE
              ZSPA2(NSPINDXG(JNM),JFIE)=_ZERO_
            ENDDO
          ENDIF
        ENDIF
      ENDDO

      DO JFIE=1,NS2D
        DO JN=0,NSMAX
          ZSPA2(NSPZERO(JN),JFIE)=_ZERO_
        ENDDO
      ENDDO

!     4.1   TOVS CONTROL VARIABLE
      IF(LTOVSCV) THEN
        DO JFIE=1,NVATOVV
          IOFF=I
          DO J=1,NOBTOVG
            I=I+1
            ZTOVSCVX(J,JFIE)=PVAZG(IOFF+NVATOVINDX(J))
          ENDDO
        ENDDO
      ENDIF

!     4.2   CHECK NVADIM

      IF (I /= NVAFIE*NVAFRE+NVATOV) THEN
        WRITE(NULOUT,FMT='('' ERROR CAININAD '',4(1X,I6))')&
         &I,NVADIM,NVAFIE,NVAFRE,NVATOV
        CALL ABOR1('CAININAD: ABOR1 CALLED')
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

        IF(LTOVSCV) THEN
          DO JFIE=1,NVATOVV
            DO J=1,NOBTOV
              TOVSCVX(J,JFIE)=ZTOVSCVX(J+NVATOVOFF(MYPROC),JFIE)
            ENDDO
          ENDDO
        ENDIF
      ENDIF

!     Security
      IF (MYSETW == NPROCM(0)) THEN
        SPVOR(1:NFLEVL,NASM0(0))=_ZERO_
        SPDIV(1:NFLEVL,NASM0(0))=_ZERO_
      ENDIF

      IF(LTOVSCV) DEALLOCATE(ZTOVSCVX)
      RETURN
      END SUBROUTINE CAININAD_ARRAY

      SUBROUTINE CAININAD_SCALE_DISTVEC (PVAZG,KSCALE)
      TYPE (distributed_vector), INTENT(IN) :: PVAZG
      INTEGER_M,                   INTENT(IN) :: KSCALE
      REAL_B :: ZVAZG(NVADIM)
      TYPE (distributed_vector) :: ZTEMP

      IF (PVAZG%global_length  /=  NVADIM) THEN
        WRITE (NULOUT,*) 'PVAZG%global_length=',PVAZG%global_length,&
         &' NVADIM=',NVADIM
        CALL ABOR1 ('CAININAD_SCALE CALLED WITH WRONG LENGTH VECT')
      ENDIF

      CALL ALLOCATE_VECTOR (ZTEMP,NVADIM)
      ZTEMP = PVAZG * SCALP_DV
      ZVAZG(:) = ZTEMP
      CALL DEALLOCATE_VECTOR (ZTEMP)

      CALL CAININAD_SCALE_HELPER (ZVAZG,KSCALE)
      RETURN
      END SUBROUTINE CAININAD_SCALE_DISTVEC

      SUBROUTINE CAININAD_SCALE_HELPER (PVAZG,KSCALE)

      REAL_B,    INTENT(IN) :: PVAZG(NVADIM)
      INTEGER_M, INTENT(IN) :: KSCALE
      REAL_B :: ZMULM(NVAFRE)
      REAL_B :: ZSPA3(NFLEVG,NSPEC2G,NS3D), ZSPA2(NSPEC2G,NS2D)
      REAL_B, ALLOCATABLE :: ZTOVSCVX(:,:)
      LOGICAL LL2DIMO
      INTEGER_M :: I, JN, JM, JFIE, JNM, JLEV, JLLOC, ILEV, JSP, IOFF,&
       &IST, INPM1, INPP1, IFRE, INM,  JSCALE
!     ------------------------------------------------------------------

      IF(LTOVSCV) ALLOCATE(ZTOVSCVX(NOBTOVG,NVATOVV))

!     1.2   PARTICULAR CASE FOR 2D MODELS
!           -----------------------------
      IF(NCONF/100 == 2.OR.NCONF/10 == 12.OR.&
       &NCONF/10 == 32.OR.NCONF/10 == 42.OR.NCONF/10 == 52 &
       &.OR.NCONF/10 == 62)THEN
        LL2DIMO=.TRUE.
      ELSE
        LL2DIMO=.FALSE.
      ENDIF

!     ------------------------------------------------------------------

      I=0
      DO JN=0,NVATRU
        DO JM=-JN,JN
          I=I+1
          ZMULM(I)=_ONE_/(_ONE_+REAL(MIN(1,ABS(JM)),JPRB) )
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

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

!     1.    3-D FIELDS.
!           -----------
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
              ZSPA3(JLEV,NSPINDXG(INM),JFIE)=PVAZG(I)*ZMULM(INM)
            ENDDO
          ENDDO
        ELSEIF(LL2DIMO) THEN
          DO JNM=1,IFRE
            INM = JNM + (INPP1+1)*(INPP1+1)
            DO JLEV=1,NFLEVG
              ZSPA3(JLEV,NSPINDXG(INM),JFIE)=_ZERO_
            ENDDO
          ENDDO
        ENDIF
      ENDDO
!     ------------------------------------------------------------------

!     2.    2-D FIELDS.
!           -----------
      I=IOFF
      DO JFIE=1,NS2D
        IF(NVA2D(JFIE) == 1)THEN
          DO JNM=1,IFRE
            INM = JNM + (INPP1+1)*(INPP1+1)
            I=I+1
            ZSPA2(NSPINDXG(INM),JFIE) = PVAZG(I)*ZMULM(INM)
          ENDDO
        ELSE
          IF (LL2DIMO) THEN
            DO JNM=1,NVAFRE
              INM = JNM + (INPP1+1)*(INPP1+1)
              ZSPA2(NSPINDXG(INM),JFIE)=_ZERO_
            ENDDO
          ENDIF
        ENDIF
      ENDDO

!     4.1   TOVS CONTROL VARIABLE
      IF(LTOVSCV .AND. KSCALE == N_WAVELET_SCALES+1) THEN
        DO JFIE=1,NVATOVV
          IOFF=I
          DO JNM=1,NOBTOVG
            I=I+1
            ZTOVSCVX(JNM,JFIE)=PVAZG(IOFF+NVATOVINDX(JNM))
          ENDDO
        ENDDO
      ENDIF

      IF (KSCALE == N_WAVELET_SCALES+1.AND. I /= NVADIM) THEN
        WRITE (NULOUT,FMT='('' ERROR CAININAD_SCALE '',2I6)')I,NVADIM
        CALL ABOR1('CAININAD_SCALE: ABOR1 CALLED')
      ENDIF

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
!     ------------------------------------------------------------------

!     3.    EXTRACT AND SAVE LOCAL SPA ARRAYS FOR THIS PE (MESSAGE P).
!           ----------------------------------------------------------

      IF (NPROC > 0) THEN
        DO JFIE=1,NS3D
          IF(NVA3D(JFIE) == 1)THEN
            DO JLLOC=1,NFLEVL
              ILEV=MYLEVS(JLLOC)
!OCL NOALIAS
              DO JSP=1,NSPEC2
                SPA3(JLLOC,JSP,JFIE)=ZSPA3(ILEV,NVAINDX(JSP),JFIE)
              ENDDO
            ENDDO
          ENDIF
        ENDDO

        IF (NPSP == 1) THEN
          DO JFIE=1,NS2D
            IF(NVA2D(JFIE) == 1)THEN
!OCL NOALIAS
              DO JSP=1,NSPEC2
                SPA2(JSP,JFIE)=ZSPA2(NVAINDX(JSP),JFIE)
              ENDDO
            ENDIF
          ENDDO
        ENDIF

        IF(LTOVSCV .AND. KSCALE == N_WAVELET_SCALES+1) THEN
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

      END MODULE YOMCAIN
