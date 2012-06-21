SUBROUTINE CVARU3 (PVAZX,LDTOUQ)

!**** *CVARU3*    - TRANSFORMATION OF MODEL FIELDS

!     PURPOSE.
!     --------

!        TRANSFORM FROM MODEL VARIABLES FROM X TO X'

!**   INTERFACE.
!     ----------

!        *CALL* *CVARU3*

!        INPUT:
!              LDTOUQ : .TRUE.  Q field may be modified
!                       .FALSE. Q field is not touched

!        OUTPUT: PVAZX

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------
!             *STEPO* - division by forecast errors - grid-point space
!             *JGNRS* - division by forecast errors spectral space
!             *JGCOR*- multiplication by SQRT of correlations (multitasked)


!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        W. HECKLEY    *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL 07:06:93
!        94-03-03 E. Andersson Multitasking spectral JG comp.
!        94-11-01 M.Hamrud : new configurations for transform steps
!        94-10-07 F. Bouttier  Change multitasking from N to M & interface
!        94-10-xx M. Hamrud    Multitasking diagnostics
!        96-05-05 L. Isaksen   Adapted for Message Passing
!        96-12-18 J.Barkmeijer & F.Bouttier    total energy Jb
!        97-05    G. Gregoric and S. Issara    3DVAR ALADIN
!        97-10-06 D.Dent :  replace SECOND by USER_CLOCK
!        97-11-26 Mike Fisher  Option for exact inverse of CVARU3I
!        97-11-26 Mike Fisher  Zero m=n=0 component of SPVOR and SPDIV
!        98-08-18 E.Andersson  TOVS control variable
!        00-01-13 C. Fischer   Gridpoint normalization in LAM

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCVA   , ONLY : NVADIM   ,NVAFIE   ,NVAFRE   ,NVATOV
USE YOMVAR   , ONLY : LTOVSCV
USE YOMDIM   , ONLY : NSMAX    ,NSPEC2   ,NFLEVL   ,NUMP
USE YOMLAP   , ONLY : MYMS     ,NASM0
USE YEMLAP   , ONLY : NESM0
USE YOMSP    , ONLY : SPVOR    ,SPDIV
USE YOMJG    , ONLY : LSPFCE   ,NGEOCOR  ,LINVJGNRI
USE YOMCT0   , ONLY : NTASKS   ,LMLTSK   ,LELAM   ,NCONF
USE YOMLUN   , ONLY : NULDILA  ,NULCONT
USE YOMMUL   , ONLY : NTSKCA   ,M        ,NSTKSZ   ,NSTKINC
USE YOMCAIN  , ONLY : CAIN     ,CAININ
USE YOMWAVELET,ONLY : LJBWAVELET
USE YOM_DISTRIBUTED_VECTORS
USE YOMTVRAD , ONLY : TOVSCVX  ,TOVSCVER
USE YOMANCS  , ONLY : RMDI
USE YEMVARGP , ONLY : LEVARGP


IMPLICIT NONE

TYPE (distributed_vector), INTENT(OUT) :: PVAZX

INTEGER_M :: ISTA(NTASKS), IEND(NTASKS)
LOGICAL LDTOUQ
REAL_B, ALLOCATABLE, DIMENSION(:) :: ZX,ZRHS
EXTERNAL JGCOR
INTEGER_M :: IM,IMAXIT,ISEC,ISMIN,IREST,IDUM,IBIDON,IREP,JMLOC,JTASK
REAL_B :: ZGREDUC,ZSEC

!     ------------------------------------------------------------------

IF (PVAZX%global_length  /=  NVADIM)&
  &CALL ABOR1 ('CVARU3: PVAZX%global_length  /=  NVADIM')

!*    1.    DIVIDE BY FORECAST ERRORS
!           -------------------------

DO JMLOC=1,NUMP
  IM = MYMS(JMLOC)
  IF (IM == 0) THEN
    IF (LELAM) THEN
      SPVOR (1:NFLEVL,NESM0(0)) = _ZERO_
      SPDIV (1:NFLEVL,NESM0(0)) = _ZERO_
    ELSE
      SPVOR (1:NFLEVL,NASM0(0)) = _ZERO_
      SPDIV (1:NFLEVL,NASM0(0)) = _ZERO_
    ENDIF
  ENDIF
ENDDO
IF (NCONF  ==  131.AND. LELAM) THEN
  IF (LSPFCE.AND.(.NOT.LEVARGP)) THEN
    CALL JGNRS(LDTOUQ)
  ELSE
    CALL STEPO('0AA00GAG0')
  ENDIF
ELSE
  IF (LSPFCE) THEN
    CALL JGNRS(LDTOUQ)
  ELSEIF (LINVJGNRI) THEN
    IMAXIT  = 30
    ZGREDUC = 1e-7_JPRB
    ALLOCATE (ZX  (NVAFIE*NVAFRE+NVATOV))
    ALLOCATE (ZRHS(NVAFIE*NVAFRE+NVATOV))
    ZRHS(:) = _ZERO_
    CALL CAININ (ZRHS)
    CALL INVJGNRI (ZX,ZRHS,NVAFIE*NVAFRE+NVATOV,IMAXIT,ZGREDUC)
    CALL CAIN   (ZX)
    DEALLOCATE (ZX)
    DEALLOCATE (ZRHS)
  ELSE
    CALL STEPO('0AA00GAG0')
  ENDIF
ENDIF
IF(LTOVSCV) THEN
  WHERE(TOVSCVER(:,:) /= RMDI)TOVSCVX(:,:)=TOVSCVX(:,:)/TOVSCVER(:,:)
  ENDIF

!     ------------------------------------------------------------------

!*    2.    SPECTRAL JG CALCULATIONS : CORRELATIONS MULTITASKED OVER 
!           M FOR STRETCHED ROTATED COORDITATES  (NGEOCOR.EQ.2) OR
!           SUBSET OF SPECTRAL COEFFICIENTS FOR ALL OTHER CASES
!           ---------------------------------------------------

  IF(NGEOCOR == 1) THEN
    IF(LMLTSK .AND. .NOT.LJBWAVELET) THEN
      ISMIN=NSPEC2/NTASKS
      IREST=NSPEC2-NTASKS*ISMIN
      ISTA(1)=1
      IEND(NTASKS)=NSPEC2
      DO JTASK = 1,NTASKS-1
        IF (JTASK <= IREST) THEN
          IEND(JTASK)=ISTA(JTASK)+ISMIN+1-1
        ELSE
          IEND(JTASK)=ISTA(JTASK)+ISMIN-1
        ENDIF
        NTSKCA(3,JTASK)=JTASK
        NTSKCA(5,JTASK)=NSTKSZ
        NTSKCA(7,JTASK)=NSTKINC
#ifdef SX4
        CALL PTFORK(NTSKCA(2,JTASK),NTSKCA(3,JTASK),JGCOR,LDTOUQ,ISTA(JTASK),&
#else
        CALL TSKSTART(NTSKCA(1,JTASK),JGCOR,LDTOUQ,ISTA(JTASK),&
#endif
         &IEND(JTASK),PVAZX)
        ISTA(JTASK+1)=IEND(JTASK)+1
      ENDDO
      CALL JGCOR(LDTOUQ,ISTA(NTASKS),IEND(NTASKS),PVAZX)
      DO JTASK = 1,NTASKS-1
        CALL TSKWAIT(NTSKCA(1,JTASK))
      ENDDO
    ELSE
      CALL JGCOR(LDTOUQ,1,NSPEC2,PVAZX)
    ENDIF
  ELSEIF(NGEOCOR == 2)THEN
    IDUM=-99
    M=0
    CALL LFIOUV(IREP,NULDILA,.TRUE.,'MATDILA','UNKNOWN',.TRUE.,&
     &.FALSE.,1,NSMAX+1,IBIDON)
    CALL LFIOUV(IREP,NULCONT,.TRUE.,'MATCONT','UNKNOWN',.TRUE.,&
     &.FALSE.,1,NSMAX+1,IBIDON)
    IF(LMLTSK) THEN
      DO JTASK = 1,NTASKS-1
        NTSKCA(3,JTASK)=JTASK
        NTSKCA(5,JTASK)=NSTKSZ
        NTSKCA(7,JTASK)=NSTKINC
#ifdef SX4
        CALL PTFORK(NTSKCA(2,JTASK),NTSKCA(3,JTASK),JGCOR,LDTOUQ,IDUM,IDUM,PVAZX)
#else
        CALL TSKSTART(NTSKCA(1,JTASK),JGCOR,LDTOUQ,IDUM,IDUM,PVAZX)
#endif
      ENDDO
      CALL JGCOR(LDTOUQ,IDUM,IDUM,PVAZX)
      DO JTASK = 1,NTASKS-1
        CALL TSKWAIT(NTSKCA(1,JTASK))
      ENDDO
    ELSE
      CALL JGCOR(LDTOUQ,IDUM,IDUM,PVAZX)
    ENDIF
    CALL LFIFER(IREP,NULDILA,'UNKNOWN')
    CALL LFIFER(IREP,NULCONT,'UNKNOWN')
  ELSE
    CALL ABOR1('UNAUTHORIZED NGEOCOR IN CVARU3')
  ENDIF

!     ------------------------------------------------------------------

  RETURN
  END SUBROUTINE CVARU3
