SUBROUTINE CVARU3I (PVAZX,LDTOUQ)

!**** *CVARU3I*    - TRANSFORMATION OF MODEL FIELDS

!     PURPOSE.
!     --------

!        TRANSFORM FROM MODEL VARIABLES FROM X' TO X

!**   INTERFACE.
!     ----------

!        *CALL* *CVARU3I*

!        INPUT:
!                 LDTOUQ : .TRUE.  Q field may be modified
!                          .FALSE. Q field is not touched

!        OUTPUT:

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------
!             *STEPO* - division by forecast errors - grid-point space
!             *JGNRS* - division by forecast errors spectral space
!             *JGCORI*- multiplication by SQRT of correlations (multitasked)


!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        W. HECKLEY    *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL 93-07-06
!        94-03-03 E. Andersson Multitasking spectral JG comp.
!        94-11-01 M.Hamrud : new configurations for transform steps
!        94-10-07 F. Bouttier  Change multitasking from N to M & interface
!        94-10-10 M. Hamrud    Multitasking diagnostics
!        96-05-05 L. Isaksen   Adapted for Message Passing
!        96-12-18 J.Barkmeijer & F.Bouttier    total energy Jb
!        97-10-06 D.Dent :  replace SECOND by USER_CLOCK
!        97-11-26 Mike Fisher  Zero m=n=0 component of SPVOR and SPDIV
!        97-05    G. Gregoric and S. Issara    3DVAR ALADIN
!        98-08-18 E.Andersson  TOVS control variable
!        00-01-13 C. Fischer   Gridpoint normalization in LAM

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMVAR   , ONLY : LTOVSCV
USE YOMCVA   , ONLY : NVADIM
USE YOMDIM   , ONLY : NSMAX    ,NSPEC2   ,NFLEVL   ,NUMP
USE YOMLAP   , ONLY : MYMS     ,NASM0
USE YEMLAP   , ONLY : NESM0
USE YOMSP    , ONLY : SPVOR    ,SPDIV
USE YOMJG    , ONLY : LSPFCE   ,NGEOCOR
USE YOMCT0   , ONLY : NTASKS   ,LMLTSK   ,LELAM   ,NCONF
USE YOMLUN   , ONLY : NULDILA  ,NULCONT
USE YOMMUL   , ONLY : NTSKCA   ,M        ,NSTKSZ   ,NSTKINC
USE YOMWAVELET,ONLY : LJBWAVELET
USE YOM_DISTRIBUTED_VECTORS
USE YOMTVRAD , ONLY : TOVSCVX  ,TOVSCVER
USE YOMANCS  , ONLY : RMDI
USE YEMVARGP , ONLY : LEVARGP


IMPLICIT NONE

TYPE (distributed_vector),INTENT(INOUT) :: PVAZX


INTEGER_M :: ISTA(NTASKS), IEND(NTASKS)
LOGICAL LDTOUQ
EXTERNAL JGCORI
INTEGER_M :: ISMIN,IREST,IDUM,IBIDON,IREP,IM,JTASK,JMLOC

!     ------------------------------------------------------------------

IF (PVAZX%global_length  /=  NVADIM)&
  &CALL ABOR1 ('CVARU3I: PVAZX%global_length  /=  NVADIM')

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
      CALL PTFORK(NTSKCA(2,JTASK),NTSKCA(3,JTASK),JGCORI,LDTOUQ,ISTA(JTASK),&
#else
      CALL TSKSTART(NTSKCA(1,JTASK),JGCORI,LDTOUQ,ISTA(JTASK),&
#endif
       &IEND(JTASK),PVAZX)
      ISTA(JTASK+1)=IEND(JTASK)+1
    ENDDO
    CALL JGCORI(LDTOUQ,ISTA(NTASKS),IEND(NTASKS),PVAZX)
    DO JTASK = 1,NTASKS-1
      CALL TSKWAIT(NTSKCA(1,JTASK))
    ENDDO
  ELSE
    CALL JGCORI(LDTOUQ,1,NSPEC2,PVAZX)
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
      CALL PTFORK(NTSKCA(2,JTASK),NTSKCA(3,JTASK),JGCORI,LDTOUQ,IDUM,IDUM,PVAZX)
#else
      CALL TSKSTART(NTSKCA(1,JTASK),JGCORI,LDTOUQ,IDUM,IDUM,PVAZX)
#endif
    ENDDO
    CALL JGCORI(LDTOUQ,IDUM,IDUM,PVAZX)
    DO JTASK = 1,NTASKS-1
      CALL TSKWAIT(NTSKCA(1,JTASK))
    ENDDO
  ELSE
    CALL JGCORI(LDTOUQ,IDUM,IDUM,PVAZX)
  ENDIF
  CALL LFIFER(IREP,NULDILA,'UNKNOWN')
  CALL LFIFER(IREP,NULCONT,'UNKNOWN')
ENDIF

!     ------------------------------------------------------------------

!*    3.    DE-NORMALISATION BY FORECAST ERRORS
!*          AND VERTICAL PROJECTIONS (OPTIONAL)
!*          -----------------------------------

IF (NCONF  ==  131.AND. LELAM) THEN
  IF (LSPFCE.AND.(.NOT.LEVARGP)) THEN
    CALL JGNRSI(LDTOUQ)
  ELSE
    CALL STEPO('0AA00XAG0')
  ENDIF
ELSE
  IF (LSPFCE) THEN
    CALL JGNRSI(LDTOUQ)
  ELSE
    CALL STEPO('0AA00XAG0')
  ENDIF
ENDIF
DO JMLOC=1,NUMP
  IM = MYMS(JMLOC)
  IF (IM == 0) then
    IF (LELAM) THEN
      SPVOR (1:NFLEVL,NESM0(0)) = _ZERO_
      SPDIV (1:NFLEVL,NESM0(0)) = _ZERO_
    ELSE
      SPVOR (1:NFLEVL,NASM0(0)) = _ZERO_
      SPDIV (1:NFLEVL,NASM0(0)) = _ZERO_
    ENDIF
  ENDIF
ENDDO

IF(LTOVSCV) THEN
  WHERE(TOVSCVER(:,:) /= RMDI)TOVSCVX(:,:)=TOVSCVX(:,:)*TOVSCVER(:,:)
  ENDIF

!     ------------------------------------------------------------------

  RETURN
  END SUBROUTINE CVARU3I
