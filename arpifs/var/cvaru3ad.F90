SUBROUTINE CVARU3AD (PVAZG)

!**** *CVARU3*    - TRANSFORMATION OF MODEL FIELDS *ADJOINT*

!     PURPOSE.
!     --------

!        TRANSFORM FROM MODEL VARIABLES FROM X TO X'

!**   INTERFACE.
!     ----------

!        *CALL* *CVARU3*

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------
!             *STEPOAD* - div by fc errors grid-point space-adjoint
!             *JGNRSAD* - div by fc errors spectral space-adjoint
!             *JGCORAD* - multiplication by sqrt of correlations (multitasked)
!             *USER_CLOCK* - timing


!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        W. HECKLEY    *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL 93-06-07
!        94-03-03 E. Andersson Multitasking spectral JG comp.
!        94-11-01 M.Hamrud : new configurations for transform steps
!        94-10-07 F. Bouttier  Change multitasking from N to M & interface
!        94-10-xx M. Hamrud    Multitasking diagnostics
!        96-05-05 L. Isaksen   Adapted for Message Passing
!        96-12-18 J.Barkmeijer & F.Bouttier    total energy Jb
!        97-05    G. Gregoric and S. Issara 3DVAR ALADIN
!        97-10-06 D.Dent :  replace SECOND by USER_CLOCK
!        97-11-26 Mike Fisher  Zero m=n=0 component of SPVOR and SPDIV
!        98-07-06 E.Andersson  TOVS control variable
!        00-01-13 C. Fischer   Gridpoint normalization in LAM
!        00-05-15 F.Bouttier   spectral q and o3 normalization

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCVA   , ONLY : NVADIM
USE YOMVAR   , ONLY : LTOVSCV
USE YOMDIM   , ONLY : NSMAX    ,NSPEC2   ,NFLEVL   ,NUMP, LSPO3
USE YOMLAP   , ONLY : MYMS     ,NASM0
USE YEMLAP   , ONLY : NESM0
USE YOMSP    , ONLY : SPVOR    ,SPDIV, SPQ, SPO3
USE YOMJG    , ONLY : LSPFCE   ,NGEOCOR  ,LINVJGNRI, LJGNRSGP, FCEMN
USE YOMLUN   , ONLY : NULDILA  ,NULCONT
USE YOMCT0   , ONLY : LELAM   ,NCONF
USE YOMWAVELET,ONLY : LJBWAVELET
USE YOM_DISTRIBUTED_VECTORS
USE YOMTVRAD , ONLY : TOVSCVX  ,TOVSCVER
USE YOMANCS  , ONLY : RMDI
USE YEMVARGP , ONLY : LEVARGP
USE YOMMP    , ONLY : MYLEVS

IMPLICIT NONE

TYPE (distributed_vector),INTENT(INOUT) :: PVAZG


INTEGER_M :: IDUM,IBIDON,IREP,IM,JMLOC,ILV,JLV

!     ------------------------------------------------------------------

IF (PVAZG%global_length  /=  NVADIM)&
  &CALL ABOR1 ('CVARU3AD: PVAZG%global_length  /=  NVADIM')

!*    2.    SPECTRAL JG CALCULATIONS : CORRELATIONS MULTITASKED OVER M
!           ----------------------------------------------------------

IF(NGEOCOR == 1) THEN
  CALL JGCORAD(.TRUE.,1,NSPEC2,PVAZG)
ELSEIF(NGEOCOR == 2)THEN
  IDUM=-99
  CALL LFIOUV(IREP,NULDILA,.TRUE.,'MATDILA','UNKNOWN',.TRUE.,&
   &.FALSE.,1,NSMAX+1,IBIDON)
  CALL LFIOUV(IREP,NULCONT,.TRUE.,'MATCONT','UNKNOWN',.TRUE.,&
   &.FALSE.,1,NSMAX+1,IBIDON)
  CALL JGCORAD(.TRUE.,IDUM,IDUM,PVAZG)
  CALL LFIFER(IREP,NULDILA,'UNKNOWN')
  CALL LFIFER(IREP,NULCONT,'UNKNOWN')
ENDIF

!     ------------------------------------------------------------------

!*    1.    DIVIDE BY FORECAST ERRORS
!           -------------------------

IF (NCONF  ==  131.AND. LELAM) THEN
  IF (LSPFCE.AND.(.NOT.LEVARGP)) THEN
    CALL JGNRS
  ELSE
    CALL STEPOAD('0AA00GAG0')
  ENDIF
ELSE
  IF (LSPFCE) THEN
    CALL JGNRS
  ELSEIF (LINVJGNRI) THEN
    CALL ABOR1 ('CVARU3AD: Adjoint of INVJGNRI not yet coded')
  ELSE
    IF (LJGNRSGP) THEN
      DO JLV=1,NFLEVL
        ILV=MYLEVS(JLV)
        SPQ(JLV,:) = SPQ(JLV,:)/FCEMN%Q(ILV)
        IF (LSPO3) SPO3(JLV,:) = SPO3(JLV,:)/FCEMN%O3(ILV)
      ENDDO
    ENDIF
    CALL STEPOAD('0AA00GAG0')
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

IF(LTOVSCV) WHERE(TOVSCVER(:,:) /= RMDI)TOVSCVX(:,:)=TOVSCVX(:,:)/TOVSCVER(:,:)

!     ------------------------------------------------------------------

  RETURN
  END SUBROUTINE CVARU3AD
