SUBROUTINE CVARU3AD(YD_PCV)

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
!        02-08-05 Y.Tremolet   Use control_vectors.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Fisher      17-Mar-2004 Wavelet Jb
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NSMAX    ,NSPEC2   ,NFLEVL   ,NUMP
USE YOMLAP   , ONLY : MYMS     ,NASM0
USE YEMLAP   , ONLY : NESM0
USE YOMSP    , ONLY : SPVOR    ,SPDIV, SPQ, SPO3
USE YOMJG    , ONLY : LSPFCE   ,NGEOCOR  , LJGNRSGP, FCEMN
USE YOMLUN   , ONLY : NULDILA  ,NULCONT
USE YOMCT0   , ONLY : LELAM   ,NCONF
USE YEMVARGP , ONLY : LEVARGP
USE YOMMP    , ONLY : MYLEVS
USE YOM_YGFL , ONLY : YO3
USE CONTROL_VECTORS, ONLY : CONTROL_VECTOR

IMPLICIT NONE

TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YD_PCV 
INTEGER(KIND=JPIM) :: IDUM,IBIDON,IREP,IM,JMLOC,ILV,JLV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "jgcorad.intfb.h"
#include "jgnrs.intfb.h"
#include "stepoad.intfb.h"

!     ------------------------------------------------------------------

!*    2.    SPECTRAL JG CALCULATIONS : CORRELATIONS MULTITASKED OVER M
!           ----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CVARU3AD',0,ZHOOK_HANDLE)
IF(NGEOCOR == 1) THEN
  CALL JGCORAD(.TRUE.,1,NSPEC2,YD_PCV)
ELSEIF(NGEOCOR == 2)THEN
  IDUM=-99
  CALL LFIOUV(IREP,NULDILA,.TRUE.,'MATDILA','UNKNOWN',.TRUE.,&
   & .FALSE.,1,NSMAX+1,IBIDON)  
  CALL LFIOUV(IREP,NULCONT,.TRUE.,'MATCONT','UNKNOWN',.TRUE.,&
   & .FALSE.,1,NSMAX+1,IBIDON)  
  CALL JGCORAD(.TRUE.,IDUM,IDUM,YD_PCV)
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
  ELSE
    IF (LJGNRSGP) THEN
      DO JLV=1,NFLEVL
        ILV=MYLEVS(JLV)
        SPQ(JLV,:) = SPQ(JLV,:)/FCEMN%Q(ILV)
        IF (YO3%LSP) SPO3(JLV,:) = SPO3(JLV,:)/FCEMN%O3(ILV)
      ENDDO
    ENDIF
    CALL STEPOAD('0AA00GAG0')
  ENDIF
ENDIF

DO JMLOC=1,NUMP
  IM = MYMS(JMLOC)
  IF (IM == 0) then
    IF (LELAM) THEN
      SPVOR (1:NFLEVL,NESM0(0)) = 0.0_JPRB
      SPDIV (1:NFLEVL,NESM0(0)) = 0.0_JPRB
    ELSE
      SPVOR (1:NFLEVL,NASM0(0)) = 0.0_JPRB
      SPDIV (1:NFLEVL,NASM0(0)) = 0.0_JPRB
    ENDIF
  ENDIF
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CVARU3AD',1,ZHOOK_HANDLE)
END SUBROUTINE CVARU3AD
