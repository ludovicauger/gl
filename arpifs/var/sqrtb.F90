SUBROUTINE SQRTB(YDSPEC,YDCV)

!**** *CVARU3*    - TRANSFORMATION OF MODEL FIELDS

!     PURPOSE.
!     --------

!        TRANSFORM FROM MODEL VARIABLES FROM X TO X'

!**   INTERFACE.
!     ----------

!        *CALL* *CVARU3*
!        OUTPUT: YDVAZX

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------
!             *CVARGPTL*- division by forecast errors - grid-point space
!             *JGNRS*  - division by forecast errors spectral space
!             *JGCOR*  - multiplication by SQRT of correlations (multitasked)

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
!        00-05-15 F.Bouttier   spectral q and o3 normalization
!        00-01-13 C. Fischer   Gridpoint normalization in LAM
!        01-09-14 E.Holm       Move forecast error division to STEPOTL
!        02-08-05 Y.Tremolet   Use control_vectors.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Fisher      17-Mar-2004 Wavelet Jb
!        L.Isaksen     01-July2004 Replace stepo call by cvargptl call
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NSMAX    ,NSPEC2   ,NFLEVL
USE YOMJG    , ONLY : LSPFCE   ,NGEOCOR  , LJGNRSGP, FCEMN3D, &
                    & SPJB_VARS_INFO, N_SPJB_VARS
USE YOMCT0   , ONLY : LELAM   ,NCONF
USE YOMLUN   , ONLY : NULDILA  ,NULCONT
USE YEMVARGP , ONLY : LEVARGP
USE YOMMP    , ONLY : MYLEVS
USE YOMGRB   , ONLY : NGRBQ, NGRBO3
USE CONTROL_VECTORS, ONLY : CONTROL_VECTOR
USE SPECTRAL_FIELDS_MOD

IMPLICIT NONE

TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSPEC
TYPE(CONTROL_VECTOR), INTENT(INOUT) :: YDCV 

INTEGER(KIND=JPIM) :: IDUM,IBIDON,IREP,ILV,JLV,ISCALE,IPTJB,JFIELD
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "jgcor.intfb.h"
#include "jgnrs.intfb.h"
#include "cvargptl.intfb.h"
#include "spec_imzero.intfb.h"

!     ------------------------------------------------------------------

!*    1.    DIVIDE BY FORECAST ERRORS
!           -------------------------

IF (LHOOK) CALL DR_HOOK('SQRTB',0,ZHOOK_HANDLE)

CALL SPEC_IMZERO(YDSPEC)

IF (NCONF  ==  131.AND. LELAM) THEN
  IF (LSPFCE.AND.(.NOT.LEVARGP)) THEN
    CALL JGNRS(YDSPEC)
  ELSE
    ISCALE=0
    CALL CVARGPTL('G',ISCALE,YDSPEC%SP3D,YDSPEC%SP2D,YDSPEC%SP1D)
  ENDIF
ELSE
  IF (LSPFCE) THEN
    CALL JGNRS(YDSPEC)
  ELSE
    ISCALE=0
    CALL CVARGPTL('G',ISCALE,YDSPEC%SP3D,YDSPEC%SP2D,YDSPEC%SP1D)
    IF (LJGNRSGP) THEN
      DO JFIELD=1,N_SPJB_VARS
        IPTJB=SPJB_VARS_INFO(JFIELD)%IPTJB
        IF (SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBQ .OR. &
          & SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBO3) THEN
          DO JLV=1,NFLEVL
            ILV=MYLEVS(JLV)
            YDSPEC%SP3D(JLV,:,IPTJB)=YDSPEC%SP3D(JLV,:,IPTJB)/FCEMN3D(ILV,IPTJB)
          ENDDO
        ENDIF
      ENDDO
    ENDIF
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*    2.    SPECTRAL JG CALCULATIONS : CORRELATIONS MULTITASKED OVER 
!           M FOR STRETCHED ROTATED COORDITATES  (NGEOCOR.EQ.2) OR
!           SUBSET OF SPECTRAL COEFFICIENTS FOR ALL OTHER CASES
!           ---------------------------------------------------

IF(NGEOCOR == 1) THEN
  CALL JGCOR(.TRUE.,1,NSPEC2,YDCV,YDSPEC)
ELSEIF(NGEOCOR == 2)THEN
  IDUM=-99
  CALL LFIOUV(IREP,NULDILA,.TRUE.,'MATDILA','UNKNOWN',.TRUE.,&
   & .FALSE.,1,NSMAX+1,IBIDON)  
  CALL LFIOUV(IREP,NULCONT,.TRUE.,'MATCONT','UNKNOWN',.TRUE.,&
   & .FALSE.,1,NSMAX+1,IBIDON)  
  CALL JGCOR(.TRUE.,IDUM,IDUM,YDCV,YDSPEC)
  CALL LFIFER(IREP,NULDILA,'UNKNOWN')
  CALL LFIFER(IREP,NULCONT,'UNKNOWN')
ELSE
  CALL ABOR1('UNAUTHORIZED NGEOCOR IN SQRTB')
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SQRTB',1,ZHOOK_HANDLE)
END SUBROUTINE SQRTB
