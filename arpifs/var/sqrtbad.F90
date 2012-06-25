SUBROUTINE SQRTBAD(YDSPEC,YDCV)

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

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      W. HECKLEY    *ECMWF*   93-06-07

!     MODIFICATIONS.
!     --------------
!      02-08-05 Y.Tremolet   Use control_vectors.
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Fisher      17-Mar-2004 Wavelet Jb
!      L.Isaksen     01-July2004 Replace stepo call by cvargpad call
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NSMAX    ,NSPEC2   ,NFLEVL
USE YOMJG    , ONLY : JB_STRUCT ! LSPFCE   ,NGEOCOR  , LJGNRSGP, FCEMN3D
                                !,SPJB_VARS_INFO, N_SPJB_VARS
USE YOMLUN   , ONLY : NULDILA  ,NULCONT
USE YOMCT0   , ONLY : LELAM   ,NCONF
USE YEMVARGP , ONLY : LEVARGP
USE YOMMP    , ONLY : MYLEVS
USE YOMGRB   , ONLY : NGRBQ, NGRBO3
USE CONTROL_VECTORS, ONLY : CONTROL_VECTOR
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD

IMPLICIT NONE

TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSPEC
TYPE(CONTROL_VECTOR), INTENT(INOUT) :: YDCV 

INTEGER(KIND=JPIM) :: IDUM,IBIDON,IREP,ILV,JLV,ISCALE,IPTJB,JFIELD
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "jgcorad.intfb.h"
#include "jgnrs.intfb.h"
#include "cvargpad.intfb.h"
#include "spec_imzero.intfb.h"

!     ------------------------------------------------------------------

!*    2.    SPECTRAL JG CALCULATIONS : CORRELATIONS MULTITASKED OVER M
!           ----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SQRTBAD',0,ZHOOK_HANDLE)
IF(JB_STRUCT%CONFIG%NGEOCOR == 1) THEN
  CALL JGCORAD(.TRUE.,1,NSPEC2,YDCV,YDSPEC)
ELSEIF(JB_STRUCT%CONFIG%NGEOCOR == 2)THEN
  IDUM=-99
  CALL LFIOUV(IREP,NULDILA,.TRUE.,'MATDILA','UNKNOWN',.TRUE.,&
   & .FALSE.,1,NSMAX+1,IBIDON)  
  CALL LFIOUV(IREP,NULCONT,.TRUE.,'MATCONT','UNKNOWN',.TRUE.,&
   & .FALSE.,1,NSMAX+1,IBIDON)  
  CALL JGCORAD(.TRUE.,IDUM,IDUM,YDCV,YDSPEC)
  CALL LFIFER(IREP,NULDILA,'UNKNOWN')
  CALL LFIFER(IREP,NULCONT,'UNKNOWN')
ENDIF

!     ------------------------------------------------------------------

!*    1.    DIVIDE BY FORECAST ERRORS
!           -------------------------

IF (NCONF  ==  131.AND. LELAM) THEN
  IF (JB_STRUCT%CONFIG%LSPFCE.AND.(.NOT.LEVARGP)) THEN
    CALL JGNRS(YDSPEC)
  ELSE
    ISCALE=0
    CALL CVARGPAD('G',ISCALE,YDSPEC%SP3D,YDSPEC%SP2D,YDSPEC%SP1D)
  ENDIF
ELSE
  IF (JB_STRUCT%CONFIG%LSPFCE) THEN
    CALL JGNRS(YDSPEC)
  ELSE
    IF (JB_STRUCT%JB_DATA%LJGNRSGP) THEN
      DO JFIELD=1,JB_STRUCT%CONFIG%N_SPJB_VARS
        IPTJB=JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
        IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBQ .OR. &
          & JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBO3) THEN
          DO JLV=1,NFLEVL
            ILV=MYLEVS(JLV)
            YDSPEC%SP3D(JLV,:,IPTJB)=YDSPEC%SP3D(JLV,:,IPTJB)/ &
                       & JB_STRUCT%JB_DATA%FCEMN3D(ILV,IPTJB)
          ENDDO
        ENDIF
      ENDDO
    ENDIF
    ISCALE=0
    CALL CVARGPAD('G',ISCALE,YDSPEC%SP3D,YDSPEC%SP2D,YDSPEC%SP1D)
  ENDIF
ENDIF

CALL SPEC_IMZERO(YDSPEC)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SQRTBAD',1,ZHOOK_HANDLE)
END SUBROUTINE SQRTBAD
