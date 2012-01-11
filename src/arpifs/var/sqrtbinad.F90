SUBROUTINE SQRTBINAD(YDCV,YDSPEC,PGP3,PGP2)

!**** *CVARU3IAD*    - TRANSFORMATION OF MODEL FIELDS  *ADJOINT*

!     PURPOSE.
!     --------

!        TRANSFORM FROM MODEL VARIABLES FROM X' TO X

!**   INTERFACE.
!     ----------

!        *CALL* *CVARU3IAD*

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
USE YOMJG    , ONLY : LSPFCE   ,NGEOCOR, LJGNRSGP, FCEMN3D, &
                    & SPJB_VARS_INFO, N_SPJB_VARS
USE YOMCT0   , ONLY : LELAM  ,NCONF
USE YOMLUN   , ONLY : NULDILA  ,NULCONT
USE YEMVARGP , ONLY : LEVARGP
USE YOMMP    , ONLY : MYLEVS
USE YOMGRB   , ONLY : NGRBQ, NGRBO3
USE CONTROL_VECTORS, ONLY : CONTROL_VECTOR
USE SPECTRAL_FIELDS_MOD

IMPLICIT NONE

TYPE(CONTROL_VECTOR), INTENT(INOUT) :: YDCV 
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSPEC
REAL(KIND=JPRB), INTENT(INOUT) :: PGP3(:,:,:),PGP2(:,:,:)

INTEGER(KIND=JPIM) :: IDUM,IBIDON,IREP,ILV,JLV,ISCALE,IPTJB,JFIELD
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "jgcoriad.intfb.h"
#include "jgnrsi.intfb.h"
#include "cvargpad.intfb.h"
#include "spec_imzero.intfb.h"

!     ------------------------------------------------------------------

!*    3.    DE-NORMALISATION BY FORECAST ERRORS
!*          AND VERTICAL PROJECTIONS (OPTIONAL)
!*          -----------------------------------

IF (LHOOK) CALL DR_HOOK('SQRTBINAD',0,ZHOOK_HANDLE)

CALL SPEC_IMZERO(YDSPEC)

IF (NCONF  ==  131.AND. LELAM) THEN
  IF (LSPFCE.AND.(.NOT.LEVARGP)) THEN
    CALL JGNRSI(YDSPEC)
  ELSE
    ISCALE=0
    CALL CVARGPAD('X',ISCALE,YDSPEC%SP3D,YDSPEC%SP2D,YDSPEC%SP1D,PGP3,PGP2)
  ENDIF
ELSE
  IF (LSPFCE) THEN
    CALL JGNRSI(YDSPEC)
  ELSE
    ISCALE=0
    CALL CVARGPAD('X',ISCALE,YDSPEC%SP3D,YDSPEC%SP2D,YDSPEC%SP1D,PGP3,PGP2)
    IF (LJGNRSGP) THEN
      DO JFIELD=1,N_SPJB_VARS
        IPTJB=SPJB_VARS_INFO(JFIELD)%IPTJB
        IF (SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBQ .OR. &
          & SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBO3) THEN
          DO JLV=1,NFLEVL
            ILV=MYLEVS(JLV)
            YDSPEC%SP3D(JLV,:,IPTJB)=YDSPEC%SP3D(JLV,:,IPTJB)*FCEMN3D(ILV,IPTJB)
          ENDDO
        ENDIF
      ENDDO
    ENDIF
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*    2.    SPECTRAL JG CALCULATIONS : CORRELATIONS MULTITASKED
!           ---------------------------------------------------

IF(NGEOCOR == 1) THEN
  CALL JGCORIAD(.TRUE.,1,NSPEC2,YDCV,YDSPEC)
ELSEIF(NGEOCOR == 2) THEN
  IDUM=-99
  CALL LFIOUV(IREP,NULDILA,.TRUE.,'MATDILA','UNKNOWN',.TRUE.,&
   & .FALSE.,1,NSMAX+1,IBIDON)  
  CALL LFIOUV(IREP,NULCONT,.TRUE.,'MATCONT','UNKNOWN',.TRUE.,&
   & .FALSE.,1,NSMAX+1,IBIDON)  
  CALL JGCORIAD(.TRUE.,IDUM,IDUM,YDCV,YDSPEC)
  CALL LFIFER(IREP,NULDILA,'UNKNOWN')
  CALL LFIFER(IREP,NULCONT,'UNKNOWN')
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SQRTBINAD',1,ZHOOK_HANDLE)
END SUBROUTINE SQRTBINAD
