SUBROUTINE CVARU3I(YD_PCV)

!**** *CVARU3I*    - TRANSFORMATION OF MODEL FIELDS

!     PURPOSE.
!     --------

!        TRANSFORM FROM MODEL VARIABLES FROM X' TO X

!**   INTERFACE.
!     ----------

!        *CALL* *CVARU3I*

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------
!             *CVARGPTL* - division by forecast errors - grid-point space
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
!        00-05-15 F.Bouttier   spectral q and o3 normalization
!        00-01-13 C. Fischer   Gridpoint normalization in LAM
!        01-09-14 E.Holm       Move forecast error division to STEPOTL
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Fisher      17-03-2004 Wavelet Jb
!        Y.Bouteloup   28-02-2005 Change call to stepotl (see below for explanation)
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM, JPRB
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK

USE YOMDIM   , ONLY : NSMAX, NSPEC2, NFLEVL, NUMP, NFLSUR
USE YOMCVA   , ONLY : NVA3D, NVA2D
USE YOMLAP   , ONLY : MYMS, NASM0
USE YEMLAP   , ONLY : NESM0
USE YOMSPJB  , ONLY : SPA3JB, SPA2JB, SPA1JB, SPVORJB, SPDIVJB
USE YOMJG    , ONLY : LSPFCE, NGEOCOR, LJGNRSGP, FCEMN3D, &
                    & SPJB_VARS_INFO, N_SPJB_VARS
USE YOMCT0   , ONLY : LELAM, NCONF
USE YOMLUN   , ONLY : NULDILA, NULCONT
USE YEMVARGP , ONLY : LEVARGP
USE YOMMP    , ONLY : MYLEVS
USE YOMGRB   , ONLY : NGRBQ, NGRBO3
USE CONTROL_VECTORS, ONLY : CONTROL_VECTOR

IMPLICIT NONE

TYPE(CONTROL_VECTOR),INTENT(IN) :: YD_PCV 

INTEGER(KIND=JPIM) :: IDUM,IBIDON,IREP,IM,JMLOC,ILV,JLV,ISCALE, &
                    & IPTJB, JFIELD
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cvargptl.intfb.h"
#include "jgcori.intfb.h"
#include "jgnrsi.intfb.h"

!     ------------------------------------------------------------------

!*    2.    SPECTRAL JG CALCULATIONS : CORRELATIONS MULTITASKED OVER 
!           M FOR STRETCHED ROTATED COORDINATES  (NGEOCOR.EQ.2) OR
!           SUBSET OF SPECTRAL COEFFICIENTS FOR ALL OTHER CASES
!           ---------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CVARU3I',0,ZHOOK_HANDLE)
IF(NGEOCOR == 1) THEN
  CALL JGCORI(.TRUE.,1,NSPEC2,YD_PCV)
ELSEIF(NGEOCOR == 2)THEN
  IDUM=-99
  CALL LFIOUV(IREP,NULDILA,.TRUE.,'MATDILA','UNKNOWN',.TRUE.,&
   & .FALSE.,1,NSMAX+1,IBIDON)  
  CALL LFIOUV(IREP,NULCONT,.TRUE.,'MATCONT','UNKNOWN',.TRUE.,&
   & .FALSE.,1,NSMAX+1,IBIDON)  
  CALL JGCORI(.TRUE.,IDUM,IDUM,YD_PCV)
  CALL LFIFER(IREP,NULDILA,'UNKNOWN')
  CALL LFIFER(IREP,NULCONT,'UNKNOWN')
ENDIF


!     ------------------------------------------------------------------

!*    3.    DE-NORMALISATION BY FORECAST ERRORS
!*          AND VERTICAL PROJECTIONS (OPTIONAL)
!*          -----------------------------------

IF (NCONF  ==  131.AND. LELAM) THEN
  IF (LSPFCE.AND.(.NOT.LEVARGP)) THEN
    CALL JGNRSI
  ELSE
    ISCALE=0
    CALL CVARGPTL('X',ISCALE,SPA3JB,SPA2JB,SPA1JB)
  ENDIF
ELSE
  IF (LSPFCE) THEN
    CALL JGNRSI
  ELSE
    IF (LJGNRSGP) THEN
      DO JFIELD=1,N_SPJB_VARS
        IPTJB=SPJB_VARS_INFO(JFIELD)%IPTJB
        IF (SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBQ .OR. &
          & SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBO3) THEN
          DO JLV=1,NFLEVL
            ILV=MYLEVS(JLV)
            SPA3JB(JLV,:,IPTJB) = SPA3JB(JLV,:,IPTJB)*FCEMN3D(ILV,IPTJB)
          ENDDO
        ENDIF
      ENDDO
    ENDIF
    ISCALE=0
    CALL CVARGPTL('X',ISCALE,SPA3JB,SPA2JB,SPA1JB)
  ENDIF
ENDIF

DO JMLOC=1,NUMP
  IM = MYMS(JMLOC)
  IF (IM == 0) then
    IF (LELAM) THEN
      SPVORJB(1:NFLEVL,NESM0(0)) = 0.0_JPRB
      SPDIVJB(1:NFLEVL,NESM0(0)) = 0.0_JPRB
    ELSE
      SPVORJB(1:NFLEVL,NASM0(0)) = 0.0_JPRB
      SPDIVJB(1:NFLEVL,NASM0(0)) = 0.0_JPRB
    ENDIF
  ENDIF
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CVARU3I',1,ZHOOK_HANDLE)
END SUBROUTINE CVARU3I
