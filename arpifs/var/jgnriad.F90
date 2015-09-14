SUBROUTINE JGNRIAD(YDGEOMETRY,KNUMB,KSTGLO,PGP3JB,PGP2JB,YD_JB_STRUCT)

!      JGNRIAD - Adjoint of JGNRI
!                Adjoint of the  multiplication by forecast error 
!                standard deviations.

!     Arguments :
!     -----------
!     Input:
!       KNUMB - number of grid columns for which computations
!               are performed 
!       KSTGLO - global offset
!     Input and output:
!       PGP3JB - 3d gridpoint fields (=transform of SPA3JB)
!       PGP2JB - 2d gridpoint fields (=transform of SPA2JB)

!     Author:  W. HECKLEY    *ECMWF*   90-03-09
!     -------

!     Modifications:
!     --------------
!     E.Holm       01-10-02   Include gridpoint change of humidity variable
!                             and rewrite comments
!     E.Holm       05-06-03   Temporary reduction of stratospheric
!                             humidity errors and pure q analysis in stratosphere
!     M.Hamrud     03-08-01   GFL introduction
!     M.Hamrud     01-Oct-2003 CY28 Cleaning
!     M.Hamrud     01-Dec-2003 CY28R1 Cleaning
!     E.Holm       04-01-23   Include gridpoint change of ozone variable
!     L. Isaksen   28-06-04  Moved from scan2mad to cvargpad; simplified
!     E.Holm       05-04-04   Smooth transition from tropospheric RH
!                             to stratospheric q control variable
!     E.Holm       05-10-20   Move variable transform to jbchvariad
!     M.Fisher     15-Feb-2013 CVA_DATA
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMJG    , ONLY : TYPE_JB_STRUCT
USE YOMCVA   , ONLY : CVA_DATA
USE YOMGRIB  , ONLY : NGRBO3, NGRBQ

IMPLICIT NONE


TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGP3JB(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,CVA_DATA%NVA3D) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGP2JB(YDGEOMETRY%YRDIM%NPROMA,CVA_DATA%NVA3D) 
TYPE(TYPE_JB_STRUCT), INTENT(IN) :: YD_JB_STRUCT

REAL(KIND=JPRB) :: ZFCE(YDGEOMETRY%YRDIM%NPROMA,YD_JB_STRUCT%JB_DATA%NOFCEF)

INTEGER(KIND=JPIM) :: IEND, IENDC, IST, ISTC, JROF, JLEV,&
                    & JFIELD, IPTJB, IOFF

LOGICAL :: LLNORMALIZE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "sc2rdg.intfb.h"
! -------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('JGNRIAD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG)
IST   = 1
IEND  = KNUMB
ISTC  = 1
IENDC = KNUMB

CALL SC2RDG(YDGEOMETRY%YRDIM,YD_JB_STRUCT%JB_DATA%FCEBUF,KSTGLO,ISTC,IENDC,ZFCE)

! -------------------------------------------------------------------

!*      1.  MULTIPLICATION BY FORECAST ERRORS

DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
  IPTJB=YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
  IOFF =YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTFCE-1

  IF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBQ .OR.&
     &YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBO3) THEN
    LLNORMALIZE=.NOT.YD_JB_STRUCT%JB_DATA%LJGNRSGP
  ELSE
    LLNORMALIZE=.TRUE.
  ENDIF

  IF (LLNORMALIZE) THEN
    IF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
      DO JROF=IST,IEND
        PGP2JB(JROF,IPTJB) = PGP2JB(JROF,IPTJB)*ZFCE(JROF,IOFF+1)
      ENDDO
    ELSE
      DO JLEV=1,NFLEVG
        DO JROF=IST,IEND
          PGP3JB(JROF,JLEV,IPTJB) =&
              & PGP3JB(JROF,JLEV,IPTJB)*ZFCE(JROF,JLEV+IOFF)
        ENDDO
      ENDDO
    ENDIF
  ENDIF
ENDDO

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('JGNRIAD',1,ZHOOK_HANDLE)
END SUBROUTINE JGNRIAD
