SUBROUTINE JGNRI(YDGEOMETRY,KNUMB,KSTGLO,PGP3JB,PGP2JB,YD_JB_STRUCT)

!      JGNRI - Multiplication by forecast error standard deviations.

!     Arguments :
!     -----------
!     Input:
!       KNUMB    - number of grid columns for which computations
!                  are performed 
!       KSTGLO   - global offset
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
!     L. Isaksen   28-06-04  Moved from scan2mtl to cvargptl; simplified
!     E.Holm       05-04-04   Smooth transition from tropospheric RH
!                             to stratospheric q control variable
!     E.Holm       05-10-20   Move variable transform to jbchvari
!     M.Fisher     15-Feb-2013 CVA_DATA
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMJG    , ONLY : TYPE_JB_STRUCT
USE YOM_GRIB_CODES  , ONLY : NGRBO3, NGRBQ
USE YOMVAR, ONLY : LCONSTANTZFCE

IMPLICIT NONE

TYPE(GEOMETRY)      ,INTENT(IN)    :: YDGEOMETRY
INTEGER(KIND=JPIM)  ,INTENT(IN)    :: KNUMB 
INTEGER(KIND=JPIM)  ,INTENT(IN)    :: KSTGLO 
TYPE(TYPE_JB_STRUCT),INTENT(IN)    :: YD_JB_STRUCT
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PGP3JB(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YD_JB_STRUCT%CONFIG%SPVARS%NS3D) 
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PGP2JB(YDGEOMETRY%YRDIM%NPROMA,YD_JB_STRUCT%CONFIG%SPVARS%NS2D) 

REAL(KIND=JPRB) :: ZFCE(YDGEOMETRY%YRDIM%NPROMA,YD_JB_STRUCT%JB_DATA%NOFCEF)

INTEGER(KIND=JPIM) :: IEND, IENDC, IST, ISTC, JROF, JLEV,&
                    & JFIELD, IPTJB, IOFF

LOGICAL :: LLNORMALIZE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('JGNRI',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG)
IST   = 1
IEND  = KNUMB
ISTC  = 1
IENDC = KNUMB

ZFCE = YD_JB_STRUCT%JB_DATA%FCE%BUF (:, :, 1+(KSTGLO-1)/YDGEOMETRY%YRDIM%NPROMA)

IF(LCONSTANTZFCE) THEN 
   ZFCE=1.0_JPRB
ENDIF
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
IF (LHOOK) CALL DR_HOOK('JGNRI',1,ZHOOK_HANDLE)
END SUBROUTINE JGNRI

