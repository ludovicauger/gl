SUBROUTINE ESPFILT(YDGEOMETRY,YDEDYN,KSTA,KEND,KOFF,PSPVOR,PSPDIV,PSPSPD)
!     ------------------------------------------------------------------

!**** *ESPFILT* - HORIZONTAL SPECTRAL SPACE FILTERING (LAM)

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *ESPFILT(..)

!     Parameters:
!     ----------
!          KSTA:    Start of work on the first dimension of fields
!          KEND:    End of work on the first dimension of fields
!          KOFF:
!          PSPVOR:  Field of vorticity
!          PSPDIV:  Horizontal divergence (not used for the time being)
!          PSPSPD:  Pressure departure

!     Author.
!     -------
!     M. Hortal Nov 2013 :after global version from Nils Wedi (2011)

!**   Modifications
!     -------------
!     M. Hortal January 2014: addition of pressure departure smoothing
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     K. Yessad (June 2017): Introduce NHQE model.
! End Modifications
!------------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMCT0   , ONLY : LNHEE
USE YEMDYN   , ONLY : TEDYN
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(IN)    :: YDGEOMETRY
TYPE(TEDYN)    ,INTENT(INOUT)    :: YDEDYN
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTA
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND
INTEGER(KIND=JPIM),INTENT(IN)    :: KOFF
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPVOR(:,:)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDIV(:,:)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSPD(:,:)

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZFACX, ZFACY, ZN
INTEGER(KIND=JPIM) :: JLEV, JSP, IN, IM
INTEGER(KIND=JPIM) :: ISP_VEC(KSTA:KEND)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPFILT',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, &
 & YDLAP=>YDGEOMETRY%YRLAP, YDLEP=>YDGEOMETRY%YRELAP)
ASSOCIATE( &
 & NFLEVG=>YDDIMV%NFLEVG, NFLEVL=>YDDIMV%NFLEVL, &
 & NSMAX=>YDDIM%NSMAX, NMSMAX=>YDDIM%NMSMAX)
!     ------------------------------------------------------------------
! dealiasing adjustments

!$OMP PARALLEL DO SCHEDULE(STATIC,1) &
!$OMP& PRIVATE(JLEV,JSP,IN,IM,ZFACX,ZFACY,ZN)
DO JSP=KSTA,KEND
  IN=YDLAP%NVALUE(JSP+KOFF)
  IM=YDLEP%MVALUE(JSP+KOFF)
  ISP_VEC(JSP)=YDLEP%NPME(IM)+IN  
  DO JLEV=1,NFLEVG
    PSPVOR(JLEV,JSP)=YDEDYN%REFILV(JLEV,ISP_VEC(JSP))*PSPVOR(JLEV,JSP)
    IF(LNHEE) PSPSPD(JLEV,JSP)=YDEDYN%REFILD(JLEV,ISP_VEC(JSP))*PSPSPD(JLEV,JSP)
  ENDDO
ENDDO
!$OMP END PARALLEL DO

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ESPFILT',1,ZHOOK_HANDLE)

END SUBROUTINE ESPFILT
