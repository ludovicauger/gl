SUBROUTINE ESPFILT(YDLAP,YDLEP,KSTA,KEND,KOFF, PSPVOR,PSPDIV,PSPSPD,PSPT)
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
!          OSOT  :  Temperature

!     Author.
!     -------
!     M. Hortal Nov 2013 :after global version from Nils Wedi (2011)

!**   Modifications
!     -------------
!     M. Hortal January 2014: addition of pressure departure smoothing
!
! End Modifications
!------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMDIM   , ONLY : NSMAX, NMSMAX
USE YOMDIMV  , ONLY : NFLEVG, NFLEVL
USE YOMLAP   , ONLY : TYPE_LAP
USE YEMLAP   , ONLY : TYPE_LEP
USE YOMDYNDIFF , ONLY : REFILV, REFILD
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

IMPLICIT NONE

TYPE(TYPE_LEP)    ,INTENT(IN)    :: YDLEP
TYPE(TYPE_LAP)    ,INTENT(IN)    :: YDLAP
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTA
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND
INTEGER(KIND=JPIM),INTENT(IN)    :: KOFF
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPVOR(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDIV(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSPD(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT(:,:) 

REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZFACX, ZFACY, ZN
INTEGER(KIND=JPIM) :: JLEV, JSP, IN, IGGX, IGGY, ISHIFTX, ISHIFTY, IM
INTEGER(KIND=JPIM) :: ISP_VEC(KSTA:KEND)
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPFILT',0,ZHOOK_HANDLE)

! dealiasing adjustments
IGGX=NINT(REAL(2*NMSMAX,JPRB)/3._JPRB)-1
IGGY=NINT(REAL(2*NSMAX,JPRB)/3._JPRB)-1
ISHIFTX = NINT(0.83_JPRB*REAL(NMSMAX,JPRB))-IGGX
ISHIFTY = NINT(0.83_JPRB*REAL(NSMAX,JPRB))-IGGY

!$OMP PARALLEL DO SCHEDULE(STATIC,1) &
!$OMP& PRIVATE(JLEV,JSP,IN,IM,ZFACX,ZFACY,ZN)
DO JSP=KSTA,KEND
  IN=YDLAP%NVALUE(JSP+KOFF)
  IM=YDLEP%MVALUE(JSP+KOFF)
  ISP_VEC(JSP)=YDLEP%NPME(IM)+IN  
  DO JLEV=1,NFLEVG
    PSPVOR(JLEV,JSP)=REFILV(JLEV,ISP_VEC(JSP))*PSPVOR(JLEV,JSP)
    PSPSPD(JLEV,JSP)=REFILD(JLEV,ISP_VEC(JSP))*PSPSPD(JLEV,JSP)
  ENDDO
ENDDO
!$OMP END PARALLEL DO

IF (LHOOK) CALL DR_HOOK('ESPFILT',1,ZHOOK_HANDLE)

END SUBROUTINE ESPFILT
