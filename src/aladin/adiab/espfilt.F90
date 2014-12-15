SUBROUTINE ESPFILT(YDLAP,YDLEP,KSTA,KEND,KOFF,PSPVOR,PSPSPD)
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
!          PSPSPD:  Pressure departure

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
USE YOMDIMV  , ONLY : NFLEVG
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
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSPD(:,:) 

REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: JLEV, JSP, IN, IM
INTEGER(KIND=JPIM) :: ISP_VEC(KSTA:KEND)
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPFILT',0,ZHOOK_HANDLE)

DO JSP=KSTA,KEND
  IN=YDLAP%NVALUE(JSP+KOFF)
  IM=YDLEP%MVALUE(JSP+KOFF)
  ISP_VEC(JSP)=YDLEP%NPME(IM)+IN  
  DO JLEV=1,NFLEVG
    PSPVOR(JLEV,JSP)=REFILV(JLEV,ISP_VEC(JSP))*PSPVOR(JLEV,JSP)
    PSPSPD(JLEV,JSP)=REFILD(JLEV,ISP_VEC(JSP))*PSPSPD(JLEV,JSP)
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('ESPFILT',1,ZHOOK_HANDLE)

END SUBROUTINE ESPFILT
