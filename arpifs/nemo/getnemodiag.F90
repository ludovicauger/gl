SUBROUTINE GETNEMODIAG(KGPTOT,KPROMA,KSTEP,YDSURF)
!
!**** *GETNEMODIAG*  - Retrieve diagnostics (from IFS POV) from NEMO.
!
!     Purpose.
!     --------
!       Interpolate NEMO data onto the reduced gaussian
!       grid and to surface data structre
!
!**   Interface.
!     ----------
!       *CALL*  *GETNEMODIAG*
!
!     Input:
!     -----
!
!     Output:
!     ------
!
!     Method:
!     ------
!       
!     Externals:
!     ---------
!
!     Reference:
!     ---------
!
!     Author:
!     -------
!       K. Mogensen, ECMWF
!
!     Modifications.
!     --------------
!     -----------------------------------------------------------
   
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1 , ONLY : JPRD, JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE MPL_MODULE, ONLY : MPL_COMM
USE YOMMP0   , ONLY : MYPROC, NPROC

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KGPTOT
INTEGER(KIND=JPIM), INTENT(IN) :: KPROMA
INTEGER(KIND=JPIM), INTENT(IN) :: KSTEP
TYPE(TSURF) :: YDSURF

REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRD), DIMENSION(KGPTOT) :: ZGSSH, ZGMLD, ZG20D, ZGSSS
INTEGER(KIND=JPIM) :: JSTGLO, IEND, IST, IBL, JROF

!     -----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GETNEMODIAG',0,ZHOOK_HANDLE)
ASSOCIATE(SD_OC=>YDSURF%SD_OC, YSD_OC=>YDSURF%YSD_OC)

! Regrid the NEMO data.

#ifdef WITH_NEMO
IF(KSTEP==0) THEN

   WRITE(NULOUT,*)
   WRITE(NULOUT,*)'INITIAL DIAGNOSTIC FIELDS RETRIEVED FROM NEMO.'
   WRITE(NULOUT,*)

ELSE

   WRITE(NULOUT,*)
   WRITE(NULOUT,*)'DIAGNOSTIC FIELDS RETRIEVED FROM NEMO.'
   WRITE(NULOUT,*)

ENDIF

CALL NEMOGCMCOUP_EXFLDS_GET( MYPROC-1, NPROC, MPL_COMM, KGPTOT,&
  & ZGSSH, ZGMLD, ZG20D, ZGSSS )

DO JSTGLO=1,KGPTOT,KPROMA
   IEND=MIN(KPROMA,KGPTOT-JSTGLO+1)
   IST=1
   IBL=(JSTGLO-1)/KPROMA+1
   DO JROF =1,IEND
      SD_OC(JROF,YSD_OC%YSSH%MP,IBL) = ZGSSH(JSTGLO+JROF-1)
      SD_OC(JROF,YSD_OC%YMLD%MP,IBL) = ZGMLD(JSTGLO+JROF-1)
      SD_OC(JROF,YSD_OC%Y20D%MP,IBL) = ZG20D(JSTGLO+JROF-1)
      SD_OC(JROF,YSD_OC%YSSS%MP,IBL) = ZGSSS(JSTGLO+JROF-1)
   ENDDO
ENDDO

#else

CALL ABOR1('ININEMO: COMPILED WITHOUT WITH_NEMO')

#endif

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GETNEMODIAG',1,ZHOOK_HANDLE)

!     -----------------------------------------------------------

END SUBROUTINE GETNEMODIAG
