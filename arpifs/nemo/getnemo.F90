SUBROUTINE GETNEMO(YDGEM,KSTEP)
!
!**** *GETNEMO*  - Retrieve SST, ICE ETC FROM NEMO.
!
!     Purpose.
!     --------
!       Interpolate NEMO data onto the reduced gaussian
!       grid and copy to CLIMR data structure
!
!**   Interface.
!     ----------
!       *CALL*  *GETNEMO*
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
!       S. Keeley + K. Mogensen Januar 2012 update to support LIM2.
!       K. Mogensen March 2014. Apply a maximum seaice of 1.0 to
!                               avoid problems in surf.
!       T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!     F. Vana  05-Mar-2015  Support for single precision
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     -----------------------------------------------------------
   
USE YOMGEM   , ONLY : TGEM
USE PARKIND1 , ONLY : JPRD, JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE MPL_MODULE, ONLY : MPL_COMM
USE YOMMP0   , ONLY : MYPROC, NPROC
USE YOMMCC   , ONLY : YRMCC
USE YOEPHY   , ONLY : YREPHY

IMPLICIT NONE

TYPE(TGEM) , INTENT(INOUT) :: YDGEM
INTEGER(KIND=JPIM), INTENT(IN) :: KSTEP
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRD) :: ZGSST(YDGEM%NGPTOT)
REAL(KIND=JPRD) :: ZGICE(YDGEM%NGPTOT)
REAL(KIND=JPRD) :: ZGUCUR(YDGEM%NGPTOT)
REAL(KIND=JPRD) :: ZGVCUR(YDGEM%NGPTOT)
INTEGER(KIND=JPIM) :: JL

!     -----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GETNEMO',0,ZHOOK_HANDLE)
ASSOCIATE(LECURR=>YREPHY%LECURR, &
 & NGPTOT=>YDGEM%NGPTOT, &
 & ALBICE=>YRMCC%ALBICE, CLIMR=>YRMCC%CLIMR, FRACICE=>YRMCC%FRACICE, &
 & LMCCDYNSEAICE=>YRMCC%LMCCDYNSEAICE, NCLIMR=>YRMCC%NCLIMR, NP2=>YRMCC%NP2, &
 & SNTICE=>YRMCC%SNTICE, TEMPICE=>YRMCC%TEMPICE, TEMPSEA=>YRMCC%TEMPSEA, &
 & THKICE=>YRMCC%THKICE)

! Regrid the NEMO SST, ice and surface currents.

#ifdef WITH_NEMO
IF(KSTEP==0) THEN

   WRITE(NULOUT,*)
   WRITE(NULOUT,*)'INITIAL FIELDS RETRIEVED FROM NEMO.'
   WRITE(NULOUT,*)

ELSE

   WRITE(NULOUT,*)
   WRITE(NULOUT,*)'COUPLING FIELDS RETRIEVED FROM NEMO.'
   WRITE(NULOUT,*)

ENDIF

IF (LMCCDYNSEAICE) THEN
      
   CALL NEMOGCMCOUP_LIM2_GET( MYPROC-1, NPROC, MPL_COMM, &
      &                       NGPTOT, TEMPSEA, TEMPICE, ALBICE, &
      &                       FRACICE, THKICE, SNTICE, ZGUCUR, ZGVCUR )
   DO JL=1,NGPTOT
      CLIMR(JL,NP2,NCLIMR+1)=TEMPSEA(JL)
      CLIMR(JL,NP2,NCLIMR+2)=MIN(FRACICE(JL),1.0_JPRD)
   ENDDO
   
ELSE
      
   CALL NEMOGCMCOUP_GET( MYPROC-1, NPROC, MPL_COMM, &
      &                  NGPTOT, ZGSST, ZGICE, ZGUCUR, ZGVCUR )
   
   DO JL=1,NGPTOT
      CLIMR(JL,NP2,NCLIMR+1)=ZGSST(JL)
      CLIMR(JL,NP2,NCLIMR+2)=MIN(ZGICE(JL),1.0_JPRD)
   ENDDO
   
ENDIF
#else
CALL ABOR1('ININEMO: COMPILED WITHOUT WITH_NEMO')
#endif

IF (LECURR) THEN
   DO JL=1,NGPTOT
      CLIMR(JL,NP2,NCLIMR+3)=ZGUCUR(JL)
      CLIMR(JL,NP2,NCLIMR+4)=ZGVCUR(JL)
   ENDDO
ENDIF

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GETNEMO',1,ZHOOK_HANDLE)

!     -----------------------------------------------------------

END SUBROUTINE GETNEMO

