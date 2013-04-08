#define WITH_NEMO
SUBROUTINE GETNEMO(KSTEP)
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
!
!     -----------------------------------------------------------
   
USE PARKIND1 , ONLY : JPRB, JPIM
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE MPL_DATA_MODULE, ONLY : MPL_COMM
USE YOMCT0   , ONLY : NPROC
USE YOMMP0   , ONLY : MYPROC
USE YOMGEM   , ONLY : NGPTOT
USE YOMMCC   , ONLY : NP2, CLIMR, NCLIMR, LMCCDYNSEAICE, &
  & TEMPSEA, TEMPICE, ALBICE, FRACICE, THKICE, SNTICE
USE YOEPHY   , ONLY : LECURR

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KSTEP
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZGSST(NGPTOT)
REAL(KIND=JPRB) :: ZGICE(NGPTOT)
REAL(KIND=JPRB) :: ZGUCUR(NGPTOT)
REAL(KIND=JPRB) :: ZGVCUR(NGPTOT)
INTEGER(KIND=JPIM) :: JL

!     -----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GETNEMO',0,ZHOOK_HANDLE)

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
      CLIMR(JL,NP2,NCLIMR+2)=FRACICE(JL)
   ENDDO
   
ELSE
      
   CALL NEMOGCMCOUP_GET( MYPROC-1, NPROC, MPL_COMM, &
      &                  NGPTOT, ZGSST, ZGICE, ZGUCUR, ZGVCUR )
   
   DO JL=1,NGPTOT
      CLIMR(JL,NP2,NCLIMR+1)=ZGSST(JL)
      CLIMR(JL,NP2,NCLIMR+2)=ZGICE(JL)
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

IF (LHOOK) CALL DR_HOOK('GETNEMO',1,ZHOOK_HANDLE)

!     -----------------------------------------------------------

END SUBROUTINE GETNEMO

