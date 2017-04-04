SUBROUTINE GETNEMO(YDMCC,YDEPHY,KGPTOT,KSTEP)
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
!     -----------------------------------------------------------
   
USE PARKIND1 , ONLY : JPRD, JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE MPL_MODULE, ONLY : MPL_COMM
USE YOMMP0   , ONLY : MYPROC, NPROC
USE YOMMCC   , ONLY : TMCC
USE YOEPHY   , ONLY : TEPHY

IMPLICIT NONE

TYPE(TEPHY)        ,INTENT(INOUT):: YDEPHY
TYPE(TMCC)         ,INTENT(INOUT):: YDMCC
INTEGER(KIND=JPIM), INTENT(IN) :: KGPTOT
INTEGER(KIND=JPIM), INTENT(IN) :: KSTEP
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRD) :: ZGSST(KGPTOT)
REAL(KIND=JPRD) :: ZGICE(KGPTOT)
REAL(KIND=JPRD) :: ZGUCUR(KGPTOT)
REAL(KIND=JPRD) :: ZGVCUR(KGPTOT)
INTEGER(KIND=JPIM) :: JL

!     -----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GETNEMO',0,ZHOOK_HANDLE)
ASSOCIATE(LECURR=>YDEPHY%LECURR, &
 & ALBICE=>YDMCC%ALBICE, CLIMR=>YDMCC%CLIMR, FRACICE=>YDMCC%FRACICE, &
 & LMCCDYNSEAICE=>YDMCC%LMCCDYNSEAICE, NCLIMR=>YDMCC%NCLIMR, NP2=>YDMCC%NP2, &
 & SNTICE=>YDMCC%SNTICE, TEMPICE=>YDMCC%TEMPICE, TEMPSEA=>YDMCC%TEMPSEA, &
 & THKICE=>YDMCC%THKICE, TICELVL=>YDMCC%TICELVL, &
 & LNEMOLIMTLVL=>YDMCC%LNEMOLIMTLVL)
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
      
   CALL NEMOGCMCOUP_LIM2_GET( MYPROC-1, NPROC, MPL_COMM,&
      &                       KGPTOT, TEMPSEA, TEMPICE, ALBICE,&
      &                       FRACICE, THKICE, SNTICE, ZGUCUR, ZGVCUR,&
      &                       TICELVL, LNEMOLIMTLVL )
   DO JL=1,KGPTOT
      CLIMR(JL,NP2,NCLIMR+1)=TEMPSEA(JL)
      CLIMR(JL,NP2,NCLIMR+2)=MIN(FRACICE(JL),1.0_JPRD)
   ENDDO
   
ELSE
      
   CALL NEMOGCMCOUP_GET( MYPROC-1, NPROC, MPL_COMM,&
      &                  KGPTOT, ZGSST, ZGICE, ZGUCUR, ZGVCUR )
   
   DO JL=1,KGPTOT
      CLIMR(JL,NP2,NCLIMR+1)=ZGSST(JL)
      CLIMR(JL,NP2,NCLIMR+2)=MIN(ZGICE(JL),1.0_JPRD)
   ENDDO
   
ENDIF
#else
CALL ABOR1('ININEMO: COMPILED WITHOUT WITH_NEMO')
#endif

IF (LECURR) THEN
   DO JL=1,KGPTOT
      CLIMR(JL,NP2,NCLIMR+3)=ZGUCUR(JL)
      CLIMR(JL,NP2,NCLIMR+4)=ZGVCUR(JL)
   ENDDO
ENDIF

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GETNEMO',1,ZHOOK_HANDLE)

!     -----------------------------------------------------------

END SUBROUTINE GETNEMO

