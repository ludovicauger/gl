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
USE CPLNG

IMPLICIT NONE

TYPE(TEPHY)        ,INTENT(INOUT):: YDEPHY
TYPE(TMCC)         ,INTENT(INOUT):: YDMCC
INTEGER(KIND=JPIM), INTENT(IN) :: KGPTOT
INTEGER(KIND=JPIM), INTENT(IN) :: KSTEP
REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: JL

!     -----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GETNEMO',0,ZHOOK_HANDLE)
ASSOCIATE(LECURR=>YDEPHY%LECURR, CLIMR=>YDMCC%CLIMR,  &
 & LMCCDYNSEAICE=>YDMCC%LMCCDYNSEAICE, NCLIMR=>YDMCC%NCLIMR, NP2=>YDMCC%NP2, &
 & LNEMOLIMTLVL=>YDMCC%LNEMOLIMTLVL, CPLNG_FLD=>YDMCC%CPLNG_FLD)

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
      
   CALL NEMOGCMCOUP_LIM2_GET( MYPROC-1, NPROC, MPL_COMM, KGPTOT, &
      &                       CPLNG_FLD(YDMCC%IP_A_SST)%D(:,1,1), &
      &                       CPLNG_FLD(YDMCC%IP_A_ICE_TEMP)%D(:,1,1), &
      &                       CPLNG_FLD(YDMCC%IP_A_ICE_ALBEDO)%D(:,1,1), &
      &                       CPLNG_FLD(YDMCC%IP_A_ICE_FRAC)%D(:,1,1), &
      &                       CPLNG_FLD(YDMCC%IP_A_ICE_THICKNESS)%D(:,1,1), &
      &                       CPLNG_FLD(YDMCC%IP_A_SNOW_THICKNESS)%D(:,1,1), &
      &                       CPLNG_FLD(YDMCC%IP_A_CURR_U)%D(:,1,1), &
      &                       CPLNG_FLD(YDMCC%IP_A_CURR_V)%D(:,1,1), &
      &                       CPLNG_FLD(YDMCC%IP_A_ICE_TEMP_LVLS)%D(:,:,1),  &
      &                       LNEMOLIMTLVL )
   DO JL=1,KGPTOT
      CLIMR(JL,NP2,NCLIMR+1)=CPLNG_FLD(YDMCC%IP_A_SST)%D(JL,1,1)
      CLIMR(JL,NP2,NCLIMR+2)=MIN(CPLNG_FLD(YDMCC%IP_A_ICE_FRAC)%D(JL,1,1),1.0_JPRD)
   ENDDO
   
ELSE
      
   CALL NEMOGCMCOUP_GET( MYPROC-1, NPROC, MPL_COMM, KGPTOT, &
      &                  CPLNG_FLD(YDMCC%IP_A_SST)%D(:,1,1), &
      &                  CPLNG_FLD(YDMCC%IP_A_ICE_FRAC)%D(:,1,1), &
      &                  CPLNG_FLD(YDMCC%IP_A_CURR_U)%D(:,1,1), &
      &                  CPLNG_FLD(YDMCC%IP_A_CURR_V)%D(:,1,1) )
   
   DO JL=1,KGPTOT
      CLIMR(JL,NP2,NCLIMR+1)=CPLNG_FLD(YDMCC%IP_A_SST)%D(JL,1,1)
      CLIMR(JL,NP2,NCLIMR+2)=MIN(CPLNG_FLD(YDMCC%IP_A_ICE_FRAC)%D(JL,1,1),1.0_JPRD)
   ENDDO
   
ENDIF
#else
CALL ABOR1('ININEMO: COMPILED WITHOUT WITH_NEMO')
#endif

IF (LECURR) THEN
   DO JL=1,KGPTOT
      CLIMR(JL,NP2,NCLIMR+3)=CPLNG_FLD(YDMCC%IP_A_CURR_U)%D(JL,1,1)
      CLIMR(JL,NP2,NCLIMR+4)=CPLNG_FLD(YDMCC%IP_A_CURR_V)%D(JL,1,1)
   ENDDO
ENDIF

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GETNEMO',1,ZHOOK_HANDLE)

!     -----------------------------------------------------------

END SUBROUTINE GETNEMO

