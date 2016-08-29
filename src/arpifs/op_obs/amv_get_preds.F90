SUBROUTINE AMV_GET_PREDS(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,YDGP5,&
                       & KOBSTYPE,PLAT,PLON,PU,PV,PDP)

!**** *AMV_GET_PREDS - Calculate predictors for AMV/SATOBs 
!                      pressure reassignment

!  Niels Bormann        ECMWF   22/06/2001
!  J. Hague: 21-Mar-2011 YDGOM Derived type added

!  Routine to calculate a suite of predictors for AMV height reassignment.
!  The predictors are derived from first guess information and other
!  observational data. 

!**   INTERFACE/ARGUMENTS:
!     --------------------
!     kobstype  = Observation type
!     plat,plon = Latitude/longitude of obs points [deg]
!     pu,pv     = u, v wind component of AMV [m/s]
!     pdp       = Originally assigned pressure of AMV [Pa]

!     amv_get_preds is called by amv_reassign

!**   METHOD
!     ------
!     Each predictor is calculated as defined and to be stored in the ODB
!     for later use.

!**   EXTERNALS
!     ---------
!     PPOBSA - Equivalents of observed values

!**   MODIFICATIONS
!     -------------
!     14/10/2009     N. Bormann             Modified best-fit pressure calculations
!     26-Mar-2012    A. Geer                GOM modernisation
!     05-Mar-2015    F. Vana                Support for single precision
!     23-Feb-2015    N. Bormann             Avoid crash when AMV pressure is missing
!     12-Aug-2015    A. Geer                Pre-OOPS cleaning: intents are now all "IN"
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     06-Oct-2015    A. Geer                The new way: use GOM_PLUS and PPNEW 

!----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMANCS  , ONLY : RMDI
USE YOMLUN   , ONLY : NULOUT, NULERR
USE ODB_INTERFACE, ONLY: AVIEW
USE YOMCST   , ONLY : RG, RPI
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS, IH

!----------------------------------------------------------------------

IMPLICIT NONE

TYPE(AVIEW), INTENT(INOUT)       :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
TYPE(TYPE_GOM_PLUS) ,INTENT(IN)  :: YDGP5
INTEGER(KIND=JPIM),INTENT(IN)    :: KOBSTYPE ! Observation type
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT(YDGP5%NDLEN) ! Latitude of profile/obs
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLON(YDGP5%NDLEN) ! Longitude of profile/obs
REAL(KIND=JPRB)   ,INTENT(IN)    :: PU(YDGP5%NDLEN) ! U of AMV/SATOB
REAL(KIND=JPRB)   ,INTENT(IN)    :: PV(YDGP5%NDLEN) ! V of AMV/SATOB
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDP(YDGP5%NDLEN) ! Assigned pressure of obs [Pa]

!----------------------------------------------------------------------

REAL(KIND=JPRB), PARAMETER                     :: ZDELTAP = 5000._JPRB  ! [Pa]
REAL(KIND=JPRB), DIMENSION(YDGP5%NDLEN)              :: ZFF, ZDD  ! Speed/direction of AMV
REAL(KIND=JPRB), DIMENSION(YDGP5%NDLEN)              :: ZP        ! Pressure [Pa] of AMV
REAL(KIND=JPRB), DIMENSION(YDGP5%NDLEN,YDGP5%NFLEVG)  :: ZVDF5     ! Vector difference (AMV-FG)
REAL(KIND=JPRB), DIMENSION(YDGP5%NDLEN,YDGP5%NFLEVG):: ZFFF5,ZDDF5 ! FG speed /dir
REAL(KIND=JPRB), ALLOCATABLE, DIMENSION(:,:)   :: ZPRES
REAL(KIND=JPRB), ALLOCATABLE, DIMENSION(:,:,:) :: ZRESULT
REAL(KIND=JPRB)                                :: ZX1, ZX2, ZX3, ZY1, ZY2, ZY3
INTEGER(KIND=JPIM), DIMENSION(YDGP5%NDLEN)           :: IABOVE
INTEGER(KIND=JPIM), DIMENSION(YDGP5%NDLEN)           :: IBEST
INTEGER(KIND=JPIM), DIMENSION(YDGP5%NDLEN)           :: I80
INTEGER(KIND=JPIM), DIMENSION(YDGP5%NDLEN)           :: ICOUNT
INTEGER(KIND=JPIM)                             :: IMXCOUNT

INTEGER(KIND=JPIM)                             :: JOBS

LOGICAL, DIMENSION(YDGP5%NFLEVG-2)          :: LLMIN_MASK
LOGICAL, DIMENSION(YDGP5%NDLEN)                    :: LLPMISSING
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!----------------------------------------------------------------------

#include "ppnew.intfb.h"


!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AMV_GET_PREDS',0,ZHOOK_HANDLE)
!----------------------------------------------------------------------

!====================================================

!*  1   Preparation
!       --------------------

!   1.1 Calculate speed and direction for obs and model

ZFF(:) = SQRT( PU(:)**2 + PV(:)**2)
WHERE(PU(:) == 0.0_JPRB)
  ZDD(:) = RPI/2._JPRB + SIGN(1._JPRB,PV(:))*RPI/2._JPRB
ELSEWHERE
  ZDD(:) = RPI - ATAN(PV(:)/PU(:))    &
   & + SIGN(1._JPRB,PU(:))*RPI/2._JPRB  
ENDWHERE
ZDD(:) = ZDD(:) * 180._JPRB / RPI

ZFFF5(:,1:YDGP5%NFLEVG)=SQRT(YDGP5%UF(:,1:YDGP5%NFLEVG,IH)**2+YDGP5%VF(:,1:YDGP5%NFLEVG,IH)**2)
WHERE(YDGP5%UF(:,1:YDGP5%NFLEVG,IH) == 0.0_JPRB)
  ZDDF5(:,1:YDGP5%NFLEVG) = RPI/2._JPRB +&
   & SIGN(1._JPRB,YDGP5%VF(:,1:YDGP5%NFLEVG,IH))*RPI/2._JPRB  
ELSEWHERE
  ZDDF5(:,1:YDGP5%NFLEVG) = RPI -&
   & ATAN(YDGP5%VF(:,1:YDGP5%NFLEVG,IH)/YDGP5%UF(:,1:YDGP5%NFLEVG,IH))&
   & + SIGN(1._JPRB,YDGP5%UF(:,1:YDGP5%NFLEVG,IH))*RPI/2._JPRB  
ENDWHERE
ZDDF5(:,1:YDGP5%NFLEVG) = ZDDF5(:,1:YDGP5%NFLEVG) * 180._JPRB / RPI

!  1.2 Check that values are reasonable

IF(ANY(ZDD(:) > 370.0_JPRB .OR. ZDD(:) < -370.0_JPRB))THEN
  WRITE(NULOUT,*) 'WARNING amv_get_preds: some zdd unreasonable.'
ENDIF
IF(ANY(ZFF(:) > 200._JPRB .OR. ZFF(:) < 0._JPRB))THEN
  WRITE(NULOUT,*) 'WARNING amv_get_preds: some zff unreasonable.'
ENDIF
IF(ANY(ZDDF5(:,1:YDGP5%NFLEVG) > 370._JPRB&
   & .OR. ZDDF5(:,1:YDGP5%NFLEVG) < -370._JPRB))THEN  
  WRITE(NULOUT,*) 'WARNING amv_get_preds: some zddf5 unreasonable.'
ENDIF
IF(ANY(ZFFF5(:,1:YDGP5%NFLEVG) > 200._JPRB&
   & .OR. ZFFF5(:,1:YDGP5%NFLEVG) < 0._JPRB))THEN  
  WRITE(NULOUT,*) 'WARNING amv_get_preds: some zfff5 unreasonable.'
ENDIF
IF(ANY(PDP(:) < 10000._JPRB .OR. PDP(:) > 110000._JPRB))THEN
  WRITE(NULERR,*) 'WARNING amv_get_preds: some pdp unreasonable.'
ENDIF

! 1.3 Avoid missing pressure levels
LLPMISSING = .FALSE.
WHERE(PDP(:) == RMDI) 
  LLPMISSING(:) = .TRUE.
ENDWHERE
ZP(:) = PDP(:)
WHERE(LLPMISSING(:)) 
  ZP(:) = 50000.0_JPRB
ENDWHERE

!*  2   Calculate predictors
!       --------------------

!   2.1 Local temperature [K]
IMXCOUNT = 1
ICOUNT = 1
ALLOCATE(ZPRES(YDGP5%NDLEN,IMXCOUNT))
ZPRES(:,1) = ZP(:)
ALLOCATE(ZRESULT(YDGP5%NDLEN,1,1))
CALL PPNEW(YDGP5,ZPRES,ICOUNT,ZRESULT,CDPAR='T')
SATHDR%DATA(:,SATHDR%T_AT_SATOB) = ZRESULT(:,1,1)
WHERE(LLPMISSING(:)) 
  SATHDR%DATA(:,SATHDR%T_AT_SATOB) = RMDI
ENDWHERE

IF(ANY(SATHDR%DATA(:,SATHDR%T_AT_SATOB) >  1000._JPRB &
   & .OR. SATHDR%DATA(:,SATHDR%T_AT_SATOB) < -1000._JPRB))THEN  
  WRITE(NULOUT,*) 'WARNING amv_get_preds: some t unreasonable.'
ENDIF

!   2.2 Temperature at 200 hPa [K]          
ZPRES(:,1) = 20000._JPRB
CALL PPNEW(YDGP5,ZPRES,ICOUNT,ZRESULT,CDPAR='T')
SATHDR%DATA(:,SATHDR%T200_AT_SATOB) = ZRESULT(:,1,1)
WHERE(LLPMISSING(:)) 
  SATHDR%DATA(:,SATHDR%T200_AT_SATOB) = RMDI
ENDWHERE

!   2.3 Temperature at 500 hPa [K]                          
ZPRES(:,1) = 50000._JPRB
CALL PPNEW(YDGP5,ZPRES,ICOUNT,ZRESULT,CDPAR='T')
SATHDR%DATA(:,SATHDR%T500_AT_SATOB) = ZRESULT(:,1,1) 
WHERE(LLPMISSING(:)) 
  SATHDR%DATA(:,SATHDR%T500_AT_SATOB) = RMDI
ENDWHERE

!   2.4 Integrated water vapour above p (currently not SI units)   
ZPRES(:,1) = ZP(:)
CALL PPNEW(YDGP5,ZPRES,ICOUNT,ZRESULT,CDPAR='Q') 
DO JOBS = 1, YDGP5%NDLEN
  IABOVE(JOBS:JOBS) = MAXLOC(YDGP5%PRESF(JOBS,1:YDGP5%NFLEVG-1,IH),&
   & MASK = YDGP5%PRESF(JOBS,1:YDGP5%NFLEVG-1,IH) <= ZP(JOBS)&
   & .AND. YDGP5%PRESF(JOBS,1:YDGP5%NFLEVG-1,IH) >= YDGP5%PRESF(JOBS,2,IH))  
  IF(IABOVE(JOBS) >= 2)THEN
    SATHDR%DATA(JOBS,SATHDR%TOP_WV_AT_SATOB) = SUM(      &
     & (YDGP5%PRESF(JOBS,2:IABOVE(JOBS),IH) - YDGP5%PRESF(JOBS,1:IABOVE(JOBS)-1,IH))&
     & * (YDGP5%QF(JOBS,2:IABOVE(JOBS),IH) + YDGP5%QF(JOBS,1:IABOVE(JOBS)-1,IH)) )&
     & / (0.2_JPRB * RG)                               &
     & + (ZP(JOBS) - YDGP5%PRESF(JOBS,IABOVE(JOBS),IH))       &
     & * ( ZRESULT(JOBS,1,1) + YDGP5%QF(JOBS,IABOVE(JOBS),IH)) &
     & / (0.2_JPRB * RG)                                
  ELSE
    SATHDR%DATA(JOBS,SATHDR%TOP_WV_AT_SATOB) = 0.0_JPRB
  ENDIF 
ENDDO
DEALLOCATE(ZPRES,ZRESULT)
WHERE(LLPMISSING(:))
   SATHDR%DATA(:,SATHDR%TOP_WV_AT_SATOB) = RMDI
ENDWHERE

!   2.5 Mean T [K] between 80 hPa and p    
IMXCOUNT = 2
ICOUNT = 2
ALLOCATE(ZPRES(YDGP5%NDLEN,IMXCOUNT))
ZPRES(:,1) = ZP(:) 
ZPRES(:,2) = 8000._JPRB
ALLOCATE(ZRESULT(YDGP5%NDLEN,IMXCOUNT,1))
CALL PPNEW(YDGP5,ZPRES,ICOUNT,ZRESULT,CDPAR='T') 
DO JOBS = 1, YDGP5%NDLEN
  I80(JOBS:JOBS) = MINLOC(YDGP5%PRESF(JOBS,:,IH),    &
   & MASK = YDGP5%PRESF(JOBS,:,IH) >= 8000._JPRB)  
  IF(IABOVE(JOBS) >= I80(JOBS))THEN
    SATHDR%DATA(JOBS,SATHDR%TOP_MEAN_T_AT_SATOB) = ( SUM(            &
     & (  LOG(YDGP5%PRESF(JOBS,I80(JOBS)+1:IABOVE(JOBS),IH))         &
     & - LOG(YDGP5%PRESF(JOBS,I80(JOBS):IABOVE(JOBS)-1,IH)) )       &
     & * (YDGP5%TF(JOBS,I80(JOBS)+1:IABOVE(JOBS),IH)          &
     & +  YDGP5%TF(JOBS,I80(JOBS):IABOVE(JOBS)-1,IH)  ) / 2. )&
     & +   (  LOG(YDGP5%PRESF(JOBS,I80(JOBS),IH)) - LOG(8000._JPRB))       &
     & * (YDGP5%TF(JOBS,I80(JOBS),IH)  + ZRESULT(JOBS,2,1)) / 2.&
     & +   (  LOG(ZP(JOBS)) - LOG(YDGP5%PRESF(JOBS,IABOVE(JOBS),IH)) )    &
     & * (  ZRESULT(JOBS,1,1) + YDGP5%TF(JOBS,IABOVE(JOBS),IH) ) / 2.  )&
     & / (  LOG(ZP(JOBS)) - LOG(8000._JPRB) )  
  ELSE
    SATHDR%DATA(JOBS,SATHDR%TOP_MEAN_T_AT_SATOB) = ZRESULT(JOBS,2,1)
  ENDIF
ENDDO
WHERE(LLPMISSING(:)) 
  SATHDR%DATA(:,SATHDR%TOP_MEAN_T_AT_SATOB) = RMDI
ENDWHERE

!   2.6 Temperature difference "-zdeltap Pa"-"+zdeltap Pa" [K / (2*zdeltap)] 
IMXCOUNT = 2
ICOUNT = 2
ZPRES(:,1) = ZP(:) + ZDELTAP
ZPRES(:,2) = ZP(:) - ZDELTAP
WHERE ( ZPRES(:,1) > YDGP5%PRESF(:,YDGP5%NFLEVG,IH) ) 
  ZPRES(:,1) = YDGP5%PRESF(:,YDGP5%NFLEVG,IH)
ENDWHERE
WHERE ( ZPRES(:,2) < 5000.0_JPRB ) ZPRES(:,2) = 5000.0_JPRB
CALL PPNEW(YDGP5,ZPRES,ICOUNT,ZRESULT,CDPAR='T') 
SATHDR%DATA(:,SATHDR%DT_BY_DP_AT_SATOB) =     &
 & ZRESULT(:,2,1) - ZRESULT(:,1,1)  
DEALLOCATE(ZRESULT)
WHERE(LLPMISSING(:)) 
  SATHDR%DATA(:,SATHDR%DT_BY_DP_AT_SATOB) = RMDI
ENDWHERE

!   2.7 Speed difference "-zdeltap Pa"-"+zdeltap Pa" [m/s / (2*zdeltap)] 
IMXCOUNT = 2
ICOUNT = 2
ALLOCATE(ZRESULT(YDGP5%NDLEN,IMXCOUNT,2))
CALL PPNEW(YDGP5,ZPRES,ICOUNT,ZRESULT,CDPAR='U')  
SATHDR%DATA(:,SATHDR%SHEAR_AT_SATOB) =     &
 & SQRT(ZRESULT(:,2,1)*ZRESULT(:,2,1)   &
 & + ZRESULT(:,2,2)*ZRESULT(:,2,2))  &
 & - SQRT(ZRESULT(:,1,1)*ZRESULT(:,1,1)   &
 & + ZRESULT(:,1,2)*ZRESULT(:,1,2))  
DEALLOCATE(ZPRES,ZRESULT)
WHERE(LLPMISSING(:))
  SATHDR%DATA(:,SATHDR%SHEAR_AT_SATOB) = RMDI
ENDWHERE


!   2.9 Best fit pressure [Pa]
DO JOBS = 1, YDGP5%NDLEN

  ! Calculate profile of vector difference

  ZVDF5(JOBS,:) = SQRT(   (PU(JOBS) - YDGP5%UF(JOBS,1:YDGP5%NFLEVG,IH))**2&
   & + (PV(JOBS) - YDGP5%VF(JOBS,1:YDGP5%NFLEVG,IH))**2)    

  ! Mask of all local minima with a vector difference of less than 4 m/s

  LLMIN_MASK = ZVDF5(JOBS,2:YDGP5%NFLEVG-1) - ZVDF5(JOBS,3:YDGP5%NFLEVG) <= 0.0_JPRB&
     & .AND. ZVDF5(JOBS,1:YDGP5%NFLEVG-2) - ZVDF5(JOBS,2:YDGP5%NFLEVG-1) >= 0.0_JPRB&
     & .AND. YDGP5%PRESF(JOBS,2:YDGP5%NFLEVG-1,IH) >= 10000.0_JPRB&
     & .AND. ZVDF5(JOBS,2:YDGP5%NFLEVG-1) <= 4.0_JPRB
  LLMIN_MASK(YDGP5%NFLEVG-2) = ZVDF5(JOBS,YDGP5%NFLEVG-1) < ZVDF5(JOBS,YDGP5%NFLEVG-2)&
     & .AND. ZVDF5(JOBS,YDGP5%NFLEVG-2) <= 4.0_JPRB

  ! Of the above minima, select the one closest to the originally assigned
  ! pressure that also looks like a deep minimum

  IF(ANY(LLMIN_MASK)) THEN
    DO
      IBEST(JOBS:JOBS) = MINLOC(ABS(YDGP5%PRESF(JOBS,2:YDGP5%NFLEVG-1,IH) - ZP(JOBS)),&
        & MASK = LLMIN_MASK) + 1            ! "+1" because of "2:yrdimv%YDGP5%NFLEVG-1"  

      IF(MINVAL(ZVDF5(JOBS,:), DIM = 1, MASK = ABS(YDGP5%PRESF(JOBS,:,IH)&
          &  - YDGP5%PRESF(JOBS,IBEST(JOBS),IH)) >= 10000.0_JPRB) &
          &  < ZVDF5(JOBS,IBEST(JOBS)) + 2.0_JPRB) THEN
        LLMIN_MASK(IBEST(JOBS) - 1) = .FALSE.
        IBEST(JOBS) = -1
        IF(.NOT.ANY(LLMIN_MASK)) THEN
          SATHDR%DATA(JOBS,SATHDR%P_BEST_AT_SATOB) = -2.0_JPRB
          EXIT
        ENDIF
      ELSE
        EXIT
      ENDIF
    ENDDO

    IF(IBEST(JOBS) > 0)THEN

      ! Determine best fit through parabolic fit (see notes 31 Oct 2000)
      ZX1 = YDGP5%PRESF(JOBS,IBEST(JOBS)-1,IH)
      ZX2 = YDGP5%PRESF(JOBS,IBEST(JOBS),IH)
      ZX3 = YDGP5%PRESF(JOBS,IBEST(JOBS)+1,IH)
      ZY1 = ZVDF5(JOBS,IBEST(JOBS)-1)
      ZY2 = ZVDF5(JOBS,IBEST(JOBS))
      ZY3 = ZVDF5(JOBS,IBEST(JOBS)+1)
      IF(ZY2 < ZY1 .AND. ZY2 < ZY3 .AND. ZY1 /= ZY3)THEN
        SATHDR%DATA(JOBS,SATHDR%P_BEST_AT_SATOB) =                &
         & (   (ZX1*ZX1 - ZX3*ZX3) * (ZY1 - ZY2)   &
         & - (ZX1*ZX1 - ZX2*ZX2) * (ZY1 - ZY3) ) &
         & / (2. * (   (ZX2 - ZX1) * (ZY1 - ZY3)     &
         & - (ZX3 - ZX1) * (ZY1 - ZY2) ) )  
      ELSEIF(ZY1 == ZY2)THEN
        SATHDR%DATA(JOBS,SATHDR%P_BEST_AT_SATOB) = (ZX1 + ZX2)/2.
      ELSEIF(ZY1 == ZY3)THEN
        SATHDR%DATA(JOBS,SATHDR%P_BEST_AT_SATOB) = (ZX1 + ZX3)/2.
      ELSEIF(ZY2 == ZY3)THEN
        SATHDR%DATA(JOBS,SATHDR%P_BEST_AT_SATOB) = (ZX2 + ZX3)/2.
      ELSE
        IF(ZY1 > ZY3)THEN
          SATHDR%DATA(JOBS,SATHDR%P_BEST_AT_SATOB) = ZX3
        ELSE
          SATHDR%DATA(JOBS,SATHDR%P_BEST_AT_SATOB) = ZX1
        ENDIF
      ENDIF
    ENDIF
  ELSE
    SATHDR%DATA(JOBS,SATHDR%P_BEST_AT_SATOB) = -1.0_JPRB
  ENDIF
ENDDO
WHERE(LLPMISSING(:)) 
  SATHDR%DATA(:,SATHDR%P_BEST_AT_SATOB) = RMDI
ENDWHERE

!   2.10 Best fit u & v [m/s]
IMXCOUNT = 1
ICOUNT = 1
ALLOCATE(ZPRES(YDGP5%NDLEN,IMXCOUNT))
ZPRES(:,1) = SATHDR%DATA(:,SATHDR%P_BEST_AT_SATOB)
WHERE(     SATHDR%DATA(:,SATHDR%P_BEST_AT_SATOB) == RMDI &
 &    .OR. SATHDR%DATA(:,SATHDR%P_BEST_AT_SATOB) <= 0.0_JPRB) 
  ZPRES(:,1) = 50000.0_JPRB    ! Result ignored anyway
ENDWHERE
ALLOCATE(ZRESULT(YDGP5%NDLEN,1,2))
CALL PPNEW(YDGP5,ZPRES,ICOUNT,ZRESULT,CDPAR='U')  
WHERE(     SATHDR%DATA(:,SATHDR%P_BEST_AT_SATOB) == RMDI &
 &    .OR. SATHDR%DATA(:,SATHDR%P_BEST_AT_SATOB) <= 0.0_JPRB)
  SATHDR%DATA(:,SATHDR%U_BEST_AT_SATOB) = RMDI
  SATHDR%DATA(:,SATHDR%V_BEST_AT_SATOB) = RMDI
ELSEWHERE
  SATHDR%DATA(:,SATHDR%U_BEST_AT_SATOB) = ZRESULT(:,1,1)
  SATHDR%DATA(:,SATHDR%V_BEST_AT_SATOB) = ZRESULT(:,1,2)
ENDWHERE
WHERE(LLPMISSING(:)) 
  SATHDR%DATA(:,SATHDR%U_BEST_AT_SATOB) = RMDI
  SATHDR%DATA(:,SATHDR%V_BEST_AT_SATOB) = RMDI
ENDWHERE

DEALLOCATE(ZPRES,ZRESULT)

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AMV_GET_PREDS',1,ZHOOK_HANDLE)


END SUBROUTINE AMV_GET_PREDS
