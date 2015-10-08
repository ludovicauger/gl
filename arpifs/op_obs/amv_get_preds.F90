SUBROUTINE AMV_GET_PREDS(YDDIMV,ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, &
                       & KDLEN,KLEN,KOBSTYPE, POROG,&
                       & PRESH5,PRESF5,PXP5,PXPD5,PUF5,PVF5,PTF5,PQF5,PO3F5,PCLWF5,PCIWF5,PCCF5,&
 & PTSTAR5,PT05,PLNPR5,PALPH5,PLAT,PLON,PU,PV,PDP)

!**** *AMV_GET_PREDS - Calculate predictors for AMV/SATOBs 
!                      pressure reassignment

!  Niels Bormann        ECMWF   22/06/2001
!  J. Hague: 21-Mar-2011 YDGOM Derived type added

!  Routine to calculate a suite of predictors for AMV height reassignment.
!  The predictors are derived from first guess information and other
!  observational data. 

!**   INTERFACE/ARGUMENTS:
!     --------------------
!     kdlen     = First dimension: Max number of observations, this set
!     klen      = Actual number of obs, this set
!     kobstype  = Observation type
!     porog     = Orography at obs points [m]
!     presh5    = Model half level pressure at obs points [Pa]
!     presf5    = Model full level pressure at obs points [Pa]
!     pxp5, pxpd5 = Intermediate variables 
!     puf5,pvf5 = Model u,v-wind component profiles at obs points [m/s]
!     ptf5      = Model temperature profiles at obs points [K]
!     pqf5      = Model moisture profiles at obs points [kg/kg]
!     po3f5     = Model ozone profiles at obs points
!     pclwf5    = Model cloud liquid water profiles at obs points [kg/kg]
!     pciwf5    = Model cloud ice water profiles at obs points [kg/kg]
!     pccf5     = Model cloud fraction profiles at obs points [1]
!     ptstar5   = Surface temperature [K]
!     pt05      = Surface temperature [K]
!     plnpr5    = LOG. of the ratio of pressure 
!     palph5    = Coefficients of the hydrostatics 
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

!----------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMANCS  , ONLY : RMDI
USE YOMLUN   , ONLY : NULOUT, NULERR
USE YOMDIMF  , ONLY : YRDIMF
USE ODB_INTERFACE, ONLY: AVIEW
USE YOMCST   , ONLY : RG, RPI

!----------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
TYPE(AVIEW), INTENT(INOUT)       :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN ! Number of obs
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN ! Number of obs in set
INTEGER(KIND=JPIM),INTENT(IN)    :: KOBSTYPE ! Observation type
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROG(KDLEN) ! Orography
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESH5(KDLEN,0:YDDIMV%NFLEVG) ! Model half level pressure [Pa]
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESF5(KDLEN,YDDIMV%NFLEVG) ! Model full level pressure [Pa]
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXP5(KDLEN,0:YDDIMV%NFLEVG,YRDIMF%NPPM) ! Intermediate values
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXPD5(KDLEN,0:YDDIMV%NFLEVG,YRDIMF%NPPM) ! Intermediate values
REAL(KIND=JPRB)   ,INTENT(IN) :: PUF5(KDLEN,0:YDDIMV%NFLEVG) ! Model U [m/s]
REAL(KIND=JPRB)   ,INTENT(IN) :: PVF5(KDLEN,0:YDDIMV%NFLEVG) ! Model V [m/s]
REAL(KIND=JPRB)   ,INTENT(IN) :: PTF5(KDLEN,0:YDDIMV%NFLEVG) ! Model temperature [K]
REAL(KIND=JPRB)   ,INTENT(IN) :: PQF5(KDLEN,0:YDDIMV%NFLEVG) ! Model humidity [kg/kg]
REAL(KIND=JPRB)   ,INTENT(IN) :: PO3F5(KDLEN,0:YDDIMV%NFLEVG) ! Model ozone
REAL(KIND=JPRB)   ,INTENT(IN) :: PCLWF5(KDLEN,0:YDDIMV%NFLEVG) ! Cloud liquid water
REAL(KIND=JPRB)   ,INTENT(IN) :: PCIWF5(KDLEN,0:YDDIMV%NFLEVG) ! Cloud ice 
REAL(KIND=JPRB)   ,INTENT(IN) :: PCCF5(KDLEN,0:YDDIMV%NFLEVG) ! Cloud cover
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSTAR5(KDLEN) ! T*
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT05(KDLEN) ! T0
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPR5(KDLEN,YDDIMV%NFLEVG) ! Log of the ratio of pressure
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALPH5(KDLEN,YDDIMV%NFLEVG) ! Coefficients of the hydrostatics
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT(KDLEN) ! Latitude of profile/obs
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLON(KDLEN) ! Longitude of profile/obs
REAL(KIND=JPRB)   ,INTENT(IN)    :: PU(KDLEN) ! U of AMV/SATOB
REAL(KIND=JPRB)   ,INTENT(IN)    :: PV(KDLEN) ! V of AMV/SATOB
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDP(KDLEN) ! Assigned pressure of obs [Pa]

!----------------------------------------------------------------------

REAL(KIND=JPRB), PARAMETER                     :: ZDELTAP = 5000._JPRB  ! [Pa]

!REAL(KIND=JPRB), DIMENSION(kdlen)              :: za, zb    ! Used for zenith angle 
REAL(KIND=JPRB), DIMENSION(KDLEN)              :: ZFF, ZDD  ! Speed/direction of AMV
REAL(KIND=JPRB), DIMENSION(KDLEN)              :: ZP        ! Pressure [Pa] of AMV
REAL(KIND=JPRB), DIMENSION(KDLEN,YDDIMV%NFLEVG)       :: ZVDF5     ! Vector difference (AMV-FG)
REAL(KIND=JPRB), DIMENSION(KDLEN,0:YDDIMV%NFLEVG)     :: ZFFF5,ZDDF5 ! FG speed /dir
REAL(KIND=JPRB), ALLOCATABLE, DIMENSION(:,:)   :: ZPRES
REAL(KIND=JPRB), ALLOCATABLE, DIMENSION(:,:,:) :: ZRESULT
REAL(KIND=JPRB)                                :: ZX1, ZX2, ZX3, ZY1, ZY2, ZY3
INTEGER(KIND=JPIM), DIMENSION(KDLEN)           :: IABOVE
INTEGER(KIND=JPIM), DIMENSION(KDLEN)           :: IBEST
INTEGER(KIND=JPIM), DIMENSION(KDLEN)           :: I80
INTEGER(KIND=JPIM), DIMENSION(KDLEN)           :: ICOUNT
INTEGER(KIND=JPIM)                             :: IMXCOUNT

INTEGER(KIND=JPIM)                             :: JOBS

LOGICAL, DIMENSION(YDDIMV%NFLEVG-2)          :: LLMIN_MASK
LOGICAL, DIMENSION(KDLEN)                    :: LLPMISSING
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!----------------------------------------------------------------------

#include "ppobsa.intfb.h"


!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AMV_GET_PREDS',0,ZHOOK_HANDLE)
!----------------------------------------------------------------------

!====================================================

!*  1   Preparation
!       --------------------

!   1.1 Calculate speed and direction for obs and model

ZFF(1:KLEN) = SQRT( PU(1:KLEN)**2 + PV(1:KLEN)**2)
WHERE(PU(1:KLEN) == 0.0_JPRB)
  ZDD(1:KLEN) = RPI/2._JPRB + SIGN(1._JPRB,PV(1:KLEN))*RPI/2._JPRB
ELSEWHERE
  ZDD(1:KLEN) = RPI - ATAN(PV(1:KLEN)/PU(1:KLEN))    &
   & + SIGN(1._JPRB,PU(1:KLEN))*RPI/2._JPRB  
ENDWHERE
ZDD(1:KLEN) = ZDD(1:KLEN) * 180._JPRB / RPI

ZFFF5(1:KLEN,1:YDDIMV%NFLEVG)=SQRT(PUF5(1:KLEN,1:YDDIMV%NFLEVG)**2+PVF5(1:KLEN,1:YDDIMV%NFLEVG)**2)
WHERE(PUF5(1:KLEN,1:YDDIMV%NFLEVG) == 0.0_JPRB)
  ZDDF5(1:KLEN,1:YDDIMV%NFLEVG) = RPI/2._JPRB +&
   & SIGN(1._JPRB,PVF5(1:KLEN,1:YDDIMV%NFLEVG))*RPI/2._JPRB  
ELSEWHERE
  ZDDF5(1:KLEN,1:YDDIMV%NFLEVG) = RPI -&
   & ATAN(PVF5(1:KLEN,1:YDDIMV%NFLEVG)/PUF5(1:KLEN,1:YDDIMV%NFLEVG))&
   & + SIGN(1._JPRB,PUF5(1:KLEN,1:YDDIMV%NFLEVG))*RPI/2._JPRB  
ENDWHERE
ZDDF5(1:KLEN,1:YDDIMV%NFLEVG) = ZDDF5(1:KLEN,1:YDDIMV%NFLEVG) * 180._JPRB / RPI

!  1.2 Check that values are reasonable

IF(ANY(ZDD(1:KLEN) > 370.0_JPRB .OR. ZDD(1:KLEN) < -370.0_JPRB))THEN
  WRITE(NULOUT,*) 'WARNING amv_get_preds: some zdd unreasonable.'
ENDIF
IF(ANY(ZFF(1:KLEN) > 200._JPRB .OR. ZFF(1:KLEN) < 0._JPRB))THEN
  WRITE(NULOUT,*) 'WARNING amv_get_preds: some zff unreasonable.'
ENDIF
IF(ANY(ZDDF5(1:KLEN,1:YDDIMV%NFLEVG) > 370._JPRB&
   & .OR. ZDDF5(1:KLEN,1:YDDIMV%NFLEVG) < -370._JPRB))THEN  
  WRITE(NULOUT,*) 'WARNING amv_get_preds: some zddf5 unreasonable.'
ENDIF
IF(ANY(ZFFF5(1:KLEN,1:YDDIMV%NFLEVG) > 200._JPRB&
   & .OR. ZFFF5(1:KLEN,1:YDDIMV%NFLEVG) < 0._JPRB))THEN  
  WRITE(NULOUT,*) 'WARNING amv_get_preds: some zfff5 unreasonable.'
ENDIF
IF(ANY(PDP(1:KLEN) < 10000._JPRB .OR. PDP(1:KLEN) > 110000._JPRB))THEN
  WRITE(NULERR,*) 'WARNING amv_get_preds: some pdp unreasonable.'
ENDIF

! 1.3 Avoid missing pressure levels
LLPMISSING = .FALSE.
WHERE(PDP(1:KLEN) == RMDI) 
  LLPMISSING(1:KLEN) = .TRUE.
ENDWHERE
ZP(1:KLEN) = PDP(1:KLEN)
WHERE(LLPMISSING(1:KLEN)) 
  ZP(1:KLEN) = 50000.0_JPRB
ENDWHERE

!*  2   Calculate predictors
!       --------------------

!   2.1 Local temperature [K]
IMXCOUNT = 1
ICOUNT = 1
ALLOCATE(ZPRES(KDLEN,IMXCOUNT))
ZPRES(1:KLEN,1) = ZP(1:KLEN)
ALLOCATE(ZRESULT(KDLEN,1,1))
CALL PPOBSA(KDLEN,KLEN,IMXCOUNT,'T',KOBSTYPE,ICOUNT,YDDIMV%NFLEVG,YRDIMF%NPPM,ZPRES,POROG,&
 & PRESH5,PRESF5,PXP5,PXPD5,PUF5,PVF5,PTF5,PQF5,PO3F5,&
 & PCLWF5,PCIWF5,PCCF5,PTSTAR5,PT05,PLNPR5,PALPH5,&
 & 1,ZRESULT)  
SATHDR%DATA(1:KLEN,SATHDR%T_AT_SATOB) = ZRESULT(1:KLEN,1,1)
WHERE(LLPMISSING(1:KLEN)) 
  SATHDR%DATA(1:KLEN,SATHDR%T_AT_SATOB) = RMDI
ENDWHERE

IF(ANY(SATHDR%DATA(1:KLEN,SATHDR%T_AT_SATOB) >  1000._JPRB &
   & .OR. SATHDR%DATA(1:KLEN,SATHDR%T_AT_SATOB) < -1000._JPRB))THEN  
  WRITE(NULOUT,*) 'WARNING amv_get_preds: some t unreasonable.'
ENDIF

!   2.2 Temperature at 200 hPa [K]          
ZPRES(1:KLEN,1) = 20000._JPRB
CALL PPOBSA(KDLEN,KLEN,IMXCOUNT,'T',KOBSTYPE,ICOUNT,YDDIMV%NFLEVG,YRDIMF%NPPM,&
 & ZPRES,POROG,&
 & PRESH5,PRESF5,PXP5,PXPD5,PUF5,PVF5,PTF5,PQF5,PO3F5,&
 & PCLWF5,PCIWF5,PCCF5,PTSTAR5,PT05,PLNPR5,PALPH5,&
 & 1,ZRESULT)  
SATHDR%DATA(1:KLEN,SATHDR%T200_AT_SATOB) = ZRESULT(1:KLEN,1,1)
WHERE(LLPMISSING(1:KLEN)) 
  SATHDR%DATA(1:KLEN,SATHDR%T200_AT_SATOB) = RMDI
ENDWHERE

!   2.3 Temperature at 500 hPa [K]                          
ZPRES(1:KLEN,1) = 50000._JPRB
CALL PPOBSA(KDLEN,KLEN,IMXCOUNT,'T',KOBSTYPE,ICOUNT,YDDIMV%NFLEVG,YRDIMF%NPPM,&
 & ZPRES,POROG,&
 & PRESH5,PRESF5,PXP5,PXPD5,PUF5,PVF5,PTF5,PQF5,PO3F5,&
 & PCLWF5,PCIWF5,PCCF5,PTSTAR5,PT05,PLNPR5,PALPH5,&
 & 1,ZRESULT)  
SATHDR%DATA(1:KLEN,SATHDR%T500_AT_SATOB) = ZRESULT(1:KLEN,1,1) 
WHERE(LLPMISSING(1:KLEN)) 
  SATHDR%DATA(1:KLEN,SATHDR%T500_AT_SATOB) = RMDI
ENDWHERE

!   2.4 Integrated water vapour above p (currently not SI units)   
ZPRES(1:KLEN,1) = ZP(1:KLEN)
CALL PPOBSA(KDLEN,KLEN,IMXCOUNT,'Q',KOBSTYPE,ICOUNT,YDDIMV%NFLEVG,YRDIMF%NPPM,&
 & ZPRES,POROG,&
 & PRESH5,PRESF5,PXP5,PXPD5,PUF5,PVF5,PTF5,PQF5,PO3F5,&
 & PCLWF5,PCIWF5,PCCF5,PTSTAR5,PT05,PLNPR5,PALPH5,&
 & 1,ZRESULT)  
DO JOBS = 1, KLEN
  IABOVE(JOBS:JOBS) = MAXLOC(PRESF5(JOBS,1:YDDIMV%NFLEVG-1),&
   & MASK = PRESF5(JOBS,1:YDDIMV%NFLEVG-1) <= ZP(JOBS)&
   & .AND. PRESF5(JOBS,1:YDDIMV%NFLEVG-1) >= PRESF5(JOBS,2))  
  IF(IABOVE(JOBS) >= 2)THEN
    SATHDR%DATA(JOBS,SATHDR%TOP_WV_AT_SATOB) = SUM(      &
     & (PRESF5(JOBS,2:IABOVE(JOBS)) - PRESF5(JOBS,1:IABOVE(JOBS)-1))&
     & * (PQF5(JOBS,2:IABOVE(JOBS)) + PQF5(  JOBS,1:IABOVE(JOBS)-1)) )&
     & / (0.2_JPRB * RG)                               &
     & + (ZP(JOBS) - PRESF5(JOBS,IABOVE(JOBS)))       &
     & * ( ZRESULT(JOBS,1,1) + PQF5(  JOBS,IABOVE(JOBS))) &
     & / (0.2_JPRB * RG)                                
  ELSE
    SATHDR%DATA(JOBS,SATHDR%TOP_WV_AT_SATOB) = 0.0_JPRB
  ENDIF 
ENDDO
DEALLOCATE(ZPRES,ZRESULT)
WHERE(LLPMISSING(1:KLEN))
   SATHDR%DATA(1:KLEN,SATHDR%TOP_WV_AT_SATOB) = RMDI
ENDWHERE

!   2.5 Mean T [K] between 80 hPa and p    
IMXCOUNT = 2
ICOUNT = 2
ALLOCATE(ZPRES(KDLEN,IMXCOUNT))
ZPRES(1:KLEN,1) = ZP(1:KLEN) 
ZPRES(1:KLEN,2) = 8000._JPRB
ALLOCATE(ZRESULT(KDLEN,IMXCOUNT,1))
CALL PPOBSA(KDLEN,KLEN,IMXCOUNT,'T',KOBSTYPE,ICOUNT,YDDIMV%NFLEVG,YRDIMF%NPPM,&
 & ZPRES,POROG,&
 & PRESH5,PRESF5,PXP5,PXPD5,PUF5,PVF5,PTF5,PQF5,PO3F5,&
 & PCLWF5,PCIWF5,PCCF5,PTSTAR5,PT05,PLNPR5,PALPH5,&
 & 1,ZRESULT)  
DO JOBS = 1, KLEN
  I80(JOBS:JOBS) = MINLOC(PRESF5(JOBS,:),    &
   & MASK = PRESF5(JOBS,:) >= 8000._JPRB)  
  IF(IABOVE(JOBS) >= I80(JOBS))THEN
    SATHDR%DATA(JOBS,SATHDR%TOP_MEAN_T_AT_SATOB) = ( SUM(            &
     & (  LOG(PRESF5(JOBS,I80(JOBS)+1:IABOVE(JOBS)  ))         &
     & - LOG(PRESF5(JOBS,I80(JOBS)  :IABOVE(JOBS)-1)) )       &
     & * (      PTF5(  JOBS,I80(JOBS)+1:IABOVE(JOBS)  )          &
     & +     PTF5(  JOBS,I80(JOBS)  :IABOVE(JOBS)-1)  ) / 2. )&
     & +   (  LOG(PRESF5(JOBS,I80(JOBS))) - LOG(8000._JPRB))       &
     & * (      PTF5(  JOBS,I80(JOBS))  + ZRESULT(JOBS,2,1)) / 2.&
     & +   (  LOG(ZP(JOBS)) - LOG(PRESF5(JOBS,IABOVE(JOBS))) )    &
     & * (  ZRESULT(JOBS,1,1) + PTF5(JOBS,IABOVE(JOBS)) ) / 2.  )&
     & / (  LOG(ZP(JOBS)) - LOG(8000._JPRB) )  
  ELSE
    SATHDR%DATA(JOBS,SATHDR%TOP_MEAN_T_AT_SATOB) = ZRESULT(JOBS,2,1)
  ENDIF
ENDDO
WHERE(LLPMISSING(1:KLEN)) 
  SATHDR%DATA(1:KLEN,SATHDR%TOP_MEAN_T_AT_SATOB) = RMDI
ENDWHERE

!   2.6 Temperature difference "-zdeltap Pa"-"+zdeltap Pa" [K / (2*zdeltap)] 
IMXCOUNT = 2
ICOUNT = 2
ZPRES(1:KLEN,1) = ZP(1:KLEN) + ZDELTAP
ZPRES(1:KLEN,2) = ZP(1:KLEN) - ZDELTAP
WHERE ( ZPRES(1:KLEN,1) > PRESF5(1:KLEN,YDDIMV%NFLEVG) ) 
  ZPRES(1:KLEN,1) = PRESF5(1:KLEN,YDDIMV%NFLEVG)
ENDWHERE
WHERE ( ZPRES(1:KLEN,2) < 5000.0_JPRB ) ZPRES(1:KLEN,2) = 5000.0_JPRB
CALL PPOBSA(KDLEN,KLEN,IMXCOUNT,'T',KOBSTYPE,ICOUNT,YDDIMV%NFLEVG,YRDIMF%NPPM,&
 & ZPRES,POROG,&
 & PRESH5,PRESF5,PXP5,PXPD5,PUF5,PVF5,PTF5,PQF5,PO3F5,&
 & PCLWF5,PCIWF5,PCCF5,PTSTAR5,PT05,PLNPR5,PALPH5,&
 & 1,ZRESULT)  
SATHDR%DATA(1:KLEN,SATHDR%DT_BY_DP_AT_SATOB) =     &
 & ZRESULT(1:KLEN,2,1) - ZRESULT(1:KLEN,1,1)  
DEALLOCATE(ZRESULT)
WHERE(LLPMISSING(1:KLEN)) 
  SATHDR%DATA(1:KLEN,SATHDR%DT_BY_DP_AT_SATOB) = RMDI
ENDWHERE

!   2.7 Speed difference "-zdeltap Pa"-"+zdeltap Pa" [m/s / (2*zdeltap)] 
IMXCOUNT = 2
ICOUNT = 2
ALLOCATE(ZRESULT(KDLEN,IMXCOUNT,2))
CALL PPOBSA(KDLEN,KLEN,IMXCOUNT,'U',KOBSTYPE,ICOUNT,YDDIMV%NFLEVG,YRDIMF%NPPM,&
 & ZPRES,POROG,&
 & PRESH5,PRESF5,PXP5,PXPD5,PUF5,PVF5,PTF5,PQF5,PO3F5,&
 & PCLWF5,PCIWF5,PCCF5,PTSTAR5,PT05,PLNPR5,PALPH5,&
 & 2,ZRESULT)  
SATHDR%DATA(1:KLEN,SATHDR%SHEAR_AT_SATOB) =     &
 & SQRT(ZRESULT(1:KLEN,2,1)*ZRESULT(1:KLEN,2,1)   &
 & + ZRESULT(1:KLEN,2,2)*ZRESULT(1:KLEN,2,2))  &
 & - SQRT(ZRESULT(1:KLEN,1,1)*ZRESULT(1:KLEN,1,1)   &
 & + ZRESULT(1:KLEN,1,2)*ZRESULT(1:KLEN,1,2))  
DEALLOCATE(ZPRES,ZRESULT)
WHERE(LLPMISSING(1:KLEN))
  SATHDR%DATA(1:KLEN,SATHDR%SHEAR_AT_SATOB) = RMDI
ENDWHERE


!   2.9 Best fit pressure [Pa]
DO JOBS = 1, KLEN

  ! Calculate profile of vector difference

  ZVDF5(JOBS,:) = SQRT(   (PU(JOBS) - PUF5(JOBS,1:YDDIMV%NFLEVG))**2&
   & + (PV(JOBS) - PVF5(JOBS,1:YDDIMV%NFLEVG))**2)    

  ! Mask of all local minima with a vector difference of less than 4 m/s

  LLMIN_MASK = ZVDF5(JOBS,2:YDDIMV%NFLEVG-1) - ZVDF5(JOBS,3:YDDIMV%NFLEVG) <= 0.0_JPRB&
     & .AND. ZVDF5(JOBS,1:YDDIMV%NFLEVG-2) - ZVDF5(JOBS,2:YDDIMV%NFLEVG-1) >= 0.0_JPRB&
     & .AND. PRESF5(JOBS,2:YDDIMV%NFLEVG-1) >= 10000.0_JPRB&
     & .AND. ZVDF5(JOBS,2:YDDIMV%NFLEVG-1) <= 4.0_JPRB
  LLMIN_MASK(YDDIMV%NFLEVG-2) = ZVDF5(JOBS,YDDIMV%NFLEVG-1) < ZVDF5(JOBS,YDDIMV%NFLEVG-2)&
     & .AND. ZVDF5(JOBS,YDDIMV%NFLEVG-2) <= 4.0_JPRB

  ! Of the above minima, select the one closest to the originally assigned
  ! pressure that also looks like a deep minimum

  IF(ANY(LLMIN_MASK)) THEN
    DO
      IBEST(JOBS:JOBS) = MINLOC(ABS(PRESF5(JOBS,2:YDDIMV%NFLEVG-1) - ZP(JOBS)),&
        & MASK = LLMIN_MASK) + 1            ! "+1" because of "2:yrdimv%nflevg-1"  

      IF(MINVAL(ZVDF5(JOBS,:), DIM = 1, MASK = ABS(PRESF5(JOBS,:)&
          &  - PRESF5(JOBS,IBEST(JOBS))) >= 10000.0_JPRB) &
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
      ZX1 = PRESF5(JOBS,IBEST(JOBS)-1)
      ZX2 = PRESF5(JOBS,IBEST(JOBS))
      ZX3 = PRESF5(JOBS,IBEST(JOBS)+1)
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
WHERE(LLPMISSING(1:KLEN)) 
  SATHDR%DATA(1:KLEN,SATHDR%P_BEST_AT_SATOB) = RMDI
ENDWHERE

!   2.10 Best fit u & v [m/s]
IMXCOUNT = 1
ICOUNT = 1
ALLOCATE(ZPRES(KDLEN,IMXCOUNT))
ZPRES(1:KLEN,1) = SATHDR%DATA(1:KLEN,SATHDR%P_BEST_AT_SATOB)
WHERE(     SATHDR%DATA(1:KLEN,SATHDR%P_BEST_AT_SATOB) == RMDI &
 &    .OR. SATHDR%DATA(1:KLEN,SATHDR%P_BEST_AT_SATOB) <= 0.0_JPRB) 
  ZPRES(1:KLEN,1) = 50000.0_JPRB    ! Result ignored anyway
ENDWHERE
ALLOCATE(ZRESULT(KDLEN,1,2))
CALL PPOBSA(KDLEN,KLEN,IMXCOUNT,'U',KOBSTYPE,ICOUNT,YDDIMV%NFLEVG,YRDIMF%NPPM,&
 & ZPRES,POROG,&
 & PRESH5,PRESF5,PXP5,PXPD5,PUF5,PVF5,PTF5,PQF5,PO3F5,&
 & PCLWF5,PCIWF5,PCCF5,PTSTAR5,PT05,PLNPR5,PALPH5,&
 & 2,ZRESULT)  
WHERE(     SATHDR%DATA(1:KLEN,SATHDR%P_BEST_AT_SATOB) == RMDI &
 &    .OR. SATHDR%DATA(1:KLEN,SATHDR%P_BEST_AT_SATOB) <= 0.0_JPRB)
  SATHDR%DATA(1:KLEN,SATHDR%U_BEST_AT_SATOB) = RMDI
  SATHDR%DATA(1:KLEN,SATHDR%V_BEST_AT_SATOB) = RMDI
ELSEWHERE
  SATHDR%DATA(1:KLEN,SATHDR%U_BEST_AT_SATOB) = ZRESULT(1:KLEN,1,1)
  SATHDR%DATA(1:KLEN,SATHDR%V_BEST_AT_SATOB) = ZRESULT(1:KLEN,1,2)
ENDWHERE
WHERE(LLPMISSING(1:KLEN)) 
  SATHDR%DATA(1:KLEN,SATHDR%U_BEST_AT_SATOB) = RMDI
  SATHDR%DATA(1:KLEN,SATHDR%V_BEST_AT_SATOB) = RMDI
ENDWHERE

!   2.11 Store old values before reassignment
!SATHDR%DATA(1:klen,!SATHDR%P_OLD_AT_SATOB) = zp(1:klen)
!zpres(1:klen,1) = zp(1:klen)
!CALL ppobsa(kdlen,klen,imxcount,'U',kobstype,icount,yrdimv%nflevg,yrdimf%nppm, &
! & zpres,porog,&
! & presh5,presf5,pxp5,pxpd5,puf5,pvf5,ptf5,pqf5,po3f5,&
! & pclwf5,pciwf5,pccf5,ptstar5,pt05,plnpr5,palph5,&
! & 2,zresult)  
!SATHDR%DATA(1:klen,!SATHDR%U_OLD_AT_SATOB) = zresult(1:klen,1,1)
!SATHDR%DATA(1:klen,!SATHDR%V_OLD_AT_SATOB) = zresult(1:klen,1,2)
DEALLOCATE(ZPRES,ZRESULT)

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AMV_GET_PREDS',1,ZHOOK_HANDLE)


END SUBROUTINE AMV_GET_PREDS
