 SUBROUTINE GPSRO_OP(YDDIMV,ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, &
                   & KDLEN,KDBDY,K_IMXCOUNT,KLEN,K_IVNMRQ,PRESF5,&
                   & P_TF5,P_QF5,P_GEOPF5,P_ZXPP,&
                   & P_ZXPP_N,P_ZXPP_DNDZ,P_ZXPP_D2NDZ2,P_ZXPP_T,K_LEVM,&
                  & LD_QC_DNDZ,LD_QC_D2NDZ2)

!**** *gpsro_op* - Operator routine for gps radio occultation observations.

!     S. Healy             ECMWF          2004/10/26
!     Based on a EUMETSAT GRAS-SAF routine that was Dr'd automatically by the CY27 merge.  

!     PURPOSE
!     -------
!     It simulates GPSRO bending angles with a 1D operator :

!**   INTERFACE
!     ---------

!    CALL gpsro_op(kdlen,kdbdy,K_IMXCOUNT,klen,K_IVNMRQ,presf5,P_TF5,P_QF5, &
!  & P_GEOPF5,P_ZXPP, P_ZXPP_N=P_ZXPP_N, P_ZXPP_DNDZ=P_ZXPP_DNDZ, &
!  & P_ZXPP_D2NDZ2=P_ZXPP_D2NDZ2, P_ZXPP_T=P_ZXPP_T, K_LEVM=K_LEVM, &
!  & LD_QC_DNDZ=LD_QC_DNDZ, LD_QC_D2NDZ2=LD_QC_D2NDZ2)
!     WHERE KDLEN      = First dimension: Max number of observations, this set (INPUT)
!           KDBDY      = Second dimension: Max number of bodies, this set (INPUT)
!           K_IMXCOUNT = Maximum number of bending angles per body (INPUT)
!           klen       = Number of bodies (number of bending angle profiles) (INPUT)
!           K_IVNMRQ   = Identifier of variable type (INPUT)
!           presf5     = Pressure on full levels (INPUT)
!           P_TF5      = Temperature on full levels (INPUT)
!           P_QF5      = Specific humidity on full levels (INPUT)
!           P_GEOPF5   = Geopotential on full levels (INPUT)
!           P_ZXPP     = Bending angle values (OUTPUT)  
!           P_ZXPP_N   = OPTIONAL Refractivity (OUTPUT)
!           P_ZXPP_DNDZ= OPTIONAL Vertical refractivity gradient (OUTPUT)
!           P_ZXPP_D2NDZ2= OPTIONAL 2nd order derivative of refract. (OUTPUT)
!           P_ZXPP_T   = OPTIONAL Temperature (OUTPUT)
!           K_LEVM     = OPTIONAL Number of the model level where lies the obs (OUTPUT)
!           LD_QC_DNDZ  = OPTIONAL False for suspicious dN/dz from model (OUTPUT)
!           LD_QC_D2NDZ2= OPTIONAL False for suspicious d2N/dz2 from model (OUTPUT)

!     gpsro_op is called from HOP

!**   METHOD
!     ------
!     1) Extract the impact parameter values from ROBODY%DATA
!     2) Copy the temperature, humidity and pressure data into temporary arrays
!     3) Calculate the refractivity on the model (full) levels
!     4) Calculate the "nr" product on full levels
!     5) Evaluate the bending angles    


!**   EXTERNALS
!     ---------
!        gpscalc_refrac - Calculate the refractivity on model (full) levels
!        gpscalc_nr     - Calculate the refractive index - radius product on full levels
!        gpscalc_alpha  - Calculate the bending angles

!**   MODIFICATIONS
!     -------------
!     Sean Healy      2004/10/26 : Original
!     Paul Poli       2006/09/12 : Added optional outputs: refractivity, 
!                                  vertical gradient of refractivity, and
!                                  number of the model level where lies the obs
!     Paul Poli       2007/03/09 : Added quality indicators based on background
!     Paul Poli       2007/03/14 : Added temperature output
!     Sean Healy      2009/03/03 : Introduced compressibility
!     Sean Healy      2013/03/04 : check RoC + Undul value
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     -------------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMANCS  , ONLY : RDEGREES, RMDI
USE YOMVNMB  , ONLY : NVNUMB
USE YOMCST   , ONLY : RG
USE VARNO_MODULE, ONLY : VARNO
USE ODB_INTERFACE, ONLY: AVIEW
USE YOMLIMB,  ONLY : ROC_MAX, ROC_MIN, RUNDUL_MAX

IMPLICIT NONE

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
TYPE(AVIEW), INTENT(INOUT)       :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDBDY 
INTEGER(KIND=JPIM),INTENT(IN)    :: K_IMXCOUNT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: K_IVNMRQ(KDLEN,KDBDY) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESF5(KDLEN,YDDIMV%NFLEVG) ! pressure on **full levels**
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_TF5(KDLEN,0:YDDIMV%NFLEVG) ! Z_TEMP. values     "
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_QF5(KDLEN,0:YDDIMV%NFLEVG) ! spec.humid values "
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_GEOPF5(KDLEN,YDDIMV%NFLEVG) ! geopotential heights "
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_ZXPP(KDLEN,K_IMXCOUNT) ! bending angles          
REAL(KIND=JPRB)   ,INTENT(OUT), OPTIONAL :: P_ZXPP_N(KDLEN,K_IMXCOUNT) ! refractivity
REAL(KIND=JPRB)   ,INTENT(OUT), OPTIONAL :: P_ZXPP_DNDZ(KDLEN,K_IMXCOUNT) ! vertical refractivity gradient
REAL(KIND=JPRB)   ,INTENT(OUT), OPTIONAL :: P_ZXPP_D2NDZ2(KDLEN,K_IMXCOUNT) ! 2nd order refractivity vertical gradient
REAL(KIND=JPRB)   ,INTENT(OUT), OPTIONAL :: P_ZXPP_T(KDLEN,K_IMXCOUNT) ! Temperature
INTEGER(KIND=JPIM),INTENT(OUT), OPTIONAL :: K_LEVM(KDLEN,K_IMXCOUNT) ! model level number
LOGICAL(KIND=JPIM),INTENT(OUT), OPTIONAL :: LD_QC_DNDZ(KDLEN,K_IMXCOUNT) ! quality control on dN/dz
LOGICAL(KIND=JPIM),INTENT(OUT), OPTIONAL :: LD_QC_D2NDZ2(KDLEN,K_IMXCOUNT) ! quality control on d2N/dz2

! local variables           
           
INTEGER(KIND=JPIM) :: I,J,I_K,I_L,I_N,ILEVG,IBOT ! loops
REAL(KIND=JPRB) :: Z_LAT              ! latitude 
REAL(KIND=JPRB) :: Z_ROC              ! radius of curvature
REAL(KIND=JPRB) :: Z_PRES(YDDIMV%NFLEVG)     ! pressure values
REAL(KIND=JPRB) :: Z_TEMP(YDDIMV%NFLEVG)     ! temperature values
REAL(KIND=JPRB) :: Z_Q(YDDIMV%NFLEVG)        ! specific humidity values
REAL(KIND=JPRB) :: ZG(YDDIMV%NFLEVG)         ! geopotential heights
REAL(KIND=JPRB) :: Z_DTDZG(YDDIMV%NFLEVG)    ! temperature lapse rate w.r.t. geop hght
REAL(KIND=JPRB) :: Z_REFRAC(YDDIMV%NFLEVG)   ! refractivity values
REAL(KIND=JPRB) :: Z_NR(YDDIMV%NFLEVG)       ! radius - refractive index product  
REAL(KIND=JPRB) :: Z_Z(YDDIMV%NFLEVG)        ! geometric heights
REAL(KIND=JPRB) :: Z_A(K_IMXCOUNT)    ! impact parameter values
REAL(KIND=JPRB) :: Z_ALPHA(K_IMXCOUNT)! bending angles
REAL(KIND=JPRB) :: Z_N(K_IMXCOUNT)    ! refractivity at obs level
REAL(KIND=JPRB) :: Z_DNDZ(K_IMXCOUNT) ! refrac. vertical gradient at obs level
REAL(KIND=JPRB) :: Z_D2NDZ2(K_IMXCOUNT) ! 2nd order derivative
INTEGER(KIND=JPIM) :: I_LEVM(K_IMXCOUNT) ! model level number
LOGICAL         :: LLD_QC1(K_IMXCOUNT), LLD_QC2(K_IMXCOUNT)
REAL(KIND=JPRB) :: Z_ZGT(K_IMXCOUNT)  ! obs geopotential height
REAL(KIND=JPRB) :: Z_TEMPATOBSL(K_IMXCOUNT) ! temperature at obs geop. height
REAL(KIND=JPRB) :: Z_PWT(K_IMXCOUNT)  ! For estimating the pressure at the ob.
REAL(KIND=JPRB) :: Z_PRES_AT_OB

! new compressibility factors

REAL(KIND=JPRB) :: ZCOMP_MIX(YDDIMV%NFLEVG)            ! compressibility of moist air 
REAL(KIND=JPRB) :: ZCOMP_DRY_INV(YDDIMV%NFLEVG)        ! inverse of comp. of dry air
REAL(KIND=JPRB) :: ZCOMP_WET_INV(YDDIMV%NFLEVG)        ! inverse of comp. of water vap.

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "gpscalc_compress.intfb.h"
#include "gpscalc_nr.intfb.h"
#include "gpscalc_refrac.intfb.h"
#include "gpscalc_alpha.intfb.h"


! initialise zxpp

IF (LHOOK) CALL DR_HOOK('GPSRO_OP',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG)
P_ZXPP(:,:) = RMDI

! loop through each ob

DO I = 1, KLEN

! set default values for optional outputs
  IF (PRESENT(P_ZXPP_N)) P_ZXPP_N(I,1:K_IMXCOUNT) = 0._JPRB
  IF (PRESENT(P_ZXPP_DNDZ)) P_ZXPP_DNDZ(I,1:K_IMXCOUNT) = 0._JPRB
  IF (PRESENT(P_ZXPP_D2NDZ2)) P_ZXPP_D2NDZ2(I,1:K_IMXCOUNT) = 0._JPRB
  IF (PRESENT(K_LEVM)) K_LEVM(I,1:K_IMXCOUNT) = 0
  IF (PRESENT(LD_QC_DNDZ)) LD_QC_DNDZ(I,1:K_IMXCOUNT) = .TRUE.
  IF (PRESENT(LD_QC_D2NDZ2)) LD_QC_D2NDZ2(I,1:K_IMXCOUNT) = .TRUE.

! lat and radius of curvature at each location

  Z_LAT = ROBHDR%DATA(I,ROBHDR%LAT_AT_HDR)*RDEGREES
  
  Z_ROC = SATHDR%DATA(I,SATHDR%RADCURV_AT_GNSSRO) + SATHDR%DATA(I,SATHDR%UNDULATION_AT_GNSSRO)

!  
! Simple check for physically reasonable RoC and undulation
! The H(x) have been initialised to missing.  
!
    
  IF (SATHDR%DATA(I,SATHDR%RADCURV_AT_GNSSRO) > ROC_MAX .OR. SATHDR%DATA(I,SATHDR%RADCURV_AT_GNSSRO) < ROC_MIN ) CYCLE  

  IF (ABS(SATHDR%DATA(I,SATHDR%UNDULATION_AT_GNSSRO)) > RUNDUL_MAX) CYCLE
 

! extract the impact parameters from ROBODY%DATA

  Z_A(:) = RMDI
   
  J=1
  I_L=1
       
  DO I_K = ROBODY%MLNKH2B(I),ROBODY%MLNKH2B(I+1) - 1
     
    IF (K_IVNMRQ(I,I_L) == VARNO%BEND_ANGLE) THEN

! copy the impact parameter value
      
      Z_A(J) = ROBODY%DATA(I_K,ROBODY%VERTCO_REFERENCE_1_AT_BODY) 

      J=J+1

    ENDIF 
      
    I_L = I_L + 1
      
    IF (J > K_IMXCOUNT) EXIT
            
  ENDDO
  
! copy pressure, temp, humidity and geopotential height in temporary arrays 
! and reverse ordering

  I_K = NFLEVG
   
  DO J = 1,NFLEVG
   
    Z_PRES(I_K) = PRESF5(I,J)
    Z_TEMP(I_K) = P_TF5(I,J) 
    Z_Q(I_K)    = P_QF5(I,J)
    ZG(I_K)   = P_GEOPF5(I,J)/RG       ! geopotential height in m 
      
    I_K = I_K-1
      
  ENDDO        
 
! calculate the compressibility factors 
 
  CALL GPSCALC_COMPRESS(NFLEVG, &
   & Z_PRES, &
   & Z_TEMP, &
   & Z_Q,     &
   & ZCOMP_MIX, &
   & ZCOMP_DRY_INV, &
   & ZCOMP_WET_INV)   
         
 
! calculate the refractivity on model levels

  CALL GPSCALC_REFRAC(NFLEVG, &
   & Z_PRES, &
   & Z_TEMP, &
   & Z_Q, & 
   & ZCOMP_DRY_INV, &
   & ZCOMP_WET_INV, &     
   & Z_REFRAC)  ! output   

! calculate the nr product and geometric heights
   
  CALL GPSCALC_NR(NFLEVG, &
   & Z_ROC,     &
   & Z_LAT,     &
   & ZG,      &
   & Z_REFRAC,  &
   & ZCOMP_MIX, &   
   & Z_NR,      &
   & P_Z=Z_Z)  

! calculate the bending angles, refractivity and refractivity vertical gradient
! at observation level

  CALL GPSCALC_ALPHA(K_IMXCOUNT, &
   & NFLEVG,   &
   & Z_ROC,     &  ! radius of curvature
   & Z_A,        &
   & Z_REFRAC,   &
   & Z_NR,       &
   & Z_Z,        &
   & Z_TEMP,     & ! new for modified refractivity between model levels
   & Z_ALPHA,    &
   & Z_N,        &
   & Z_DNDZ,     &
   & Z_D2NDZ2,   &
   & I_LEVM,     &
   & LLD_QC1,     &
   & LLD_QC2,     &
   & Z_PWT)

! Now store the bending angles

  P_ZXPP(I,1:K_IMXCOUNT) = Z_ALPHA(1:K_IMXCOUNT)           

! Now estimate pressure at the ob. and store

  J=1
  I_L=1
       
  DO I_K = ROBODY%MLNKH2B(I),ROBODY%MLNKH2B(I+1) - 1
     
    IF (K_IVNMRQ(I,I_L) == VARNO%BEND_ANGLE) THEN

       IF (Z_ALPHA(J) == RMDI .OR. Z_PWT(J) == RMDI) THEN
       
           ROBODY%DATA(I_K,ROBODY%JACOBIAN_PEAK_AT_BODY) = RMDI
       ELSE   

! interpolate pressure between model levels to ob.
           Z_PRES_AT_OB = & 
          &Z_PWT(J)*LOG(Z_PRES(I_LEVM(J))) + (1.0_JPRB- Z_PWT(J))*LOG(Z_PRES(I_LEVM(J)+1))    

           Z_PRES_AT_OB = EXP(Z_PRES_AT_OB)
! store value in body
           ROBODY%DATA(I_K,ROBODY%JACOBIAN_PEAK_AT_BODY) = Z_PRES_AT_OB

       ENDIF  

      J=J+1

    ENDIF 
      
    I_L = I_L + 1
      
    IF (J > K_IMXCOUNT) EXIT
            
  ENDDO


! Store refractivity and refractivity vertical gradient, if required

  IF (PRESENT(P_ZXPP_N)) &
    & P_ZXPP_N(I,1:K_IMXCOUNT) = Z_N(1:K_IMXCOUNT)
  IF (PRESENT(P_ZXPP_DNDZ)) &
    & P_ZXPP_DNDZ(I,1:K_IMXCOUNT) = Z_DNDZ(1:K_IMXCOUNT)
  IF (PRESENT(P_ZXPP_D2NDZ2))  &
    & P_ZXPP_D2NDZ2(I,1:K_IMXCOUNT) = Z_D2NDZ2(1:K_IMXCOUNT)
  IF (PRESENT(K_LEVM)) &
    & K_LEVM(I,1:K_IMXCOUNT) = I_LEVM(1:K_IMXCOUNT)
  IF (PRESENT(LD_QC_DNDZ)) &
    & LD_QC_DNDZ(I,1:K_IMXCOUNT) = LLD_QC1(1:K_IMXCOUNT)
  IF (PRESENT(LD_QC_D2NDZ2)) &
    & LD_QC_D2NDZ2(I,1:K_IMXCOUNT) = LLD_QC2(1:K_IMXCOUNT)

! Calculate temperature at obs geopotential height, if required

  IF (PRESENT(P_ZXPP_T)) THEN

     ! extract geopotential heights from ROBODY%DATA

     Z_ZGT(:) = RMDI
     J=1
     I_L=1
     DO I_K = ROBODY%MLNKH2B(I),ROBODY%MLNKH2B(I+1) - 1
       IF (K_IVNMRQ(I,I_L) == VARNO%BEND_ANGLE) THEN
         ! copy the geopotential height value and QC check
         Z_ZGT(J) = SATBODY%DATA(I_K,SATBODY%OBS_ZVALUE_AT_GNSSRO_BODY)
         IF (Z_ZGT(J) < -1.E3 .OR. Z_ZGT(J) > 8.E4) Z_ZGT(J) = RMDI
         J=J+1
       ENDIF
       I_L = I_L + 1
       IF (J > K_IMXCOUNT) EXIT
     ENDDO

     ! calculate temperature lapse rate w.r.t. geopot. height

     Z_DTDZG(:) = RMDI
     DO ILEVG=1,NFLEVG-1
        Z_DTDZG(ILEVG) = (Z_TEMP(ILEVG+1)-Z_TEMP(ILEVG)) / &
         & MAX(1.0_JPRB,(ZG(ILEVG+1)-ZG(ILEVG)))
     ENDDO

     ! calculate temperature at obs geopotential height

     Z_TEMPATOBSL(:) = RMDI
     DO I_N=1,K_IMXCOUNT

        ! search for model layer

        IBOT = 0
        DO ILEVG = 1, NFLEVG-1
           IF (Z_ZGT(I_N) >= ZG(ILEVG) .AND. Z_ZGT(I_N) < ZG(ILEVG+1)) &
            & IBOT=ILEVG
        ENDDO

        ! calculate temperature within the layer, if found

        IF (IBOT /= 0) Z_TEMPATOBSL(I_N) = Z_TEMP(IBOT) + &
         & Z_DTDZG(IBOT) * (Z_ZGT(I_N)-ZG(IBOT))
     ENDDO

     ! save results

     P_ZXPP_T(I,1:K_IMXCOUNT) = Z_TEMPATOBSL(1:K_IMXCOUNT)

  ENDIF

ENDDO

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GPSRO_OP',1,ZHOOK_HANDLE)


END SUBROUTINE GPSRO_OP
