SUBROUTINE GPSCALC_COMPRESSAD(KLEV,PRES,PRES_HAT,PTEMP,PTEMP_HAT,PQ,PQ_HAT,&
&PZCOMP_MIX_HAT,PZCOMP_DRY_INV_HAT,PZCOMP_WET_INV_HAT)

!**** *gpscalc_compress* - Operator routine for gps radio occultation observations.

!     S. Healy             ECMWF          2009/03/04
!     
!     PURPOSE
!     -------
!     Calculates the compressibility of air

!**   INTERFACE
!     ---------

!SUBROUTINE gpscalc_compress(KLEV,PRES,PTEMP,PQ,PZCOMP_MIX,PZCOMP_DRY_INV, &
!&PZCOMP_WET_INT)
!      KLEV   = number of model levels
!      PRES   = pressure on model levels
!      PTEMP  = temp on model levels
!      PQ     = specific humidity on model levs 
!      PZCOMP_MIX = compressibility of moist air
!      PZCOMP_DRY_INV = inverse of compressibility of dry air
!      PZCOMP_WET_INV = inverse of compressibility of moisture

!     gpscalc_compress is called from gpsro_op

!**   METHOD
!     ------
!    
!     1) See R.S. Davis, 1992, Metrologia, vol 29, pp 67-70.


!**   EXTERNALS
!     ---------
!
!**   MODIFICATIONS
!     -------------
!     Sean Healy      2009/03/04 : Original
!     -------------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCST, ONLY : RMV, RMD   

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KLEV 
REAL(KIND=JPRB),INTENT(IN)    :: PRES(KLEV)     ! pressure values
REAL(KIND=JPRB),INTENT(INOUT) :: PRES_HAT(KLEV)     ! pressure values
REAL(KIND=JPRB),INTENT(IN)    :: PTEMP(KLEV)     ! pressure values
REAL(KIND=JPRB),INTENT(INOUT) :: PTEMP_HAT(KLEV)     ! pressure values
REAL(KIND=JPRB),INTENT(IN)    :: PQ(KLEV)       ! specific humidity values
REAL(KIND=JPRB),INTENT(INOUT) :: PQ_HAT(KLEV)       ! specific humidity values
REAL(KIND=JPRB),INTENT(INOUT) :: PZCOMP_MIX_HAT(KLEV)      ! comp of mixture
REAL(KIND=JPRB),INTENT(INOUT) :: PZCOMP_DRY_INV_HAT(KLEV)  ! inverse dry air comp.
REAL(KIND=JPRB),INTENT(INOUT) :: PZCOMP_WET_INV_HAT(KLEV)  ! inverse water vapour comp.

! local variables

INTEGER(KIND=JPIM) :: I
REAL(KIND=JPRB) :: ZCOMP1(KLEV),ZCOMP2(KLEV),ZCOMP3(KLEV)
REAL(KIND=JPRB) :: ZCOMP1_HAT(KLEV),ZCOMP2_HAT(KLEV),ZCOMP3_HAT(KLEV)
REAL(KIND=JPRB) :: ZPD(KLEV),ZPWET(KLEV),ZTC,ZX,ZPOT
REAL(KIND=JPRB) :: ZPD_HAT,ZPWET_HAT,ZTC_HAT,ZX_HAT,ZPOT_HAT
REAL(KIND=JPRB) :: ZTERM1(KLEV),ZTERM2(KLEV),ZTERM3(KLEV)
REAL(KIND=JPRB) :: ZTERM1_HAT,ZTERM2_HAT,ZTERM3_HAT
REAL(KIND=JPRB) :: Z_EPS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! parameters from the Davis paper

REAL(KIND=JPRB), PARAMETER :: ZA0=1.58123E-6_JPRB
REAL(KIND=JPRB), PARAMETER :: ZA1=-2.91331E-8_JPRB
REAL(KIND=JPRB), PARAMETER :: ZA2=1.1043E-10_JPRB
REAL(KIND=JPRB), PARAMETER :: ZB0=5.707E-6_JPRB
REAL(KIND=JPRB), PARAMETER :: ZB1=-2.051E-8_JPRB
REAL(KIND=JPRB), PARAMETER :: ZC0=1.9898E-4_JPRB
REAL(KIND=JPRB), PARAMETER :: ZC1=-2.376E-6_JPRB
REAL(KIND=JPRB), PARAMETER :: ZD=1.83E-11_JPRB
REAL(KIND=JPRB), PARAMETER :: ZE=-0.765E-8_JPRB



IF (LHOOK) CALL DR_HOOK('GPSCALC_COMPRESSAD',0,ZHOOK_HANDLE)

! initialise adjoint variables

ZCOMP1_HAT(:) = 0.0_JPRB
ZCOMP2_HAT(:) = 0.0_JPRB
ZCOMP3_HAT(:) = 0.0_JPRB
ZPD_HAT   = 0.0_JPRB
ZPWET_HAT = 0.0_JPRB
ZTC_HAT   = 0.0_JPRB
ZX_HAT    = 0.0_JPRB
ZPOT_HAT  = 0.0_JPRB
ZTERM1_HAT= 0.0_JPRB
ZTERM2_HAT= 0.0_JPRB
ZTERM3_HAT= 0.0_JPRB

Z_EPS = RMV/RMD

DO I = 1,KLEV

! Temp in celcius
   
   ZTC = PTEMP(I) - 273.15_JPRB   

! calculate the water vapour and dry pressure

   ZPWET(I) = PRES(I) * PQ(I) / (Z_EPS + (1.0_JPRB - Z_EPS)*PQ(I))

! dry pressure

   ZPD(I) = PRES(I) - ZPWET(I)

   ZTERM1(I) = ZA0+ZTC*(ZA1+ZTC*ZA2)

   ZTERM2(I) = ZB0+ZB1*ZTC
   
   ZTERM3(I) = ZC0+ZC1*ZTC
   
! compressibility of moist air
  
   ZPOT = PRES(I)/PTEMP(I)
  
   ZX = ZPWET(I)/PRES(I)
 
   ZCOMP1(I) = 1.0_JPRB - ZPOT*(ZTERM1(I) + ZX*(ZTERM2(I) + ZX*ZTERM3(I))) 
   
   ZCOMP1(I) = ZCOMP1(I) + ZPOT**2*(ZD + ZX**2*ZE)
   
! compressibility for dry air
   
   ZPOT = ZPD(I)/PTEMP(I)
   
   ZCOMP2(I) = 1.0_JPRB - ZPOT*(ZTERM1(I) - ZPOT*ZD)
   
! compressibility of water vapour

   ZPOT = ZPWET(I)/PTEMP(I)
   
   ZCOMP3(I) = 1.0_JPRB - ZPOT*(ZTERM1(I) + ZTERM2(I) + ZTERM3(I) - ZPOT*(ZD+ZE))
   
ENDDO   


! adjoint bit

DO I = KLEV, 1, -1


!!   PZCOMP_WET_INV_PRIME(i) = -1.0_JPRB/zcomp3(i)**2*zcomp3_prime(i)

   ZCOMP3_HAT(I) = ZCOMP3_HAT(I) -1.0_JPRB/ZCOMP3(I)**2*PZCOMP_WET_INV_HAT(I)
   PZCOMP_WET_INV_HAT(I) = 0.0_JPRB
   
!!   PZCOMP_DRY_INV_PRIME(i) = - 1.0_JPRB/zcomp2(i)**2*zcomp2_prime(i)
   
   ZCOMP2_HAT(I) = ZCOMP2_HAT(I) -1.0_JPRB/ZCOMP2(I)**2*PZCOMP_DRY_INV_HAT(I)
   PZCOMP_DRY_INV_HAT(I) = 0.0_JPRB


   IF (I == 1) THEN
   
!!      PZCOMP_MIX_PRIME(i) = zcomp1_prime(i)
      
      ZCOMP1_HAT(I) = ZCOMP1_HAT(I) + PZCOMP_MIX_HAT(I)
      PZCOMP_MIX_HAT(I) = 0.0_JPRB
      
              
   ELSE
  
! use the mean value of the i and (i-1) levels
   
!!      PZCOMP_MIX_PRIME(i) = 0.5_JPRB*(zcomp1_prime(i)+zcomp1_prime(i-1))
  
      ZCOMP1_HAT(I) = ZCOMP1_HAT(I)     + 0.5_JPRB*PZCOMP_MIX_HAT(I) 
      ZCOMP1_HAT(I-1) = ZCOMP1_HAT(I-1) + 0.5_JPRB*PZCOMP_MIX_HAT(I) 
      PZCOMP_MIX_HAT(I) = 0.0_JPRB
  
      
   ENDIF    

   
ENDDO   



DO I = KLEV, 1, -1

! vapour

   ZPOT = ZPWET(I)/PTEMP(I)

!!   zcomp3_prime(i) = -(zterm1 + zterm2 + zterm3 - 2.0_JPRB*zpot*(zd+ze))*zpot_prime &
!!                   & -zpot*(zterm1_prime + zterm2_prime + zterm3_prime)     

   ZPOT_HAT = ZPOT_HAT - &
  &(ZTERM1(I) + ZTERM2(I) + ZTERM3(I) - 2.0_JPRB*ZPOT*(ZD+ZE))*ZCOMP3_HAT(I)
   ZTERM1_HAT = ZTERM1_HAT - ZPOT*ZCOMP3_HAT(I)
   ZTERM2_HAT = ZTERM2_HAT - ZPOT*ZCOMP3_HAT(I)
   ZTERM3_HAT = ZTERM3_HAT - ZPOT*ZCOMP3_HAT(I)
   ZCOMP3_HAT(I) = 0.0_JPRB
   
   ZPWET_HAT = ZPWET_HAT + ZPOT_HAT/PTEMP(I)
   PTEMP_HAT(I) = PTEMP_HAT(I) - ZPOT/PTEMP(I)*ZPOT_HAT
   ZPOT_HAT = 0.0_JPRB
   
  
! dry air

   ZPOT = ZPD(I)/PTEMP(I)

!!   zcomp2_prime(i) = - (zterm1 - 2.0_JPRB*zpot*zd)*zpot_prime  & 
!!                   & - zpot*zterm1_prime     
   
   ZPOT_HAT = ZPOT_HAT - (ZTERM1(I) - 2.0_JPRB*ZPOT*ZD)*ZCOMP2_HAT(I)
   ZTERM1_HAT = ZTERM1_HAT - ZPOT*ZCOMP2_HAT(I)
   ZCOMP2_HAT(I) = 0.0_JPRB   

!!   zpot_prime = zpot/zpd*zpd_prime - zpot/PTEMP(i)*PTEMP_PRIME(i)

   ZPD_HAT = ZPD_HAT + ZPOT/ZPD(I)*ZPOT_HAT
   PTEMP_HAT(I) = PTEMP_HAT(I) - ZPOT/PTEMP(I)*ZPOT_HAT
   ZPOT_HAT = 0.0_JPRB


! mixture

   ZPOT = PRES(I)/PTEMP(I)
   ZX = ZPWET(I)/PRES(I)

!!   zcomp1_prime(i) = zcomp1_prime(i) + 2.0_JPRB*zpot*(zd + zx**2*ze)*zpot_prime + &
!!                   & 2.0_JPRB*zpot**2*zx*ze*zx_prime   

   ZPOT_HAT = ZPOT_HAT + 2.0_JPRB*ZPOT*(ZD + ZX**2*ZE)*ZCOMP1_HAT(I)
   ZX_HAT = ZX_HAT + 2.0_JPRB*ZPOT**2*ZX*ZE*ZCOMP1_HAT(I)
   ZCOMP1_HAT(I) = ZCOMP1_HAT(I)

!!   zcomp1_prime(i) = -(zterm1 + zx*(zterm2 + zx*zterm3))*zpot_prime  &
!!                &   -zpot*(zterm1_prime + (zterm2 + 2.0_JPRB*zx*zterm3)*zx_prime  &
!!                &   +zx*(zterm2_prime + zx*zterm3_prime))
   

   ZPOT_HAT = ZPOT_HAT - (ZTERM1(I) + ZX*(ZTERM2(I) + ZX*ZTERM3(I)))*ZCOMP1_HAT(I)
   ZTERM1_HAT = ZTERM1_HAT - ZPOT*ZCOMP1_HAT(I)
   ZTERM2_HAT = ZTERM2_HAT - ZPOT*ZX*ZCOMP1_HAT(I)
   ZTERM3_HAT = ZTERM3_HAT - ZPOT*ZX*ZX*ZCOMP1_HAT(I)
   ZX_HAT     = ZX_HAT - ZPOT*(ZTERM2(I) + 2.0_JPRB*ZX*ZTERM3(I))*ZCOMP1_HAT(I)
   ZCOMP1_HAT(I) = 0.0_JPRB
   
!!   zx_prime = 1.0_JPRB/PRES(i)*zpwet_prime - zx/PRES(i)*PRES_PRIME(i) 
      
   ZPWET_HAT = ZPWET_HAT + ZX_HAT/PRES(I)
   PRES_HAT(I) = PRES_HAT(I) - ZX/PRES(I)*ZX_HAT
   ZX_HAT = 0.0_JPRB
   
!!   zpot_prime = zpot/PRES(i)*PRES_PRIME(i) - zpot/PTEMP(i)*PTEMP_PRIME(i)

   PRES_HAT(I) = PRES_HAT(I) + ZPOT/PRES(I)*ZPOT_HAT
   PTEMP_HAT(I)= PTEMP_HAT(I) - ZPOT/PTEMP(I)*ZPOT_HAT
   ZPOT_HAT = 0.0_JPRB

!!   zterm3_prime = zc1*ztc_prime
   
   ZTC_HAT = ZTC_HAT + ZC1*ZTERM3_HAT
   ZTERM3_HAT = 0.0_JPRB
   
!!   zterm2_prime = zb1*ztc_prime

   ZTC_HAT = ZTC_HAT + ZB1*ZTERM2_HAT 
   ZTERM2_HAT = 0.0_JPRB
   
!!   zterm1_prime = (za1+2.0_JPRB*ztc*za2)*ztc_prime
  
   ZTC = PTEMP(I) - 273.15_JPRB
   ZTC_HAT = ZTC_HAT + (ZA1+2.0_JPRB*ZTC*ZA2)*ZTERM1_HAT
   ZTERM1_HAT = 0.0_JPRB       
  
!!   zpd_prime = PRES_PRIME(i) - zpwet_prime 

   PRES_HAT(I) = PRES_HAT(I) + ZPD_HAT
   ZPWET_HAT = ZPWET_HAT - ZPD_HAT
   ZPD_HAT = 0.0_JPRB   

!!   zpwet_prime = zpwet/PRES(i)*PRES_PRIME(i) &
!!             & + PRES(i)*z_eps/(z_eps + (1.0_JPRB - z_eps)*PQ(i))**2*PQ_PRIME(i)   

   PRES_HAT(I) = PRES_HAT(I) + ZPWET(I)/PRES(I)*ZPWET_HAT
   PQ_HAT(I) = PQ_HAT(I) + PRES(I)*Z_EPS/(Z_EPS + (1.0_JPRB - Z_EPS)*PQ(I))**2*ZPWET_HAT
   ZPWET_HAT = 0.0_JPRB

!!   ztc_prime = PTEMP_PRIME(i)
     
   PTEMP_HAT(I) = PTEMP_HAT(I) + ZTC_HAT
   ZTC_HAT = 0.0_JPRB


ENDDO

IF (LHOOK) CALL DR_HOOK('GPSCALC_COMPRESSAD',1,ZHOOK_HANDLE)



END SUBROUTINE GPSCALC_COMPRESSAD
