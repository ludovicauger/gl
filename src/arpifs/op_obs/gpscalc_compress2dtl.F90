SUBROUTINE GPSCALC_COMPRESS2DTL(KLEV,KHORIZ,PRES,PRES_PRIME,PTEMP,PTEMP_PRIME,PQ,PQ_PRIME,&
&PZCOMP_MIX,PZCOMP_MIX_PRIME,PZCOMP_DRY_INV,PZCOMP_DRY_INV_PRIME, &
&PZCOMP_WET_INV,PZCOMP_WET_INV_PRIME)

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

INTEGER(KIND=JPIM), INTENT(IN) :: KLEV,KHORIZ 
REAL(KIND=JPRB),INTENT(IN)  :: PRES(KLEV,KHORIZ)     ! pressure values
REAL(KIND=JPRB),INTENT(IN)  :: PRES_PRIME(KLEV,KHORIZ)     ! pressure values
REAL(KIND=JPRB),INTENT(IN)  :: PTEMP(KLEV,KHORIZ)     ! pressure values
REAL(KIND=JPRB),INTENT(IN)  :: PTEMP_PRIME(KLEV,KHORIZ)     ! pressure values
REAL(KIND=JPRB),INTENT(IN)  :: PQ(KLEV,KHORIZ)       ! specific humidity values
REAL(KIND=JPRB),INTENT(IN)  :: PQ_PRIME(KLEV,KHORIZ)       ! specific humidity values
REAL(KIND=JPRB),INTENT(OUT) :: PZCOMP_MIX(KLEV,KHORIZ)      ! comp of mixture
REAL(KIND=JPRB),INTENT(OUT) :: PZCOMP_MIX_PRIME(KLEV,KHORIZ)      ! comp of mixture
REAL(KIND=JPRB),INTENT(OUT) :: PZCOMP_DRY_INV(KLEV,KHORIZ)  ! inverse dry air comp.
REAL(KIND=JPRB),INTENT(OUT) :: PZCOMP_DRY_INV_PRIME(KLEV,KHORIZ)  ! inverse dry air comp.
REAL(KIND=JPRB),INTENT(OUT) :: PZCOMP_WET_INV(KLEV,KHORIZ)  ! inverse water vapour comp.
REAL(KIND=JPRB),INTENT(OUT) :: PZCOMP_WET_INV_PRIME(KLEV,KHORIZ)  ! inverse water vapour comp.

! local variables

INTEGER(KIND=JPIM) :: I,J
REAL(KIND=JPRB) :: ZCOMP1(KLEV),ZCOMP2(KLEV),ZCOMP3(KLEV)
REAL(KIND=JPRB) :: ZCOMP1_PRIME(KLEV),ZCOMP2_PRIME(KLEV),ZCOMP3_PRIME(KLEV)
REAL(KIND=JPRB) :: ZPD,ZPWET,ZTC,ZX,ZPOT
REAL(KIND=JPRB) :: ZPD_PRIME,ZPWET_PRIME,ZTC_PRIME,ZX_PRIME,ZPOT_PRIME
REAL(KIND=JPRB) :: ZTERM1,ZTERM2,ZTERM3
REAL(KIND=JPRB) :: ZTERM1_PRIME,ZTERM2_PRIME,ZTERM3_PRIME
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



IF (LHOOK) CALL DR_HOOK('GPSCALC_COMPRESS2DTL',0,ZHOOK_HANDLE)

Z_EPS = RMV/RMD

DO J = 1,KHORIZ

DO I = 1,KLEV

! Temp in celcius
   
   ZTC = PTEMP(I,J) - 273.15_JPRB
   
   ZTC_PRIME = PTEMP_PRIME(I,J)
   

! calculate the water vapour and dry pressure

   ZPWET = PRES(I,J) * PQ(I,J) / (Z_EPS + (1.0_JPRB - Z_EPS)*PQ(I,J))

   ZPWET_PRIME = ZPWET/PRES(I,J)*PRES_PRIME(I,J) &
             & + PRES(I,J)*Z_EPS/(Z_EPS + (1.0_JPRB - Z_EPS)*PQ(I,J))**2*PQ_PRIME(I,J)   

! dry pressure

   ZPD = PRES(I,J) - ZPWET

   ZPD_PRIME = PRES_PRIME(I,J) - ZPWET_PRIME 

   ZTERM1 = ZA0+ZTC*(ZA1+ZTC*ZA2)

   ZTERM1_PRIME = (ZA1+2.0_JPRB*ZTC*ZA2)*ZTC_PRIME

   ZTERM2 = ZB0+ZB1*ZTC
   
   ZTERM2_PRIME = ZB1*ZTC_PRIME
   
   ZTERM3 = ZC0+ZC1*ZTC
   
   ZTERM3_PRIME = ZC1*ZTC_PRIME
   
! compressibility of moist air
  
   ZPOT = PRES(I,J)/PTEMP(I,J)
  
   ZPOT_PRIME = ZPOT/PRES(I,J)*PRES_PRIME(I,J) - ZPOT/PTEMP(I,J)*PTEMP_PRIME(I,J)
  
   ZX = ZPWET/PRES(I,J)
 
   ZX_PRIME = 1.0_JPRB/PRES(I,J)*ZPWET_PRIME - ZX/PRES(I,J)*PRES_PRIME(I,J) 
 
   ZCOMP1(I) = 1.0_JPRB - ZPOT*(ZTERM1 + ZX*(ZTERM2 + ZX*ZTERM3)) 
   
   ZCOMP1_PRIME(I) = -(ZTERM1 + ZX*(ZTERM2 + ZX*ZTERM3))*ZPOT_PRIME  &
                &   -ZPOT*(ZTERM1_PRIME + (ZTERM2 + 2.0_JPRB*ZX*ZTERM3)*ZX_PRIME  &
                &   +ZX*(ZTERM2_PRIME + ZX*ZTERM3_PRIME))   
   
   ZCOMP1(I) = ZCOMP1(I) + ZPOT**2*(ZD + ZX**2*ZE)
   
   ZCOMP1_PRIME(I) = ZCOMP1_PRIME(I) + 2.0_JPRB*ZPOT*(ZD + ZX**2*ZE)*ZPOT_PRIME + &
                   & 2.0_JPRB*ZPOT**2*ZX*ZE*ZX_PRIME   
   
        
! compressibility for dry air
   
   ZPOT = ZPD/PTEMP(I,J)
   
   ZPOT_PRIME = ZPOT/ZPD*ZPD_PRIME - ZPOT/PTEMP(I,J)*PTEMP_PRIME(I,J)
    
   ZCOMP2(I) = 1.0_JPRB - ZPOT*(ZTERM1 - ZPOT*ZD)
   
   ZCOMP2_PRIME(I) = - (ZTERM1 - 2.0_JPRB*ZPOT*ZD)*ZPOT_PRIME  & 
                   & - ZPOT*ZTERM1_PRIME     
   
! compressibility of water vapour

   ZPOT = ZPWET/PTEMP(I,J)
   
   ZPOT_PRIME = ZPWET_PRIME/PTEMP(I,J) - ZPOT/PTEMP(I,J)*PTEMP_PRIME(I,J)
   
   ZCOMP3(I) = 1.0_JPRB - ZPOT*(ZTERM1 + ZTERM2 + ZTERM3 - ZPOT*(ZD+ZE))
   
   ZCOMP3_PRIME(I) = -(ZTERM1 + ZTERM2 + ZTERM3 - 2.0_JPRB*ZPOT*(ZD+ZE))*ZPOT_PRIME &
                   & -ZPOT*(ZTERM1_PRIME + ZTERM2_PRIME + ZTERM3_PRIME)     
   
ENDDO   

! 
    
DO I = 1, KLEV

   IF (I == 1) THEN
   
      PZCOMP_MIX(I,J) = ZCOMP1(I)
      
      PZCOMP_MIX_PRIME(I,J) = ZCOMP1_PRIME(I)
         
   ELSE
  
! use the mean value of the i and (i-1) levels
   
      PZCOMP_MIX(I,J) = 0.5_JPRB*(ZCOMP1(I)+ZCOMP1(I-1))
      
      PZCOMP_MIX_PRIME(I,J) = 0.5_JPRB*(ZCOMP1_PRIME(I)+ZCOMP1_PRIME(I-1))
      
   ENDIF    
   
! return the inverse of the compresibility for dry air + vapour   
   
   PZCOMP_DRY_INV(I,J) = 1.0_JPRB/ZCOMP2(I)
   
   PZCOMP_DRY_INV_PRIME(I,J) = - 1.0_JPRB/ZCOMP2(I)**2*ZCOMP2_PRIME(I)
   
   PZCOMP_WET_INV(I,J) = 1.0_JPRB/ZCOMP3(I)

   PZCOMP_WET_INV_PRIME(I,J) = -1.0_JPRB/ZCOMP3(I)**2*ZCOMP3_PRIME(I)

!!   PZCOMP_DRY_INV(i) = 1.0_JPRB
   
!!   PZCOMP_DRY_INV_PRIME(i) =  0.0_JPRB
   
!!   PZCOMP_WET_INV(i) = 1.0_JPRB

!!   PZCOMP_WET_INV_PRIME(i) = 0.0_JPRB
   
ENDDO   

ENDDO


IF (LHOOK) CALL DR_HOOK('GPSCALC_COMPRESS2DTL',1,ZHOOK_HANDLE)



END SUBROUTINE GPSCALC_COMPRESS2DTL
