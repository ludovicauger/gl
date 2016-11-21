SUBROUTINE calc_geom_height(kdlen,klev,plat,pgeopf,ppresf,ptf,pqf,phgt)

! Routine to calculate the geometric height. Based on similar code
! used in the GPSRO observation operator.
!
! Niels Bormann, October 2015.
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : jpim     ,jprb
USE YOMCST, ONLY : rmv, rmd, rg
USE YOMANCS  , ONLY : rmdi

USE YOMHOOK   ,ONLY : lhook,   dr_hook

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: kdlen                ! Number of profiles
INTEGER(KIND=JPIM),INTENT(IN)    :: klev               ! Number of levels
REAL(KIND=JPRB)   ,INTENT(IN)    :: plat(kdlen)
REAL(KIND=JPRB)   ,INTENT(IN)    :: pgeopf(kdlen,klev)
REAL(KIND=JPRB)   ,INTENT(IN)    :: ppresf(kdlen,klev)
REAL(KIND=JPRB)   ,INTENT(IN)    :: ptf(kdlen,klev)
REAL(KIND=JPRB)   ,INTENT(IN)    :: pqf(kdlen,klev)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: phgt(kdlen,klev) ! Geometric height [m]

INTEGER(KIND=JPIM) :: iobs
INTEGER(KIND=JPIM) :: ilev
REAL(KIND=JPRB) :: zcomp1(klev), zcomp_mix(klev), zg(klev)
REAL(KIND=JPRB) :: zpwet,ztc,zx,zpot
REAL(KIND=JPRB) :: zterm1,zterm2,zterm3
REAL(KIND=JPRB) :: z_grat, z_radius
REAL(KIND=JPRB) :: z_eps
REAL(KIND=JPRB) :: zhook_handle

REAL(KIND=JPRB) :: fcseradi              ! function to calculate effective radius
REAL(KIND=JPRB) :: fcsglat              ! g varying with latitude

! parameters from the Davis paper

REAL(KIND=JPRB), PARAMETER :: za0=1.58123E-6_JPRB
REAL(KIND=JPRB), PARAMETER :: za1=-2.91331E-8_JPRB
REAL(KIND=JPRB), PARAMETER :: za2=1.1043E-10_JPRB
REAL(KIND=JPRB), PARAMETER :: zb0=5.707E-6_JPRB
REAL(KIND=JPRB), PARAMETER :: zb1=-2.051E-8_JPRB
REAL(KIND=JPRB), PARAMETER :: zc0=1.9898E-4_JPRB
REAL(KIND=JPRB), PARAMETER :: zc1=-2.376E-6_JPRB
REAL(KIND=JPRB), PARAMETER :: zd=1.83E-11_JPRB
REAL(KIND=JPRB), PARAMETER :: ze=-0.765E-8_JPRB

!==============================================================


IF (lhook) CALL DR_HOOK('CALC_GEOM_HEIGHT',0,ZHOOK_HANDLE)

z_eps = rmv/rmd

DO iobs = 1, kdlen

! calculate the radius and g values used in the geopotential/geometric height
! conversion.

  z_grat   = fcsglat(plat(iobs))/rg     ! RG is gravity value 9.80...   
  z_radius = fcseradi(plat(iobs))

  DO ilev = 1, klev

! Temp in celcius
   
    ztc = ptf(iobs,ilev) - 273.15_jprb

! calculate the water vapour and dry pressure

    zpwet = ppresf(iobs,ilev) * pqf(iobs,ilev) / (z_eps + (1.0_JPRB - z_eps)*pqf(iobs,ilev))
 
    zterm1 = za0+ztc*(za1+ztc*za2)

    zterm2 = zb0+zb1*ztc
   
    zterm3 = zc0+zc1*ztc
   
! compressibility of moist air
  
    zpot = ppresf(iobs,ilev)/ptf(iobs,ilev)
  
    zx = zpwet/ppresf(iobs,ilev)
 
    zcomp1(ilev) = 1.0_JPRB - zpot*(zterm1 + zx*(zterm2 + zx*zterm3)) 
   
    zcomp1(ilev) = zcomp1(ilev) + zpot**2*(zd + zx**2*ze)
       
  ENDDO   

! 
    
  DO ilev = 1, klev

    IF (ilev == klev) THEN
   
      zcomp_mix(ilev) = zcomp1(ilev)
   
    ELSE
  
! use the mean value of the i and (i+1) levels
   
      zcomp_mix(ilev) = 0.5_jprb*(zcomp1(ilev)+zcomp1(ilev+1))
      
    ENDIF    

  ENDDO

! calculate geometric height
! Note: KLEV is the bottom level

  DO ilev = klev, 1, -1

    IF (ilev == klev) THEN
    
      zg(ilev) = zcomp_mix(ilev)*pgeopf(iobs,ilev)
       
    ELSE 
    
      IF (zg(ilev+1) == RMDI) THEN 
       
        zg(ilev) = zcomp_mix(iobs)*pgeopf(iobs,ilev)

      ELSE   
    
        zg(ilev) = zg(ilev+1) + zcomp_mix(ilev)*(pgeopf(iobs,ilev)-pgeopf(iobs,ilev+1))   

      ENDIF

    ENDIF 
     
    phgt(iobs,ilev)=zg(ilev)/(z_grat - zg(ilev)/z_radius)/rg

  ENDDO

ENDDO   


IF (LHOOK) CALL DR_HOOK('CALC_GEOM_HEIGHT',1,ZHOOK_HANDLE)

END SUBROUTINE CALC_GEOM_HEIGHT
