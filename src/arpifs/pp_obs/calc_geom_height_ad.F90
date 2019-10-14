SUBROUTINE calc_geom_height_ad(kdlen,klev,plat,pgeopf,ppresf,ptf,pqf,phgt,&
 &                                             pgeopf5,ppresf5,ptf5,pqf5)

! TL Routine to calculate the geometric height. Based on similar code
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
REAL(KIND=JPRB)   ,INTENT(INOUT) :: pgeopf(kdlen,klev)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: ppresf(kdlen,klev)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: ptf(kdlen,klev)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: pqf(kdlen,klev)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: phgt(kdlen,klev) ! Geometric height [m]
REAL(KIND=JPRB)   ,INTENT(IN)    :: pgeopf5(kdlen,klev)
REAL(KIND=JPRB)   ,INTENT(IN)    :: ppresf5(kdlen,klev)
REAL(KIND=JPRB)   ,INTENT(IN)    :: ptf5(kdlen,klev)
REAL(KIND=JPRB)   ,INTENT(IN)    :: pqf5(kdlen,klev)

INTEGER(KIND=JPIM) :: iobs
INTEGER(KIND=JPIM) :: ilev
REAL(KIND=JPRB) :: zcomp1(klev), zcomp_mix(klev), zg(klev)
REAL(KIND=JPRB) :: zcomp1_5(klev), zcomp_mix_5(klev), zg_5(klev)
REAL(KIND=JPRB) :: zpwet,ztc,zx,zpot
REAL(KIND=JPRB) :: zpwet5(klev),ztc5,zx5,zpot5
REAL(KIND=JPRB) :: zterm1,zterm2,zterm3
REAL(KIND=JPRB) :: zterm1_5(klev),zterm2_5(klev),zterm3_5(klev)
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


IF (lhook) CALL DR_HOOK('CALC_GEOM_HEIGHT_AD',0,ZHOOK_HANDLE)

z_eps = rmv/rmd

DO iobs = 1, kdlen

! calculate the radius and g values used in the geopotential/geometric height
! conversion.

  z_grat   = fcsglat(plat(iobs))/rg     ! RG is gravity value 9.80...   
  z_radius = fcseradi(plat(iobs))

!   Direct part
!=================================================================

  DO ilev = 1, klev

! Temp in celcius
   
    ztc5 = ptf5(iobs,ilev) - 273.15_jprb

! calculate the water vapour and dry pressure

    zpwet5(ilev) = ppresf5(iobs,ilev) * pqf5(iobs,ilev) / (z_eps + (1.0_JPRB - z_eps)*pqf5(iobs,ilev))

! compressibility of moist air

    zterm1_5(ilev) = za0+ztc5*(za1+ztc5*za2)

    zterm2_5(ilev) = zb0+zb1*ztc5

    zterm3_5(ilev) = zc0+zc1*ztc5
     
    zpot5 = ppresf5(iobs,ilev)/ptf5(iobs,ilev)
  
    zx5 = zpwet5(ilev)/ppresf5(iobs,ilev)

    zcomp1_5(ilev) = 1.0_JPRB - zpot5*(zterm1_5(ilev) + zx5*(zterm2_5(ilev) + zx5*zterm3_5(ilev)))
   
    zcomp1_5(ilev) = zcomp1_5(ilev) + zpot5**2*(zd + zx5**2*ze)
       
  ENDDO   

    
  DO ilev = 1, klev

    IF (ilev == klev) THEN
   
      zcomp_mix_5(ilev) = zcomp1_5(ilev)
   
    ELSE
  
! use the mean value of the i and (i+1) levels
   
      zcomp_mix_5(ilev) = 0.5_jprb*(zcomp1_5(ilev)+zcomp1_5(ilev+1))
     
    ENDIF    

  ENDDO

! Note: KLEV is the bottom level

  DO ilev = klev, 1, -1

    IF (ilev == klev) THEN
    
      zg_5(ilev) = zcomp_mix_5(ilev)*pgeopf5(iobs,ilev)
       
    ELSE 
    
      IF (zg_5(ilev+1) == RMDI) THEN 
       
        zg_5(ilev) = zcomp_mix_5(ilev)*pgeopf5(iobs,ilev)

      ELSE   
    
        zg_5(ilev) = zg_5(ilev+1) + zcomp_mix_5(ilev)*(pgeopf5(iobs,ilev)-pgeopf5(iobs,ilev+1))   

      ENDIF

    ENDIF 
     
  ENDDO

!     Adjoint part
!=================================================================
  zcomp1    = 0.0_JPRB
  zcomp_mix = 0.0_JPRB         ! ZCOMP_MIX_PRIME
  zg        = 0.0_JPRB         ! ZG_PRIME

! calculate geometric height
! Note: KLEV is the bottom level
  DO ilev = 1, klev

    zg(ilev) = zg(ilev) &
     &         + z_grat/(z_grat-zg_5(ilev)/z_radius)**2 * phgt(iobs,ilev)
    phgt(iobs,ilev) = 0.0_JPRB

    IF (ilev == klev) THEN
      pgeopf(iobs,ilev) = pgeopf(iobs,ilev) + zcomp_mix_5(ilev)  * zg(ilev)
      zcomp_mix(ilev)   = zcomp_mix(ilev)   + pgeopf5(iobs,ilev) * zg(ilev)
      zg(ilev) = 0.0_JPRB
    ELSE 
      IF (zg_5(ilev+1) == RMDI) THEN 
        pgeopf(iobs,ilev) = pgeopf(iobs,ilev) + zcomp_mix_5(ilev)  * zg(ilev)
        zcomp_mix(ilev)   = zcomp_mix(ilev)   + pgeopf5(iobs,ilev) * zg(ilev)
        zg(ilev) = 0.0_JPRB
      ELSE   
        zcomp_mix(ilev)   = zcomp_mix(ilev) + (pgeopf5(iobs,ilev)-pgeopf5(iobs,ilev+1)) * zg(ilev)
        pgeopf(iobs,ilev) = pgeopf(iobs,ilev)     + zcomp_mix_5(ilev) * zg(ilev)
        pgeopf(iobs,ilev+1) = pgeopf(iobs,ilev+1) - zcomp_mix_5(ilev) * zg(ilev)
        zg(ilev+1)        = zg(ilev+1) + zg(ilev)
        zg(ilev) = 0.0_JPRB
      ENDIF
    ENDIF 

  ENDDO

! Compressibility
    
  DO ilev = klev, 1, -1

    IF (ilev == klev) THEN
   
      zcomp1(ilev) = zcomp1(ilev) + zcomp_mix(ilev)
      zcomp_mix(ilev) = 0.0_JPRB
   
    ELSE
  
! use the mean value of the i and (i+1) levels
   
      zcomp1(ilev)   = zcomp1(ilev) + 0.5_JPRB*zcomp_mix(ilev) 
      zcomp1(ilev+1) = zcomp1(ilev+1) + 0.5_JPRB*zcomp_mix(ilev) 
      zcomp_mix(ilev) = 0.0_JPRB
     
    ENDIF    

  ENDDO

  zpot = 0.0_JPRB
  zx   = 0.0_JPRB
  zterm1 = 0.0_JPRB
  zterm2 = 0.0_JPRB
  zterm3 = 0.0_JPRB
  zpwet  = 0.0_JPRB
  ztc    = 0.0_JPRB

  DO ilev = klev, 1, -1
    zpot5 = ppresf5(iobs,ilev)/ptf5(iobs,ilev)
    zx5   = zpwet5(ilev)/ppresf5(iobs,ilev)

    zpot = zpot + 2.0_JPRB*zpot5*(zd + zx5**2*ze) * zcomp1(ilev)
    zx   = zx + 2.0_JPRB*zpot5**2*zx5*ze          * zcomp1(ilev)
    zcomp1(ilev) = zcomp1(ilev)

    zpot = zpot - (zterm1_5(ilev) + zx5*(zterm2_5(ilev) + zx5*zterm3_5(ilev))) &
     &            * zcomp1(ilev)
    zterm1 = zterm1 -         zpot5 * zcomp1(ilev)
    zterm2 = zterm2 -     zpot5*zx5 * zcomp1(ilev)
    zterm3 = zterm3 - zpot5*zx5*zx5 * zcomp1(ilev)
    zx     = zx - zpot5*(zterm2_5(ilev) + 2.0_JPRB*zx5*zterm3_5(ilev)) &
     &            * zcomp1(ilev)
    zcomp1(ilev) = 0.0_JPRB   
      
    zpwet             = zpwet + zx/ppresf5(iobs,ilev)
    ppresf(iobs,ilev) = ppresf(iobs,ilev) - zx5/ppresf5(iobs,ilev)*zx
    zx = 0.0_JPRB
   
    ppresf(iobs,ilev) = ppresf(iobs,ilev) + zpot5/ppresf5(iobs,ilev) * zpot
    ptf(iobs,ilev)    = ptf(iobs,ilev)    - zpot5/ptf5(iobs,ilev)    * zpot
    zpot = 0.0_JPRB
   
    ztc = ztc + zc1 * zterm3
    zterm3 = 0.0_JPRB
   
    ztc = ztc + zb1 * zterm2 
    zterm2 = 0.0_JPRB
   
    ztc5 = ptf5(iobs,ilev) - 273.15_JPRB
    ztc = ztc + (za1+2.0_JPRB*ztc5*za2) * zterm1
    zterm1 = 0.0_JPRB       

    ppresf(iobs,ilev) = ppresf(iobs,ilev) + zpwet5(ilev)/ppresf5(iobs,ilev)*zpwet
    pqf(iobs,ilev)    = pqf(iobs,ilev) &
     &  + ppresf5(iobs,ilev)*z_eps&
     &    /(z_eps + (1.0_JPRB - z_eps)*pqf5(iobs,ilev))**2 * zpwet
    zpwet = 0.0_JPRB

    ptf(iobs,ilev) = ptf(iobs,ilev) + ztc
    ztc = 0.0_JPRB

  ENDDO   

ENDDO   


IF (LHOOK) CALL DR_HOOK('CALC_GEOM_HEIGHT_AD',1,ZHOOK_HANDLE)

END SUBROUTINE CALC_GEOM_HEIGHT_AD
