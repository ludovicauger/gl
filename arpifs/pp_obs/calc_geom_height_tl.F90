SUBROUTINE calc_geom_height_tl(kdlen,klev,plat,pgeopf,ppresf,ptf,pqf,phgt,&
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: pgeopf(kdlen,klev)
REAL(KIND=JPRB)   ,INTENT(IN)    :: ppresf(kdlen,klev)
REAL(KIND=JPRB)   ,INTENT(IN)    :: ptf(kdlen,klev)
REAL(KIND=JPRB)   ,INTENT(IN)    :: pqf(kdlen,klev)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: phgt(kdlen,klev) ! Geometric height [m]
REAL(KIND=JPRB)   ,INTENT(IN)    :: pgeopf5(kdlen,klev)
REAL(KIND=JPRB)   ,INTENT(IN)    :: ppresf5(kdlen,klev)
REAL(KIND=JPRB)   ,INTENT(IN)    :: ptf5(kdlen,klev)
REAL(KIND=JPRB)   ,INTENT(IN)    :: pqf5(kdlen,klev)

INTEGER(KIND=JPIM) :: iobs
INTEGER(KIND=JPIM) :: ilev
REAL(KIND=JPRB) :: zcomp1(klev), zcomp_mix(klev), zg(klev)
REAL(KIND=JPRB) :: zcomp1_5(klev), zcomp_mix_5(klev), zg_5(klev)
REAL(KIND=JPRB) :: zpwet,ztc,zx,zpot
REAL(KIND=JPRB) :: zpwet5,ztc5,zx5,zpot5
REAL(KIND=JPRB) :: zterm1,zterm2,zterm3
REAL(KIND=JPRB) :: zterm1_5,zterm2_5,zterm3_5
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


IF (lhook) CALL DR_HOOK('CALC_GEOM_HEIGHT_TL',0,ZHOOK_HANDLE)

z_eps = rmv/rmd

DO iobs = 1, kdlen

! calculate the radius and g values used in the geopotential/geometric height
! conversion.

  z_grat   = fcsglat(plat(iobs))/rg     ! RG is gravity value 9.80...   
  z_radius = fcseradi(plat(iobs))

  DO ilev = 1, klev

! Temp in celcius
   
    ztc5 = ptf5(iobs,ilev) - 273.15_jprb
    ztc  = ptf(iobs,ilev) 

! calculate the water vapour and dry pressure

    zpwet5 = ppresf5(iobs,ilev) * pqf5(iobs,ilev) / (z_eps + (1.0_JPRB - z_eps)*pqf5(iobs,ilev))
    zpwet  = zpwet5/ppresf5(iobs,ilev)*ppresf(iobs,ilev) &
             & + ppresf5(iobs,ilev)*z_eps/(z_eps + (1.0_jprb - z_eps)*pqf5(iobs,ilev))**2*pqf(iobs,ilev)   

! compressibility of moist air

    zterm1_5 = za0+ztc5*(za1+ztc5*za2)
    zterm1   = (za1+2.0_jprb*ztc5*za2)*ztc

    zterm2_5 = zb0+zb1*ztc5
    zterm2   = zb1*ztc

    zterm3_5 = zc0+zc1*ztc5
    zterm3   = zc1*ztc
     
    zpot5 = ppresf5(iobs,ilev)/ptf5(iobs,ilev)
    zpot  = zpot5/ppresf5(iobs,ilev)*ppresf(iobs,ilev) - zpot5/ptf5(iobs,ilev)*ptf(iobs,ilev)
  
    zx5 = zpwet5/ppresf5(iobs,ilev)
    zx  = 1.0_jprb/ppresf5(iobs,ilev)*zpwet - zx5/ppresf5(iobs,ilev)*ppresf(iobs,ilev) 

    zcomp1_5(ilev) = 1.0_JPRB - zpot5*(zterm1_5 + zx5*(zterm2_5 + zx5*zterm3_5)) 
    zcomp1(ilev)   = -(zterm1_5 + zx5*(zterm2_5 + zx5*zterm3_5))*zpot  &
                &   -zpot5*(zterm1 + (zterm2_5 + 2.0_jprb*zx5*zterm3_5)*zx  &
                &   +zx5*(zterm2 + zx5*zterm3))   
   
    zcomp1_5(ilev) = zcomp1_5(ilev) + zpot5**2*(zd + zx5**2*ze)
    zcomp1(ilev)   = zcomp1(ilev) + 2.0_jprb*zpot5*(zd + zx5**2*ze)*zpot + &
                   & 2.0_jprb*zpot5**2*zx5*ze*zx   
       
  ENDDO   

! 
    
  DO ilev = 1, klev

    IF (ilev == klev) THEN
   
      zcomp_mix_5(ilev) = zcomp1_5(ilev)
      zcomp_mix(ilev)   = zcomp1(ilev)
   
    ELSE
  
! use the mean value of the i and (i+1) levels
   
      zcomp_mix_5(ilev) = 0.5_jprb*(zcomp1_5(ilev)+zcomp1_5(ilev+1))
      zcomp_mix(ilev)   = 0.5_jprb*(zcomp1(ilev)+zcomp1(ilev+1))
     
    ENDIF    

  ENDDO

! calculate geometric height
! Note: KLEV is the bottom level

  DO ilev = klev, 1, -1

    IF (ilev == klev) THEN
    
      zg_5(ilev) = zcomp_mix_5(ilev)*pgeopf5(iobs,ilev)
      zg(ilev)   = zcomp_mix_5(ilev)*pgeopf(iobs,ilev) &
       &           + zcomp_mix(ilev)*pgeopf5(iobs,ilev)
       
    ELSE 
    
      IF (zg_5(ilev+1) == RMDI) THEN 
       
        zg_5(ilev) = zcomp_mix_5(ilev)*pgeopf5(iobs,ilev)
        zg(ilev)   = zcomp_mix_5(ilev)*pgeopf(iobs,ilev) &
         &           + zcomp_mix(ilev)*pgeopf5(iobs,ilev)

      ELSE   
    
        zg_5(ilev) = zg_5(ilev+1) + zcomp_mix_5(ilev)*(pgeopf5(iobs,ilev)-pgeopf5(iobs,ilev+1))   
        zg(ilev)   = zg(ilev+1)   + zcomp_mix_5(ilev)*(pgeopf(iobs,ilev)-pgeopf(iobs,ilev+1)) &  
         &                        + zcomp_mix(ilev)*(pgeopf5(iobs,ilev)-pgeopf5(iobs,ilev+1))   

      ENDIF

    ENDIF 
     
    phgt(iobs,ilev) =z_grat/(z_grat-zg_5(ilev)/z_radius)**2 * zg(ilev)    

  ENDDO

ENDDO   


IF (LHOOK) CALL DR_HOOK('CALC_GEOM_HEIGHT_TL',1,ZHOOK_HANDLE)

END SUBROUTINE CALC_GEOM_HEIGHT_TL
