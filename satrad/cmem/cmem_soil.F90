SUBROUTINE CMEM_SOIL (cmem_var)

! Purpose :
! -------
!   CMEM SOIL MODULE
!   Calculate surface emissivity 
   
! Interface :
! ---------

! Externals :
! ---------
!   dielco_sub.F90 : contains all dielectric models
!   smref_sub.F90 : contains models for smooth surface reflectivity
!   rghref_sub.F90 : contains models for rough surface reflectivity

! Method :
!-------

! Reference :
! ---------

! Author :
! ------
!   23-Aug-2006 Thomas Holmes   *ECMWF*
! Revised:      
!     Patricia de Rosnay    August 2007
!                           Nov 2008 (Tskin for water bodies: lakes and sea)
!     Joaquin Munoz Sabater Feb 2010 --> Adapted for IFS interface

! Modifications :
! -------------
! End Modifications

!   alpha : fitting parameter (Wang and Schmugge, 1980)
! z : depth of center of layer [m]
! dz : layer thickness [m]
!   medium : choose pure water (0), sea water (1), soil water (2)
!   isal : choose model for diel_wat, stogryn (1), Klein&Swift (2)
!------------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMLUN   , ONLY : NULOUT
USE YOMCMEMTYPES
USE YOMCMEMPAR 

IMPLICIT NONE

TYPE(CMEM_FIELDS) , INTENT(INOUT)  :: cmem_var

INTEGER(KIND=JPIM) :: i
INTEGER(KIND=JPIM) :: medium, isal
REAL(KIND=JPRB) :: frostfrac, sal
REAL(KIND=JPRB) :: z, dz, zb1, zb2, zb3
COMPLEX(KIND=JPRB) :: ew, j

! Local variables (structure type)
! Soil
  REAL(KIND = JPRB) :: tb_soil (2)  
  REAL(KIND = JPRB), POINTER :: tsoil (:)
  REAL(KIND = JPRB) :: tsoildeep
  REAL(KIND = JPRB) :: tc
  REAL(KIND = JPRB), POINTER :: zsoil (:)
  REAL(KIND = JPRB) :: z1
  REAL(KIND = JPRB) :: z2
  REAL(KIND = JPRB) :: z3  
  REAL(KIND = JPRB) :: wc1
  REAL(KIND = JPRB), POINTER :: wcsoil (:)
  REAL(KIND = JPRB) :: wc
  REAL(KIND = JPRB) :: t_eff(2)
  REAL(KIND = JPRB) :: surf_emis (2)
  REAL(KIND = JPRB) :: r_r (2)
  REAL(KIND = JPRB) :: r_s (2)
  REAL(KIND = JPRB) :: tsd (2)
  REAL(KIND = JPRB) :: p
  REAL(KIND = JPRB) :: rho_b
  REAL(KIND = JPRB) :: sand
  REAL(KIND = JPRB) :: clay
  REAL(KIND = JPRB) :: wp
  REAL(KIND = JPRB) :: alpha
  REAL(KIND = JPRB) :: sal_soil
  REAL(KIND = JPRB) :: sal_wat
  REAL(KIND = JPRB) :: hrmodel
  REAL(KIND = JPRB) :: eps_0
  REAL(KIND = JPRB) :: eps_winf
  COMPLEX(KIND=JPRB) :: eps
  COMPLEX(KIND=JPRB),POINTER :: eps_soil(:)
  COMPLEX(KIND=JPRB) :: er
  COMPLEX(KIND=JPRB) :: ef
  INTEGER(KIND=JPIM) :: JLAYER
! General fields
  REAL(KIND = JPRB),POINTER :: ftskin (:)
  REAL(KIND = JPRB),POINTER :: ftlake (:)
  REAL(KIND = JPRB),POINTER :: ftsurf (:)
  REAL(KIND = JPRB),POINTER :: ftl2 (:)
  REAL(KIND = JPRB),POINTER :: ftdeep (:) 
  REAL(KIND = JPRB),POINTER :: fwc (:)
  REAL(KIND = JPRB),POINTER :: fwc2 (:)
  REAL(KIND = JPRB),POINTER :: fwc3 (:)
  REAL(KIND = JPRB),POINTER :: fsand (:)
  REAL(KIND = JPRB),POINTER :: fclay (:)
  REAL(KIND = JPRB),POINTER :: frho_b (:)
  REAL(KIND = JPRB),POINTER :: fp (:)
  REAL(KIND = JPRB),POINTER :: fWP (:)
  REAL(KIND = JPRB),POINTER :: falpha (:)
  REAL(KIND = JPRB),POINTER :: fteffC (:,:)
  REAL(KIND = JPRB),POINTER :: fh (:)
  REAL(KIND = JPRB),POINTER :: fsal_wat (:)
  INTEGER(KIND = JPIM)      :: JJ
  INTEGER(KIND = JPIM)      :: JCMEMTILE

#include "dielice_sub.h"
#include "dielwat_sub.h"
#include "fresnel_sub.h"
#include "teff_sub.h"
#include "dielsoil_sub.h"
#include "wilheit_sub.h"
#include "rghref_sub.h"

! Define local variables and pointers (CMEM structure_type):
!----------------------------
! Soil
  tb_soil (:) = cmem_var % soils % tb_soil (:)
       tsoil => cmem_var % soils % tsoil
    tsoildeep = cmem_var % soils % tsoildeep
           tc = cmem_var % soils % tc
       zsoil => cmem_var % soils % zsoil
           z1 = cmem_var % soils % z1
           z2 = cmem_var % soils % z2
           z3 = cmem_var % soils % z3 
          wc1 = cmem_var % soils % wc1
      wcsoil => cmem_var % soils % wcsoil
           wc = cmem_var % soils % wc
    t_eff (:) = cmem_var % soils % t_eff (:)
surf_emis (:) = cmem_var % soils % surf_emis (:)
      tsd (:) = cmem_var % soils % tsd (:)
            p = cmem_var % soils % p
        rho_b = cmem_var % soils % rho_b
         sand = cmem_var % soils % sand
         clay = cmem_var % soils % clay
           wp = cmem_var % soils % wp
        alpha = cmem_var % soils % alpha
     sal_soil = cmem_var % soils % sal_soil  
      sal_wat = cmem_var % soils % sal_wat
      hrmodel = cmem_var % soils % hrmodel
          eps = cmem_var % soils % eps
        eps_0 = cmem_var % soils % eps_0
     eps_winf = cmem_var % soils % eps_winf
    eps_soil => cmem_var % soils % eps_soil
           er = cmem_var % soils % er
           ef = cmem_var % soils % ef
       JLAYER = cmem_var % soils % JLAYER
! General fields
       ftskin => cmem_var % ftskin
       ftlake => cmem_var % ftlake
       ftsurf => cmem_var % ftsurf
         ftl2 => cmem_var % ftl2 
       ftdeep => cmem_var % ftdeep 
          fwc => cmem_var % fwc
         fwc2 => cmem_var % fwc2
         fwc3 => cmem_var % fwc3
        fsand => cmem_var % fsand
        fclay => cmem_var % fclay
       frho_b => cmem_var % frho_b
           fp => cmem_var % fp
          fWP => cmem_var % fWP 
       falpha => cmem_var % falpha
       fteffC => cmem_var % fteffC
           fh => cmem_var % fh
     fsal_wat => cmem_var % fsal_wat
           JJ =  cmem_var % JJ
    JCMEMTILE =  cmem_var % JCMEMTILE


!------------------------------------------------------------------------------
! 0.0 Initialize
!------------------------------------------------------------------------------

surf_emis(:) = (/0.,0./)
tb_soil(:) = (/0.,0./)
    
! 1. Input from datafields
!    ---------------------
 wc1 = fwc(JJ)
 sand = fsand(JJ)
 clay = fclay(JJ)
 rho_b = frho_b(JJ)
 p = fp(JJ)
 sal_wat = fsal_wat(JJ)

!ALLOCATE (eps_soil(nlay_soil))
!ALLOCATE (zsoil(nlay_soil))
!!ALLOCATE (tsoil(nlay_soil))
!ALLOCATE (wcsoil(nlay_soil))

zsoil(1) = z1
tsoil(1) = ftsurf(JJ) 
wcsoil(1) = wc1 

IF (nlay_soil > 1) THEN
  zb1 = (z2-z1)/2.
  zb2 = (z3-z2)/2.
  zb3 = 1.
  dz = zb3/(nlay_soil)
  z = -dz/2.
  DO JLAYER = 1,nlay_soil
   zsoil(JLAYER) = dz*100.
   z = z + dz   
   IF (z <= z1) THEN
     tsoil(JLAYER) = ftsurf(JJ)
     wcsoil(JLAYER) = wc1
   ELSEIF (z <= z2) THEN
     tsoil(JLAYER) = ftsurf(JJ) + &
                &   (ftl2(JJ)-ftsurf(JJ)) * ((z-z1)/(z2-z1))
     wcsoil(JLAYER) = wc1 + (fwc2(JJ)-wc1) * ((z-z1)/(z2-z1))
   ELSEIF (z <= z3) THEN
     tsoil(JLAYER) = ftl2(JJ) + &
                &   (ftdeep(JJ)-ftl2(JJ)) * ((z-z2)/(z3-z2))
     wcsoil(JLAYER) = fwc2(JJ) + (fwc3(JJ)-fwc2(JJ)) * ((z-z2)/(z3-z2))
   ELSE
     tsoil(JLAYER) = ftdeep(JJ)
     wcsoil(JLAYER) = fwc3(JJ)
   ENDIF
  ENDDO
ENDIF

! 2. Compute Smooth Surface Reflectivity of surface
!    -----------------------------------------------
TILE: SELECT CASE (JCMEMTILE)  

! 2A. Water tile
!------------------------------------------------------------------------------
  CASE ( 7 ) TILE
    fh(JJ) = 0.
    
    ! 2A.1 Effective temperature : tsea = tsoil1 (sea+ice)  
    !t_eff(:) = (/ftskin(JJ),ftskin(JJ)/)
    t_eff(:) = (/ftlake(JJ),ftlake(JJ)/)
    
    ! 2A.2 Compute Dielectric Constant of surface medium
    SELECT CASE ( ((t_eff(1)-tfreeze) < -0.5) )
      CASE ( .TRUE. )  ! water is pure ice
        cmem_var % soils % t_eff (:) = t_eff (:)
        CALL DIEL_ICE (t_eff(1),ew)
        t_eff (:) = cmem_var % soils % t_eff (:)  

      CASE DEFAULT
        medium = 1
        isal = 2
        cmem_var % soils % rho_b = rho_b
        cmem_var % soils % sand  = sand
        CALL DIEL_WAT (cmem_var,medium,isal,t_eff(1)-tfreeze,sal_wat,ew)
       rho_b = cmem_var % soils % rho_b 
        sand = cmem_var % soils % sand  

    END SELECT
      
    ! 2A.3. Compute Smooth Surface Reflectivity
    CALL FRESNEL (cmem_var,ew)           
       ! transfer smooth surface reflectivity to structure variable
         r_s (:) = cmem_var % soils % r_s (:)

     tsd  = (/-9.99,-9.99/)  
     fteffC(JJ,1)=tsd(1)
     fteffC(JJ,2)=t_eff(1)
    
! 2B. Soil tiles
!------------------------------------------------------------------------------
  CASE ( :6 ) TILE
  
    ! 2B.1 Effective temperature of soil medium
    SELECT CASE (CITEFF)
      CASE ( 'Tsoil' )
        t_eff(1) = tsoil(1)
      CASE ( 'Choudhury', 'Wigneron','Holmes' )

        ! This is safer way  
        cmem_var % soils % t_eff (:) = t_eff (:)     
        cmem_var % soils % wc1 = wc1
        cmem_var % soils % p   = p
        CALL TEFF_SUB(cmem_var,tsoil(1),tsoildeep)
         ! Recover temp effective from structure type
        t_eff (:) = cmem_var % soils % t_eff (:)
                p = cmem_var % soils % p

    END SELECT
    t_eff(2) = t_eff(1) ! h- and v-pol. are equal

  ! 2B.2 Compute Dielectric Constant of soil medium
  DO JLAYER = 1, nlay_soil   
    ! Temperature of soil JLAYER
    SELECT CASE (CITDIEL)
      CASE ( 'Teff' )  
        tc = t_eff(1) - tfreeze
      CASE ( 'Tsurf' )  
        tc = tsoil(JLAYER) - tfreeze
    END SELECT    
    ! Water content of soil JLAYER
    wc = wcsoil(JLAYER)
    ! dielectric constant of surface medium  

    DRY: SELECT CASE ((wc < 0.02) .AND. (sand > 90.) .AND. fghz<10.)
    
      CASE ( .TRUE. ) DRY ! Microwave 1-10GHz permittivity of dry sand (matzler '98)    
          j = (0.,1.)     !   relaxation frequency of 0.27 GHz 
          eps = 2.53 + (2.79 - 2.53) / (1. - j * (fghz/0.27)) + j * 0.002
  
      CASE DEFAULT DRY
        ! Calculate dielectric constant of soil water
        ICE: SELECT CASE ( (tc < -0.5) )
          CASE ( .TRUE. ) ICE
            CALL DIEL_ICE (tc+tfreeze,ew)
          CASE DEFAULT ICE
            isal = 2
            medium = 2
           cmem_var % soils % rho_b = rho_b
           cmem_var % soils % sand  = sand
           cmem_var % soils % clay  = clay
           cmem_var % soils % wc    = wc
          CALL DIEL_WAT (cmem_var,medium,isal,tc,sal_soil,ew)
!           rho_b = cmem_var % soils % rho_b 
!            sand = cmem_var % soils % sand  

        END SELECT ICE
        ! dielectric of surface medium    
        SELECT CASE (CIDIEL)
          CASE ( 'Wang' )  
            wp = fWP(JJ)
            alpha = falpha(JJ)
            ! Safer way, return local value to structure-type:
            cmem_var % soils % p = p
            cmem_var % soils % eps = eps
            cmem_var % soils % alpha = alpha
            cmem_var % soils % wc = wc
            cmem_var % soils % wp = wp
            CALL DIELWANG (cmem_var,ew)
            ! retrieve computed dielectric value
            eps = cmem_var % soils % eps  
          CASE ( 'Dobson' )      
            cmem_var % soils % eps   = eps
            cmem_var % soils % rho_b = rho_b
            cmem_var % soils % sand  = sand
            cmem_var % soils % clay  = clay
            cmem_var % soils %   wc  = wc
            CALL DIELDOBSON (cmem_var,ew)
            ! retrieve computed dielectric value
            eps = cmem_var % soils % eps  

          CASE ( 'Mironov')
           cmem_var % soils % clay  = clay
           cmem_var % soils %   wc  = wc
           cmem_var % soils % eps_0 = eps_0 
           cmem_var % soils % eps_winf = eps_winf
           cmem_var % soils % eps = eps 
           CALL DIELMIRONOV (cmem_var) 
           ! retrieve computed dielectric value
           eps = cmem_var % soils % eps  

        END SELECT    

     END SELECT DRY
     
     ! mix dielectric constant of frozen and non-frozen soil
     IF (tc < -5.) THEN ! frozen soil
       frostfrac = 1.
     ELSEIF (tc < -0.5) THEN
       frostfrac = 0.5
     ELSE 
       frostfrac = 0.
     ENDIF
     eps = eps * (1.-frostfrac) + ef * frostfrac 
     eps_soil(JLAYER) = eps
     
  ENDDO

  ! 2B.3. Compute Smooth Surface Reflectivity
  !       -----------------------------------
  SELECT CASE (CISMR)
    CASE ( 'Fresnel' )  
      CALL FRESNEL (cmem_var,eps_soil(1))   
       ! transfer smooth surface reflectivity to structure variable
       r_s (:) = cmem_var % soils % r_s (:)
       tsd  = (/-9.99,-9.99/)   
    CASE ( 'Wilheit' ) 
      cmem_var % soils % t_eff (:) = t_eff (:)
      cmem_var % soils % tsd (:)   = tsd (:)
      cmem_var % soils % r_s (:)   = r_s (:)
      CALL WILHEIT (cmem_var)
       r_s (:) = cmem_var % soils % r_s (:)
     t_eff (:) = cmem_var % soils % t_eff (:)
       tsd (:) = cmem_var % soils % tsd (:)
      fteffC(JJ,1)=tsd(1)
      fteffC(JJ,2)=t_eff(1)
  END SELECT
   

IF (LGPRINT) WRITE(NULOUT,*) '--- REFLSOL :',r_s(:)

END SELECT TILE 


!------------------------------------------------------------------------------

! 4. Compute Rough Surface Reflectivity
!   ----------------------------------
IF (hrmodel == 0. .AND. ip_Q == 0. ) THEN
  r_r (:) = cmem_var % soils % r_r (:)
  r_r(:) = r_s(:)
ELSE
  SELECT CASE (CIRGHR)
    CASE ( 'No' )  
      r_r (:) = cmem_var % soils % r_r (:)
      r_r(:) = r_s(:)
    CASE ( 'Choudhury','Wsimple','Wtexture','Wigneron' ) 
      CALL RGHCHOU (cmem_var)
      r_r (:) = cmem_var % soils % r_r (:)
    CASE ( 'Wegmueller' )
      CALL RGHWEGM (cmem_var)
      r_r (:) = cmem_var % soils % r_r (:)
  END SELECT
ENDIF
IF (LGPRINT) WRITE(NULOUT,*) '--- REFL ROUGH:', r_r

! 5. Compute Surface Emissivity 
!   ------------------------------
DO i = 1,2    ! h- and v-polarization
  surf_emis(i) = 1.0 - r_r(i)
ENDDO

! 6. Compute surface brightness temperatures
!     --------------------------------------
DO i = 1,2    ! h- and v-polarization
  tb_soil(i) = t_eff(i) * surf_emis(i)
ENDDO
IF (LGPRINT) WRITE(NULOUT,*) '--- Tb soil :', tb_soil

! 7. Clean
!    -----
!DEALLOCATE (eps_soil)
!DEALLOCATE (zsoil)
!!DEALLOCATE (tsoil)
!DEALLOCATE (wcsoil) 

  ! 8. Save computed emissivity and TB in structure-type variables
  cmem_var % soils % tb_soil (:)   = tb_soil (:)
  cmem_var % soils % surf_emis (:) = surf_emis (:)
      cmem_var % soils % t_eff (:) = t_eff (:)
        cmem_var % soils % r_r (:) = r_r (:)


END SUBROUTINE CMEM_SOIL
