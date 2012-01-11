SUBROUTINE CMEM_MAIN (klevs, kproma  ,& ! in: soil levels, profiles
           ! & cmem_var               ,& ! inout: cmem_variables in structure to avoid variables not saved per THREAD
            & phys_sm_fw             ,& ! in: soil moisture 
            & phys_st_fw             ,& ! in: soil temperature
            & phys_skt_fw            ,& ! in: skin temperature
            & phys_t2m_fw            ,& ! in: 2m temperature
            & phys_sndt_fw           ,& ! in: snow density
            & phys_sndp_fw           ,& ! in: snow depth
            & phys_laih_fw           ,& ! in: LAI high vegetation
            & phys_lail_fw           ,& ! in: LAI low vegetation
            & phys_fch_fw            ,& ! in: fraction cover high vegetation
            & phys_fcl_fw            ,& ! in: fraction cover low vegetation
            & phys_vegth_fw          ,& ! in: high vegetation type
            & phys_vegtl_fw          ,& ! in: low vegetation type
            & phys_or_fw             ,& ! in: geopotential at surface (orography)
            & phys_lsm_fw            ,& ! in: land-sea mask
            & phys_stp_fw            ,& ! in: soil type
            & phys_ang_fw            ,& ! in: incidence angle
            & prad_tb_fw )              ! out: TB's

!       PURPOSE.
!       -------
!     CMEM Main program
!     CMEM: Copyright © ECMWF
!     Compute Low frequency passive microwave emission of the surface, 
!     from 1.4 to 20 GHz.
!     Compatible with SMOS (Soil Moisture and Ocean Salinity) 
!
!       INTERFACE :
!       ---------
!
!       EXTERNALS :
!       ---------
!         RD_*    : Read input data
!         CMEM_*  : module of emission model
!         IO_* : read grib and netcdf data
!         WR*  : write output data
!
!       REFERENCES
!      ------------
!      Drusch, M., T. Holmes, P. de Rosnay and G. Balsamo, 2009: 
!      Comparing ERA-40 based L-band brightness temperatures with Skylab observations: 
!      A calibration / validation study using the
!      Community Microwave Emission Model, J. Hydromet., Vol 10, DOI: 10.1175/2008JHM964.1, 2009 
!
!      de Rosnay P., M. Drusch, A. Boone, G. Balsamo, 
!      B. Decharme, P. Harris, Y. Kerr, T. Pellarin, J.
!      Polcher and J.-P. Wigneron, 
!      "The AMMA Land Surface Model Intercomparison 
!      Experiment coupled to the Community Microwave Emission Model: ALMIP-MEM", 
!      J. Geophys. Res., Vol 114, doi:10.1029/2008JD010724, 2009  
!
!      AUTHOR.
!      --------
!     Thomas Holmes   ECMWF     v0 6/09/06
!     Patricia de Rosnay ECMWF  v1.1 Dec  2007 (Grib and ASCII options)      
!                               v1.2 February 2008 (Netcdf option added)
!                               v1.3 April 2008
!                               v1.4 November 2008 
!                                    December 2008 (Grib API option added)
!                               v2.0 January 2009  (GRIB API version released)
!                               v2.1 March 2009  (gfortran and IFC compatibility)
!     Joaquin Munoz Sabater ECMWF    Dec09 - Mars10   (IFS interface)  
!                               
!------------------------------------------------------------------------------
!
! Modules
 USE YOMLUN, ONLY : NULOUT, NULTMP
! Kind
 USE PARKIND1, ONLY : JPIM, JPRB
! CMEM
 USE YOMCMEMTYPES
 USE YOMCMEMPAR
! 
IMPLICIT NONE
!
!**** VARIABLES
!
!* IN/OUTPUT
!
 INTEGER(KIND=JPIM), INTENT(IN)  :: klevs, kproma
 REAL   (KIND=JPRB), INTENT(IN), DIMENSION (kproma,klevs) ::   phys_sm_fw, phys_st_fw
 REAL   (KIND=JPRB), INTENT(IN), DIMENSION (kproma)       ::   phys_skt_fw, phys_t2m_fw, &
        & phys_sndt_fw, phys_sndp_fw, phys_laih_fw, phys_lail_fw, phys_fch_fw, phys_fcl_fw, &
        & phys_or_fw, phys_lsm_fw, phys_ang_fw
 INTEGER(KIND=JPIM), INTENT(IN), DIMENSION (kproma)     :: phys_vegth_fw, phys_vegtl_fw, phys_stp_fw
 REAL   (KIND=JPRB), INTENT(OUT), DIMENSION (2)    ::   prad_tb_fw
 
!
! Other variables
 INTEGER(KIND=JPIM) :: JJPOL, N, err 
 REAL(KIND = JPRB)  :: RSN(2), ESN(2)
 REAL(KIND = JPRB)  :: tfrac(JPCMEMTILE)
!
 TYPE(CMEM_FIELDS)  :: cmem_var

! Local variables (structure type) : ************************************************
! Atmosphere:
   REAL(KIND = JPRB) :: tb_toa (2)
   REAL(KIND = JPRB) :: tb_tov (2)
   REAL(KIND = JPRB) :: tb_au
   REAL(KIND = JPRB) :: tb_ad
   REAL(KIND = JPRB) :: tau_atm
   REAL(KIND = JPRB) :: tair
! Vegetation
   REAL(KIND = JPRB) :: t_veg 
   REAL(KIND = JPRB) :: wc_veg
   REAL(KIND = JPRB) :: bj
   REAL(KIND = JPRB) :: w_eff (2)
   REAL(KIND = JPRB) :: a_geo (2)
   REAL(KIND = JPRB) :: a_geoL (2)
   REAL(KIND = JPRB) :: a_geoH (2)
   REAL(KIND = JPRB) :: tau_veg (2)
   REAL(KIND = JPRB) :: tauN
   REAL(KIND = JPRB) :: ttv
   REAL(KIND = JPRB) :: tth
   REAL(KIND = JPRB) :: tb_veg (2)
! Soil
   REAL(KIND = JPRB) :: tb_soil (2)  
   REAL(KIND = JPRB) :: tsoildeep
   REAL(KIND = JPRB) :: surf_emis (2)
   REAL(KIND = JPRB) :: r_r (2)
   REAL(KIND = JPRB) :: XMV
   REAL(KIND = JPRB) :: Nrv
   REAL(KIND = JPRB) :: Nrh
   REAL(KIND = JPRB) :: hrmodel
! General fields
  REAL(KIND = JPRB),POINTER :: ftair(:) 
  REAL(KIND = JPRB),POINTER :: ftveg(:) 
  REAL(KIND = JPRB),POINTER :: ftsurf(:) 
  REAL(KIND = JPRB),POINTER :: ftdeep(:) 
  REAL(KIND = JPRB),POINTER :: ftb_soil(:,:)      
  REAL(KIND = JPRB),POINTER :: ftb_toa(:,:)       
  REAL(KIND = JPRB),POINTER :: fsurf_emis(:,:)    
  REAL(KIND = JPRB),POINTER :: ftau_atm(:)  
  REAL(KIND = JPRB),POINTER :: ftb_au(:)  
  REAL(KIND = JPRB),POINTER :: ftb_ad(:)  
  REAL(KIND = JPRB),POINTER :: fsnowd(:) 
  REAL(KIND = JPRB),POINTER :: frsnow(:) 
  integer(kind=jpim),pointer :: mask(:)    
  REAL(KIND = JPRB),POINTER :: ftfrac(:,:)  
  REAL(KIND = JPRB),POINTER :: fNrh_L(:)
  REAL(KIND = JPRB),POINTER :: fNrh_H(:)
  REAL(KIND = JPRB),POINTER :: fNrv_L(:)
  REAL(KIND = JPRB),POINTER :: fNrv_H(:)
  REAL(KIND = JPRB),POINTER :: ftau_veg(:,:)  
  REAL(KIND = JPRB),POINTER :: ftth(:,:)
  REAL(KIND = JPRB),POINTER :: fttv(:,:)
  REAL(KIND = JPRB),POINTER :: fw_effL(:,:)
  REAL(KIND = JPRB),POINTER :: fw_effH(:,:)
  REAL(KIND = JPRB),POINTER :: fhrmodel(:,:)
  REAL(KIND = JPRB),POINTER :: fwc_veg(:,:) 
  REAL(KIND = JPRB),POINTER :: fb(:,:) 
  REAL(KIND = JPRB),POINTER :: ftauN(:,:) 
  INTEGER(KIND = JPIM)      :: JJ
  INTEGER(KIND = JPIM)      :: JCMEMTILE

#include "cmem_setup.h"
#include "rdcmemifs.h"
#include "cmem_init.h"
#include "cmem_soil.h"
#include "cmem_veg.h"
#include "cmem_rtm.h"
#include "cmem_snow.h"
#include "cmem_alloc_types.h" 
#include "cmem_dealloc_types.h"

! Allocation with observations per THREAD
 N = kproma

CALL cmem_alloc_types (N, cmem_var)

! Define pointers
        ftair => cmem_var % ftair
        ftveg => cmem_var % ftveg 
       ftsurf => cmem_var % ftsurf 
       ftdeep => cmem_var % ftdeep 
     ftb_soil => cmem_var % ftb_soil      
      ftb_toa => cmem_var % ftb_toa       
   fsurf_emis => cmem_var % fsurf_emis    
     ftau_atm => cmem_var % ftau_atm  
       ftb_au => cmem_var % ftb_au  
       ftb_ad => cmem_var % ftb_ad  
       fsnowd => cmem_var % fsnowd 
       frsnow => cmem_var % frsnow 
         mask => cmem_var % mask    
       ftfrac => cmem_var % ftfrac  
       fNrh_L => cmem_var % fNrh_L
       fNrh_H => cmem_var % fNrh_H 
       fNrv_L => cmem_var % fNrv_L
       fNrv_H => cmem_var % fNrv_H
     ftau_veg => cmem_var % ftau_veg  
         ftth => cmem_var % ftth
         fttv => cmem_var % fttv
      fw_effL => cmem_var % fw_effL
      fw_effH => cmem_var % fw_effH
     fhrmodel => cmem_var % fhrmodel
      fwc_veg => cmem_var % fwc_veg 
           fb => cmem_var % fb 
        ftauN => cmem_var % ftauN 

!
! 0.1 Model SETUP
! ------------------------------------
!
 CALL CMEM_SETUP (cmem_var,phys_ang_fw,N)

! Allocate variables that need of CMEM_SETUP
    IF (.NOT. ASSOCIATED( cmem_var % soils % tsoil )) THEN 
       ALLOCATE( cmem_var % soils % tsoil(nlay_soil) )
    ENDIF
    IF (.NOT. ASSOCIATED( cmem_var % soils % zsoil )) THEN
       ALLOCATE( cmem_var % soils % zsoil(nlay_soil) )
    ENDIF
    IF (.NOT. ASSOCIATED( cmem_var % soils % wcsoil )) THEN 
      ALLOCATE( cmem_var % soils % wcsoil (nlay_soil) )
    ENDIF
    IF (.NOT. ASSOCIATED( cmem_var % soils % eps_soil )) THEN 
      ALLOCATE( cmem_var % soils % eps_soil (nlay_soil) )
    ENDIF
    IF (.NOT. ASSOCIATED( cmem_var % atmos % fs_tatm )) THEN 
      ALLOCATE ( cmem_var % atmos  % fs_tatm (N,nobs_atm) )
    ENDIF
    IF (.NOT. ASSOCIATED( cmem_var % atmos % fs_R )) THEN 
      ALLOCATE( cmem_var % atmos  % fs_R (N,nobs_atm) )
    ENDIF

!
! 0.2 Define local variables :
!----------------------------
! Atmosphere
   tb_toa (:) = cmem_var % atmos % tb_toa (:)
        tb_au = cmem_var % atmos % tb_au
        tb_ad = cmem_var % atmos % tb_ad
      tau_atm = cmem_var % atmos % tau_atm
         tair = cmem_var % atmos % tair
! Vegetation
        t_veg = cmem_var % veget % t_veg
       wc_veg = cmem_var % veget % wc_veg
           bj = cmem_var % veget % bj
    w_eff (:) = cmem_var % veget % w_eff (:)
    a_geo (:) = cmem_var % veget % a_geo (:)
   a_geoL (:) = cmem_var % veget % a_geoL (:)
   a_geoH (:) = cmem_var % veget % a_geoH (:)
         tauN = cmem_var % veget % tauN
          ttv = cmem_var % veget % ttv
          tth = cmem_var % veget % tth
   tb_veg (:) = cmem_var % veget % tb_veg (:)
! Soil
  tb_soil (:) = cmem_var % soils % tb_soil (:)
    tsoildeep = cmem_var % soils % tsoildeep
surf_emis (:) = cmem_var % soils % surf_emis (:)
      r_r (:) = cmem_var % soils % r_r (:)
          XMV = cmem_var % soils % XMV 
          Nrv = cmem_var % soils % Nrv
          Nrh = cmem_var % soils % Nrh
      hrmodel = cmem_var % soils % hrmodel
! General fields
           JJ =  cmem_var % JJ
    JCMEMTILE =  cmem_var % JCMEMTILE
!
! 1. Get information on the input files and allocate variables accordingly
!------------------------------------------------------------------------------
!  
! Read input file and get information on grid size N 
!
!
!SELECT CASE ( CFINOUT )
!
!  CASE ( 'gribex' )
!  
!   CALL RDCMEMGRIBEXINFO
!
!  CASE ( 'gribapi' )
!  
!   CALL RDCMEMGRIBAPIINFO
!
!  CASE ( 'ascii' )
!
!  CALL RDCMEMASCIIINFO
!
!  CASE ( 'netcdf' )
!  
!  CALL RDCMEMNETCDFINFO
!
!END SELECT
!
!
! 2. Read input data
!      ---------------
!
SELECT CASE (CFINOUT)
!
!  CASE ('gribex')
!
!   CALL RDCMEMGRIBEX
!
!  CASE ('gribapi')
!
!   CALL RDCMEMGRIBAPI
!
!  CASE ('ascii')
!  
!   CALL RDCMEMASCII
!
!  CASE ('netcdf')
!
!   CALL RDCMEMNETCDF
!
  CASE ('IFS')
!
   CALL RDCMEMIFS(klevs, kproma      ,& ! in: soil levels, profiles
            & cmem_var               ,& ! inout : CMEM variables
            & phys_sm_fw             ,& ! in: soil moisture 
            & phys_st_fw             ,& ! in: soil temperature
            & phys_skt_fw            ,& ! in: skin temperature
            & phys_t2m_fw            ,& ! in: 2m temperature
            & phys_sndt_fw           ,& ! in: snow density
            & phys_sndp_fw           ,& ! in: snow depth
            & phys_laih_fw           ,& ! in: LAI high vegetation
            & phys_lail_fw           ,& ! in: LAI low vegetation
            & phys_fch_fw            ,& ! in: fraction cover high vegetation
            & phys_fcl_fw            ,& ! in: fraction cover low vegetation
            & phys_vegth_fw          ,& ! in: high vegetation type
            & phys_vegtl_fw          ,& ! in: low vegetation type
            & phys_or_fw             ,& ! in: geopotential at surface (orography)
            & phys_lsm_fw            ,& ! in: land-sea mask
            & phys_stp_fw            ,& ! in: soil type
            & phys_ang_fw)              ! in: incidence angle   
!
END SELECT
!
!
! 2.1 Compute atmospheric and vegetation optical depth,  and soil roughness 
!
CALL CMEM_INIT (cmem_var, kproma)
!
! 2.0 deallocate variables that are not useful anymore
!
!DEALLOCATE (fwater) ! read in RD_frac used in RD_soil
!DEALLOCATE (fTVL)   ! read in RD_frac used in RD_veg 
!DEALLOCATE (fTVH)   ! read in RD_frac used in RD_veg
!DEALLOCATE (fs_laiL) ! read in RD_frac used in RD_veg
!
!DEALLOCATE (fZ)
!
!SELECT CASE (CIATM)
!    CASE ( 'Liebe' )
!    DEALLOCATE (fs_spres)
!    DEALLOCATE (fs_R)
!    DEALLOCATE (fs_tatm)
!    DEALLOCATE (r_atm)
!    DEALLOCATE (p_atm)
!    DEALLOCATE (z_atm)
!    DEALLOCATE (t_atm)
!    DEALLOCATE (rh_atm)
!    DEALLOCATE (ah)
!END SELECT
!
!
IF (LGPRINT) WRITE(NULOUT,*) 'CMEM_main, end of 1.2'
!

!
! 3. Compute toa brightness temperatures
!    -----------------------------------
!
FIELD: DO JJ = 1, N 

!  
! 3.1 Initialize
!---------------
!
tb_soil(:) = (/0.,0./)
tb_veg(:) = (/0.,0./)
tb_toa(:) = (/0.,0./)
fsurf_emis(JJ,:) = (/0.,0./) 
ftb_soil(JJ,:) = (/0.,0./) 
ftau_veg(JJ,:) = (/0.,0./) 
!  
SELECT CASE (MASK(JJ))  
!
  CASE ( 0_JPIM )    ! points on which TB is not computed (merge MASK_AUTO and MASK_OCEAN)
!
    CYCLE
!
  CASE ( 1_JPIM )    ! points on which TB is computed
!
! Cell values
  tfrac(:) = (ftfrac(JJ,:))
  tau_atm = ftau_atm(JJ) / costheta
  tb_au = ftb_au(JJ)
  tb_ad = ftb_ad(JJ)
!  IF (LGPRINT)  WRITE(NULOUT,*) '--- TBSKY up:' ,tb_au
!  IF (LGPRINT)  WRITE(NULOUT,*) '--- TBSKY down:' ,tb_ad
!  WRITE(NULOUT,*) '--- TBSKY up:' ,tb_au
!  WRITE(NULOUT,*) '--- TBSKY down:' ,tb_ad
  t_veg = ftveg(JJ)
  tair = ftair(JJ)
!
!
  DO JCMEMTILE = 1, JPCMEMTILE 
!
    IF (ftfrac(JJ,JCMEMTILE) == 0.)   CYCLE  
!
IF (LGPRINT) WRITE(NULOUT,*) '----------- Tile',JCMEMTILE

    ! transfer tile number to subroutines
    cmem_var % JCMEMTILE = JCMEMTILE
!
! 3.2 Compute surface emissivity    
!
    ! Transfer emissivity and tb value to structure variable
    cmem_var % soils % surf_emis (:) = surf_emis (:)
    cmem_var % soils % tb_soil (:)   = tb_soil (:)
    cmem_var % JJ = JJ

    SELECT CASE (JCMEMTILE)  
      CASE ( 1,2 )
        Nrh = fNrh_L(JJ)
        Nrv = fNrv_L(JJ)
        hrmodel = fhrmodel(JJ,1)
        tsoildeep = ftdeep(JJ)
        cmem_var % soils % tsoildeep  = tsoildeep
        cmem_var % soils % hrmodel    = hrmodel
        cmem_var % soils % Nrh        = Nrh
        cmem_var % soils % Nrv        = Nrv
          CALL CMEM_SOIL (cmem_var)
!
      CASE ( 6 )
        Nrh = fNrh_H(JJ)
        Nrv = fNrv_H(JJ)
        hrmodel = fhrmodel(JJ,2)
        tsoildeep = ftsurf(JJ)
        cmem_var % soils % tsoildeep  = tsoildeep
        cmem_var % soils % hrmodel    = hrmodel
        cmem_var % soils % Nrh        = Nrh
        cmem_var % soils % Nrv        = Nrv
          CALL CMEM_SOIL (cmem_var)
!
      CASE (  3, 4 )
        Nrh = fNrh_L(JJ)
        Nrv = fNrv_L(JJ)
        hrmodel = fhrmodel(JJ,1)
        tsoildeep = ftdeep(JJ)
        cmem_var % soils % tsoildeep  = tsoildeep
        cmem_var % soils % hrmodel    = hrmodel
        cmem_var % soils % Nrh        = Nrh
        cmem_var % soils % Nrv        = Nrv
           CALL CMEM_SOIL (cmem_var)
!
      CASE ( 5 )
        Nrh = fNrh_H(JJ)
        Nrv = fNrv_H(JJ)
        hrmodel = fhrmodel(JJ,2)
        tsoildeep = ftdeep(JJ)
        cmem_var % soils % tsoildeep  = tsoildeep
        cmem_var % soils % hrmodel    = hrmodel
        cmem_var % soils % Nrh        = Nrh
        cmem_var % soils % Nrv        = Nrv
           CALL CMEM_SOIL (cmem_var)
!
      CASE ( 7 )
        Nrh = 0.0_JPRB
        Nrv = 0.0_JPRB
        hrmodel = 0.0_JPRB
        tsoildeep = ftdeep(JJ)
        cmem_var % soils % tsoildeep  = tsoildeep
        cmem_var % soils % hrmodel    = hrmodel
        cmem_var % soils % Nrh        = Nrh
        cmem_var % soils % Nrv        = Nrv
          CALL CMEM_SOIL (cmem_var)
!
    END SELECT

        ! Retrieve computed values
        surf_emis (:) = cmem_var % soils % surf_emis (:)
          tb_soil (:) = cmem_var % soils % tb_soil (:)
              r_r (:) = cmem_var % soils % r_r (:)
!                   JJ = cmem_var % JJ 
!          
! 3.3 Compute vegetation emissivity if present          
!
!
    SELECT CASE (JCMEMTILE)  
      CASE ( 3, 4 )  ! Low vegetation
        w_eff(:) = fw_effL(JJ,:) 
        a_geo = a_geoL 
        wc_veg =  fwc_veg(JJ,1)
        bj =  fb(JJ,1)
        tauN = ftauN(JJ,1)
        tth = ftth(JJ,1)
        ttv = fttv(JJ,1)
        IF (tb_veg(1) == 0.) THEN
           cmem_var % veget % a_geo = a_geo
           cmem_var % veget % t_veg = t_veg
           cmem_var % veget % wc_veg = wc_veg
           cmem_var % veget % tauN  = tauN
           cmem_var % veget % tth  = tth
           cmem_var % veget % ttv  = ttv
           cmem_var % veget % bj   = bj
           cmem_var % veget % w_eff = w_eff
           CALL CMEM_VEG(cmem_var)
           tau_veg (:) = cmem_var % veget % tau_veg (:)
            tb_veg (:) = cmem_var % veget % tb_veg (:)
        ENDIF

     CASE ( 5, 6)  ! High vegetation
        w_eff(:) = fw_effH(JJ,:)
        a_geo = a_geoH 
        wc_veg = fwc_veg(JJ,2)
        bj =  fb(JJ,2)
        tauN = ftauN(JJ,2)
        tth = ftth(JJ,2)
        ttv = fttv(JJ,2)
           cmem_var % veget % a_geo = a_geo
           cmem_var % veget % t_veg = t_veg
           cmem_var % veget % wc_veg = wc_veg
           cmem_var % veget % tauN  = tauN
           cmem_var % veget % tth  = tth
           cmem_var % veget % ttv  = ttv
           cmem_var % veget % bj   = bj
           cmem_var % veget % w_eff = w_eff
        CALL CMEM_VEG(cmem_var)  
        tau_veg (:) = cmem_var % veget % tau_veg (:)
         tb_veg (:) = cmem_var % veget % tb_veg (:)
     CASE ( 1, 2, 7 )
        tau_veg (:) = cmem_var % veget % tau_veg (:)
        tau_veg (:) = (/0.,0./)
         tb_veg (:) = (/0.,0./)
    END SELECT     

!
!
! 3.4 Compute top-of-vegetation brightness temperature
        cmem_var % veget % tau_veg (:) = tau_veg (:)
        cmem_var % veget % tb_veg (:) = tb_veg (:)
        cmem_var % atmos % tb_ad = tb_ad
        cmem_var % soils % tb_soil (:) = tb_soil (:)
        cmem_var % soils % r_r (:) = r_r (:)
    CALL CMEM_RTM (cmem_var)
        tb_tov (:) = cmem_var % atmos % tb_tov (:)
!     
!  3.5 Add snow layer: tb_tov-->tb top-of-snow
!
    SELECT CASE (JCMEMTILE)  
      CASE ( 2_JPIM, 4_JPIM, 6_JPIM )
        XMV = 0.1 ! Snow Moisture, should be from data field
        DO JJPOL = 1,2    ! h- and v-polarization
          RSN(JJPOL)=1._JPRB  - tb_tov(JJPOL) / ftsurf(JJ)
        ENDDO
        cmem_var % soils % XMV = XMV 
        cmem_var % atmos % tb_tov (:) = tb_tov (:)
        CALL CMEM_SNOW(cmem_var,RSN,frsnow(JJ)/1000.,fsnowd(JJ),ESN)
        tb_tov (:) = cmem_var % atmos % tb_tov (:)
    END SELECT    
!    
!
! 3.6 Add vegetation layer for High vegetation over snow
!
    SELECT CASE (JCMEMTILE)  
      CASE ( 6_JPIM )  ! High vegetation, snow
        ! soil
        DO JJPOL = 1,2    ! h- and v-polarization
          r_r(JJPOL)=1. - ESN(JJPOL)
        ENDDO
        tb_soil = tb_tov
        ! vegetation
        w_eff(:) = fw_effH(JJ,:) 
        a_geo = a_geoH 
        wc_veg = fwc_veg(JJ,2)
        bj =  fb(JJ,2)
           cmem_var % veget % tau_veg (:) = tau_veg (:)
           cmem_var % veget % a_geo = a_geo
           cmem_var % veget % t_veg = t_veg
           cmem_var % veget % wc_veg = wc_veg
           cmem_var % veget % tauN  = tauN
           cmem_var % veget % tth  = tth
           cmem_var % veget % ttv  = ttv
           cmem_var % veget % bj   = bj
           cmem_var % veget % w_eff = w_eff
        CALL CMEM_VEG (cmem_var)  
           tau_veg (:) = cmem_var % veget % tau_veg (:)
        ! Tb top-of-vegetation
           cmem_var % veget % tau_veg (:) = tau_veg (:)
           cmem_var % veget % tb_veg (:) = tb_veg (:)
           cmem_var % atmos % tb_ad = tb_ad
           cmem_var % soils % tb_soil (:) = tb_soil (:)
           cmem_var % soils % r_r (:) = r_r (:)
        CALL CMEM_RTM (cmem_var)
           tb_tov (:) = cmem_var % atmos % tb_tov (:)
    END SELECT  
!        
! 3.7 Compute contribution to top-of-atmosphere brightness temperature
!
     tb_toa(:) = tb_toa(:) + ftfrac(JJ,JCMEMTILE) * tb_tov(:)
     fsurf_emis(JJ,:) = fsurf_emis(JJ,:) + ftfrac(JJ,JCMEMTILE) * surf_emis(:)
     ftb_soil(JJ,:) = ftb_soil(JJ,:) + ftfrac(JJ,JCMEMTILE) * tb_soil(:)
!    Diagnostic Tau_veg
     ftau_veg(JJ,:) = ftau_veg(JJ,:) + ftfrac(JJ,JCMEMTILE) * tau_veg(:)   
!
  ENDDO ! end JCMEMTILE
!
!
!   3.7 Top-of-Atmosphere brightness temperature
!
  IF (LGPRINT) WRITE(NULOUT,*) '--- TB no atm:',tb_toa(:)
  ftb_toa(JJ,:) = tb_toa(:) * exp(-tau_atm) + ftb_au(JJ)   
  IF (LGPRINT) WRITE(NULOUT,*) '--- TBTOA:',ftb_toa(JJ,:)
!
!
END SELECT  ! end of mask selection
!
ENDDO FIELD
!
!
! 4. Write outputs 
!-----------------

SELECT CASE (CFINOUT)
!
!  CASE ('gribex')
!
!     CALL WRCMEMGRIBEX
!
!  CASE ('gribapi')
!
!     CALL WRCMEMGRIBAPI
!
!  CASE ('ascii')
!
!    CALL WRCMEMASCII
!
!  CASE ('netcdf')
!
!    CALL WRCMEMNETCDF
!
  CASE ('IFS')
! 
!    CALL WRCMEMIFS
 OUTPUT: DO JJ = 1, N 
            prad_tb_fw(:) = ftb_toa(JJ,:)
         END DO OUTPUT
!
END SELECT


CALL cmem_dealloc_types (cmem_var)


END SUBROUTINE CMEM_MAIN
