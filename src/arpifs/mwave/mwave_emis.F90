subroutine mwave_emis (kobs, klev, kmaxchannels, &  ! in    : dimensions    
 & kuse, &                           ! in    : obs to be processed   
 & yd_mwave_phys_fw, yd_mwave_rad)              ! in/out: 2d/3d fields, FW

!**** Observation operator for 
!     4D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer   ECMWF    May 2005

!     1. Call RTTOV-interface of observation operator

!     MWAVE_EMIS is called from MWAVE_SCREEN (ifs/phys_ec)

!     Modifications:
!     September 2006, P. Bauer, Recoded to outsource phys operators to CALLPAR and 
!                               Use new F90   types
!     21-Nov-2007     A. Geer   RTTOV9 compatible
!     16-Apr-2008    Alan Geer  Extension to multiple sensors
!     23-Sep-2008    Alan Geer  Initialisations now done in ec_phys; code is now
!                               diffable with ad and tl versions.
!     09 Mar  2009    W. Bell   Add azimuth angles for windsat-like sensors
!     10-Jun-2009    Alan Geer  Per-channel status flag; normalised polarisation 
!                               difference calculated at 19 and 37 GHz.
!     16-Dec-2009     F. Karbou Surface emissivity estimation
!     11-Aug-2010    Alan Geer  Revised observation & profile indexing
!**** MODULES      

!* KIND     
use parkind1, only: jpim, jprb
use yomhook , only: lhook, dr_hook

!* IFS
use yommwave, only: mwave_phys_type, mwave_rad_type, mwave_id, n_satsens, &
 & mwave_serious, &
 & rscale_snow
use parmwave, only: rmissing_angle, & 
 & imwave_cfrac, rmwave_no_emis
use yomcst  , only: rpi
use yomcoctp, only : nssmi

implicit none

!* Common variables
integer (kind=jpim), intent    (in)    :: kobs, klev, kmaxchannels
integer (kind=jpim), intent    (in)    :: kuse(kobs)

type (mwave_phys_type), intent (inout) :: yd_mwave_phys_fw (kobs)
type (mwave_rad_type) , intent (inout) :: yd_mwave_rad     (:)

!* OTHER
integer (kind=jpim) :: iprof, inproc, inrt, i, inchan, ich, j, jsat, irt
integer (kind=jpim), dimension (kobs) :: jprof, jrt

real    (kind=jprb), dimension (kobs,klev+1) :: zphys_ph_fw
real    (kind=jprb), dimension (kobs,klev)   :: zphys_rfl_fw, zphys_sfl_fw
real    (kind=jprb), dimension (kobs,klev)   :: zphys_cwc_fw, zphys_cic_fw , zphys_cc_fw
real    (kind=jprb), dimension (kobs,klev)   :: zphys_p_fw, zphys_t_fw, zphys_z_fw, zphys_q_fw
real    (kind=jprb), dimension (kobs)        :: zphys_u10_fw, zphys_v10_fw , zphys_t2m_fw , zphys_q2m_fw
real    (kind=jprb), dimension (kobs)        :: zphys_lsm, zphys_sim, zphys_tsfc_fw, zphys_lat, zphys_elevation
real    (kind=jprb), dimension (kobs)        :: zrad_zen

real    (kind=jprb), dimension (kobs,kmaxchannels) :: zrad_tb_fw
real    (kind=jprb), dimension (kobs,kmaxchannels) :: zrad_tb_clr
real    (kind=jprb), dimension (kobs,kmaxchannels,10) :: zrad_emis
real    (kind=jprb), dimension (kobs,kmaxchannels) :: zrad_ee_fw

real    (kind=jprb), dimension (kobs)              :: zcfrac_fw
real    (kind=jprb) :: zemis1, zemis2, zemis3, zemis4


real    (kind=jprb), dimension (kobs) :: znvang
real    (kind=jprb) :: zzeang(1)
integer (kind=jpim) :: iscanpos(1)


logical :: llprocess

! adjustment variables
real (kind=jprb) :: zhook_handle

!* INTERFACES
#include "hsatang.intfb.h"
#include "mwave_cpfrac.intfb.h"

if (lhook) call dr_hook ('MWAVE_EMIS',0,zhook_handle)

!* Loop over all satellite/sensor combinations
do jsat = 1, n_satsens

  inrt     = 0
  inproc   = 0

  inchan = mwave_id (jsat) % nchannels 

  do j = 1, kobs
    i = kuse(j)

    ! call RTTOV one satellite at a time
    if( yd_mwave_rad (i) % isat /= jsat ) cycle 

    !* Process any profile with at least one channel with no serious errors
    llprocess = .false.
    do ich = 1, inchan
      if ( .not. mwave_serious(yd_mwave_rad (i) % screen(ich)) ) then 
        llprocess = .true.
        exit
      endif
    enddo
    if (llprocess) then 

      !* Calculate cloud / precip fraction
      call mwave_cpfrac ( &
       & klev,                       &  ! in  : dimensions   
       & jsat,                       &  ! in : satellite ID (for mwave) 
       & yd_mwave_phys_fw (j),       &  ! in: 2d/3d fields, FW
       & yd_mwave_rad (i) % diag (imwave_cfrac)) ! out: cloud / precip fraction

      inproc = inproc + 1
      jprof (inproc) = i

      inrt = inrt + 1
      jrt(inproc) = inrt

      zphys_p_fw    (inrt,1:klev)   = yd_mwave_phys_fw (j) % p   (1:klev)
      zphys_ph_fw   (inrt,1:klev+1) = yd_mwave_phys_fw (j) % ph  (1:klev+1)
      zphys_t_fw    (inrt,1:klev)   = yd_mwave_phys_fw (j) % t   (1:klev) 
      zphys_z_fw    (inrt,1:klev)   = yd_mwave_phys_fw (j) % z   (1:klev) 
      zphys_q_fw    (inrt,1:klev)   = yd_mwave_phys_fw (j) % q   (1:klev) 

      zphys_rfl_fw  (inrt,1:klev)   = yd_mwave_phys_fw (j) % rfl (1:klev) &
                                  & + yd_mwave_phys_fw (j) % crfl(1:klev)
      zphys_sfl_fw  (inrt,1:klev)   = yd_mwave_phys_fw (j) % sfl (1:klev) * rscale_snow &
                                  & + yd_mwave_phys_fw (j) % csfl(1:klev) * rscale_snow 
      zphys_cwc_fw  (inrt,1:klev)   = yd_mwave_phys_fw (j) % cwc (1:klev) 
      zphys_cic_fw  (inrt,1:klev)   = yd_mwave_phys_fw (j) % cic (1:klev) 
      zphys_cc_fw   (inrt,1:klev)   = yd_mwave_phys_fw (j) % cc  (1:klev)

      zphys_t2m_fw  (inrt) = yd_mwave_phys_fw (j) % t2m
      zphys_q2m_fw  (inrt) = yd_mwave_phys_fw (j) % q2m
      zphys_u10_fw  (inrt) = yd_mwave_phys_fw (j) % u10
      zphys_v10_fw  (inrt) = yd_mwave_phys_fw (j) % v10
      zphys_tsfc_fw (inrt) = yd_mwave_phys_fw (j) % tsk 

      zphys_lsm     (inrt) = yd_mwave_phys_fw (j) % lsm
      zphys_sim     (inrt) = yd_mwave_phys_fw (j) % sim
      zphys_lat     (inrt) = asin( yd_mwave_phys_fw (j) % slat ) * 180.0_JPRB / rpi
      zphys_elevation (inrt) = yd_mwave_phys_fw (j) % orog ! metres

      zcfrac_fw (inrt) = yd_mwave_rad (i) % diag (imwave_cfrac)

      iscanpos         = yd_mwave_rad (i) % scanpos
      call hsatang( 1, 1, 0, mwave_id(jsat) % satseries, NSSMI, &
        & mwave_id(jsat) % satgrp, znvang(inrt), zzeang, iscanpos)

      if ( yd_mwave_rad (i) % zenith /= rmissing_angle ) then 
        ! Zenith angle available from observation data
        zrad_zen (inrt) = yd_mwave_rad (i) % zenith
        else
        ! Fixed zenith angle from hsatang (SSM/I, SSMIS, AMSR-E)
        zrad_zen (inrt) = zzeang(1)
        endif

      zrad_emis(inrt,1:inchan,1)= yd_mwave_rad (i) % obs   (1:inchan) 

      if (zphys_lsm (inrt) > 0.01_JPRB) THEN
        zrad_emis(inrt,1:inchan,7)= 0.9_JPRB
      else
        zrad_emis(inrt,1:inchan,7)= rmwave_no_emis
        endif

      endif
  enddo

  if (inrt > 0) then

    !* RTTOV-SCATT
    call mwave_emis_rttov (klev, inrt, &  ! in: levels, profiles
     &  inchan                           , &  ! in: channels
     &  jsat                             , &  ! in: satellite/sensor index
     &  zphys_p_fw    (1:inrt,:)       , &  ! in: pressure
     &  zphys_ph_fw   (1:inrt,:)       , &  ! in: pressure half levels
     &  zphys_t_fw    (1:inrt,:)       , &  ! in: temperature
     &  zphys_q_fw    (1:inrt,:)       , &  ! in: spec. humidity
     &  zphys_rfl_fw  (1:inrt,:)       , &  ! in: rain flux 
     &  zphys_sfl_fw  (1:inrt,:)       , &  ! in: snow flux
     &  zphys_cwc_fw  (1:inrt,:)       , &  ! in: cloud water content 
     &  zphys_cic_fw  (1:inrt,:)       , &  ! in: cloud ice content 
     &  zphys_cc_fw   (1:inrt,:)       , &  ! in: cloud coverage    
     &  zphys_t2m_fw  (1:inrt)         , &  ! in: 2m-temperature
     &  zphys_q2m_fw  (1:inrt)         , &  ! in: 2m-spec. humdity                            
     &  zphys_u10_fw  (1:inrt)         , &  ! in: 10m-u windspeed
     &  zphys_v10_fw  (1:inrt)         , &  ! in: 10m-v windspeed
     &  zphys_tsfc_fw (1:inrt)         , &  ! in: skin temperature
     &  zphys_lsm     (1:inrt)         , &  ! in: land fraction
     &  zphys_lat     (1:inrt)         , &  ! in: latitude (degrees)
     &  zphys_elevation (1:inrt)       , &  ! in: surface elevation (m)
     &  zrad_zen      (1:inrt)         , &  ! in: satellite zenith angle
     &  zrad_emis    (1:inrt,1:inchan,:), &  ! in/out: emissivity 
     &  zrad_tb_fw    (1:inrt,1:inchan) , &  ! out: TB's
     &  zrad_tb_clr   (1:inrt,1:inchan) , &  ! out: TB's assuming clear sky (forward only)
     &  zcfrac_fw     (1:inrt))              ! out: UNUSED? AJGDB

    !* Restore to kproma-array                     
    do iprof = 1, inproc
      i = jprof (iprof)
      irt = jrt   (iprof) 

      yd_mwave_rad (i) % eesat (1:inchan) = zrad_emis     (irt,1:inchan,2)
      yd_mwave_rad (i) % eemod (1:inchan) = zrad_emis     (irt,1:inchan,3)
      yd_mwave_rad (i) % trans (1:inchan) = zrad_emis     (irt,1:inchan,4)
      yd_mwave_rad (i) % pers2 (1:inchan) = zrad_emis     (irt,1:inchan,5)
      yd_mwave_rad (i) % eesurf (1:inchan) = zrad_emis     (irt,1:inchan,7)

      ! assign emissivity to channels

      if (zphys_lsm (irt) /= 0.0_JPRB) THEN

        zrad_ee_fw (irt,1:inchan) = 0.9_JPRB

        If (mwave_id(jsat) % sensid == 6 ) then
          ! only valid for ssmi
          zemis1=yd_mwave_rad (i) % eesat   (4) 
          zemis2=yd_mwave_rad (i) % eesat   (5)

          if ((zemis1 > 0.0_JPRB).and.(zemis1 <= 1.0_JPRB)) then 
            zrad_ee_fw (irt,1) =  zemis1
            zrad_ee_fw (irt,3) =  zemis1 
            zrad_ee_fw (irt,4) =  zemis1
            zrad_ee_fw (irt,6) =  zemis1
          else
            zrad_ee_fw (irt,1) =  0.955_JPRB
            zrad_ee_fw (irt,3) =  0.955_JPRB 
            zrad_ee_fw (irt,4) =  0.955_JPRB
            zrad_ee_fw (irt,6) =  0.955_JPRB
          endif
          if ((zemis2 > 0.0_JPRB).and.(zemis2 <= 1.0_JPRB)) then 
            zrad_ee_fw (irt,2) =  zemis2
            zrad_ee_fw (irt,5) =  zemis2
            zrad_ee_fw (irt,7) =  zemis2
          else
            zrad_ee_fw (irt,2) =  0.855_JPRB
            zrad_ee_fw (irt,5) =  0.855_JPRB
            zrad_ee_fw (irt,7) =  0.855_JPRB
          endif
        endif

        If (mwave_id(jsat) % sensid == 10 ) then
          ! only valid for ssmis 

          ! emissivity at 50V is given to temperature channels
          zemis1=yd_mwave_rad (i) % eesat   (1) 
          zemis2=yd_mwave_rad (i) % eesat   (16)
          zemis3=yd_mwave_rad (i) % eesat   (15) 
          zemis4=yd_mwave_rad (i) % eesat   (18) 

          if ((zemis1 > 0.0_JPRB).and.(zemis1 <= 1.0_JPRB)) then 
            zrad_ee_fw (irt,1:7) =  zemis1 
            zrad_ee_fw (irt,19:inchan) =  zemis1
          else
            zrad_ee_fw (irt,1:7) =  0.955_JPRB 
            zrad_ee_fw (irt,19:inchan) =  0.955_JPRB
          endif
          ! emissivities at 37GHz are given to 19,22 
          ! emissivities at 37H are given to humidity channels 
          if ((zemis2 > 0.0_JPRB).and.(zemis2 <= 1.0_JPRB)) then 
            zrad_ee_fw (irt,13) =  zemis2
            zrad_ee_fw (irt,16) =  zemis2
            zrad_ee_fw (irt,14) =  zemis2 
            zrad_ee_fw (irt,17) =  zemis2 
          else
            zrad_ee_fw (irt,13) =  0.955_JPRB
            zrad_ee_fw (irt,16) =  0.955_JPRB
            zrad_ee_fw (irt,14) =  0.955_JPRB 
            zrad_ee_fw (irt,17) =  0.955_JPRB 
          endif
          if ((zemis4 > 0.0_JPRB).and.(zemis4 <= 1.0_JPRB)) then 

            zrad_ee_fw (iprof,8:11) =  zemis4
          else
            if ((zemis3 > 0.0_JPRB).and.(zemis3 <= 1.0_JPRB)) then
              zrad_ee_fw (irt,8:11) =  zemis3- 0.01_JPRB 
            else
              zrad_ee_fw (irt,8:11) =  0.855_JPRB
            endif
          endif
          if ((zemis3 > 0.0_JPRB).and.(zemis3 <= 1.0_JPRB)) then 
            zrad_ee_fw (irt,12) =  zemis3
            zrad_ee_fw (irt,15) = zemis3
            zrad_ee_fw (irt,18) =  zemis3
          else
            zrad_ee_fw (irt,12) =  0.855_JPRB
            zrad_ee_fw (irt,15) = 0.855_JPRB
            zrad_ee_fw (irt,18) =  0.855_JPRB
          endif

        endif
        If (mwave_id(jsat) % sensid == 9 ) then
          ! only valid for tmi
          zemis1= yd_mwave_rad (i) % eesat   (6)
          zemis2= yd_mwave_rad (i) % eesat   (7)
          ! emissivities at 37GHz are given to all channels
          if ((zemis1 > 0.0_JPRB).and.(zemis1 <= 1.0_JPRB)) then 
            zrad_ee_fw (irt,1) =  zemis1
            zrad_ee_fw (irt,3) =  zemis1
            zrad_ee_fw (irt,5) =  zemis1
            zrad_ee_fw (irt,8) =  zemis1
            zrad_ee_fw (irt,6) =  zemis1
          else
            zrad_ee_fw (irt,1) =  0.955_JPRB
            zrad_ee_fw (irt,3) =  0.955_JPRB
            zrad_ee_fw (irt,5) =  0.955_JPRB
            zrad_ee_fw (irt,8) =  0.955_JPRB
            zrad_ee_fw (irt,6) =  0.955_JPRB
          endif


          if ((zemis2 > 0.0_JPRB).and.(zemis2 <= 1.0_JPRB)) then 
            zrad_ee_fw (irt,2) =  zemis2
            zrad_ee_fw (irt,4) =  zemis2
            zrad_ee_fw (irt,7) =  zemis2
            zrad_ee_fw (irt,9) =  zemis2
          else
            zrad_ee_fw (irt,2) =  0.855_JPRB
            zrad_ee_fw (irt,4) =  0.855_JPRB
            zrad_ee_fw (irt,7) =  0.855_JPRB
            zrad_ee_fw (irt,9) =  0.855_JPRB
          endif

        endif
        If (mwave_id(jsat) % sensid == 17 ) then
          ! only valid for tmi
          zemis1= yd_mwave_rad (i) % eesat   (9)
          zemis2= yd_mwave_rad (i) % eesat   (10)
          ! emissivities at 37GHz are given to all channels
          if ((zemis2 > 0.0_JPRB).and.(zemis2 <= 1.0_JPRB)) then 
            zrad_ee_fw (irt,1) = zemis1
            zrad_ee_fw (irt,3) = zemis1
            zrad_ee_fw (irt,5) = zemis1
            zrad_ee_fw (irt,7) = zemis1
            zrad_ee_fw (irt,9) = zemis1
          else
            zrad_ee_fw (irt,1) = 0.955_JPRB
            zrad_ee_fw (irt,3) = 0.955_JPRB
            zrad_ee_fw (irt,5) = 0.955_JPRB
            zrad_ee_fw (irt,7) = 0.955_JPRB
            zrad_ee_fw (irt,9) = 0.955_JPRB
          endif

          if ((zemis2 > 0.0_JPRB).and.(zemis2 <= 1.0_JPRB)) then 
            zrad_ee_fw (irt,2) =  zemis2
            zrad_ee_fw (irt,4) =  zemis2
            zrad_ee_fw (irt,6) =  zemis2
            zrad_ee_fw (irt,8) =  zemis2  
            zrad_ee_fw (irt,10) = zemis2
          else
            zrad_ee_fw (irt,2) =  0.855_JPRB
            zrad_ee_fw (irt,4) =  0.855_JPRB
            zrad_ee_fw (irt,6) =  0.855_JPRB
            zrad_ee_fw (irt,8) =  0.855_JPRB
            zrad_ee_fw (irt,10) = 0.855_JPRB
          endif

        endif

      else
        zrad_ee_fw(irt,:)= rmwave_no_emis
      endif

      yd_mwave_rad (i) % pers1 (1:inchan) = zrad_ee_fw (irt,1:inchan)
    enddo


  endif


enddo

if (lhook) call dr_hook ('MWAVE_EMIS',1,zhook_handle) 

end subroutine mwave_emis
