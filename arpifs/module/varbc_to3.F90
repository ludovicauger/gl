MODULE varbc_to3
!-----------------------------------------------------------------------
!   VARBC_TO3 - Module for variational bias correction (ozone data)

!   Purpose. 
!   --------
!   Data structures and controls for variational bias correction (ozone data)

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/10/01
!   A. Inness   2009/07/22 Add varno as selection criterion 
!   A. Benedetti 2009/08/15 Activate bias correction for aerosol optical depth (AOD) 
!   R. Dragani  2011/03/19  Can correct profiles defined on variable pressure layers
!   R. Dragani  2011/03/29  Updated MIPAS O3, added MIPAS WV 
!   Paul Poli   2011/03/03  Specify quality control parameters, TO3-only coldstart
!   R. Dragani  2011/10/10  Reorganise the config subroutine. Split Oper and MACC 
!                         yconfig definitions to simplify implementation of future data.
!   A. Benedetti 2012/10/17 Add surface type indicator as selection criterion for AOD bias correction.
!  S. Massart  2012/11/12  Add GHG
!------------------------------------------------------------------------

USE parkind1  , ONLY : JPIM, JPRB
USE yomhook   , ONLY : LHOOK, DR_HOOK
USE yomlun    , ONLY : NULOUT, NULNAM
USE yomsats   , ONLY : SATREO3GRP_TABLE, NSATREO3GRP
USE varbc_pred, ONLY : NPREDCS_TO3, NQCPARMS
USE varbc_table,ONLY : CSTART_MODE
USE yomdb

IMPLICIT NONE

SAVE

PRIVATE
PUBLIC lbc_to3, lcoldstart_to3
PUBLIC varbc_to3_config, varbc_to3_groups
PUBLIC varbc_to3_varbcix, varbc_to3_pred
PUBLIC varbc_to3_min, varbc_to3_groupdescr

INTERFACE varbc_to3_config
  MODULE PROCEDURE config
END INTERFACE varbc_to3_config

INTERFACE varbc_to3_groups
  MODULE PROCEDURE find_groups
END INTERFACE varbc_to3_groups

INTERFACE varbc_to3_groupdescr
  MODULE PROCEDURE groupdescr
END INTERFACE varbc_to3_groupdescr

INTERFACE varbc_to3_pred
  MODULE PROCEDURE get_predictors
END INTERFACE varbc_to3_pred

INTERFACE varbc_to3_varbcix
  MODULE PROCEDURE set_varbcix
END INTERFACE varbc_to3_varbcix

INTERFACE varbc_to3_min
  MODULE PROCEDURE get_min
END INTERFACE varbc_to3_min

CHARACTER(LEN=*), PARAMETER :: modname = 'VarBC_TO3'

! Table for available satellite/sensor/varno combinations 
! -------------------------------------------------------
TYPE type_sensors
  INTEGER(KIND=JPIM) :: nbufrid 
  INTEGER(KIND=JPIM) :: nsensor 
  INTEGER(KIND=JPIM) :: nvarno 
  INTEGER(KIND=JPIM) :: nprod_type 
END TYPE type_sensors

INTEGER(KIND=JPIM), PARAMETER :: jpmxns = 100   ! max number of sat/sensor/varno combinations
TYPE(type_sensors) :: YSENSORS(1:jpmxns)

INTEGER(KIND=JPIM), PARAMETER :: jpmxnl = 67    ! max number of layers per instrument
INTEGER(KIND=JPIM), PARAMETER :: jpmxnp = SIZE(NPREDCS_TO3) ! max number of parameters per group

INTEGER(KIND=JPIM), PARAMETER :: jconfig_oper = 15  ! max number of retrievals in operations 
                                                    ! (i.e. distinct combination sat/sens/varno)
INTEGER(KIND=JPIM), PARAMETER :: jconfig_macc = 29  ! max number of retrievals in MACC
                                                    ! (i.e. distinct combination sat/sens/varno)

! jconfig = max number of retrievals in Ops and MACC (distinct combination sat/sens/varno)
INTEGER(KIND=JPIM), PARAMETER :: jconfig = jconfig_oper + jconfig_macc 

INTEGER(KIND=JPIM), PARAMETER :: jpmxnqc = NQCPARMS ! max number of quality control parameters

! Table for settings by instrument
! --------------------------------
TYPE type_config
  CHARACTER(LEN=20)  :: name              ! instrument name
  INTEGER(KIND=JPIM) :: nsensor           ! sensor id
  INTEGER(KIND=JPIM) :: nvarno            ! variable number
  INTEGER(KIND=JPIM) :: nlayers           ! number of layers
  INTEGER(KIND=JPIM) :: nprod_type        ! product type
  REAL(KIND=JPRB)    :: press_top(jpmxnl) ! layer top edge
  REAL(KIND=JPRB)    :: press_bottom(jpmxnl) ! layer bottom edge
  INTEGER(KIND=JPIM) :: nparam            ! number of parameters
  INTEGER(KIND=JPIM) :: npredcs(jpmxnp)   ! list of predictors
  LOGICAL            :: llconst(jpmxnp)   ! flags for constant parameters
  REAL(KIND=JPRB)    :: zparams(jpmxnp)   ! a priori parameter values
  REAL(KIND=JPRB)    :: dfgdep(jpmxnl)    ! histogram range, for estimating the mode
  REAL(KIND=JPRB)    :: qcparms(jpmxnqc)  ! quality control parameters
  INTEGER(KIND=JPIM) :: ncstart           ! cold start option
  INTEGER(KIND=JPIM) :: nbgstdv           ! eqv #obs for background constraint
  LOGICAL            :: lreset            ! flag to reset parameters
  LOGICAL            :: llmode            ! flag for mode correction
END TYPE type_config

!-----------------------------------------------------------------------
! Namelist parameters
!-----------------------------------------------------------------------
TYPE(type_config)  :: yconfig(1:jconfig)
TYPE(type_config)  :: yconfig_oper(1:jconfig_oper)
TYPE(type_config)  :: yconfig_macc(1:jconfig_macc)
LOGICAL            :: lbc_to3, lcoldstart_to3
LOGICAL     :: lbc_toms, lbc_sbuv, lbc_gome, lbc_sciamachy, lbc_gomos, & 
                & lbc_mipas, lbc_seviri, lbc_omi, lbc_mls, lbc_gome2, &
                & lbc_wv_mipas,lbc_g2o3p, lbc_omps, lbc_omps_nadp
INTEGER(KIND=JPIM) :: nbg_toms, nbg_sbuv, nbg_gome, nbg_sciamachy,  &
                    & nbg_mipas, nbg_seviri, nbg_omi, nbg_mls,  &
                    & nbg_gomos,nbg_gome2,nbg_g2o3p, nbg_omps
LOGICAL            :: lbc_go3_toms, lbc_go3_sbuv, lbc_go3_gome, &
                    & lbc_go3_sciamachy, lbc_go3_gomos, lbc_go3_mipas, &
                   & lbc_go3_seviri,lbc_go3_omi,lbc_go3_mls,lbc_go3_gome2
INTEGER(KIND=JPIM) :: nbg_go3_toms, nbg_go3_sbuv, nbg_go3_gome, &
                    & nbg_go3_sciamachy, nbg_go3_gomos, nbg_go3_mipas, &
                 & nbg_go3_seviri, nbg_go3_omi, nbg_go3_mls, nbg_go3_gome2
LOGICAL            :: lbc_co_mopitt, lbc_co_iasi
INTEGER(KIND=JPIM) :: nbg_co_mopitt, nbg_co_iasi
LOGICAL            :: lbc_no2_sciamachy, lbc_no2_omi, lbc_no2_gome2
INTEGER(KIND=JPIM) :: nbg_no2_sciamachy, nbg_no2_omi, nbg_no2_gome2
LOGICAL            :: lbc_hcho_sciamachy, lbc_hcho_omi
INTEGER(KIND=JPIM) :: nbg_hcho_sciamachy, nbg_hcho_omi
LOGICAL            :: lbc_so2_sciamachy, lbc_so2_omi
INTEGER(KIND=JPIM) :: nbg_so2_sciamachy, nbg_so2_omi
!BEN Add predictor for AOD bias
LOGICAL            :: lbc_aod_modis
INTEGER(KIND=JPIM) :: nbg_aod_modis
LOGICAL            :: lbc_aod_aatsr
INTEGER(KIND=JPIM) :: nbg_aod_aatsr
LOGICAL            :: lbc_aod_pmap
INTEGER(KIND=JPIM) :: nbg_aod_pmap
!BEN Add predictor for fine mode AOD (RAO) bias 
LOGICAL            :: lbc_rao_modis
INTEGER(KIND=JPIM) :: nbg_rao_modis
!BEN Add predictor for lidar aerosol backscatter (LBS) bias
LOGICAL            :: lbc_lbs_calipso
INTEGER(KIND=JPIM) :: nbg_lbs_calipso

LOGICAL            :: lconst             ! Keep all VarBC parameters fixed
LOGICAL            :: lmode              ! Correct pdf mode rather than mean
INTEGER(KIND=JPIM) :: ncstart_to3        ! Global cold start configuration
! GHG
LOGICAL            :: lbc_ch4_sciamachy, lbc_ch4_tanso, &
                    & lbc_co2_tanso, lbc_ch4_iasi
INTEGER(KIND=JPIM) :: nbg_ch4_sciamachy, nbg_ch4_tanso, &
                    & nbg_co2_tanso, nbg_ch4_iasi

NAMELIST /NAMVARBC_TO3/ yconfig, &
                      & lbc_to3, &
                      & lcoldstart_to3, &
                      & lbc_toms, lbc_sbuv, lbc_gome, lbc_sciamachy, lbc_gomos, lbc_omps, lbc_omps_nadp,&
                      & lbc_mipas, lbc_seviri, lbc_omi, lbc_mls, lbc_gome2, lbc_wv_mipas, lbc_g2o3p, &
                      & nbg_toms, nbg_sbuv, nbg_gome, nbg_sciamachy, nbg_gomos, nbg_omps,&
                      & nbg_mipas, nbg_seviri, nbg_omi, nbg_mls, nbg_gome2, nbg_g2o3p,  &
                      & lconst, lmode, ncstart_to3, &
                      & lbc_go3_toms, lbc_go3_sbuv, lbc_go3_gome, &
                      & lbc_go3_sciamachy, lbc_go3_gomos, lbc_go3_mipas, &
                      & lbc_go3_seviri, lbc_go3_omi, lbc_go3_mls, &
                      & lbc_go3_gome2, nbg_go3_toms, nbg_go3_sbuv, &
                      & nbg_go3_gome, nbg_go3_sciamachy, nbg_go3_gomos, &
                      & nbg_go3_mipas, nbg_go3_seviri, nbg_go3_omi, &
                      & nbg_go3_mls, nbg_go3_gome2, &
                      & lbc_co_mopitt, lbc_co_iasi, nbg_co_mopitt, nbg_co_iasi, &
                      & lbc_no2_sciamachy, lbc_no2_omi, lbc_no2_gome2, &
                      & nbg_no2_sciamachy, nbg_no2_omi,  nbg_no2_gome2, &
                      & lbc_hcho_sciamachy, lbc_hcho_omi, nbg_hcho_sciamachy, nbg_hcho_omi, &
                      & lbc_so2_sciamachy, lbc_so2_omi, nbg_so2_sciamachy, nbg_so2_omi, &
                      & lbc_aod_modis, nbg_aod_modis, lbc_rao_modis, nbg_rao_modis, &
                      & lbc_aod_aatsr, nbg_aod_aatsr, &
                      & lbc_aod_pmap, nbg_aod_pmap, &
                      & lbc_lbs_calipso, nbg_lbs_calipso, &
                      & lbc_ch4_sciamachy, lbc_ch4_tanso, lbc_co2_tanso, lbc_ch4_iasi, &
                      & nbg_ch4_sciamachy, nbg_ch4_tanso, nbg_co2_tanso, nbg_ch4_iasi

!-----------------------------------------------------------------------

#include "getdb.h"
#include "putdb.h"

#include "abor1.intfb.h"
#include "posnam.intfb.h"

! ========
CONTAINS
! ========

SUBROUTINE config

!-----------------------------------------------------------------------
!   config - Configure ozone VarBC

!   Interface.
!   ----------
!   CALL config

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/03/01
!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: is
REAL(KIND=JPRB)    :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (config)'

IF (LHOOK) CALL dr_hook('VARBC_TO3:CONFIG',0,zhook_handle)

WRITE(NULOUT,'(/,a)') myname//': Configuring ozone VarBC'

!********************** Predictor definitions: ********************** 
! p0 : 1 (constant)         
! p1 : 1000-300hPa thickness minus     9207.0 divided by      446.0
! p2 : 200-50hPa thickness   minus     8491.0 divided by      387.0
! p3 : T_skin                minus      285.0 divided by       20.5
! p4 : total column water    minus       25.0 divided by       17.8
! p5 : 10-1hPa thickness     minus    16622.0 divided by      374.0
! p6 : 50-5hPa thickness     minus    14975.0 divided by      570.0
! p7 : surface wind speed    minus        6.0 divided by        3.6
! p8 : nadir viewing angle   minus        5.5 divided by       28.7
! p9 : nadir view angle **2  minus      853.0 divided by      744.0
! p10: nadir view angle **3  minus     9300.0 divided by    46700.0
! p11: nadir view angle **4  minus  1540000.0 divided by  2799000.0
! p12: cos solar zen angle   minus        0.0 divided by        0.3
! p13: solar elevation       minus      -12.0 divided by       40.0
! p14: TMI diurnal bias      minus        0.0 divided by        1.0
! p15: land or sea ice mask  minus        0.0 divided by        1.0
! p16: view angle (land)     minus        5.5 divided by       28.7
! p17: view angle **2 (land) minus      853.0 divided by      744.0
! p18: view angle **3 (land) minus     9300.0 divided by    46700.0
! p19: ln(rain rate+1)       minus        0.0 divided by        0.1
! p20: ln(rain rate+1)**2    minus        0.0 divided by        0.0
! p21: ln(rain rate+1)**3    minus        0.0 divided by        0.0
! p28: sea mask              minus        0.0 divided by        1.0
!********************************************************************

DO is = 1, SIZE(yconfig_oper,1)
  yconfig_oper(is)%nparam       = 0  
  yconfig_oper(is)%npredcs(:)   = 0            ! available predictors for ozone 
  yconfig_oper(is)%zparams(:)   = 0.0_JPRB     ! a priori parameter estimates
  yconfig_oper(is)%llconst(:)   = .false.      ! keep this parameter fixed
  yconfig_oper(is)%qcparms      = (/999.0_JPRB,30.0_JPRB/) ! quality control parameters
  yconfig_oper(is)%nbgstdv      = 0            ! background error std dev parameter
  yconfig_oper(is)%llmode       = .false.      ! correct mode of pdf, rather than mean
ENDDO

DO is = 1, SIZE(yconfig_macc,1)
  yconfig_macc(is)%nparam       = 0  
!antje  yconfig_macc(is)%npredcs(:)   = NPREDCS_TO3  ! available predictors for ozone 
  yconfig_macc(is)%npredcs(:)   = 0  ! available predictors for ozone 
  yconfig_macc(is)%zparams(:)   = 0.0_JPRB     ! a priori parameter estimates
  yconfig_macc(is)%llconst(:)   = .false.      ! keep this parameter fixed
  yconfig_macc(is)%qcparms      = (/999.0_JPRB,30.0_JPRB/) ! quality control parameters
  yconfig_macc(is)%nbgstdv      = 0            ! background error std dev parameter
  yconfig_macc(is)%llmode       = .false.      ! correct mode of pdf, rather than mean
ENDDO

! List of sensors for operational ozone
!--------------------------------------
DO is = 1, SIZE(yconfig_oper,1)
  yconfig_oper(is)%nparam       = 2  
  yconfig_oper(is)%npredcs(1:2) = (/0,13/)  ! const, soe as predictors for GO3
ENDDO
yconfig_oper(1)%name    = 'TOMS'
yconfig_oper(1)%nsensor = 431
yconfig_oper(1)%nvarno  = 206
yconfig_oper(1)%nlayers = 1
yconfig_oper(1)%nprod_type = 1
yconfig_oper(1)%press_top(1) = 0.0_JPRB
yconfig_oper(1)%press_bottom(1) = 1E5_JPRB
yconfig_oper(1)%dfgdep(1) = 1E-2_JPRB

yconfig_oper(2)%name    = 'SBUV'
yconfig_oper(2)%nsensor = 624
yconfig_oper(2)%nvarno  = 206
yconfig_oper(2)%nlayers = 6
yconfig_oper(2)%nprod_type = 1
yconfig_oper(2)%press_top(1:6) = (/10.0_JPRB, 100.0_JPRB, 160.0_JPRB, 410.0_JPRB,640.0_JPRB,  1600.0_JPRB /)
yconfig_oper(2)%press_bottom(1:6) = (/ 100.0_JPRB, 160.0_JPRB, 410.0_JPRB, 640.0_JPRB, 1600.0_JPRB,1E5_JPRB/)
yconfig_oper(2)%dfgdep(1:6) = (/1E-4_JPRB, 1E-4_JPRB, 5E-4_JPRB, 1E-3_JPRB, 5E-3_JPRB, 1E-2_JPRB/)

yconfig_oper(3)%name    = 'GOME'
yconfig_oper(3)%nsensor = 170
yconfig_oper(3)%nvarno  = 206
yconfig_oper(3)%nlayers = 15
yconfig_oper(3)%nprod_type = 31
yconfig_oper(3)%press_top(1:15) = (/42170.0_JPRB, 17783.0_JPRB, 10000.0_JPRB, 5623.0_JPRB, &
  &  3162.0_JPRB, 1778.0_JPRB, 1000.0_JPRB, 562.0_JPRB, 316.0_JPRB, 178.0_JPRB, &
  &  100.0_JPRB, 56.0_JPRB, 32.0_JPRB, 18.0_JPRB, 10.0_JPRB/)
yconfig_oper(3)%press_bottom(1:15) = (/1E5_JPRB, 42170.0_JPRB, 17783.0_JPRB, 10000.0_JPRB, 5623.0_JPRB, &
  &  3162.0_JPRB, 1778.0_JPRB, 1000.0_JPRB, 562.0_JPRB, 316.0_JPRB, 178.0_JPRB, &
  &  100.0_JPRB, 56.0_JPRB, 32.0_JPRB, 18.0_JPRB/)
yconfig_oper(3)%dfgdep(1:15) = (/1E-2_JPRB, 5E-3_JPRB, 2E-3_JPRB, 2E-3_JPRB, &
  &  2E-3_JPRB, 1E-3_JPRB, 1E-3_JPRB, 5E-4_JPRB, 5E-4_JPRB, 2E-4_JPRB, &
  &  2E-4_JPRB, 1E-4_JPRB, 5E-5_JPRB, 5E-5_JPRB, 2E-5_JPRB/)

yconfig_oper(4)%name    = 'SCIAMACHY'
yconfig_oper(4)%nsensor = 175
yconfig_oper(4)%nvarno  = 206
yconfig_oper(4)%nlayers = 1
yconfig_oper(4)%nprod_type = 11
yconfig_oper(4)%press_top(1) = 0.0_JPRB
yconfig_oper(4)%press_bottom(1) = 1E5_JPRB
yconfig_oper(4)%dfgdep(1) = 1E-2_JPRB

yconfig_oper(5)%name    = 'GOMOS'
yconfig_oper(5)%nsensor = 172
yconfig_oper(5)%nvarno  = 206
yconfig_oper(5)%nlayers = 16
yconfig_oper(5)%nprod_type = 4
yconfig_oper(5)%press_top(1:16) = (/20.0_JPRB, 40.0_JPRB, 70.0_JPRB, 110.0_JPRB, &
  &  170.0_JPRB, 260.0_JPRB, 390.0_JPRB, 610.0_JPRB, 1000.0_JPRB, 2000.0_JPRB,   &
  &  4000.0_JPRB, 6000.0_JPRB, 8000.0_JPRB, 10000.0_JPRB, 12000.0_JPRB, 15000.0_JPRB/)
yconfig_oper(5)%press_bottom(1:16) = (/40.0_JPRB, 70.0_JPRB, 110.0_JPRB, &
  &  170.0_JPRB, 260.0_JPRB, 390.0_JPRB, 610.0_JPRB, 1000.0_JPRB, 2000.0_JPRB,   &
  &  4000.0_JPRB, 6000.0_JPRB, 8000.0_JPRB, 10000.0_JPRB, 12000.0_JPRB, 15000.0_JPRB, 1E5_JPRB/)
yconfig_oper(5)%dfgdep(1:16) = (/2E-5_JPRB, 2E-5_JPRB, 5E-5_JPRB, 5E-5_JPRB, 1E-4_JPRB,  &
  &  2E-4_JPRB, 2E-4_JPRB, 5E-4_JPRB, 5E-4_JPRB, 1E-3_JPRB, 1E-3_JPRB,2E-3_JPRB, &    
  &  2E-3_JPRB, 2E-3_JPRB, 5E-3_JPRB, 1E-2_JPRB/)

yconfig_oper(6)%name    = 'MIPAS'
yconfig_oper(6)%nsensor = 161
yconfig_oper(6)%nvarno  = 206
yconfig_oper(6)%nlayers = 26
yconfig_oper(6)%nprod_type = 2
yconfig_oper(6)%press_top(1:26) = (/2.0_JPRB, 4.0_JPRB, 8.0_JPRB, 15.0_JPRB, 27.0_JPRB,  &
  &   45.0_JPRB, 77.0_JPRB, 113.0_JPRB, 167.0_JPRB, 248.0_JPRB, 373.0_JPRB, 570.0_JPRB,  &
  &   757.0_JPRB, 1016.0_JPRB, 1375.0_JPRB, 1870.0_JPRB, 2550.0_JPRB, 3250.0_JPRB,  &
  &   4100.0_JPRB, 5250.0_JPRB, 6660.0_JPRB, 8470.0_JPRB, 10600.0_JPRB, 13350.0_JPRB,  &
  &   16520.0_JPRB, 20480.0_JPRB/)
yconfig_oper(6)%press_bottom(1:26) = (/4.0_JPRB, 8.0_JPRB, 15.0_JPRB, 27.0_JPRB,  &
  &   45.0_JPRB, 77.0_JPRB, 113.0_JPRB, 167.0_JPRB, 248.0_JPRB, 373.0_JPRB, 570.0_JPRB,  &
  &   757.0_JPRB, 1016.0_JPRB, 1375.0_JPRB, 1870.0_JPRB, 2550.0_JPRB, 3250.0_JPRB,  &
  &   4100.0_JPRB, 5250.0_JPRB, 6660.0_JPRB, 8470.0_JPRB, 10600.0_JPRB, 13350.0_JPRB,  &
  &   16520.0_JPRB, 20480.0_JPRB, 25700.0_JPRB/)
yconfig_oper(6)%dfgdep(1:26) = (/2E-5_JPRB, 2E-5_JPRB, 5E-5_JPRB, 5E-5_JPRB, 1E-4_JPRB,  &
  &  2E-4_JPRB, 2E-4_JPRB, 5E-4_JPRB, 5E-4_JPRB, 1E-3_JPRB, 1E-3_JPRB, 2E-3_JPRB, &    
  &  2E-3_JPRB, 2E-3_JPRB, 2E-3_JPRB, 2E-3_JPRB, 5E-3_JPRB, 5E-3_JPRB, 5E-3_JPRB, &
  &  5E-3_JPRB, 5E-3_JPRB, 5E-3_JPRB, 5E-3_JPRB, 5E-3_JPRB, 5E-3_JPRB, 1E-2_JPRB/)
 
yconfig_oper(7)%name    = 'SEVIRI'
yconfig_oper(7)%nsensor = 207
yconfig_oper(7)%nvarno  = 206
yconfig_oper(7)%nlayers = 1
yconfig_oper(7)%nprod_type = 1
yconfig_oper(7)%press_top(1) = 0.0_JPRB
yconfig_oper(7)%press_bottom(1) = 1E5_JPRB
yconfig_oper(7)%dfgdep(1) = 1E-2_JPRB

yconfig_oper(8)%name    = 'OMI'
yconfig_oper(8)%nsensor = 394
yconfig_oper(8)%nvarno  = 206
yconfig_oper(8)%nlayers = 1
yconfig_oper(8)%nprod_type = 1
yconfig_oper(8)%press_top(1) = 0.0_JPRB
yconfig_oper(8)%press_bottom(1) = 1E5_JPRB
yconfig_oper(8)%dfgdep(1) = 1E-2_JPRB

yconfig_oper(9)%name    = 'MLS'
yconfig_oper(9)%nsensor = 387
yconfig_oper(9)%nvarno  = 206
yconfig_oper(9)%nlayers = 17
yconfig_oper(9)%nprod_type = 2
yconfig_oper(9)%press_top(1:17) = (/1.0_JPRB, 22.0_JPRB, 68.1_JPRB, 100.0_JPRB, 147.0_JPRB, 215.0_JPRB, &
   &  316.0_JPRB, 464.0_JPRB, 681.0_JPRB, 1000.0_JPRB, 1468.0_JPRB, 2154.0_JPRB, &
   &  3162.0_JPRB, 4642.0_JPRB, 6813.0_JPRB, 10000.0_JPRB, 14678.0_JPRB/)
yconfig_oper(9)%press_bottom(1:17) = (/22.0_JPRB, 68.1_JPRB, 100.0_JPRB, 147.0_JPRB, 215.0_JPRB, &
   &  316.0_JPRB, 464.0_JPRB, 681.0_JPRB, 1000.0_JPRB, 1468.0_JPRB, 2154.0_JPRB, &
   &  3162.0_JPRB, 4642.0_JPRB, 6813.0_JPRB, 10000.0_JPRB, 14678.0_JPRB, 21544.0_JPRB/)
yconfig_oper(9)%dfgdep(1:17) = (/2E-4_JPRB, 2E-4_JPRB, 2E-4_JPRB, 2E-4_JPRB, 2E-4_JPRB, &
  &  5E-4_JPRB, 5E-4_JPRB, 5E-4_JPRB, 5E-4_JPRB, 5E-4_JPRB,1E-3_JPRB, 1E-3_JPRB, 1E-3_JPRB, &
  &  2E-3_JPRB, 2E-3_JPRB, 2E-3_JPRB, 1E-2_JPRB/)

yconfig_oper(10)%name    = 'GOME2'
yconfig_oper(10)%nsensor = 220
yconfig_oper(10)%nvarno  = 206
yconfig_oper(10)%nlayers = 1
yconfig_oper(10)%nprod_type = 1
yconfig_oper(10)%press_top(1) = 0.0_JPRB
yconfig_oper(10)%press_bottom(1) = 1E5_JPRB
yconfig_oper(10)%dfgdep(1) = 1E-2_JPRB

yconfig_oper(11)%name    = 'GOME'
yconfig_oper(11)%nsensor = 170
yconfig_oper(11)%nvarno  = 206
yconfig_oper(11)%nlayers = 1
yconfig_oper(11)%nprod_type = 1
yconfig_oper(11)%press_top(1) = 0.0_JPRB
yconfig_oper(11)%press_bottom(1) = 1E5_JPRB
yconfig_oper(11)%dfgdep(1) = 1E-2_JPRB

yconfig_oper(12)%name    = 'MIPAS'
yconfig_oper(12)%nsensor = 161
yconfig_oper(12)%nvarno  = 9              ! MIPAS WV
yconfig_oper(12)%nlayers = 26
yconfig_oper(12)%nprod_type = 2
yconfig_oper(12)%press_top(1:26) = (/2.0_JPRB, 4.0_JPRB, 8.0_JPRB, 15.0_JPRB, 27.0_JPRB,  &
  &   45.0_JPRB, 77.0_JPRB, 113.0_JPRB, 167.0_JPRB, 248.0_JPRB, 373.0_JPRB, 570.0_JPRB,  &
  &   757.0_JPRB, 1016.0_JPRB, 1375.0_JPRB, 1870.0_JPRB, 2550.0_JPRB, 3250.0_JPRB,  &
  &   4100.0_JPRB, 5250.0_JPRB, 6660.0_JPRB, 8470.0_JPRB, 10600.0_JPRB, 13350.0_JPRB,  &
  &   16520.0_JPRB, 20480.0_JPRB/)
yconfig_oper(12)%press_bottom(1:26) = (/4.0_JPRB, 8.0_JPRB, 15.0_JPRB, 27.0_JPRB,  &
  &   45.0_JPRB, 77.0_JPRB, 113.0_JPRB, 167.0_JPRB, 248.0_JPRB, 373.0_JPRB, 570.0_JPRB,  &
  &   757.0_JPRB, 1016.0_JPRB, 1375.0_JPRB, 1870.0_JPRB, 2550.0_JPRB, 3250.0_JPRB,  &
  &   4100.0_JPRB, 5250.0_JPRB, 6660.0_JPRB, 8470.0_JPRB, 10600.0_JPRB, 13350.0_JPRB,  &
  &   16520.0_JPRB, 20480.0_JPRB, 25700.0_JPRB/)
yconfig_oper(12)%dfgdep(1:26) = (/2E-5_JPRB, 2E-5_JPRB, 5E-5_JPRB, 5E-5_JPRB, 1E-4_JPRB,  &
  &  2E-4_JPRB, 2E-4_JPRB, 5E-4_JPRB, 5E-4_JPRB, 1E-3_JPRB, 1E-3_JPRB, 2E-3_JPRB, &    
  &  2E-3_JPRB, 2E-3_JPRB, 2E-3_JPRB, 2E-3_JPRB, 5E-3_JPRB, 5E-3_JPRB, 5E-3_JPRB, &
  &  5E-3_JPRB, 5E-3_JPRB, 5E-3_JPRB, 5E-3_JPRB, 5E-3_JPRB, 5E-3_JPRB, 1E-2_JPRB/)
yconfig_oper(12)%npredcs(1:2)= (/0,4/)  ! same predictors used for MERIS TCWV (constant + TCWV)                         

yconfig_oper(13)%name    = 'GOME2'
yconfig_oper(13)%nsensor = 220
yconfig_oper(13)%nvarno  = 206
yconfig_oper(13)%nlayers = 8
yconfig_oper(13)%nprod_type = 11
yconfig_oper(13)%press_top(1:8) = (/1.0E1_JPRB, 1.5E2_JPRB, 5.0E2_JPRB, 3.16E3_JPRB, & 
   &  7.9E3_JPRB, 1.2E4_JPRB, 1.5E4_JPRB, 3.2E4_JPRB/)
yconfig_oper(13)%press_bottom(1:8) = (/1.5E2_JPRB, 5.0E2_JPRB, 3.16E3_JPRB, 7.9E3_JPRB, & 
   &  1.2E4_JPRB, 1.5E4_JPRB, 3.2E4_JPRB, 1.E5_JPRB/)
yconfig_oper(13)%dfgdep(1:8) = (/1E-4_JPRB, 1E-4_JPRB, 1E-4_JPRB, 1E-3_JPRB, 5E-3_JPRB,  & 
   & 5E-3_JPRB, 1E-2_JPRB, 1E-2_JPRB/)

yconfig_oper(14)%name    = 'OMPS'
yconfig_oper(14)%nsensor = 947
yconfig_oper(14)%nvarno  = 206
yconfig_oper(14)%nlayers = 1
yconfig_oper(14)%nprod_type = 1
yconfig_oper(14)%press_top(1) = 0.0_JPRB
yconfig_oper(14)%press_bottom(1) = 1E5_JPRB
yconfig_oper(14)%dfgdep(1) = 1E-2_JPRB

yconfig_oper(15)%name    = 'OMPS'
yconfig_oper(15)%nsensor = 947
yconfig_oper(15)%nvarno  = 206
yconfig_oper(15)%nlayers = 11
yconfig_oper(15)%nprod_type = 11
yconfig_oper(15)%press_top(1:11) = (/20.0_JPRB, 50._JPRB, 100.0_JPRB, 200.0_JPRB, 400.0_JPRB, &
   &  790.0_JPRB, 1580.0_JPRB, 3170.0_JPRB, 6330.0_JPRB, 12700.0_JPRB, 25300.0_JPRB/)
yconfig_oper(15)%press_top(1:11) = (/50._JPRB, 100.0_JPRB, 200.0_JPRB, 400.0_JPRB, &
   &  790.0_JPRB, 1580.0_JPRB, 3170.0_JPRB, 6330.0_JPRB, 12700.0_JPRB, 25300.0_JPRB, 101300.0_JPRB/)
yconfig_oper(15)%dfgdep(1:11) = (/2E-4_JPRB, 2E-4_JPRB, 2E-4_JPRB, 5E-4_JPRB, &
  &  5E-4_JPRB, 5E-4_JPRB, 1E-3_JPRB, 1E-3_JPRB, 2E-3_JPRB, 2E-3_JPRB,  1E-2_JPRB/)



! End List of sensors for operational ozone

! List of sensors for MACC ozone

DO is = 1, SIZE(yconfig_macc,1)
  yconfig_macc(is)%nparam       = 2  
  yconfig_macc(is)%npredcs(1:2) = (/0,13/)  ! const, soe as predictors for GO3
ENDDO
yconfig_macc(1)%name    = 'TOMS'
yconfig_macc(1)%nsensor = 431
yconfig_macc(1)%nvarno  = 185
yconfig_macc(1)%nlayers = 1
yconfig_macc(1)%nprod_type = 1
yconfig_macc(1)%press_top(1) = 0.0_JPRB
yconfig_macc(1)%press_bottom(1) = 1E5_JPRB
yconfig_macc(1)%dfgdep(1) = 1E-2_JPRB

yconfig_macc(2)%name    = 'SBUV'
yconfig_macc(2)%nsensor = 624
yconfig_macc(2)%nvarno  = 185
yconfig_macc(2)%nlayers = 6
yconfig_macc(2)%nprod_type = 1
yconfig_macc(2)%press_top(1:6) = (/12.0_JPRB, 99.0_JPRB, 198.0_JPRB, 396.0_JPRB, 792.0_JPRB, 1583.0_JPRB/)
yconfig_macc(2)%press_bottom(1:6) = (/99.0_JPRB, 198.0_JPRB, 396.0_JPRB, 792.0_JPRB, 1583.0_JPRB, 1E5_JPRB/)
yconfig_macc(2)%dfgdep(1:6) = (/1E-4_JPRB, 1E-4_JPRB, 5E-4_JPRB, 1E-3_JPRB, 5E-3_JPRB, 1E-2_JPRB/)

yconfig_macc(3)%name    = 'GOME'
yconfig_macc(3)%nsensor = 170
yconfig_macc(3)%nvarno  = 185
yconfig_macc(3)%nlayers = 15
yconfig_macc(3)%nprod_type = 31
yconfig_macc(3)%press_top(1:15) = (/42170.0_JPRB, 17783.0_JPRB, 10000.0_JPRB, 5623.0_JPRB, &
  &  3162.0_JPRB, 1778.0_JPRB, 1000.0_JPRB, 562.0_JPRB, 316.0_JPRB, 178.0_JPRB, &
  &  100.0_JPRB, 56.0_JPRB, 32.0_JPRB, 18.0_JPRB, 10.0_JPRB/)
yconfig_macc(3)%press_bottom(1:15) = (/1E5_JPRB, 42170.0_JPRB, 17783.0_JPRB, 10000.0_JPRB,  &
  &  5623.0_JPRB, 3162.0_JPRB, 1778.0_JPRB, 1000.0_JPRB, 562.0_JPRB, 316.0_JPRB, 178.0_JPRB, &
  &  100.0_JPRB, 56.0_JPRB, 32.0_JPRB, 18.0_JPRB/)
yconfig_macc(3)%dfgdep(1:15) = (/1E-2_JPRB, 5E-3_JPRB, 2E-3_JPRB, 2E-3_JPRB, &
  &  2E-3_JPRB, 1E-3_JPRB, 1E-3_JPRB, 5E-4_JPRB, 5E-4_JPRB, 2E-4_JPRB, &
  &  2E-4_JPRB, 1E-4_JPRB, 5E-5_JPRB, 5E-5_JPRB, 2E-5_JPRB/)

yconfig_macc(4)%name    = 'SCIAMACHY'
yconfig_macc(4)%nsensor = 175
yconfig_macc(4)%nvarno  = 185
yconfig_macc(4)%nlayers = 1
yconfig_macc(4)%nprod_type = 11
yconfig_macc(4)%press_top(1) = 0.0_JPRB
yconfig_macc(4)%press_bottom(1) = 1E5_JPRB
yconfig_macc(4)%dfgdep(1) = 1E-2_JPRB

yconfig_macc(5)%name    = 'GOMOS'
yconfig_macc(5)%nsensor = 172
yconfig_macc(5)%nvarno  = 185
yconfig_macc(5)%nlayers = 16
yconfig_macc(5)%nprod_type = 4
yconfig_macc(5)%press_top(1:16) = (/20.0_JPRB, 40.0_JPRB, 70.0_JPRB, 110.0_JPRB, &
  &  170.0_JPRB, 260.0_JPRB, 390.0_JPRB, 610.0_JPRB, 1000.0_JPRB, 2000.0_JPRB,   &
  &  4000.0_JPRB, 6000.0_JPRB, 8000.0_JPRB, 10000.0_JPRB, 12000.0_JPRB, 15000.0_JPRB/)
yconfig_macc(5)%press_bottom(1:16) = (/40.0_JPRB, 70.0_JPRB, 110.0_JPRB, &
  &  170.0_JPRB, 260.0_JPRB, 390.0_JPRB, 610.0_JPRB, 1000.0_JPRB, 2000.0_JPRB,   &
  &  4000.0_JPRB, 6000.0_JPRB, 8000.0_JPRB, 10000.0_JPRB, 12000.0_JPRB, 15000.0_JPRB, 1E5_JPRB/)
yconfig_macc(5)%dfgdep(1:16) = (/2E-5_JPRB, 2E-5_JPRB, 5E-5_JPRB, 5E-5_JPRB, 1E-4_JPRB,  &
  &  2E-4_JPRB, 2E-4_JPRB, 5E-4_JPRB, 5E-4_JPRB, 1E-3_JPRB, 1E-3_JPRB,2E-3_JPRB, &    
  &  2E-3_JPRB, 2E-3_JPRB, 5E-3_JPRB, 1E-2_JPRB/)


yconfig_macc(6)%name    = 'MIPAS'
yconfig_macc(6)%nsensor = 161
yconfig_macc(6)%nvarno  = 185
yconfig_macc(6)%nlayers = 26
yconfig_macc(6)%nprod_type = 2
yconfig_macc(6)%press_top(1:26) = (/2.0_JPRB, 4.0_JPRB, 8.0_JPRB, 15.0_JPRB, 27.0_JPRB,  &
  &   45.0_JPRB, 77.0_JPRB, 113.0_JPRB, 167.0_JPRB, 248.0_JPRB, 373.0_JPRB, 570.0_JPRB,  &
  &   757.0_JPRB, 1016.0_JPRB, 1375.0_JPRB, 1870.0_JPRB, 2550.0_JPRB, 3250.0_JPRB,  &
  &   4100.0_JPRB, 5250.0_JPRB, 6660.0_JPRB, 8470.0_JPRB, 10600.0_JPRB, 13350.0_JPRB,  &
  &   16520.0_JPRB, 20480.0_JPRB/)
yconfig_macc(6)%press_bottom(1:26) = (/4.0_JPRB, 8.0_JPRB, 15.0_JPRB, 27.0_JPRB,  &
  &   45.0_JPRB, 77.0_JPRB, 113.0_JPRB, 167.0_JPRB, 248.0_JPRB, 373.0_JPRB, 570.0_JPRB,  &
  &   757.0_JPRB, 1016.0_JPRB, 1375.0_JPRB, 1870.0_JPRB, 2550.0_JPRB, 3250.0_JPRB,  &
  &   4100.0_JPRB, 5250.0_JPRB, 6660.0_JPRB, 8470.0_JPRB, 10600.0_JPRB, 13350.0_JPRB,  &
  &   16520.0_JPRB, 20480.0_JPRB, 25700.0_JPRB/)
yconfig_macc(6)%dfgdep(1:26) = (/2E-5_JPRB, 2E-5_JPRB, 5E-5_JPRB, 5E-5_JPRB, 1E-4_JPRB,  &
  &  2E-4_JPRB, 2E-4_JPRB, 5E-4_JPRB, 5E-4_JPRB, 1E-3_JPRB, 1E-3_JPRB, 2E-3_JPRB, &    
  &  2E-3_JPRB, 2E-3_JPRB, 2E-3_JPRB, 2E-3_JPRB, 5E-3_JPRB, 5E-3_JPRB, 5E-3_JPRB, &
  &  5E-3_JPRB, 5E-3_JPRB, 5E-3_JPRB, 5E-3_JPRB, 5E-3_JPRB, 5E-3_JPRB, 1E-2_JPRB/)

yconfig_macc(7)%name    = 'SEVIRI'
yconfig_macc(7)%nsensor = 207
yconfig_macc(7)%nvarno  = 185
yconfig_macc(7)%nlayers = 1
yconfig_macc(7)%nprod_type = 1
yconfig_macc(7)%press_top(1) = 0.0_JPRB
yconfig_macc(7)%press_bottom(1) = 1E5_JPRB
yconfig_macc(7)%dfgdep(1) = 1E-2_JPRB

yconfig_macc(8)%name    = 'OMI'
yconfig_macc(8)%nsensor = 394
yconfig_macc(8)%nvarno  = 185
yconfig_macc(8)%nlayers = 1
yconfig_macc(8)%nprod_type = 1
yconfig_macc(8)%press_top(1) = 0.0_JPRB
yconfig_macc(8)%press_bottom(1) = 1E5_JPRB
yconfig_macc(8)%dfgdep(1) = 1E-2_JPRB

yconfig_macc(9)%name    = 'MLS'
yconfig_macc(9)%nsensor = 387
yconfig_macc(9)%nvarno  = 185
yconfig_macc(9)%nlayers = 21
yconfig_macc(9)%nprod_type = 2
yconfig_macc(9)%nlayers = 17
yconfig_macc(9)%press_top(1:17) = (/1.0_JPRB, 22.0_JPRB, 68.1_JPRB, 100.0_JPRB, 147.0_JPRB, 215.0_JPRB, &
   &  316.0_JPRB, 464.0_JPRB, 681.0_JPRB, 1000.0_JPRB, 1468.0_JPRB, 2154.0_JPRB, &
   &  3162.0_JPRB, 4642.0_JPRB, 6813.0_JPRB, 10000.0_JPRB, 14678.0_JPRB/)
yconfig_macc(9)%press_bottom(1:17) = (/22.0_JPRB, 68.1_JPRB, 100.0_JPRB, 147.0_JPRB, 215.0_JPRB, &
   &  316.0_JPRB, 464.0_JPRB, 681.0_JPRB, 1000.0_JPRB, 1468.0_JPRB, 2154.0_JPRB, &
   &  3162.0_JPRB, 4642.0_JPRB, 6813.0_JPRB, 10000.0_JPRB, 14678.0_JPRB, 21544.0_JPRB/)
yconfig_macc(9)%dfgdep(1:17) = (/2E-4_JPRB, 2E-4_JPRB, 2E-4_JPRB, 2E-4_JPRB, 2E-4_JPRB, &
  &  5E-4_JPRB, 5E-4_JPRB, 5E-4_JPRB, 5E-4_JPRB, 5E-4_JPRB,1E-3_JPRB, 1E-3_JPRB, 1E-3_JPRB, &
  &  2E-3_JPRB, 2E-3_JPRB, 2E-3_JPRB, 1E-2_JPRB/)

yconfig_macc(10)%name    = 'GOME2'
yconfig_macc(10)%nsensor = 220
yconfig_macc(10)%nvarno  = 185
yconfig_macc(10)%nlayers = 1
yconfig_macc(10)%nprod_type = 1
yconfig_macc(10)%press_top(1) = 0.0_JPRB
yconfig_macc(10)%press_bottom(1) = 1E5_JPRB
yconfig_macc(10)%dfgdep(1) = 1E-2_JPRB

yconfig_macc(11)%name    = 'GOME'
yconfig_macc(11)%nsensor = 170
yconfig_macc(11)%nvarno  = 185
yconfig_macc(11)%nlayers = 1
yconfig_macc(11)%nprod_type = 1
yconfig_macc(11)%press_top(1) = 0.0_JPRB
yconfig_macc(11)%press_bottom(1) = 1E5_JPRB
yconfig_macc(11)%dfgdep(1) = 1E-2_JPRB
! End List of sensors for MACC ozone

! List of sensors for MACC CO
yconfig_macc(12)%name    = 'MOPITT'
yconfig_macc(12)%nsensor = 090
yconfig_macc(12)%nvarno  = 183
yconfig_macc(12)%nlayers = 1
yconfig_macc(12)%nprod_type = 1
yconfig_macc(12)%press_top(1) = 0.0_JPRB
yconfig_macc(12)%press_bottom(1) = 1E5_JPRB
yconfig_macc(12)%dfgdep(1) = 1E-2_JPRB
yconfig_macc(12)%nparam    = 3
yconfig_macc(12)%npredcs(1:3)= (/0,1,29/)  ! const, 1000-300 thickness, thermal contrast for CO

yconfig_macc(13)%name    = 'IASI'
yconfig_macc(13)%nsensor = 221
yconfig_macc(13)%nvarno  = 183
yconfig_macc(13)%nlayers = 1
yconfig_macc(13)%nprod_type = 1
yconfig_macc(13)%press_top(1) = 0.0_JPRB
yconfig_macc(13)%press_bottom(1) = 1E5_JPRB
yconfig_macc(13)%dfgdep(1) = 1E-2_JPRB
yconfig_macc(13)%nparam    = 3
yconfig_macc(13)%npredcs(1:3)= (/0,1,29/)  ! const, 1000-300 thickness, thermal contrast for CO
! END List of sensors for MACC CO

! List of sensors for MACC NO2
yconfig_macc(14)%name    = 'SCIAMACHY'
yconfig_macc(14)%nsensor = 175
yconfig_macc(14)%nvarno  = 181
yconfig_macc(14)%nlayers = 1
yconfig_macc(14)%nprod_type = 1
yconfig_macc(14)%press_top(1) = 0.0_JPRB
yconfig_macc(14)%press_bottom(1) = 1E5_JPRB
yconfig_macc(14)%dfgdep(1) = 1E-2_JPRB

yconfig_macc(15)%name    = 'OMI'
yconfig_macc(15)%nsensor = 394
yconfig_macc(15)%nvarno  = 181
yconfig_macc(15)%nlayers = 1
yconfig_macc(15)%nprod_type = 1
yconfig_macc(15)%press_top(1) = 0.0_JPRB
yconfig_macc(15)%press_bottom(1) = 1E5_JPRB
yconfig_macc(15)%dfgdep(1) = 1E-2_JPRB

yconfig_macc(16)%name    = 'GOME2'
yconfig_macc(16)%nsensor = 220
yconfig_macc(16)%nvarno  = 181
yconfig_macc(16)%nlayers = 1
yconfig_macc(16)%nprod_type = 1
yconfig_macc(16)%press_top(1) = 0.0_JPRB
yconfig_macc(16)%press_bottom(1) = 1E5_JPRB
yconfig_macc(16)%dfgdep(1) = 1E-2_JPRB
! END List of sensors for MACC NO2

! List of sensors for MACC HCHO
yconfig_macc(17)%name    = 'SCIAMACHY'
yconfig_macc(17)%nsensor = 175
yconfig_macc(17)%nvarno  = 184
yconfig_macc(17)%nlayers = 1
yconfig_macc(17)%nprod_type = 1
yconfig_macc(17)%press_top(1) = 0.0_JPRB
yconfig_macc(17)%press_bottom(1) = 1E5_JPRB
yconfig_macc(17)%dfgdep(1) = 1E-2_JPRB

yconfig_macc(18)%name    = 'OMI'
yconfig_macc(18)%nsensor = 394
yconfig_macc(18)%nvarno  = 184
yconfig_macc(18)%nlayers = 1
yconfig_macc(18)%nprod_type = 1
yconfig_macc(18)%press_top(1) = 0.0_JPRB
yconfig_macc(18)%press_bottom(1) = 1E5_JPRB
yconfig_macc(18)%dfgdep(1) = 1E-2_JPRB
! END List of sensors for MACC HCHO

! List of sensors for MACC SO2
yconfig_macc(19)%name    = 'SCIAMACHY'
yconfig_macc(19)%nsensor = 175
yconfig_macc(19)%nvarno  = 182
yconfig_macc(19)%nlayers = 1
yconfig_macc(19)%nprod_type = 1
yconfig_macc(19)%press_top(1) = 0.0_JPRB
yconfig_macc(19)%press_bottom(1) = 1E5_JPRB
yconfig_macc(19)%dfgdep(1) = 1E-2_JPRB

yconfig_macc(20)%name    = 'OMI'
yconfig_macc(20)%nsensor = 394
yconfig_macc(20)%nvarno  = 182
yconfig_macc(20)%nlayers = 1
yconfig_macc(20)%nprod_type = 1
yconfig_macc(20)%press_top(1) = 0.0_JPRB
yconfig_macc(20)%press_bottom(1) = 1E5_JPRB
yconfig_macc(20)%dfgdep(1) = 1E-2_JPRB
! END List of sensors for MACC SO2

! List of sensors for MACC AEROSOL (AOD and RAO)
yconfig_macc(21)%name    = 'MODIS'
yconfig_macc(21)%nsensor = 389
yconfig_macc(21)%nvarno  = 174
yconfig_macc(21)%nlayers = 1
yconfig_macc(21)%nprod_type = 1
yconfig_macc(21)%press_top(1) = 0.0_JPRB
yconfig_macc(21)%press_bottom(1) = 1.E5_JPRB
yconfig_macc(21)%dfgdep(1) = 10._JPRB
yconfig_macc(21)%nparam    = 2
yconfig_macc(21)%npredcs(1:2)= (/0,27/) 

yconfig_macc(22)%name    = 'MODIS'
yconfig_macc(22)%nsensor = 389
yconfig_macc(22)%nvarno  = 176
yconfig_macc(22)%nlayers = 1
yconfig_macc(22)%nprod_type = 1
yconfig_macc(22)%press_top(1) = 0.0_JPRB
yconfig_macc(22)%press_bottom(1) = 1.E5_JPRB
yconfig_macc(22)%dfgdep(1) = 10._JPRB
yconfig_macc(22)%nparam    = 1
yconfig_macc(22)%npredcs(:)= 0  ! p0 (global constant) as predictor
yconfig_macc(22)%ncstart   = 0            ! cold start option - starts from zero

yconfig_macc(27)%name    = 'CALIOP'
yconfig_macc(27)%nsensor = 113
yconfig_macc(27)%nvarno  = 222
yconfig_macc(27)%nlayers = 67
yconfig_macc(27)%nprod_type = 1
yconfig_macc(27)%press_top(1:67) = (/20036.482422_JPRB, 19737.101562_JPRB, 19437.718750_JPRB, &
& 19138.337891_JPRB, 18838.957031_JPRB, &
& 18539.574219_JPRB, 18240.193359_JPRB, 17940.810547_JPRB, 17641.429688_JPRB, 17342.048828_JPRB, &
& 17042.667969_JPRB, 16743.285156_JPRB, 16443.902344_JPRB, 16144.521484_JPRB, 15845.140625_JPRB, &
& 15545.757812_JPRB, 15246.376953_JPRB, 14946.995117_JPRB, 14647.613281_JPRB, 14348.232422_JPRB, &
& 14048.849609_JPRB, 13749.468750_JPRB, 13450.087891_JPRB, 13150.705078_JPRB, 12851.324219_JPRB, &
& 12551.941406_JPRB, 12252.560547_JPRB, 11953.179688_JPRB, 11653.796875_JPRB, 11354.416016_JPRB, &
& 11055.034180_JPRB, 10755.652344_JPRB, 10456.271484_JPRB, 10156.889648_JPRB, 9857.507812_JPRB, &
& 9558.125977_JPRB, 9258.744141_JPRB, 8959.363281_JPRB, 8659.981445_JPRB, 8360.599609_JPRB, &
& 8061.218262_JPRB, 7761.836914_JPRB, 7462.454590_JPRB, 7163.073730_JPRB, 6863.691895_JPRB, &
& 6564.310059_JPRB, 6264.928711_JPRB, 5965.546387_JPRB, 5666.165527_JPRB, 5366.784180_JPRB, &
& 5067.401855_JPRB, 4768.020508_JPRB, 4468.639160_JPRB, 4169.257324_JPRB, 3869.875732_JPRB, &
& 3570.494141_JPRB, 3271.112549_JPRB, 2971.730957_JPRB, 2672.349121_JPRB, 2372.967773_JPRB, &
& 2073.585938_JPRB, 1774.204468_JPRB, 1474.822876_JPRB, 1175.441284_JPRB, 876.059631_JPRB, &
& 576.678040_JPRB, 277.296417_JPRB/)
yconfig_macc(27)%press_bottom(1:67) = (/19737.101562_JPRB, 19437.718750_JPRB, 19138.337891_JPRB, &
& 18838.957031_JPRB, &
& 18539.574219_JPRB, 18240.193359_JPRB, 17940.810547_JPRB, 17641.429688_JPRB, 17342.048828_JPRB, &
& 17042.667969_JPRB, 16743.285156_JPRB, 16443.902344_JPRB, 16144.521484_JPRB, 15845.140625_JPRB, &
& 15545.757812_JPRB, 15246.376953_JPRB, 14946.995117_JPRB, 14647.613281_JPRB, 14348.232422_JPRB, &
& 14048.849609_JPRB, 13749.468750_JPRB, 13450.087891_JPRB, 13150.705078_JPRB, 12851.324219_JPRB, &
& 12551.941406_JPRB, 12252.560547_JPRB, 11953.179688_JPRB, 11653.796875_JPRB, 11354.416016_JPRB, &
& 11055.034180_JPRB, 10755.652344_JPRB, 10456.271484_JPRB, 10156.889648_JPRB, 9857.507812_JPRB, &
& 9558.125977_JPRB, 9258.744141_JPRB, 8959.363281_JPRB, 8659.981445_JPRB, 8360.599609_JPRB, &
& 8061.218262_JPRB, 7761.836914_JPRB, 7462.454590_JPRB, 7163.073730_JPRB, 6863.691895_JPRB, &
& 6564.310059_JPRB, 6264.928711_JPRB, 5965.546387_JPRB, 5666.165527_JPRB, 5366.784180_JPRB, &
& 5067.401855_JPRB, 4768.020508_JPRB, 4468.639160_JPRB, 4169.257324_JPRB, 3869.875732_JPRB, &
& 3570.494141_JPRB, 3271.112549_JPRB, 2971.730957_JPRB, 2672.349121_JPRB, 2372.967773_JPRB, &
& 2073.585938_JPRB, 1774.204468_JPRB, 1474.822876_JPRB, 1175.441284_JPRB, 876.059631_JPRB, &
& 576.678040_JPRB, 277.296417_JPRB ,  10.0_JPRB/)
yconfig_macc(27)%dfgdep(1:67) = (/10E-7_JPRB, 10E-7_JPRB, 10E-7_JPRB, 10E-7_JPRB,&
  &  10E-7_JPRB, 10E-7_JPRB,10E-7_JPRB, 10E-7_JPRB, 10E-7_JPRB, 10E-7_JPRB, 10E-7_JPRB, &
  &  10E-7_JPRB, 10E-7_JPRB,10E-7_JPRB, 10E-7_JPRB, 10E-7_JPRB, 10E-7_JPRB, 10E-7_JPRB, &
  &  10E-7_JPRB, 10E-7_JPRB,10E-7_JPRB, 10E-7_JPRB, 10E-7_JPRB, 10E-7_JPRB, 10E-7_JPRB, &
  &  10E-7_JPRB, 10E-7_JPRB,10E-7_JPRB, 10E-7_JPRB, 10E-7_JPRB, 10E-7_JPRB, 10E-7_JPRB, &
  &  10E-7_JPRB, 10E-7_JPRB,10E-7_JPRB, 10E-7_JPRB, 10E-7_JPRB, 10E-7_JPRB, 10E-7_JPRB, &
  &  10E-7_JPRB, 10E-7_JPRB,10E-7_JPRB, 10E-7_JPRB, 10E-7_JPRB, 10E-7_JPRB, 10E-7_JPRB, &
  &  20E-7_JPRB, 20E-7_JPRB,20E-7_JPRB, 20E-7_JPRB, 20E-7_JPRB, 20E-7_JPRB, 20E-7_JPRB, &
  &  20E-7_JPRB, 20E-7_JPRB,20E-7_JPRB, 20E-7_JPRB, 20E-7_JPRB, 30E-7_JPRB, 30E-7_JPRB, &
  &  30E-7_JPRB, 30E-7_JPRB,30E-7_JPRB, 30E-7_JPRB, 30E-7_JPRB, 30E-7_JPRB, 50E-7_JPRB/)
yconfig_macc(27)%nparam    = 1
yconfig_macc(27)%npredcs(:)= 0  ! only p0 (global constant) as predictor (for now)

yconfig_macc(28)%name    = 'PMAP'
yconfig_macc(28)%nsensor = 202
yconfig_macc(28)%nvarno  = 174
yconfig_macc(28)%nlayers = 1
yconfig_macc(28)%nprod_type = 1
yconfig_macc(28)%press_top(1) = 0.0_JPRB
yconfig_macc(28)%press_bottom(1) = 1.E5_JPRB
yconfig_macc(28)%dfgdep(1) = 10._JPRB
yconfig_macc(28)%nparam    = 2
yconfig_macc(28)%npredcs(1:2)= (/0,27/)  

yconfig_macc(29)%name    = 'AATSR'
yconfig_macc(29)%nsensor = 10
yconfig_macc(29)%nvarno  = 174
yconfig_macc(29)%nlayers = 1
yconfig_macc(29)%nprod_type = 1
yconfig_macc(29)%press_top(1) = 0.0_JPRB
yconfig_macc(29)%press_bottom(1) = 1.E5_JPRB
yconfig_macc(29)%dfgdep(1) = 10._JPRB
yconfig_macc(29)%nparam    = 2
yconfig_macc(29)%npredcs(1:2)= (/0,27/) 

! END List of sensors for MACC AEROSOL

! List of sensors for MACC GHG 

! List of sensors for MACC CH4
yconfig_macc(23)%name    = 'SCIAMACHY'
yconfig_macc(23)%nsensor = 175
yconfig_macc(23)%nvarno  = 188
yconfig_macc(23)%nlayers = 1
yconfig_macc(23)%nprod_type = 1
yconfig_macc(23)%press_top(1) = 0.0_JPRB
yconfig_macc(23)%press_bottom(1) = 1.E5_JPRB
yconfig_macc(23)%dfgdep(1) = 1E-2_JPRB
yconfig_macc(23)%nparam    = 1
yconfig_macc(23)%npredcs(:)= 0  
yconfig_macc(23)%ncstart   = 1            ! cold start option - starts from a priori
yconfig_macc(23)%zparams(1)= 0.0E-08_JPRB         ! applied bias of 0 ppb  
yconfig_macc(23)%llconst(1)= .true.       ! fixed bias correction    

yconfig_macc(24)%name    = 'GOSAT'
yconfig_macc(24)%nsensor = 516
yconfig_macc(24)%nvarno  = 188
yconfig_macc(24)%nlayers = 1
yconfig_macc(24)%nprod_type = 1
yconfig_macc(24)%press_top(1) = 0.0_JPRB
yconfig_macc(24)%press_bottom(1) = 1.E5_JPRB
yconfig_macc(24)%dfgdep(1) = 1E-2_JPRB
yconfig_macc(24)%nparam    = 1
yconfig_macc(24)%npredcs(:)= 0  
yconfig_macc(24)%ncstart   = 1            ! cold start option - starts from a priori
yconfig_macc(24)%zparams(1)= 0.0E-08_JPRB         ! applied bias of 0 ppb  
yconfig_macc(24)%llconst(1)= .true.       ! fixed bias correction    

yconfig_macc(25)%name    = 'IASI'
yconfig_macc(25)%nsensor = 221
yconfig_macc(25)%nvarno  = 188
yconfig_macc(25)%nlayers = 1
yconfig_macc(25)%nprod_type = 1
yconfig_macc(25)%press_top(1) = 0.0_JPRB
yconfig_macc(25)%press_bottom(1) = 1.E5_JPRB
yconfig_macc(25)%dfgdep(1) = 1E-2_JPRB
yconfig_macc(25)%nparam    = 1
yconfig_macc(25)%npredcs(:)= 0  
yconfig_macc(25)%ncstart   = 1            ! cold start option - starts from a priori
yconfig_macc(25)%zparams(1)= 0.0E-08_JPRB         ! applied bias of 0 ppb  
yconfig_macc(25)%llconst(1)= .true.       ! fixed bias correction    

yconfig_macc(26)%name    = 'ACOS GOSAT'
yconfig_macc(26)%nsensor = 516
yconfig_macc(26)%nvarno  = 186
yconfig_macc(26)%nlayers = 1
yconfig_macc(26)%nprod_type = 1
yconfig_macc(26)%press_top(1) = 0.0_JPRB
yconfig_macc(26)%press_bottom(1) = 1.E5_JPRB
yconfig_macc(26)%dfgdep(1) = 1E-2_JPRB
yconfig_macc(26)%nparam    = 1
yconfig_macc(26)%npredcs(:)= 0  
yconfig_macc(26)%ncstart   = 1            ! cold start option - starts from a priori
yconfig_macc(26)%zparams(1)= 0.0E-06_JPRB           
yconfig_macc(26)%llconst(1)= .true.           

! END List of sensors for MACC GHG


! Switches by sensor:
! ------------------
! operational ozone
lbc_toms      = .true. 
!lbc_sbuv      = .false.        ! Use SBUV as anchor to VarBC
lbc_sbuv      = .true. 
lbc_gome      = .true.
lbc_sciamachy = .true. 
lbc_gomos     = .true.
lbc_mipas     = .true. 
lbc_seviri    = .true. 
lbc_omi       = .true. 
lbc_mls       = .true. 
lbc_gome2     = .true.
lbc_wv_mipas  = .true. 
lbc_g2o3p     = .true.
lbc_omps      = .true.
lbc_omps_nadp = .true.

! MACC ozone
lbc_go3_toms      = .true. 
lbc_go3_sbuv      = .false.   ! Use SBUV as anchor to VarBC for GO3
lbc_go3_gome      = .true.
lbc_go3_sciamachy = .true. 
lbc_go3_gomos     = .true.
lbc_go3_mipas     = .false. 
lbc_go3_seviri    = .true. 
lbc_go3_omi       = .true. 
lbc_go3_mls       = .false.  ! Use MLS as anchor for GO3 
lbc_go3_gome2     = .true.
! MACC CO
lbc_co_mopitt     = .false.  ! Use MOPITT  as anchor for CO
lbc_co_iasi       = .true.   
!MACC NO2
lbc_no2_sciamachy = .false.   
lbc_no2_omi       = .false.   
lbc_no2_gome2     = .false.   ! GOME-2 as anchor
!MACC HCHO
lbc_hcho_sciamachy = .false.  ! No varbc for HCHO
lbc_hcho_omi       = .false.  ! No varbc for HCHO
!MACC SO2
lbc_so2_sciamachy = .false.   ! No varbc for SO2
lbc_so2_omi       = .false.   ! No varbc for SO2
! MACC AEROSOL
lbc_aod_modis     = .false.   ! No varbc for AOD - setup in namelist
lbc_rao_modis     = .false.   ! No varbc for fine mode AOD (RAO) - setup in namelist
lbc_lbs_calipso   = .false.   ! No varbc for lidar aerosol backscatter (LBS) - setup in namelist
lbc_aod_aatsr     = .false.   ! No varbc for AOD AATSR- setup in namelist
lbc_aod_pmap      = .false.   ! No varbc for AOD PMAP- setup in namelist
! MACC GHG
lbc_ch4_sciamachy = .false. 
lbc_ch4_tanso     = .false. 
lbc_co2_tanso     = .false. 
lbc_ch4_iasi      = .false. 

! Background error parameters by sensor:
! -------------------------------------
! operational ozone
nbg_toms      = 5000 
nbg_sbuv      = 5000 
nbg_gome      = 5000
nbg_sciamachy = 5000 
nbg_gomos     = 5000
nbg_mipas     = 5000 
nbg_seviri    = 5000 
nbg_omi       = 5000 
nbg_mls       = 5000 
nbg_gome2     = 5000
nbg_g2o3p     = 5000
nbg_omps      = 5000
! MACC ozone
nbg_go3_toms      = 5000 
nbg_go3_sbuv      = 5000 
nbg_go3_gome      = 5000
nbg_go3_sciamachy = 5000 
nbg_go3_gomos     = 5000
nbg_go3_mipas     = 5000 
nbg_go3_seviri    = 5000 
nbg_go3_omi       = 5000 
nbg_go3_mls       = 5000 
nbg_go3_gome2     = 5000
! MACC CO
nbg_co_mopitt     = 5000 
nbg_co_iasi       = 5000 
! MACC NO2
nbg_no2_sciamachy = 5000
nbg_no2_omi       = 5000 
nbg_no2_gome2     = 5000 
! MACC HCHO
nbg_hcho_sciamachy = 5000
nbg_hcho_omi       = 5000 
! MACC SO2
nbg_so2_sciamachy = 5000
nbg_so2_omi       = 5000 
! MACC AEROSOL
nbg_aod_modis     = 100
nbg_rao_modis     = 100
nbg_lbs_calipso   = 100
nbg_aod_aatsr     = 100
nbg_aod_pmap      = 100
! MACC GHG
nbg_ch4_sciamachy = 5000 
nbg_ch4_tanso     = 5000 
nbg_ch4_iasi      = 5000 
nbg_co2_tanso     = 5000 

! Panic button:
! ------------
lbc_to3 = .true. ! If this is false then no ozone bias correction

! Force coldstart: (should only be activated occasionally, via namelist)
!----------------
lcoldstart_to3 = .false. ! If this is true, then force cold-start

! All parameters constant:
! -----------------------
lconst = .false.

! Correct mode rather than mean:
! -----------------------------
lmode = .false.

! Cold start option:
! ------------------
ncstart_to3 = CSTART_MODE

WRITE(NULOUT,'(a)') myname//': Reading namelist NAMVARBC_TO3, first iteration'
CALL posnam(NULNAM,'NAMVARBC_TO3')
READ(NULNAM,NAMVARBC_TO3)
      
! Operational ozone
IF (.NOT. (lbc_to3 .AND. lbc_toms     )) yconfig_oper( 1)%nparam = 0    
IF (.NOT. (lbc_to3 .AND. lbc_sbuv     )) yconfig_oper( 2)%nparam = 0     
IF (.NOT. (lbc_to3 .AND. lbc_gome     )) yconfig_oper( 3)%nparam = 0     
IF (.NOT. (lbc_to3 .AND. lbc_sciamachy)) yconfig_oper( 4)%nparam = 0
IF (.NOT. (lbc_to3 .AND. lbc_gomos    )) yconfig_oper( 5)%nparam = 0    
IF (.NOT. (lbc_to3 .AND. lbc_mipas    )) yconfig_oper( 6)%nparam = 0    
IF (.NOT. (lbc_to3 .AND. lbc_omi      )) yconfig_oper( 7)%nparam = 0      
IF (.NOT. (lbc_to3 .AND. lbc_seviri   )) yconfig_oper( 8)%nparam = 0   
IF (.NOT. (lbc_to3 .AND. lbc_mls      )) yconfig_oper( 9)%nparam = 0      
IF (.NOT. (lbc_to3 .AND. lbc_gome2    )) yconfig_oper(10)%nparam = 0    
IF (.NOT. (lbc_to3 .AND. lbc_gome     )) yconfig_oper(11)%nparam = 0    
IF (.NOT. (lbc_to3 .AND. lbc_wv_mipas )) yconfig_oper(12)%nparam = 0    
IF (.NOT. (lbc_to3 .AND. lbc_g2o3p    )) yconfig_oper(13)%nparam = 0    
IF (.NOT. (lbc_to3 .AND. lbc_omps     )) yconfig_oper(14)%nparam = 0    
IF (.NOT. (lbc_to3 .AND. lbc_omps_nadp)) yconfig_oper(15)%nparam = 0    
! MACC ozone
IF (.NOT. (lbc_to3 .AND. lbc_go3_toms     )) yconfig_macc(1)%nparam = 0    
IF (.NOT. (lbc_to3 .AND. lbc_go3_sbuv     )) yconfig_macc(2)%nparam = 0     
IF (.NOT. (lbc_to3 .AND. lbc_go3_gome     )) yconfig_macc(3)%nparam = 0     
IF (.NOT. (lbc_to3 .AND. lbc_go3_sciamachy)) yconfig_macc(4)%nparam = 0
IF (.NOT. (lbc_to3 .AND. lbc_go3_gomos    )) yconfig_macc(5)%nparam = 0    
IF (.NOT. (lbc_to3 .AND. lbc_go3_mipas    )) yconfig_macc(6)%nparam = 0    
IF (.NOT. (lbc_to3 .AND. lbc_go3_omi      )) yconfig_macc(7)%nparam = 0      
IF (.NOT. (lbc_to3 .AND. lbc_go3_seviri   )) yconfig_macc(8)%nparam = 0   
IF (.NOT. (lbc_to3 .AND. lbc_go3_mls      )) yconfig_macc(9)%nparam = 0      
IF (.NOT. (lbc_to3 .AND. lbc_go3_gome2    )) yconfig_macc(10)%nparam = 0    
IF (.NOT. (lbc_to3 .AND. lbc_go3_gome     )) yconfig_macc(11)%nparam = 0    
! MACC CO
IF (.NOT. (lbc_to3 .AND. lbc_co_mopitt    )) yconfig_macc(12)%nparam = 0    
IF (.NOT. (lbc_to3 .AND. lbc_co_iasi      )) yconfig_macc(13)%nparam = 0     
!MACC NO2
IF (.NOT. (lbc_to3 .AND. lbc_no2_sciamachy)) yconfig_macc(14)%nparam = 0
IF (.NOT. (lbc_to3 .AND. lbc_no2_omi      )) yconfig_macc(15)%nparam = 0
IF (.NOT. (lbc_to3 .AND. lbc_no2_gome2    )) yconfig_macc(16)%nparam = 0
!MACC HCHO
IF (.NOT. (lbc_to3 .AND. lbc_hcho_sciamachy)) yconfig_macc(17)%nparam = 0
IF (.NOT. (lbc_to3 .AND. lbc_hcho_omi      )) yconfig_macc(18)%nparam = 0
!MACC SO2
IF (.NOT. (lbc_to3 .AND. lbc_so2_sciamachy)) yconfig_macc(19)%nparam = 0
IF (.NOT. (lbc_to3 .AND. lbc_so2_omi      )) yconfig_macc(20)%nparam = 0
! MACC AEROSOL
IF (.NOT. (lbc_to3 .AND. lbc_aod_modis    )) yconfig_macc(21)%nparam = 0
IF (.NOT. (lbc_to3 .AND. lbc_rao_modis    )) yconfig_macc(22)%nparam = 0
IF (.NOT. (lbc_to3 .AND. lbc_lbs_calipso  )) yconfig_macc(27)%nparam = 0
IF (.NOT. (lbc_to3 .AND. lbc_aod_pmap     )) yconfig_macc(28)%nparam = 0
IF (.NOT. (lbc_to3 .AND. lbc_aod_aatsr    )) yconfig_macc(29)%nparam = 0

! MACC GHG
IF (.NOT. (lbc_to3 .AND. lbc_ch4_sciamachy)) yconfig_macc(23)%nparam = 0
IF (.NOT. (lbc_to3 .AND. lbc_ch4_tanso    )) yconfig_macc(24)%nparam = 0
IF (.NOT. (lbc_to3 .AND. lbc_ch4_iasi     )) yconfig_macc(25)%nparam = 0
IF (.NOT. (lbc_to3 .AND. lbc_co2_tanso    )) yconfig_macc(26)%nparam = 0


! Operational ozone
yconfig_oper( 1)%nbgstdv = nbg_toms     
yconfig_oper( 2)%nbgstdv = nbg_sbuv     
yconfig_oper( 3)%nbgstdv = nbg_gome     
yconfig_oper( 4)%nbgstdv = nbg_sciamachy
yconfig_oper( 5)%nbgstdv = nbg_gomos    
yconfig_oper( 6)%nbgstdv = nbg_mipas    
yconfig_oper( 7)%nbgstdv = nbg_seviri   
yconfig_oper( 8)%nbgstdv = nbg_omi      
yconfig_oper( 9)%nbgstdv = nbg_mls      
yconfig_oper(10)%nbgstdv = nbg_gome2    
yconfig_oper(11)%nbgstdv = nbg_gome  
yconfig_oper(12)%nbgstdv = nbg_mipas     ! MIPAS WV uses the same value of MIPAS O3
yconfig_oper(13)%nbgstdv = nbg_g2o3p
yconfig_oper(14)%nbgstdv = nbg_omps      ! total column ozone
yconfig_oper(15)%nbgstdv = nbg_omps      ! nadir profiles
! MACC ozone
yconfig_macc(1)%nbgstdv = nbg_go3_toms     
yconfig_macc(2)%nbgstdv = nbg_go3_sbuv     
yconfig_macc(3)%nbgstdv = nbg_go3_gome     
yconfig_macc(4)%nbgstdv = nbg_go3_sciamachy
yconfig_macc(5)%nbgstdv = nbg_go3_gomos    
yconfig_macc(6)%nbgstdv = nbg_go3_mipas    
yconfig_macc(7)%nbgstdv = nbg_go3_seviri   
yconfig_macc(8)%nbgstdv = nbg_go3_omi      
yconfig_macc(9)%nbgstdv = nbg_go3_mls      
yconfig_macc(10)%nbgstdv = nbg_go3_gome2    
yconfig_macc(11)%nbgstdv = nbg_go3_gome    
! MACC CO
yconfig_macc(12)%nbgstdv = nbg_co_mopitt
yconfig_macc(13)%nbgstdv = nbg_co_iasi
!MACC NO2
yconfig_macc(14)%nbgstdv = nbg_no2_sciamachy
yconfig_macc(15)%nbgstdv = nbg_no2_omi
yconfig_macc(16)%nbgstdv = nbg_no2_gome2
!MACC HCHO
yconfig_macc(17)%nbgstdv = nbg_hcho_sciamachy
yconfig_macc(18)%nbgstdv = nbg_hcho_omi
!MACC SO2
yconfig_macc(19)%nbgstdv = nbg_so2_sciamachy
yconfig_macc(20)%nbgstdv = nbg_so2_omi
! MACC AEROSOL
yconfig_macc(21)%nbgstdv = nbg_aod_modis
yconfig_macc(22)%nbgstdv = nbg_rao_modis
yconfig_macc(27)%nbgstdv = nbg_lbs_calipso
yconfig_macc(29)%nbgstdv = nbg_aod_aatsr
yconfig_macc(28)%nbgstdv = nbg_aod_pmap

! MACC GHG
yconfig_macc(23)%nbgstdv = nbg_ch4_sciamachy
yconfig_macc(24)%nbgstdv = nbg_ch4_tanso
yconfig_macc(25)%nbgstdv = nbg_ch4_iasi
yconfig_macc(26)%nbgstdv = nbg_co2_tanso


! Join yconfig_oper and yconfig_macc together into yconfig:
yconfig(1:jconfig_oper) = yconfig_oper(1:jconfig_oper)
yconfig(jconfig_oper+1:jconfig) = yconfig_macc(1:jconfig_macc)


DO is = 1, SIZE(yconfig,1)
  yconfig(is)%llconst(:) = lconst
  yconfig(is)%llmode     = lmode
  yconfig(is)%ncstart    = ncstart_to3
ENDDO


! Override settings for individual layers/predictors:
! ---------------------------------------------------
WRITE(NULOUT,'(a)') myname//': Reading namelist NAMVARBC_TO3, second iteration'
CALL posnam(NULNAM,'NAMVARBC_TO3')
READ(NULNAM,NAMVARBC_TO3)

IF (LHOOK) CALL dr_hook('VARBC_TO3:CONFIG',1,zhook_handle)

END SUBROUTINE config
!-----------------------------------------------------------------------------

SUBROUTINE encode_groupkey (cdkey, kbufrid, ksensor, klayer, kvarno, kprod_type)

!-----------------------------------------------------------------------
! Encodes group description

! cdkey:  encoded string defining a group of ozone data
!-----------------------------------------------------------------------
CHARACTER(LEN=*)  , INTENT(OUT) :: cdkey
INTEGER(KIND=JPIM), INTENT(IN)  :: kbufrid, ksensor, klayer, kvarno, kprod_type

REAL(KIND=JPRB) :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (encode_groupkey)'

IF (LHOOK) CALL dr_hook('VARBC_TO3:ENCODE_GROUPKEY',0,zhook_handle)

WRITE(cdkey,'(5(i0,x))') kbufrid, ksensor, klayer, kvarno, kprod_type

IF (LHOOK) CALL dr_hook('VARBC_TO3:ENCODE_GROUPKEY',1,zhook_handle)

END SUBROUTINE encode_groupkey
!-----------------------------------------------------------------------

SUBROUTINE decode_groupkey (cdkey, kbufrid, ksensor, klayer, kvarno, kprod_type, kerr)

!-----------------------------------------------------------------------
! Decodes group description

! cdkey:  encoded string defining a group of ozone data
!-----------------------------------------------------------------------
CHARACTER(LEN=*)  , INTENT(IN)  :: cdkey
INTEGER(KIND=JPIM), INTENT(OUT) :: kbufrid, ksensor, klayer, kvarno, kprod_type, kerr

REAL(KIND=JPRB) :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (decode_groupkey)'

IF (LHOOK) CALL dr_hook('VARBC_TO3:DECODE_GROUPKEY',0,zhook_handle)

kerr=0
kbufrid=-999
ksensor=-999
klayer=-999
kvarno=-999
kprod_type=-999

READ(cdkey,*,ERR=100,END=100,IOSTAT=kerr) kbufrid, ksensor, klayer, kvarno,  kprod_type
IF(kbufrid<0 .OR. ksensor<0 .OR. kvarno<0 .OR. klayer<0 .OR. kprod_type<0) kerr=-999

100 continue

IF (LHOOK) CALL dr_hook('VARBC_TO3:DECODE_GROUPKEY',1,zhook_handle)

END SUBROUTINE decode_groupkey
!-----------------------------------------------------------------------

SUBROUTINE groupdescr (cdkey, cdescr)

!-----------------------------------------------------------------------
! Returns group description

! cdkey:      encoded string defining a group of ozone data
! cdescr:     string suitable for printing

!-----------------------------------------------------------------------

CHARACTER(LEN=*), INTENT(IN)  :: cdkey
CHARACTER(LEN=*), INTENT(OUT) :: cdescr

CHARACTER(LEN=80)  :: cldesc
INTEGER(KIND=JPIM) :: ibufrid, isensor, ilayer, ivarno, iprod_type, ierr, j, ilen
REAL(KIND=JPRB)    :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (groupdescr)'

IF (LHOOK) CALL dr_hook('VARBC_TO3:GROUPDESCR',0,zhook_handle)

CALL decode_groupkey (cdkey, ibufrid, isensor, ilayer, ivarno, iprod_type, ierr)

! Fallback string

WRITE(cldesc,'(a,4x,5(a,i0))') 'ozone', &
          & ' satid=', ibufrid, ' sensor=', isensor, ' layer number=', ilayer, &
          & ' varno=', ivarno,' prod type=', iprod_type

!! Try to get string from SATREO3GRP_TABLE


DO j = 1, NSATREO3GRP
  IF (SATREO3GRP_TABLE(j)%bufrid   /=ibufrid   ) CYCLE  
  IF (SATREO3GRP_TABLE(j)%sensor   /=isensor   ) CYCLE 
  IF (SATREO3GRP_TABLE(j)%varno    /=ivarno    ) CYCLE 
  IF (SATREO3GRP_TABLE(j)%prodtype /=iprod_type) CYCLE 

!  WRITE(cldesc,'(a,4x,a,4x,2(a,i0))') 'ozone', &
   WRITE(cldesc,'(a,4x,5(a,i0))') 'ozone', &
          & ' satid=', ibufrid, ' sensor=', isensor, ' layer number=', ilayer, &
          & ' varno=', ivarno,' prod type=', iprod_type
ENDDO

ilen = LEN(TRIM(cldesc))
IF (LEN(cdescr)<ilen) CALL ABOR1(myname//': Increase string length')

cdescr(1:ilen) = cldesc

IF (LHOOK) CALL dr_hook('VARBC_TO3:GROUPDESCR',1,zhook_handle)

END SUBROUTINE groupdescr
!-----------------------------------------------------------------------

SUBROUTINE find_groups (cdkeys, kng)

!-----------------------------------------------------------------------
!   find_groups - Find data groups present in ODB requiring VarBC

!   Interface.
!   ----------
!   CALL find_groups (cdkeys, kng)

!       cdkeys(1:kng)    group descriptions

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/03/01
!-----------------------------------------------------------------------

CHARACTER(LEN=*)  , INTENT(OUT) :: cdkeys(:)
INTEGER(KIND=JPIM), INTENT(OUT) :: kng

INTEGER(KIND=JPIM) :: ibufrid, isensor, ivarno, ilayer, iprod_type
INTEGER(KIND=JPIM) :: is, js, ins
REAL(KIND=JPRB)    :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (find_groups)'

IF (LHOOK) CALL dr_hook('VARBC_TO3:FIND_GROUPS',0,zhook_handle)

WRITE(NULOUT,'(a)') myname//': Looking for ozone data groups..'

! Find all satellite/sensor/varno combinations for this codetype 
! --------------------------------------------------------
CALL find_sensors (ins)

! Return group descriptions for VarBC
! -----------------------------------
kng = 0
IF (lbc_to3 .AND. ins>0) THEN

  DO is = 1, ins  ! Look at each sensor

    ibufrid = YSENSORS(is)%nbufrid
    isensor = YSENSORS(is)%nsensor
    ivarno  = YSENSORS(is)%nvarno
    iprod_type = YSENSORS(is)%nprod_type
    DO js = 1, size(yconfig)     
      IF (yconfig(js)%nsensor==isensor .AND. yconfig(js)%nvarno==ivarno &
       & .AND. yconfig(js)%nprod_type==iprod_type .AND. yconfig(js)%nparam>0) THEN 
        DO ilayer = 1, yconfig(js)%nlayers  ! Bias correction for each layer 
          kng = kng + 1
          IF (kng>size(cdkeys)) CALL ABOR1(myname//': Insufficient allocation.')
          CALL encode_groupkey (cdkeys(kng), ibufrid, isensor, ilayer, ivarno, iprod_type)
        ENDDO
      ENDIF
    ENDDO

  ENDDO

  WRITE(NULOUT,'(a,i3,a)') myname//': ', kng, ' ozone data groups for VarBC'

ENDIF

IF (LHOOK) CALL dr_hook('VARBC_TO3:FIND_GROUPS',1,zhook_handle)

END SUBROUTINE find_groups
!-----------------------------------------------------------------------------

SUBROUTINE get_min ( cdkey, knparam, kbgstdv, pdfgdep )

!-----------------------------------------------------------------------
!   get_min - Return parameters used in the minimisation for a particular 
!             group of ozone data

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/03/01
!-----------------------------------------------------------------------

CHARACTER(LEN=*)  , INTENT(IN)  :: cdkey
INTEGER(KIND=JPIM), INTENT(IN)  :: knparam
INTEGER(KIND=JPIM), INTENT(OUT) :: kbgstdv
REAL(KIND=JPRB)   , INTENT(OUT) :: pdfgdep

INTEGER(KIND=JPIM) :: js, jl, ibufrid, isensor, ivarno, ilayer, iprod_type, ierr
REAL(KIND=JPRB)    :: zhook_handle
LOGICAL            :: llmatch

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (get_min)'

IF (LHOOK) CALL dr_hook('VARBC_TO3:GET_MIN',0,zhook_handle)

CALL decode_groupkey (cdkey, ibufrid, isensor, ilayer, ivarno, iprod_type, ierr)

llmatch = .false.    
DO js = 1, size(yconfig)
  IF (yconfig(js)%nsensor==isensor .AND. yconfig(js)%nvarno==ivarno &
    & .AND. yconfig(js)%nprod_type==iprod_type) THEN
    kbgstdv = yconfig(js)%nbgstdv
    DO jl = 1, yconfig(js)%nlayers 
      IF (jl==ilayer) THEN
        pdfgdep = yconfig(js)%dfgdep(jl)
        llmatch = .true.
      ENDIF
    ENDDO
    EXIT
  ENDIF
ENDDO

IF (.NOT. llmatch) CALL ABOR1(myname//': No match.')

IF (LHOOK) CALL dr_hook('VARBC_TO3:GET_MIN',1,zhook_handle)

END SUBROUTINE get_min
!-----------------------------------------------------------------------------

SUBROUTINE find_sensors (kns)

INTEGER(KIND=JPIM), INTENT(OUT) :: kns

INTEGER(KIND=JPIM) :: ibufrid, is, isensor, ivarno, iprod_type, ipt
INTEGER(KIND=JPIM) :: iret, info(1), ic, j
REAL(KIND=JPRB)    :: zinfo(0)
REAL(KIND=JPRB)    :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (find_sensors)'


#include "openmp_obs.h"

IF (LHOOK) CALL dr_hook('VARBC_TO3:FIND_SENSORS',0,zhook_handle)

WRITE(NULOUT,'(a)') &
 &   myname//': Checking ODB for available bufrid/sensor/varno combinations'

CALL getdb('GETSATID_RESAT', 0, iret, info, 0, zinfo, 0, &
          & -1, -1, -1, -1, -1, -1)  
! ROBSU(:,MDB_SATID_AT_SAT   ) contains bufrid
! ROBSU(:,MDBSSIA            ) contains sensor
! ROBSU(:,MDBVNM             ) contains varno
! ROBSU(:,MDBRESATPT           ) contains product type
! ROBSU(:,MDBAERSTF            ) contains surface type

ic = 0
DO is = 1, size(yconfig) ! For each sensor, ..
  isensor = yconfig(is)%nsensor
  ivarno  = yconfig(is)%nvarno
  ipt     = yconfig(is)%nprod_type
  ibufrid = -1
  iprod_type = -1
  DO j = 1, NROWS_ROBSU ! .. find all distinct bufrid's
    IF (ROBSU(j,MDBSSIA            )/=isensor) CYCLE
    
    IF (ROBSU(j,MDB_SATID_AT_SAT) == ibufrid .AND. ROBSU(j,MDBRESATPT) == iprod_type) CYCLE ! duplicate
    IF (ROBSU(j,MDBVNM)   /= ivarno ) CYCLE ! avoid variable numbers not wanted
    IF (ROBSU(j,MDBRESATPT) /= ipt ) CYCLE    ! avoid data type no longer available in ODB 
    ibufrid = ROBSU(j,MDB_SATID_AT_SAT)
    iprod_type = ROBSU(j,MDBRESATPT)   
    ic = ic + 1
    IF (ic>jpmxns) &
      & CALL ABOR1(myname//': Insufficient allocation - increase jpmxnsAT')
    YSENSORS(ic)%NBUFRID = ibufrid
    YSENSORS(ic)%NSENSOR = isensor
    YSENSORS(ic)%NVARNO  = ivarno
    YSENSORS(ic)%NPROD_TYPE = iprod_type
    WRITE(NULOUT,'(4(a,i0))') myname//': bufrid=', ibufrid, ' sensor=', isensor, &
      & ' varno=', ivarno, ' prod_type=', iprod_type
  ENDDO
ENDDO
kns = ic

CALL putdb('GETSATID_RESAT', 0, iret, info, 0, zinfo, 0)

IF (LHOOK) CALL dr_hook('VARBC_TO3:FIND_SENSORS',1,zhook_handle)

#include "openmp_obs_undef.h"

END SUBROUTINE find_sensors
!-----------------------------------------------------------------------------

SUBROUTINE get_predictors (cdkey, knparam, &
                         & kpredcs, pparams, ldreset, kcstart, pdfgdep, pqcparms)

! Return list of predictors, a-priori parameter values, ..
 
CHARACTER(LEN=*)  , INTENT(IN)  :: cdkey
INTEGER(KIND=JPIM), INTENT(OUT) :: knparam, kcstart
LOGICAL           , INTENT(OUT) :: ldreset
INTEGER(KIND=JPIM), INTENT(OUT) :: kpredcs(jpmxnp)
REAL(KIND=JPRB)   , INTENT(OUT) :: pparams(jpmxnp)
REAL(KIND=JPRB)   , INTENT(OUT) :: pdfgdep
REAL(KIND=JPRB)   , INTENT(OUT) :: pqcparms(jpmxnqc)

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (get_predictors)'

LOGICAL            :: llmatch
INTEGER(KIND=JPIM) :: ibufrid, isensor, ilayer, ivarno, iprod_type, ierr, js, jl
REAL(KIND=JPRB)    :: zhook_handle

IF (LHOOK) CALL dr_hook('VARBC_TO3:GET_PREDICTORS',0,zhook_handle)

CALL decode_groupkey (cdkey, ibufrid, isensor, ilayer, ivarno, iprod_type, ierr)

llmatch = .false.
IF (ierr==0) THEN
  DO js = 1, size(yconfig)
    IF (yconfig(js)%nsensor==isensor .AND. yconfig(js)%nvarno==ivarno &
      & .AND. yconfig(js)%nprod_type==iprod_type) THEN
      knparam           = yconfig(js)%nparam
      kpredcs(1:knparam) = yconfig(js)%npredcs(1:knparam)
      pparams(1:knparam) = yconfig(js)%zparams(1:knparam) 
      kcstart           = yconfig(js)%ncstart
      pqcparms(1:jpmxnqc)= yconfig(js)%qcparms(1:jpmxnqc)
      ldreset           = yconfig(js)%lreset
      DO jl = 1, yconfig(js)%nlayers 
        IF (jl==ilayer) THEN
          pdfgdep = yconfig(js)%dfgdep(jl)
          llmatch   = .true.
        ENDIF
      ENDDO
      EXIT   
    ENDIF
  ENDDO
ELSE
  knparam = 0
ENDIF

!IF (.NOT. llmatch) CALL ABOR1(myname//': No match.')

IF (LHOOK) CALL dr_hook('VARBC_TO3:GET_PREDICTORS',1,zhook_handle)

END SUBROUTINE get_predictors
!-----------------------------------------------------------------------------

SUBROUTINE set_varbcix (cdkeys, kix, kng)

!-----------------------------------------------------------------------
!   set_varbcix - Set VarBC group indices in ODB

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/03/01
!   R. Dragani  2011/03/29  Accept variable pressure layers
!-----------------------------------------------------------------------

INTEGER(KIND=JPIM), INTENT(IN) :: kng
INTEGER(KIND=JPIM), INTENT(IN) :: kix(kng)
CHARACTER(LEN=*)  , INTENT(IN) :: cdkeys(kng)

INTEGER(KIND=JPIM) :: iret, ilen, jg, info(1), jobs, jlev, jinst, iinst
INTEGER(KIND=JPIM) :: ibufrid, isensor, ilayer, ivarno, iprod_type, ierr
REAL(KIND=JPRB)    :: zinfo(0), zhook_handle
INTEGER(KIND=JPIM) :: iminloc_ptop(jpmxnl), iminloc_pbot(jpmxnl), iminloc
INTEGER(KIND=JPIM) :: III(1)

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (set_varbcix)'


#include "openmp_obs.h"

IF (LHOOK) CALL dr_hook('VARBC_TO3:SET_VARBCIX',0,zhook_handle)

WRITE (NULOUT,'(/,a)') myname//': Setting VarBC group indices (varbc_ix@body) in ODB'

CALL GETDB('VARBC_TO3',0,iret,info,0,zinfo,0, -1, -1, -1, -1, -1, -1)  

! ROBODY(:,MDBPPP           ) contains top pressure level (vertco_ref_1)
! ROBODY(:,MDBPRL           ) contains bottom pressure level (vertco_ref_2)

iminloc_ptop(:)=0
iminloc_pbot(:)=0
iminloc=0

ilen = iret
DO jg = 1, kng

  CALL decode_groupkey (cdkeys(jg), ibufrid, isensor, ilayer, ivarno, iprod_type, ierr)

  DO jobs = 1, ilen

! AOD  and fine mode AOD (RAO, varno = 176) specifications (no iprod_type and levels)
   IF( ivarno == 174) THEN

     IF (ROBHDR(jobs,MDB_SATID_AT_SAT) == ibufrid .AND. &
       & ROBHDR(jobs,MDBSSIA         ) == isensor .AND. &
       & ROBODY(MLNKH2B(jobs),MDBVNM)==ivarno) THEN
          ROBODY(MLNKH2B(jobs),MDB_VARBC_IX_AT_BODY) = kix(jg)
     ENDIF

   ELSEIF(ivarno == 176) THEN

     IF (ROBHDR(jobs,MDB_SATID_AT_SAT) == ibufrid .AND. &
       & ROBHDR(jobs,MDBSSIA         ) == isensor ) THEN

       DO jlev = MLNKH2B(jobs), MLNKH2B(jobs+1)-1
         IF (ROBODY(jlev,MDBVNM)==ivarno) THEN
          ROBODY(jlev,MDB_VARBC_IX_AT_BODY) = kix(jg)
         ENDIF
       ENDDO

     ENDIF

! LBS specifications (no iprod_type)
   ELSEIF(ivarno == 222) THEN

     IF (ROBHDR(jobs,MDB_SATID_AT_SAT) == ibufrid .AND. &
       & ROBHDR(jobs,MDBSSIA         ) == isensor ) THEN

       do jinst=1,jconfig
         if (yconfig(jinst)%nsensor==isensor .AND. yconfig(jinst)%nvarno==ivarno  &
             & .AND. yconfig(jinst)%nprod_type==iprod_type) iinst=jinst
       enddo

       DO jlev = MLNKH2B(jobs), MLNKH2B(jobs+1)-1

! Cycle if the top and bottom pressures of a layer are negative in ODB.
          IF (ROBODY(jlev,MDBPRL) < 0. .OR. ROBODY(jlev,MDBPPP) < 0.) CYCLE

          III=minloc(abs(ROBODY(jlev,MDBPPP)-yconfig(iinst)%press_top(:)))
          iminloc_ptop(1:yconfig(iinst)%nlayers)= III(1)
          III=minloc(abs(ROBODY(jlev,MDBPRL)-yconfig(iinst)%press_bottom(:)))
          iminloc_pbot(1:yconfig(iinst)%nlayers)= III(1)
          iminloc=min(iminloc_ptop(1),iminloc_pbot(1))

          IF (iminloc==ilayer .AND. ROBODY(jlev,MDBVNM)==ivarno)  THEN
             ROBODY(jlev,MDB_VARBC_IX_AT_BODY) = kix(jg)
          ENDIF
       ENDDO
     ENDIF

   ELSE

     IF (ROBHDR(jobs,MDB_SATID_AT_SAT) == ibufrid .AND. &
       & ROBHDR(jobs,MDBSSIA         ) == isensor .AND. &
       & ROBHDR(jobs,MDBRESATPT        ) == iprod_type      ) THEN

       do jinst=1,jconfig
         if (yconfig(jinst)%nsensor==isensor .AND. yconfig(jinst)%nvarno==ivarno  &
             & .AND. yconfig(jinst)%nprod_type==iprod_type) iinst=jinst
       enddo
       
       DO jlev = MLNKH2B(jobs), MLNKH2B(jobs+1)-1

! Cycle if the top and bottom pressures of a layer are negative in ODB.
          IF (ROBODY(jlev,MDBPRL) < 0. .OR. ROBODY(jlev,MDBPPP) < 0.) CYCLE
!         iminloc_ptop(1:yconfig(iinst)%nlayers)= &
!             &  minloc(abs(ROBODY(jlev,MDBPPP)-yconfig(iinst)%press_top(:)))
!         iminloc_pbot(1:yconfig(iinst)%nlayers)= &
!             &  minloc(abs(ROBODY(jlev,MDBPRL)-yconfig(iinst)%press_bottom(:)))

          III=minloc(abs(ROBODY(jlev,MDBPPP)-yconfig(iinst)%press_top(:)))

          iminloc_ptop(1:yconfig(iinst)%nlayers)= III(1)

          III=minloc(abs(ROBODY(jlev,MDBPRL)-yconfig(iinst)%press_bottom(:)))

          iminloc_pbot(1:yconfig(iinst)%nlayers)= III(1)

          iminloc=min(iminloc_ptop(1),iminloc_pbot(1))
          IF (iminloc==ilayer .AND. ROBODY(jlev,MDBVNM)==ivarno)  THEN 

                 ROBODY(jlev,MDB_VARBC_IX_AT_BODY) = kix(jg)
     
          ENDIF
       ENDDO
     ENDIF

   ENDIF ! if on ivarno = 174 (AOD) or ivarno = 176 (RAO) or ivarno=222 (LBS)


  ENDDO
  
WRITE (NULOUT,'(/,a,i4,a,i4)') myname//': Found ', kix(jg), 'VarBC group indices (varbc_ix@body) in ODB ', jg

ENDDO

CALL PUTDB('VARBC_TO3',0,iret,info,0,zinfo,0)

IF (LHOOK) CALL dr_hook('VARBC_TO3:SET_VARBCIX',1,zhook_handle)

#include "openmp_obs_undef.h"

END SUBROUTINE set_varbcix
!-----------------------------------------------------------------------------

END MODULE VARBC_TO3
