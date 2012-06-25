SUBROUTINE SUSPSDT

!**** *SUSPSDT*  - Initialize spectral stochastic diabatic tendency scheme
!                     (a.k.a. stochastic physics with a spectral pattern generator;
!                      CAVE: this is a pars pro toto)
!     Purpose.
!     --------
!           Initialize spectral stochastic diabatic tendency scheme

!**   Interface.
!     ----------
!        *CALL* *SUSPSDT

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        MODULE YOMSPSDT

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        M. Leutbecher,  ECMWF

!     Modifications.
!     --------------
!        2009-01-02   *Original*
!        2009-01-03   M Leutbecher:     Refinements

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LALLOPR, NPRINTLEV
USE YOMDIM   , ONLY : NSMAX
USE YOMDYN   , ONLY : TDT
USE YOMGRB   , ONLY : NENSFNB 
USE YOMLUN   , ONLY : NULOUT, NULNAM

USE YOMSPSDT , ONLY : LSPSDT, LEXTRAFIELDS_SDT,  LCLIP_SPEC_SDT, LCLIP_GRID_SDT, &
                     &SDEV_SDT, TAU_SDT, XCLIP_RATIO_SDT, CSPEC_SHAPE_SDT, &
                     &XWC_KAPPA_T, YSPSDT_AR1, YGPSDT, LWRITE_ARP, LQPERTLIMIT2, &
                     &LTAPER_BL0, XSIGMATOP, XSIGMABOT, &
                     &XTAPER0, XTAPER1, XTAPER2, XTAPER3, &
                     &LTAPER_ST0, XPRESSTOP_ST0, XPRESSBOT_ST0, &
                     &XTAPER0_ST0, XTAPER1_ST0, XTAPER2_ST0, XTAPER3_ST0, &
                     &NSEED_SDT, LUSESETRAN_SDT
                     
USE SPECTRAL_ARP_MOD,     ONLY : ALLOCATE_ARP, SET_ARP2D, EVOLVE_ARP
USE SPECTRAL_FIELDS_MOD,  ONLY : SPECTRAL_NORM
USE GRIDPOINT_FIELDS_MIX, ONLY : ALLOCATE_GRID

IMPLICIT NONE
!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE
LOGICAL         :: LLP
INTEGER(KIND=JPIM), DIMENSION(1) :: IGRIB
REAL(KIND=JPRB), DIMENSION(:),     allocatable:: zchi
REAL(KIND=JPRB), DIMENSION(:,:),   allocatable:: zsdev2d, zphi2d
INTEGER(KIND=JPIM) :: jn
INTEGER(KIND=JPIM) :: iseed
REAL(KIND=JPRB)    :: ZGAMMAN, ZALPHA, ZPHI,  ZCONSTF0
CHARACTER(LEN=32)  :: CLFILE
REAL(KIND=JPRB)    :: ZDSIGMA_M3, ZDPRESS_M3

#include "abor1.intfb.h"
#include "fcttim.h"
#include "namspsdt.h"
#include "posnam.intfb.h"
#include "setran.intfb.h"
#include "write_spec_grib.intfb.h"


IF (LHOOK) CALL DR_HOOK('SUSPSDT',0,ZHOOK_HANDLE)
!     -----------------------------------------------------------------
!*    1. Set default values for spectral stochastic diabatic tendencies
!     -----------------------------------------------------------------
LSPSDT=.FALSE.
LEXTRAFIELDS_SDT=.FALSE.
LCLIP_SPEC_SDT=.TRUE.
LCLIP_GRID_SDT=.TRUE.
LWRITE_ARP    =.FALSE.
LQPERTLIMIT2   =.TRUE.
LUSESETRAN_SDT =.TRUE.
NSEED_SDT= NENSFNB+1000
SDEV_SDT=0.50_JPRB
TAU_SDT=21600._JPRB      ! 6 h correlation time scale
XCLIP_RATIO_SDT=3.0_JPRB 
CSPEC_SHAPE_SDT='WeaverCourtier'
XWC_KAPPA_T=3.08e-3_JPRB ! 500 km correlation length scale

LTAPER_BL0=.TRUE.
XSIGMATOP =0.87_JPRB
XSIGMABOT =0.97_JPRB

LTAPER_ST0=.TRUE.
XPRESSTOP_ST0=50.E2_JPRB
XPRESSBOT_ST0=100.E2_JPRB
!     -----------------------------------------------------------------
!*    2. Read Namelist
!     -----------------------------------------------------------------
CALL POSNAM(NULNAM,'NAMSPSDT')
READ(NULNAM,NAMSPSDT)
!     -----------------------------------------------------------------
!*    3. Set derived variables
!     -----------------------------------------------------------------
IF (LSPSDT) THEN
  !
  !     tapering in boundary layer
  !
  zdsigma_m3 = 1._jprb/(xsigmabot-xsigmatop)**3

  xtaper3 =  2._jprb                      *zdsigma_m3  
  xtaper2 = -3._jprb*(xsigmatop+xsigmabot)*zdsigma_m3
  xtaper1 =  6._jprb* xsigmatop*xsigmabot *zdsigma_m3
  xtaper0 =  xsigmabot**2 * &
       &  (xsigmabot - 3._jprb*xsigmatop) *zdsigma_m3
  !
  !     tapering above tropopause
  !
  zdpress_m3=1./(xpressbot_st0-xpresstop_st0)**3

  xtaper3_st0 = -2._jprb                              *zdpress_m3
  xtaper2_st0 =  3._jprb*(xpresstop_st0+xpressbot_st0)*zdpress_m3
  xtaper1_st0 = -6._jprb* xpresstop_st0*xpressbot_st0 *zdpress_m3
  xtaper0_st0 =  1._jprb -xpressbot_st0**2 * &
             &  (xpressbot_st0-3._jprb*xpresstop_st0) *zdpress_m3
ENDIF
!     -----------------------------------------------------------------
!*    4. Write settings to NULOUT
!     -----------------------------------------------------------------
WRITE(NULOUT,'('' >> Sub SUSPSDT ,,'')')


LLP = NPRINTLEV >= 1.OR. LALLOPR
WRITE(NULOUT,'(''      spectral stochastic diabatic tendencies LSPSDT= '',L1)') LSPSDT
IF (LSPSDT) THEN
  WRITE(NULOUT,'(''      SDEV_SDT='',E14.5,'', TAU_SDT='',E14.5)') SDEV_SDT, TAU_SDT
  WRITE(NULOUT,'(''      CSPEC_SHAPE_SDT='',A)') trim(CSPEC_SHAPE_SDT)
  WRITE(NULOUT,'(''      XWC_KAPPA_T='',E14.5)') XWC_KAPPA_T
  WRITE(NULOUT,'(''      LCLIP_SPEC_SDT='',L1,'', LCLIP_GRID_SDT='',L1)') &
       &                 LCLIP_SPEC_SDT,          LCLIP_GRID_SDT
  WRITE(NULOUT,'(''      LQPERTLIMIT2='',L1)')  LQPERTLIMIT2
  WRITE(NULOUT,'(''      XCLIP_RATIO_SDT='',F12.5)') XCLIP_RATIO_SDT
  WRITE(NULOUT,'(''      LUSESETRAN_SDT='',L1)')  LUSESETRAN_SDT
  WRITE(NULOUT,'(''      NSEED_SDT='',I12)')  NSEED_SDT
  WRITE(NULOUT,'(''      LEXTRAFIELDS_SDT='',L1,'', LWRITE_ARP='',L1)') &
       &                 LEXTRAFIELDS_SDT,          LWRITE_ARP
  WRITE(NULOUT,'(''      LTAPER_BL0='',L1)')  LTAPER_BL0
  IF (LTAPER_BL0) THEN
    WRITE(NULOUT,'(''XSIGMATOP='',F12.5,'', XSIGMABOT='',F12.5)') &
         & XSIGMATOP, XSIGMABOT
    IF (XSIGMATOP > XSIGMABOT) THEN
      CALL ABOR1('XSIGMATOP > XSIGMABOT is not allowed for tapering.')
    ENDIF
    WRITE(NULOUT,'(''XTAPER3='',E14.5,'', XTAPER2='',E14.5)') &
         & XTAPER3,XTAPER2
    WRITE(NULOUT,'(''XTAPER1='',E14.5,'', XTAPER0='',E14.5)') &
         & XTAPER1,XTAPER0
  ENDIF
  WRITE(NULOUT,'(''      LTAPER_ST0='',L1)')  LTAPER_ST0
  IF (LTAPER_ST0) THEN
    WRITE(NULOUT,'(''XPRESSTOP_ST0='',F12.5,'', XPRESSBOT_ST0='',F12.5)') &
         & XPRESSTOP_ST0, XPRESSBOT_ST0
    IF (XPRESSTOP_ST0 > XPRESSBOT_ST0) THEN
      CALL ABOR1('XPRESSTOP_ST0 > XPRESSBOT_ST0 is not allowed for tapering.')
    ENDIF
    WRITE(NULOUT,'(''XTAPER3_ST0='',E14.5,'', XTAPER2_ST0='',E14.5)') &
         & XTAPER3_ST0,XTAPER2_ST0
    WRITE(NULOUT,'(''XTAPER1_ST0='',E14.5,'', XTAPER0_ST0='',E14.5)') &
         & XTAPER1_ST0,XTAPER0_ST0
  ENDIF
ELSE
  LQPERTLIMIT2   =.FALSE.
  WRITE(NULOUT,'(''      LQPERTLIMIT2='',L1)')  LQPERTLIMIT2
ENDIF
!     -----------------------------------------------------------------
!*    5. Initialize spectral AR(1) process
!     -----------------------------------------------------------------
igrib=(/ 101 /)
IF (LSPSDT) THEN
  IF (LUSESETRAN_SDT) THEN
    CALL SETRAN( NSEED_SDT, KOUTSEED=ISEED)
  ELSE
    ISEED=NSEED_SDT
  ENDIF
  WRITE(NULOUT,'('' SUSPSDT: Using seed '',I12)')  ISEED     
  CALL ALLOCATE_ARP(  YSPSDT_AR1,nsmax,0,0,1,0,igrib,ISEED,ldclip=LCLIP_SPEC_SDT)
  CALL ALLOCATE_GRID( YGPSDT, 0, 1, igrib )
  allocate(zchi(0:nsmax))
  allocate(zsdev2d(0:nsmax,1))
  allocate(zphi2d( 0:nsmax,1))
  ZCHI    =  0._JPRB
  SELECT CASE (CSPEC_SHAPE_SDT)
  !CASE ('PowerLaw')
  !  DO IN=1,NSMAX
  !    ZCHI(IN)=IN**REXPONENT ! set mean spectral power as a function of n
  !  ENDDO
  CASE ('WeaverCourtier')
    DO JN=1,NSMAX
      ZCHI(JN)=exp(-0.5* XWC_KAPPA_T * REAL(JN*(JN+1),KIND=JPRB))
    ENDDO
  CASE DEFAULT
    WRITE(NULOUT,'(''CSPEC_SHAPE_SDT='',A)') trim(CSPEC_SHAPE_SDT)
    CALL ABOR1('SURAND1: unknown shape of variance spectrum.')
  END SELECT

  ZGAMMAN  =  0._JPRB
  DO JN=1,NSMAX
    ZGAMMAN= ZGAMMAN + (2*JN+1)*ZCHI(JN)**2
  ENDDO
  ZALPHA  =  1._JPRB-EXP(-TDT/TAU_SDT)  
  ZPHI    =  1._JPRB - ZALPHA

  ZCONSTF0= SQRT(0.5_JPRB*(1.0_JPRB - ZPHI*ZPHI))*SDEV_SDT/SQRT(ZGAMMAN) 
  ZSDEV2D(:,1) = ZCONSTF0*ZCHI(:)
  ZPHI2D(:,1 ) = ZPHI

  call set_arp2d(YSPSDT_AR1, zsdev2d, zphi2d)
  call evolve_arp(YSPSDT_AR1, ldinit=.true.)
  if (lwrite_arp) then
    write(clfile,'(''spsdt_ar1'')') 
    call write_spec_grib(clfile, yspsdt_ar1%sf)
  endif
  call spectral_norm(YSPSDT_AR1%SF, 'SUSPSDT, YSPSDT_AR1, ')
  deallocate(zsdev2d, zphi2d)
ELSE
  CALL ALLOCATE_GRID( YGPSDT, 0, 0, igrib )
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUSPSDT',1,ZHOOK_HANDLE)
END SUBROUTINE SUSPSDT
