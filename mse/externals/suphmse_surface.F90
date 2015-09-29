SUBROUTINE SUPHMSE_SURFACE(YDGEOMETRY,KULOUT, CDCONFSFX, KPROMA)

!**** *SUPHMSE*   - Initialize SURFEX

!     Purpose.
!     --------
!           Initialize MODD_PARAMETERS, MODD_CST, MODD_CONF,
!           MODD_RAIN_ICE_DESCR, MODD_RAIN_ICE_PARAM, MODD_BUDGET
!           parameters used in meso_NH Physics and aladin/meso_NH physics
!           interface

!**   Interface.
!     ----------
!        *CALL* *SUPHMSE_SURFACE(KULOUT)

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output

!        Implicit arguments :
!        --------------------
!        COMMON YOMPHY2

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        Documentation AROME

!     Author.
!     -------
!        R. Zaaboul

!     Modifications.
!     --------------
!        Original : 21-Oct-2011  (part of suphmse.F90)
!        G.Mozdzynski     2011 : OOPS cleaning, use of derived type TGSGEOM
!        A. Mary : April 2012 : add CLPGD_FNAME
!        P. Marguinaud : Sep 2012 : Cleaning + move CALL SUGRIDSFX here
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN    ,ONLY : NULOUT, NULNAM
USE YOMPARAR  ,ONLY : YRPARAR
USE YOMCST    ,ONLY : RMD,RDAY,REA,REPSM,RPI
USE YOMGPPB   ,ONLY : GPARBUF
USE YOMRIP0   ,ONLY : NINDAT, NSSSSS, RTIMST, LASTRF
USE YOMRIP    ,ONLY : YRRIP
USE YOMGSGEOM ,ONLY : YRGSGEOM_NB
USE YOMCT0    ,ONLY : LELAM    ,LTWOTL
USE YOM_YGFL  ,ONLY : YGFL
USE YOMMP0 , ONLY : NPROC, MYPROC, NPRCIDS, M_BARRINC_DIWRGRID, L_GATHERV_WRGP,&
 & N_REGIONS, N_REGIONS_NS, N_REGIONS_EW, NGPSET2PE, NPRINTLEV
USE YOMTAG    ,ONLY : MTAGDISTGP
USE YOMTRANS  ,ONLY : RDISTR_E
USE YOMMCC   ,ONLY  : YRMCC
USE YOMMSE,   ONLY  : YRMSE


!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)   :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)   :: KULOUT
CHARACTER(LEN=*),  INTENT(IN)   :: CDCONFSFX
INTEGER(KIND=JPIM),INTENT(IN)   :: KPROMA

#include "sc2wrg.intfb.h"
#include "abor1.intfb.h"
#include "posnam.intfb.h"

#include "fctast.func.h"
#include "fcttim.func.h"
!#include "aroini_frommpa.h"
#include "aroini_mnhc.h"
#include "aroini_nsv.h"
!#include "aroini_wet_dep.h"

LOGICAL , POINTER ::  LFAPGD
LOGICAL , POINTER ::  LCHKCFA
LOGICAL , POINTER ::  LFMREAD
LOGICAL , POINTER ::  LFP2SX1FA
LOGICAL , POINTER ::  LFTZERO
CHARACTER(LEN=128) , POINTER ::  CLPGD_FNAME
LOGICAL , POINTER ::  LPGDFWR
CHARACTER(LEN=128) , POINTER ::  CLSURFEX_FNAME
LOGICAL , POINTER ::  LFMWRIT
INTEGER(KIND=JPIM) , POINTER ::  NSURFEXCTL
LOGICAL , POINTER ::  LHISFWR
REAL (KIND=JPRB) , POINTER ::  XZSEPS
#include "namphmse.nam.h"

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZCO2 ,ZTETA, ZTI
REAL(KIND=JPRB), DIMENSION (:,:),ALLOCATABLE :: ZGPAR
REAL(KIND=JPRB), DIMENSION (:,:),ALLOCATABLE :: ZGPAR2
REAL(KIND=JPRB), DIMENSION (:),  ALLOCATABLE :: ZMU0
INTEGER(KIND=JPIM) :: IIEXT,IJEXT,IENDC,JKGLO,JF,JLON
INTEGER(KIND=JPIM) :: IDAY, IMONTH, IYEAR, IMYPROC, IA0,IM0,IJ0,IS0, ISSADD
LOGICAL :: LLPAR

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUPHMSE_SURFACE',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NSWB_MNH=>YRPARAR%NSWB_MNH, MVTS=>YRPARAR%MVTS, &
 & MALBSCA=>YRPARAR%MALBSCA, MALBDIR=>YRPARAR%MALBDIR, MVEMIS=>YRPARAR%MVEMIS, &
 & NGPAR=>YRPARAR%NGPAR, NSV=>YRPARAR%NSV, MLSM=>YRPARAR%MLSM, &
 & NSURFEXCTLMAX=>YRMSE%NSURFEXCTLMAX, CPREFIX_SFX1=>YRMSE%CPREFIX_SFX1, &
 & LFAHIS=>YRMSE%LFAHIS, &
 & NDGLG=>YDDIM%NDGLG, NDLUXG=>YDDIM%NDLUXG, NDGUXG=>YDDIM%NDGUXG, &
 & NDGSAG=>YDDIM%NDGSAG, NDGENG=>YDDIM%NDGENG, NDLON=>YDDIM%NDLON, &
 & NSTA=>YDMP%NSTA, NFRSTLAT=>YDMP%NFRSTLAT, NONL=>YDMP%NONL, &
 & NPTRFRSTLAT=>YDMP%NPTRFRSTLAT, NLSTLAT=>YDMP%NLSTLAT, &
 & TSTEP=>YRRIP%TSTEP, &
 & NGPTOTG=>YDGEM%NGPTOTG, NGPTOT_CAP=>YDGEM%NGPTOT_CAP, NGPTOT=>YDGEM%NGPTOT, &
 & RLOCEN=>YDGEM%RLOCEN, NLOENG=>YDGEM%NLOENG, NGPTOTL=>YDGEM%NGPTOTL, &
 & RSTRET=>YDGEM%RSTRET, &
 & NGFL_EXT=>YGFL%NGFL_EXT, RSOVR=>YRRIP%RSOVR, RSIDEC=>YRRIP%RSIDEC, &
 & RCODEC=>YRRIP%RCODEC, RHGMT=>YRRIP%RHGMT, &
 & RDECLI=>YRRIP%RDECLI, REQTIM=>YRRIP%REQTIM, RSIVSR=>YRRIP%RSIVSR, &
 & RCOVSR=>YRRIP%RCOVSR, RWSOVR=>YRRIP%RWSOVR, &
 & LMCC03=>YRMCC%LMCC03)

LPGDFWR => YRMSE%LPGDFWR
LCHKCFA => YRMSE%LCHKCFA
CLSURFEX_FNAME => YRMSE%CLSURFEX_FNAME
LFP2SX1FA => YRMSE%LFP2SX1FA
CLPGD_FNAME => YRMSE%CLPGD_FNAME
NSURFEXCTL => YRMSE%NSURFEXCTL
LFMWRIT => YRMSE%LFMWRIT
LFAPGD => YRMSE%LFAPGD
LFTZERO => YRMSE%LFTZERO
LFMREAD => YRMSE%LFMREAD
LHISFWR => YRMSE%LHISFWR
XZSEPS => YRMSE%XZSEPS

CLSURFEX_FNAME='TEST'
CLPGD_FNAME='PGD'

CALL POSNAM(NULNAM,'NAMPHMSE')
READ(NULNAM,NAMPHMSE)

WRITE(NULOUT,*) 'CLSURFEX_FNAME = ',CLSURFEX_FNAME
WRITE(NULOUT,*) 'CLPGD_FNAME = ',CLPGD_FNAME
WRITE(NULOUT,*) ' LFMWRIT = ', LFMWRIT, ' LFMREAD = ', LFMREAD,&
              & ' LFAPGD = ', LFAPGD, ' LPGDFWR = ', LPGDFWR,&
              & ' LHISFWR = ', LHISFWR, ' LFTZERO = ', LFTZERO

! ANNEE

IYEAR = NINDAT / 10000
! MOIS

IMONTH = (NINDAT - 10000*IYEAR ) / 100
! JOUR DU MOIS

IDAY = NINDAT - 10000*IYEAR - 100*IMONTH

IMYPROC=MYPROC



!     Initialisation of surface scheme
! for surface
NSV=NGFL_EXT

!initialisation de ZCO2 pour la surface (Il sera écrasé ensuite sous suecrad/surdi)
ZCO2=360.E-06_JPRB*44.0/RMD

IF (ALLOCATED (YRPARAR%XSW_BANDS)) DEALLOCATE (YRPARAR%XSW_BANDS)
ALLOCATE (YRPARAR%XSW_BANDS(NSWB_MNH))

!  DO J=1,NSWB_MNH
!    XSW_BANDS(J)=((RLIMIT(J)+RLIMIT(J+1))/2.)*10E-6
!  ENDDO
!On initialise en dur pour l'instant xsw_bands, mais il serait mieux de le
!faire dans le setup du rayonnement (suswn)

SELECT CASE (NSWB_MNH)
  CASE (1)
    YRPARAR%XSW_BANDS(1)=999.
  CASE (2)
    YRPARAR%XSW_BANDS(1)=0.47_JPRB
    YRPARAR%XSW_BANDS(2)=2.345_JPRB
    YRPARAR%XSW_BANDS=YRPARAR%XSW_BANDS*0.000001_JPRB
  CASE (4)
    YRPARAR%XSW_BANDS(1)=0.47_JPRB
    YRPARAR%XSW_BANDS(2)=0.94_JPRB
    YRPARAR%XSW_BANDS(3)=1.785_JPRB
    YRPARAR%XSW_BANDS(4)=3.19_JPRB
    YRPARAR%XSW_BANDS=YRPARAR%XSW_BANDS*0.000001_JPRB
  CASE (6)
    YRPARAR%XSW_BANDS(1)=0.215_JPRB
    YRPARAR%XSW_BANDS(2)=0.345_JPRB
    YRPARAR%XSW_BANDS(3)=0.565_JPRB
    YRPARAR%XSW_BANDS(4)=0.94_JPRB
    YRPARAR%XSW_BANDS(5)=1.785_JPRB
    YRPARAR%XSW_BANDS(6)=3.19_JPRB
    YRPARAR%XSW_BANDS=YRPARAR%XSW_BANDS*0.000001_JPRB
  CASE DEFAULT
    CALL ABOR1('SUPHMSE_SURFACE: NSWB_MNH /= 1,2,4,6 not coded')
ENDSELECT

! calculation of astronomical parameters needed by ini_surf
! as it is done in updtim.f90
ALLOCATE (ZMU0(NGPTOT))

RHGMT=REAL(MOD(NSSSSS,NINT(RDAY)),JPRB)
IF (LTWOTL) THEN
  ISSADD=NINT(TSTEP*0.5_JPRB)
ELSE
  ISSADD=0_JPIM
ENDIF
IF (LASTRF) THEN
  IJ0=NDD(NINDAT)
  IM0=NMM(NINDAT)
  IA0=NCCAA(NINDAT)
  ! Keep a year close to year 2000 (reference year)
  ! so that RET is correctly used
  IA0 = MOD(IA0,4)+2000
  IS0 = INT(RHGMT)
  ZTI=RTIME(IA0,IM0,IJ0,IS0,RDAY)+ISSADD
  ZTETA=RTETA(ZTI)
ELSE
  ZTI=RTIMST+ISSADD
  ZTETA =RTETA(ZTI)
ENDIF
RDECLI=RDS(ZTETA)
REQTIM=RET(ZTETA)
RSOVR =REQTIM+RHGMT
RWSOVR=RSOVR*2.0_JPRB*RPI/RDAY
RCODEC=COS(RDECLI)
RSIDEC=SIN(RDECLI)
RCOVSR=COS(RWSOVR)
RSIVSR=SIN(RWSOVR)
DO JKGLO=1,NGPTOT
  ZMU0(JKGLO)=MAX ( RSIDEC*YRGSGEOM_NB%GEMU(JKGLO)&
  & -RCODEC*RCOVSR*SQRT(1.0_JPRB-YRGSGEOM_NB%GEMU(JKGLO)**2)*COS(YRGSGEOM_NB%GELAM(JKGLO))&
  & +RCODEC*RSIVSR*SQRT(1.0_JPRB-YRGSGEOM_NB%GEMU(JKGLO)**2)*SIN(YRGSGEOM_NB%GELAM(JKGLO))&
  & ,0.0_JPRB )
ENDDO

IF (LELAM) THEN
   IJEXT=NDGLG-NDGUXG
   IIEXT=NDLON-NDLUXG
ELSE
   IJEXT=0
   IIEXT=0
ENDIF


! allocation du buffer
ALLOCATE (ZGPAR(NGPTOT,NGPAR))
ALLOCATE (ZGPAR2(KPROMA,NGPAR))

LLPAR = NGPAR /= 0

IF (LLPAR) THEN
   ZGPAR=0.0_JPRB
   ZGPAR2=0.0_JPRB
ENDIF

IF (NSURFEXCTL > 0) THEN

  CALL AROINI_SURF(YDGEOMETRY,CDCONFSFX,CLSURFEX_FNAME,CLPGD_FNAME,LELAM,KULOUT,NPRINTLEV,&
   & NGPTOT,NGPTOT_CAP,KPROMA,&
   & NGFL_EXT,NSWB_MNH,N_REGIONS_NS, N_REGIONS_EW,SIZE(N_REGIONS,1),&
   & N_REGIONS,NDGSAG, NDGENG,NPROC,M_BARRINC_DIWRGRID,MTAGDISTGP,&
   & NSTA,NONL,NPTRFRSTLAT,NFRSTLAT ,NLSTLAT,NPRCIDS ,NGPSET2PE,&
   & NLOENG,NGPTOTL,NDGLG,NDGUXG,NDLON,RDISTR_E,L_GATHERV_WRGP,LFMWRIT,LFMREAD,&
   & IYEAR, IMONTH, IDAY, NSSSSS,&
   & IIEXT, IJEXT,IMYPROC,ZCO2,ZMU0,&
   & ZGPAR(:,MALBDIR:MALBDIR+NSWB_MNH-1),&
   & ZGPAR(:,MALBSCA:MALBSCA+NSWB_MNH-1),&
   & ZGPAR(:,MVEMIS),ZGPAR(:,MVTS),YRPARAR%XSW_BANDS,LMCC03,ZGPAR(:,MLSM),&
   & NGPTOTG,RLOCEN,RSTRET,LLPAR)

ENDIF

IF (LLPAR) THEN

  DO JKGLO=1,NGPTOT,KPROMA
    IENDC=MIN(KPROMA,NGPTOT-JKGLO+1)
    DO JF=1,NGPAR
      DO JLON=1,IENDC
        ZGPAR2(JLON,JF)=ZGPAR(JKGLO+JLON-1,JF)
      ENDDO
    ENDDO

    CALL SC2WRG(YDGEOMETRY%YRDIM,GPARBUF,JKGLO,1,IENDC,ZGPAR2,1,NGPAR )
  ENDDO

  DEALLOCATE(ZGPAR)
  DEALLOCATE(ZGPAR2)
  DEALLOCATE(ZMU0)

ENDIF


END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUPHMSE_SURFACE',1,ZHOOK_HANDLE)

CONTAINS

SUBROUTINE AROINI_SURF(YDGEOMETRY,CDCONFSFX,CDSURFEX_FNAME,CDPGD_FNAME,LDELAM,KULOUT,&
                      & KPRINTLEV,KDIM,KGPTOT_CAP,KPROMA,&
                      & KSV,KSWB,K_REGIONS_NS, K_REGIONS_EW, KDIMREGIONS,&
                      & K_REGIONS,KDGSAG, KDGENG,KPROC,&
                      & K_BARRINC_DIWRGRID,KTAGDISTGP,&
                      & KSTA,KONL,KPTRFRSTLAT,KFRSTLAT ,KLSTLAT,&
                      & KPRCIDS ,KGPSET2PE,KLOENG,KGPTOTL,&
                      & KDGLG,KDGUXG,KDLON,PDISTR_E,LD_GATHERV_WRGP, LDFMWRIT,LDFMREAD,&
                      & KYEAR, KMONTH, KDAY, KSSSSS, KEXTI,KEXTJ,KYPROC,PCO2,&
                      & PMU0,&
                      & PDIR_ALB,PSCA_ALB,PEMIS,PTSRAD,PSW_BANDS,LDOMCC03,PITM,KGPGLO,&
                      & PLOCEN,PSTRET,LDOUT)
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1, ONLY : JPRB, JPIM
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
USE YOMMSE,   ONLY : YRMSE
USE MODD_IO_SURF_ARO, ONLY : SURFEX_FIELD_BUF_DEALLOC,&
                           & YSURFEX_CACHE_IN_IO_SURF,&
                           & YSURFEX_CACHE_IN
!     #######################################################
!
!!****  *INI_SURF* - routine to initialize externalised surface things for AROME
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!      S.Malardel   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    02/2004
!!      A.Alias     06/2007 - setup for ARPEGE (Gaussian Grid)
!!      A.Alias     09/2007 - arguments added to AROINI_SURF (KULOUT/PLOCEN/PSTRET)
!!      Y.Seity     01/2008 - add consistency checks for date
!!      Y.Seity     09/2008 - modifications for DUSTS
!!      A.Alias     04/2008 - init surface file is from now in FA format for a ARPEGE run
!!      Y.Seity     10/2009 - Add missed deallocations
!!     R. El Khatib 06/2010 - CDSURFEX_FNAME
!!     P.Marguinaud 07/2010 - Read only for NBLOCK==1 and distribute on other procs
!!     P.Marguinaud 08/2010 - Cleaning
!!     P.Marguinaud 09/2010 - Broadcast small parameters
!!     A.Voldoire   12/2010 - test on PLOCEN fixed and CALL FLUSH added
!!     A.Alias      12/2010 - Modification to deal with FA file for ALADIN
!!     B.Decharme   12/2010 - Put Earth System Model key into SURFEX
!!     A.Alias      06/2011 - Bugfix : no open of file .des when LLFA
!!     P.Marguinaud 07/2014 - Use YSURFEX_CACHE_IN_IO_SURF
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
TYPE(GEOMETRY), INTENT(INOUT)      :: YDGEOMETRY
CHARACTER(LEN=*),    INTENT(IN)    :: CDCONFSFX
CHARACTER(LEN=*),    INTENT(IN)    :: CDSURFEX_FNAME ! Surfex PREP file name (radical)
CHARACTER(LEN=*),    INTENT(IN)    :: CDPGD_FNAME ! Surfex PGD file name (radical)
LOGICAL,             INTENT(IN)    :: LDELAM      ! T for LAMs, F for global models
INTEGER(KIND=JPIM),  INTENT(IN)    :: KULOUT     ! Logical unit for the output
INTEGER(KIND=JPIM),  INTENT(IN)    :: KPRINTLEV  ! Verbosity level
INTEGER(KIND=JPIM),  INTENT(IN)    :: KDIM       ! DIM of array
INTEGER(KIND=JPIM),  INTENT(IN)    :: KGPTOT_CAP ! DIM of array excepted upper E aladin zone
INTEGER(KIND=JPIM),  INTENT(IN)    :: KPROMA     ! NPROMA
INTEGER(KIND=JPIM),  INTENT(IN)    :: KSV        ! number of passiv scalars
                                                 !for chemical scheme
INTEGER(KIND=JPIM),  INTENT(IN)    :: KSWB       ! number of SW bands
INTEGER(KIND=JPIM),  INTENT(IN)    :: K_REGIONS_NS  ! number of NS slicing
INTEGER(KIND=JPIM),  INTENT(IN)    :: K_REGIONS_EW  ! number of EW slicing
INTEGER(KIND=JPIM),  INTENT(IN)    :: KDIMREGIONS   ! Size(K_REGIONS)
INTEGER(KIND=JPIM),  INTENT(IN)    :: K_REGIONS(KDIMREGIONS) !Number of partitions in each region
INTEGER(KIND=JPIM),  INTENT(IN)    :: KDGSAG ! YDDIM%NDGSAG in yomdim
INTEGER(KIND=JPIM),  INTENT(IN)    :: KDGENG ! YDDIM%NDGENG in yomdim
INTEGER(KIND=JPIM),  INTENT(IN)    :: KPROC  ! number of mpi tasks
INTEGER(KIND=JPIM),  INTENT(IN)    :: K_BARRINC_DIWRGRID !for use by diwrgrid*.F90
!routine(s) : Override this via nampar1.h
INTEGER(KIND=JPIM),  INTENT(IN)    :: KTAGDISTGP ! tag for communications done in
! DISGRID DIWRGRID
INTEGER(KIND=JPIM),  INTENT(IN)    :: KSTA(KDGSAG:KDGENG+K_REGIONS_NS-1,K_REGIONS_EW)
! Position of first grid column for the latitudes on a processor.
INTEGER(KIND=JPIM),  INTENT(IN)    :: KONL(KDGSAG:KDGENG+K_REGIONS_NS-1,K_REGIONS_EW)
! number of grid columns for the latitudes on a processor.

INTEGER(KIND=JPIM),  INTENT(IN)    :: KPTRFRSTLAT(K_REGIONS_NS) !pointer to the last latitude of each
!             a-set in NSTA and NONL arrays
INTEGER(KIND=JPIM),  INTENT(IN)    :: KFRSTLAT(K_REGIONS_NS) ! first lat of each a-set
!in grid-point space
INTEGER(KIND=JPIM),  INTENT(IN)    :: KLSTLAT(K_REGIONS_NS) !  last lat of each a-set
! in grid-point space
INTEGER(KIND=JPIM),  INTENT(IN)    :: KPRCIDS(KPROC) !array containing the process ids
INTEGER(KIND=JPIM),  INTENT(IN)    :: KGPSET2PE(K_REGIONS_NS,K_REGIONS_EW)
INTEGER(KIND=JPIM),  INTENT(IN)    :: KLOENG(KDGSAG:KDGENG)
INTEGER(KIND=JPIM),  INTENT(IN)    :: KGPTOTL(K_REGIONS_NS,K_REGIONS_EW) !number of points per region
INTEGER(KIND=JPIM),  INTENT(IN)    :: KDGLG      ! number of rows of latitudes
INTEGER(KIND=JPIM),  INTENT(IN)    :: KDGUXG     ! last  row of the area of interest in LAM
INTEGER(KIND=JPIM),  INTENT(IN)    :: KDLON      ! length of a row of latitude
REAL(KIND=JPRB),     INTENT(IN)    :: PDISTR_E   ! fraction of E-zone distributed
LOGICAL, INTENT(IN)                :: LD_GATHERV_WRGP

INTEGER(KIND=JPIM),  INTENT(IN)    :: KYEAR      ! Current Year
INTEGER(KIND=JPIM),  INTENT(IN)    :: KMONTH     ! Current Month
INTEGER(KIND=JPIM),  INTENT(IN)    :: KDAY       ! Current Day
INTEGER(KIND=JPIM),  INTENT(IN)    :: KSSSSS     ! Number of seconds since 0 TU
INTEGER(KIND=JPIM),  INTENT(IN)    :: KEXTI      ! DIM of E zone along LONG axis
INTEGER(KIND=JPIM),  INTENT(IN)    :: KEXTJ      ! DIM of E zone along LAT  axis
INTEGER(KIND=JPIM),  INTENT(IN)    :: KYPROC     ! Proc number
REAL(KIND=JPRB),     INTENT(IN)    :: PCO2       ! CO2 concentration (kg/kg)
REAL(KIND=JPRB),             DIMENSION(KDIM),     INTENT(IN)  :: PMU0      ! cos of zenithal angle at t  +dt
REAL(KIND=JPRB),             DIMENSION(KDIM,KSWB),INTENT(OUT) :: PDIR_ALB  ! direct albedo for each band
REAL(KIND=JPRB),             DIMENSION(KDIM,KSWB),INTENT(OUT) :: PSCA_ALB  ! diffuse albedo for each band
REAL(KIND=JPRB),             DIMENSION(KDIM),  INTENT(OUT) :: PEMIS     ! emissivity
REAL(KIND=JPRB),             DIMENSION(KDIM),  INTENT(OUT) :: PTSRAD    ! radiative temperature
REAL(KIND=JPRB),             DIMENSION(KSWB),  INTENT(IN)  :: PSW_BANDS ! centers of spectral bands
LOGICAL, INTENT(IN)     :: LDFMWRIT
LOGICAL, INTENT(IN)     :: LDFMREAD
LOGICAL,                          INTENT(IN)      :: LDOMCC03  ! Oceanic variables are given by the coupler
REAL(KIND=JPRB), DIMENSION(KDIM), INTENT(OUT)     :: PITM      ! land-sea mask
INTEGER(KIND=JPIM),   INTENT(IN)                  :: KGPGLO    ! DIM of array excepted for Gaussian grid
REAL(KIND=JPRB),      INTENT(IN)                  :: PLOCEN    ! Longitude of the pole of stretching
REAL(KIND=JPRB),      INTENT(IN)                  :: PSTRET    ! Stretching factor
LOGICAL,              INTENT(IN)                  :: LDOUT
INTEGER(KIND=JPIM)                                :: IVAR,ZNVAR
INTEGER(KIND=JPIM)                                :: KFILE
CHARACTER                                         :: CVAR
CHARACTER(LEN=28)                                 :: CDSURFEX_FNAME_SAVE
CHARACTER(LEN=28)                                 :: CDSURFEX_FNAME2

#include "aroini_surfa.h"
#include "sugridsfx.h"
#include "aroini_surfb.h"
#include "aroini_surfc.h"


REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('SUPHMSE_SURFACE:AROINI_SURF',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NSWB_MNH=>YRPARAR%NSWB_MNH, MVTS=>YRPARAR%MVTS, &
 & MALBSCA=>YRPARAR%MALBSCA, MALBDIR=>YRPARAR%MALBDIR, MVEMIS=>YRPARAR%MVEMIS, &
 & NGPAR=>YRPARAR%NGPAR, NSV=>YRPARAR%NSV, MLSM=>YRPARAR%MLSM, &
 & CLSURFEX_FNAME=>YRMSE%CLSURFEX_FNAME, CLPGD_FNAME=>YRMSE%CLPGD_FNAME, &
 & LFMREAD=>YRMSE%LFMREAD, LHISFWR=>YRMSE%LHISFWR, XZSEPS=>YRMSE%XZSEPS, &
 & LPGDFWR=>YRMSE%LPGDFWR, LFTZERO=>YRMSE%LFTZERO, LFP2SX1FA=>YRMSE%LFP2SX1FA, &
 & LCHKCFA=>YRMSE%LCHKCFA, NSURFEXCTL=>YRMSE%NSURFEXCTL, LFMWRIT=>YRMSE%LFMWRIT, &
 & LFAPGD=>YRMSE%LFAPGD, &
 & NDGLG=>YDDIM%NDGLG, NDLUXG=>YDDIM%NDLUXG, NDGUXG=>YDDIM%NDGUXG, &
 & NDGSAG=>YDDIM%NDGSAG, NDGENG=>YDDIM%NDGENG, NDLON=>YDDIM%NDLON, &
 & NSTA=>YDMP%NSTA, NFRSTLAT=>YDMP%NFRSTLAT, NONL=>YDMP%NONL, &
 & NPTRFRSTLAT=>YDMP%NPTRFRSTLAT, NLSTLAT=>YDMP%NLSTLAT, &
 & TSTEP=>YRRIP%TSTEP, &
 & NGPTOTG=>YDGEM%NGPTOTG, NGPTOT_CAP=>YDGEM%NGPTOT_CAP, NGPTOT=>YDGEM%NGPTOT, &
 & RLOCEN=>YDGEM%RLOCEN, NLOENG=>YDGEM%NLOENG, NGPTOTL=>YDGEM%NGPTOTL, &
 & RSTRET=>YDGEM%RSTRET, &
 & NGFL_EXT=>YGFL%NGFL_EXT)

YSURFEX_CACHE_IN => YSURFEX_CACHE_IN_IO_SURF

! Initialization of how many times we should do initialization
CDSURFEX_FNAME_SAVE=CDSURFEX_FNAME
IVAR=1
INIT: DO

  ! If we have more than one initialization to do
  ! Surfex initialization is kept in mse routines
  IF ( IVAR > 1 ) THEN
    ! For last initialization, we must re-do the first.
    ! Could be avoided by introducing knowlegde of LASSIM on this level
    IF ( IVAR /= ZNVAR ) THEN
      WRITE(CVAR,'(I1.1)') IVAR-2
      CDSURFEX_FNAME2="PREP_EKF_PERT"//CVAR
    ELSE
      CDSURFEX_FNAME2=CDSURFEX_FNAME_SAVE
    ENDIF
  ELSE
    CDSURFEX_FNAME2=CDSURFEX_FNAME_SAVE
  ENDIF
  IF (CDCONFSFX >= 'A') THEN
    CALL AROINI_SURFA (CDSURFEX_FNAME2, CDPGD_FNAME,LDELAM, KULOUT, KPRINTLEV,&
                     & KDIM, KGPTOT_CAP, KPROMA,&
                     & K_REGIONS_NS, K_REGIONS_EW, KDIMREGIONS,&
                     & K_REGIONS, KDGSAG, KDGENG, KPROC,&
                     & K_BARRINC_DIWRGRID, KTAGDISTGP,&
                     & KSTA, KONL, KPTRFRSTLAT, KFRSTLAT, KLSTLAT,&
                     & KPRCIDS, KGPSET2PE, KLOENG, KGPTOTL,&
                     & KDGLG, KDGUXG, KDLON, PDISTR_E, LD_GATHERV_WRGP,&
                     & LDFMWRIT, LDFMREAD,&
                     & KEXTI, KEXTJ, KYPROC, KGPGLO, KNVAR=ZNVAR)
  ENDIF

  IF (CDCONFSFX >= 'B') THEN
    
    IF (( IVAR > 1 ) .AND. ( IVAR < ZNVAR )) THEN
      KFILE=90+IVAR-2
      IF (.NOT. LFMREAD) CALL SUGRIDSFX(YDGEOMETRY,YSURFEX_CACHE_IN,KFILE=KFILE)
    ELSE
      IF (.NOT. LFMREAD) CALL SUGRIDSFX(YDGEOMETRY,YSURFEX_CACHE_IN)
    ENDIF
    CALL AROINI_SURFB (KYEAR, KMONTH, KDAY, KSSSSS, PLOCEN, PSTRET)
  ENDIF


  IF (CDCONFSFX >= 'C') THEN
    CALL AROINI_SURFC (KSV, KSWB, PCO2, PMU0, PDIR_ALB, PSCA_ALB,&
                   & PEMIS, PTSRAD, PSW_BANDS, LDOMCC03, PITM, LDOUT)
    IF (.NOT. LFMREAD) THEN
      CALL SURFEX_FIELD_BUF_DEALLOC (YSURFEX_CACHE_IN_IO_SURF)
    ENDIF

  ENDIF

  ! Check if we need more initalizations
  IF ( IVAR == ZNVAR ) THEN
    EXIT INIT
  ELSE
    ! It this is not the last time we do initialization, release surfex memory
    ! so we can start a new initialization for a new file
    CALL DEALLMSE
    IVAR=IVAR+1
  ENDIF
ENDDO INIT

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUPHMSE_SURFACE:AROINI_SURF',1,ZHOOK_HANDLE)

END SUBROUTINE AROINI_SURF

END SUBROUTINE SUPHMSE_SURFACE
