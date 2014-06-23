SUBROUTINE RADTR(KSAT,KSENSOR,KDPROF,KPROF,KDFS,KMXCH,KNCH,PRCH,&
 & LDCLOUD,&
 & PZENANG,PAZIANG,PSOLZENANG,PSOLAZIANG,PLAT,PLON,POROG,&
 & PTQOSAT,PPSSAT,PTSSAT,PLSSAT,PT2SAT,PH2SAT,PCTOP,PCAMT,&
 & PUSSAT,PVSSAT,PEMIS,PTBCLR,PTBTOT,PTAU,PRADCLDLEV,PCLDLEV,POBS,&
 & PVAROUT,PTAUSFC, YDGEMSPROF)  

!**** *RADTR* - INTERFACE TO TOVS RAD. TRANSFER CODE

!     AUTHOR: TONY McNALLY     DATE  : 90-11-05

!     PURPOSE.
!     -------
!     SET UP REASONABLE CHUNKS OF WORK FOR THE TOVS RADIANCE
!     CALCULATION.

!**   INTERFACE.
!**   ---------
!**   *CALL* * RADTR( )*  (FROM TOVCLR)
!     WHERE PZENANG: Satellite zenith Angle
!           PAZIANG: Satellite azimuth angle
!           PSOLZENANG: Solar zenith angle
!           PSOLAZIANG: Solar azimuth angle
!           PLAT:    Latitude [deg]
!           PLON:    Longitude [deg]
!           POROG:   Orography [m^2 s^-2]
!           KSAT   : NOAA-sateliite id
!           KSENSOR: Sensor id
!           KMXCH  : Maximum number of channels
!           KNCH   : Number of channels to be computed
!           PRCH   : List of channels to be computed
!           KDPROF : First dimension of arrays
!           KPROF  : Actual number of TOVS points
!           PTQOSAT: Model values at TOVS locations, T/Q/O3
!           YDGEMSPROF : GEMS variables
!           PPSSAT : Surface pressure
!           PTSSAT : Surface temperature
!           PLSSAT : MODEL SURFACE TYPE
!           PT2SAT : 2m temperature
!           PH2SAT : 2m humidity
!           PUSSAT : Surface wind u
!           PVSSAT : Surface wind v
!           PEMIS  : Surface emissivity for each channel
!           PTBCLR : Clear brightness temperatures  (output)
!           PTBTOT : Total brightness temperatures  (output)
!           PTAU   : Transmittances (output)
!           PRADCLDLEV   : overcast radiances at each level
!           PTAUSFC  : Transmittance to surface    (output)
!           POBS   : Observed brightness temperatures (optional input)
!           PVAROUT: Various optional output for emis/skin temp retrieval

!**   EXTERNALS
!     ---------
!        RTTOV   - RT-CODE

!     MODIFICATIONS
!     -------------
!     Niels Bormann  010921 : Output transmittances for AMV/SATOB obs oper.,
!                             correct dimensions of ztau,zradov for new RTTOV 
!     M.Hamrud      01-Oct-2003 CY28 Cleaning
!     O.Spaniel     Oct-2004 cleaning AL29
!     Niels Bormann  070901 : Updated for RTTOV-9
!     Alan Geer      080718 : Fix units for orography (IFS uses m^2 s^-2)
!     V.Guidard     23-Feb-2007 Add arg KSENSOR (after A.Collard)
!     V.Guidard     26-Feb-2008 Remove useless print
!     Richard Engelen  081015 : Archive total transmittance for use in blacklist
!     Richard Engelen  090210 : More flexible interface between tracers and RTTOV input
!     V.Guidard     24-Feb-2009 CO2-slicing for AIRS
!     R. El Khatib 27-Jul-2009 Interface to rttov_ec
!     E.Sevault     07-Oct-2009 Various optimisations
!     N. Bormann     08-Mar-2011 RTTOV-10
!     N. Bormann     20-Jul-2011 Update IFS/RTTOV interface
!     V.Guidard      12-Jun-2012 Cleaning INCH + bf following IFAIL modifications
!     V.Guidard      31-Jul-2012 Merge co2cldairs and co2cldiasi into generic co2slicing
!     P.Marguinaud   07-Nov-2012 Fix array bounds
!     Alan Geer      17-Feb-2014 IFS/RTTOV interface improved
!     LF Meunier     14-Apr-2014 CO2 slicing: don't allow the cloud top to be below the surface
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK,  DR_HOOK
USE YOMVAR   , ONLY : LTOVSCV, LCLDSINK 
USE YOMDIMO  , ONLY : NMXTCHU, NPTNAV       
USE YOMSATS  , ONLY : NJPPF, RADPRE, MSENSOR_AIRS, MSENSOR_IASI, MSENSOR_CRIS, &
 & AIRSCHAN_BACK, IASICHAN_BACK, CRISCHAN_BACK
USE SATS_MIX , ONLY : LABORT_RTTOV_FAILURE, LCO2_DIAG_AIRS, LCO2_DIAG_IASI, NLSAT, &
 & CTOP_SFC_OFFSET, LCLDSTR_SIMPLE
USE YOMANCS  , ONLY : RMDI, NMDI
USE YOM_YGFL , ONLY : YGFL
USE YOMCST   , ONLY : RG
USE TYPE_GEMS_PROFILES, ONLY : TYPE_GEMSPROF
USE YOMCOSJO , ONLY : JOT
USE YOMCOCTP , ONLY : NSATEM
USE YOMLUN   , ONLY : NULERR
USE RTTOV_EC_MOD, ONLY : RTTOV_EC_OPTS, IPAV

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF
INTEGER(KIND=JPIM),INTENT(IN)    :: KSAT
INTEGER(KIND=JPIM),INTENT(IN)    :: KSENSOR
INTEGER(KIND=JPIM),INTENT(IN)    :: KMXCH 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDFS
INTEGER(KIND=JPIM),INTENT(IN)    :: KNCH(KDPROF)
LOGICAL,           INTENT(IN)    :: LDCLOUD
REAL(KIND=JPRB)   ,INTENT(IN)    :: PZENANG(KDPROF)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCTOP(KDPROF),PCAMT(KDPROF) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAZIANG(KDPROF)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSOLZENANG(KDPROF) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSOLAZIANG(KDPROF) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT(KDPROF) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLON(KDPROF) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROG(KDPROF) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCH(KDPROF,KMXCH) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTQOSAT(KDPROF,NLSAT,KDFS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PPSSAT(KDPROF) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSSAT(KDPROF) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSSAT(KDPROF) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT2SAT(KDPROF) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PH2SAT(KDPROF) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUSSAT(KDPROF) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSSAT(KDPROF) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEMIS(KDPROF,KMXCH) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTBCLR(KDPROF,KMXCH) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTBTOT(KDPROF,KMXCH) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTAU(KDPROF,KMXCH,NLSAT) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRADCLDLEV(KDPROF,KMXCH,NLSAT) 
REAL(KIND=JPRB)   ,INTENT(OUT), OPTIONAL   :: PCLDLEV(KDPROF,KMXCH) 
REAL(KIND=JPRB)   ,INTENT(IN) , OPTIONAL   :: POBS(KDPROF,KMXCH)
REAL(KIND=JPRB)   ,INTENT(OUT), OPTIONAL   :: PVAROUT(KDPROF,KMXCH,4)
REAL(KIND=JPRB)   ,INTENT(OUT), OPTIONAL   :: PTAUSFC(KDPROF,KMXCH) 
TYPE (TYPE_GEMSPROF)   ,INTENT(IN), OPTIONAL :: YDGEMSPROF(KDPROF,YGFL%NGEMS)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM), DIMENSION(NJPPF*NMXTCHU) :: ICHID,IPFID
INTEGER(KIND=JPIM), DIMENSION(NJPPF)         :: ISURF
INTEGER(KIND=JPIM)                           :: IFAIL
REAL(KIND=JPRB), DIMENSION(NJPPF*NMXTCHU):: ZTBCLR ! Clear brightness temperatures
REAL(KIND=JPRB), DIMENSION(NJPPF*NMXTCHU):: ZRADCLR! Clear radiances (mw/cm-1/ster/sq.m) 
REAL(KIND=JPRB), DIMENSION(NJPPF*NMXTCHU):: ZTBTOT ! Total brightness temperatures
REAL(KIND=JPRB), DIMENSION(NJPPF*NMXTCHU):: ZRADTOT! Total radiances (mw/cm-1/ster/sq.m) 
REAL(KIND=JPRB), DIMENSION(NJPPF*NMXTCHU):: ZRADCLD! 100% cloudy radiances (mw/cm-1/ster/sq.m) 

REAL(KIND=JPRB), DIMENSION(NJPPF*NMXTCHU)        :: ZTAUSFC,ZEM
REAL(KIND=JPRB), DIMENSION(NLSAT,NJPPF)          :: ZPPRES
REAL(KIND=JPRB), DIMENSION(NLSAT,NPTNAV,NJPPF) :: ZPROF
REAL(KIND=JPRB), DIMENSION(NJPPF)                :: ZPSSAT 
REAL(KIND=JPRB), DIMENSION(NJPPF)                :: ZTSSAT 
REAL(KIND=JPRB), DIMENSION(NJPPF)                :: ZT2SAT 
REAL(KIND=JPRB), DIMENSION(NJPPF)                :: ZH2SAT 
REAL(KIND=JPRB), DIMENSION(NJPPF)                :: ZUSSAT 
REAL(KIND=JPRB), DIMENSION(NJPPF)                :: ZVSSAT 
REAL(KIND=JPRB), DIMENSION(NJPPF)                :: ZCTOP
REAL(KIND=JPRB), DIMENSION(NJPPF)                :: ZCAMT
REAL(KIND=JPRB), DIMENSION(NJPPF)                :: ZLAT,ZLON,ZOROG
REAL(KIND=JPRB), DIMENSION(NJPPF)                :: ZZENANG,ZAZIANG
REAL(KIND=JPRB), DIMENSION(NJPPF)                :: ZSOLZENANG,ZSOLAZIANG
REAL(KIND=JPRB), DIMENSION(NLSAT,KMXCH*NJPPF)    :: ZRADCLDLEV,ZTAU
REAL(KIND=JPRB), DIMENSION(NJPPF*NMXTCHU)        :: ZOBS
REAL(KIND=JPRB), DIMENSION(4,NJPPF*NMXTCHU)      :: ZVAROUT

!*         Local variables for Cloud detection (AIRS & IASI only)
REAL(KIND=JPRB) :: Z_D0,Z_D1,Z_XINC,Z_XLEVSAVE,Z_INVRADCLR
INTEGER(KIND=JPIM) :: IFOUND

INTEGER(KIND=JPIM) :: IPACK,IFIN,IEND,IDONE,ICHPF,IMXCHPF
INTEGER(KIND=JPIM) :: JJPACK,JJPF,JCH,JLEV,JF, JP
INTEGER(KIND=JPIM) :: JTOPLEVELS
LOGICAL :: LL_PTAUSFC
LOGICAL :: LL_RETR_EMIS_TSKIN, LL_RETR_EMIS_TSKIN_TMP
CHARACTER(LEN=80) :: CLERROR

TYPE(RTTOV_EC_OPTS) :: EC_OPTS

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "rttov_ec.h"
#include "rttov_ec_alloc.h"
#include "abor1.intfb.h"
#include "co2slicing.intfb.h"

!     ------------------------------------------------------------------
ASSOCIATE(NGHG=>YGFL%NGHG, NGEMS=>YGFL%NGEMS)
IF (LHOOK) CALL DR_HOOK('RADTR',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

EC_OPTS%LCLDSTR_SIMPLE = LCLDSTR_SIMPLE
EC_OPTS%LCLOUD         = LDCLOUD
EC_OPTS%LINTERP        = .FALSE.

LL_RETR_EMIS_TSKIN = PRESENT(POBS) .AND. PRESENT(PVAROUT)
LL_PTAUSFC = PRESENT(PTAUSFC)

!*    1.0  Number of packets
!*    ------------------------------------------------------------------

IPACK=KPROF/NJPPF+1
IFIN=MOD(KPROF,NJPPF)
IF(IFIN == 0) THEN
  IPACK=IPACK-1
  IFIN=NJPPF
ENDIF

!*    1.1  Pressure Pa--> hPa

DO JJPF=1,NJPPF
  ZPPRES(:,JJPF)=RADPRE(:)/100._JPRB
ENDDO

!*    1.2  Allocate RTTOV temporary arrays

IMXCHPF=KMXCH*NJPPF
IF(NGHG > 0) THEN
  DO JF=1,NGEMS
    IF(YDGEMSPROF(1,JF)%LRTTOV) THEN
      IF(YDGEMSPROF(1,JF)%IGRIB == 210061) EC_OPTS%LTRACER(1)=.TRUE. !CO2
      IF(YDGEMSPROF(1,JF)%IGRIB == 210063) EC_OPTS%LTRACER(2)=.TRUE. !N2O
      IF(YDGEMSPROF(1,JF)%IGRIB == 210062) EC_OPTS%LTRACER(3)=.TRUE. !CH4
    ENDIF
  ENDDO
ENDIF
CALL RTTOV_EC_ALLOC(IFAIL, KSAT, IMXCHPF, NJPPF, NLSAT, &
 &    EC_OPTS,                    &
 &    1_JPIM)

!*    2.0  Make packets, Call RT-code.
!*    ------------------------------------------------------------------

IDONE=0
PACKET_LOOP: DO JJPACK=1,IPACK
  IFAIL=0

  IF(JJPACK == IPACK) THEN
    IEND=IFIN
  ELSE
    IEND=NJPPF
  ENDIF

!*    2.1  Profile variables, surface, T2m, q2m, Ts and Ps.
!*         Ozon, cloud pressure and amount, emissivity
!*         Surface indicators and angles

  DO JJPF=1,IEND
    ZPROF(1:NLSAT,IPAV%T,JJPF)=PTQOSAT(JJPF+IDONE,1:NLSAT,1)  ! T
    ZPROF(1:NLSAT,IPAV%Q,JJPF)=PTQOSAT(JJPF+IDONE,1:NLSAT,2)  ! Q 
    ZPROF(1:NLSAT,IPAV%O3,JJPF)=PTQOSAT(JJPF+IDONE,1:NLSAT,3)  ! O3

    ZTSSAT(JJPF) = PTSSAT(JJPF+IDONE)
    ZT2SAT(JJPF) = PT2SAT(JJPF+IDONE)
    ZH2SAT(JJPF) = PH2SAT(JJPF+IDONE)
    ZPSSAT(JJPF) = PPSSAT(JJPF+IDONE)/100._JPRB
    ZUSSAT(JJPF) = PUSSAT(JJPF+IDONE)
    ZVSSAT(JJPF) = PVSSAT(JJPF+IDONE)

    IF(LTOVSCV .AND. LCLDSINK) THEN 
      ! Prevent cloud top pressure going below surface
      ZCTOP(JJPF)=MIN(MAX(PCTOP(JJPF+IDONE),51.0_JPRB),ZPSSAT(JJPF)-CTOP_SFC_OFFSET) 
      ZCAMT(JJPF)=MIN(MAX(PCAMT(JJPF+IDONE),0.0_JPRB),1.0_JPRB)     ! cloud amount
    ELSEIF ((((KSENSOR == MSENSOR_AIRS).AND.(LCO2_DIAG_AIRS)) .OR.&
     & ((KSENSOR == MSENSOR_IASI).AND.(LCO2_DIAG_IASI))).AND.&
     & (.NOT.(LL_RETR_EMIS_TSKIN))) THEN
      ZCTOP(JJPF)=MIN(MAX(PCTOP(JJPF+IDONE),51.0_JPRB),ZPSSAT(JJPF)-CTOP_SFC_OFFSET)
      ZCAMT(JJPF)=MIN(MAX(PCAMT(JJPF+IDONE),0.0_JPRB),1.0_JPRB)     ! cloud amount
    ELSE
      ZCTOP(JJPF)= 500.0_JPRB     ! cloud top pressure
      ZCAMT(JJPF)= 0.0_JPRB       ! cloud amount
    ENDIF

    ZZENANG(JJPF)=PZENANG(JJPF+IDONE)
    ZAZIANG(JJPF)=PAZIANG(JJPF+IDONE)
    ZSOLZENANG(JJPF)=PSOLZENANG(JJPF+IDONE)
    ZSOLAZIANG(JJPF)=PSOLAZIANG(JJPF+IDONE)
    ZLAT(JJPF)  =PLAT(JJPF+IDONE)
    ZLON(JJPF)  =PLON(JJPF+IDONE)
    ZOROG(JJPF) =POROG(JJPF+IDONE)/RG ! convert to m
    IF(PLSSAT(JJPF+IDONE)  <=  0.5_JPRB) THEN
      ISURF(JJPF)=1
    ELSE
      ISURF(JJPF)=0
    ENDIF
  ENDDO
  IF(LDCLOUD)THEN
    DO JJPF=1,IEND
      ZPROF(1:NLSAT,IPAV%L,JJPF)=PTQOSAT(JJPF+IDONE,1:NLSAT,5)  ! CLW
      ZPROF(1:NLSAT,IPAV%I,JJPF)=PTQOSAT(JJPF+IDONE,1:NLSAT,6)  ! CIW
      ZPROF(1:NLSAT,IPAV%A,JJPF)=PTQOSAT(JJPF+IDONE,1:NLSAT,4)  ! CC
    ENDDO
  ELSE
    ZPROF(1:NLSAT,IPAV%L,1:IEND)=0.0_JPRB
    ZPROF(1:NLSAT,IPAV%I,1:IEND)=0.0_JPRB
    ZPROF(1:NLSAT,IPAV%A,1:IEND)=0.0_JPRB
  ENDIF

!*   2.2 GEMS greenhouse gases

  IF(NGHG > 0) THEN
    DO JF=1,NGEMS
      DO JJPF=1,IEND
        IF(YDGEMSPROF(JJPF+IDONE,JF)%LRTTOV) THEN
          IF(YDGEMSPROF(JJPF+IDONE,JF)%IGRIB == 210061) JP=IPAV%CO2
          IF(YDGEMSPROF(JJPF+IDONE,JF)%IGRIB == 210063) JP=IPAV%N2O
          IF(YDGEMSPROF(JJPF+IDONE,JF)%IGRIB == 210062) JP=IPAV%CH4
          ZPROF(:,JP,JJPF)=YDGEMSPROF(JJPF+IDONE,JF)%RTTOVPROF(:)
        ENDIF
      ENDDO
    ENDDO
  ENDIF
! The following bit has not been tested yet
!  IF(NGRG > 0) THEN
!    DO JF=1,NGEMS
!      DO JJPF=1,IEND
!        IF(YDGEMSPROF(JJPF+IDONE,JF)%LRTTOV) THEN
!          IF(YDGEMSPROF(JJPF+IDONE,JF)%IGRIB == 210123) JP=IPAV%CO
!          IF(YDGEMSPROF(JJPF+IDONE,JF)%IGRIB == 210123) LLTRACER(4)=.TRUE. !CO
!          ZPROF(:,JP,JJPF) = YDGEMSPROF(JJPF+IDONE,JF)%RTTOVPROF(:)
!        ENDIF
!      ENDDO
!    ENDDO
!  ENDIF 


!*    2.3  Set indices of TOVS channels
!*         Perform radiative transfer calculations

  ICHPF=0
  PF_LOOP_RI: DO JJPF=1,IEND
    DO JCH=1,KNCH(JJPF+IDONE)
      ICHID(ICHPF+JCH)=NINT(PRCH(JJPF+IDONE,JCH))
      IPFID(ICHPF+JCH)=JJPF
      ZEM(ICHPF+JCH)=PEMIS(JJPF+IDONE,JCH)
      IF ( LL_RETR_EMIS_TSKIN ) ZOBS(ICHPF+JCH)=POBS(JJPF+IDONE,JCH)
    ENDDO
    ICHPF=ICHPF+KNCH(JJPF+IDONE)
  ENDDO PF_LOOP_RI

  ! Reset channel numbers to the values in the reduced set initialised in 
  ! RTTVI
  SELECT CASE (KSENSOR)
  CASE (MSENSOR_AIRS)
    ICHID(1:ICHPF) = AIRSCHAN_BACK(ICHID(1:ICHPF))
  CASE (MSENSOR_IASI)
    ICHID(1:ICHPF) = IASICHAN_BACK(ICHID(1:ICHPF))
  CASE (MSENSOR_CRIS)
    ICHID(1:ICHPF) = CRISCHAN_BACK(ICHID(1:ICHPF))
  END SELECT
  IF (ANY(ICHID(1:ICHPF) == -NMDI)) THEN
    WRITE(CLERROR, *) &
     &  'Error in channel subsetting for RTTOV for'//JOT(NSATEM)%jost(ksat)%sname
    CALL ABOR1(CLERROR)
  ENDIF

!*    2.4  Call RTTOV

  LL_RETR_EMIS_TSKIN_TMP = LL_RETR_EMIS_TSKIN
  IF (((KSENSOR == MSENSOR_AIRS) .AND. LCO2_DIAG_AIRS).OR.&
    & ((KSENSOR == MSENSOR_IASI) .AND. LCO2_DIAG_IASI))&
    & LL_RETR_EMIS_TSKIN_TMP=.FALSE.

  JTOPLEVELS = 0
  CALL RTTOV_EC(IFAIL, KSAT, ICHPF, IEND, NLSAT, JTOPLEVELS, NPTNAV,  &
   &    ICHID, IPFID,                                         &
   &    ZPPRES, ZPROF, ZT2SAT, ZH2SAT, ZPSSAT, ZUSSAT, ZVSSAT,&
   &    ZCTOP, ZCAMT, ZTSSAT, ISURF, ZEM,                     &
   &    ZZENANG, ZAZIANG, ZSOLZENANG, ZSOLAZIANG,             &
   &    ZLAT, ZLON, ZOROG,                                    &
   &    EC_OPTS,                        &
   &    ZTBCLR, ZRADCLR, ZTBTOT, ZRADTOT, ZRADCLD, ZRADCLDLEV,&
   &    ZTAU, ZTAUSFC, LL_RETR_EMIS_TSKIN_TMP, ZOBS, ZVAROUT) 

!*    2.5  Construct output array containing model radiances, transmittances

  ICHPF=0
  IF(IFAIL == 2)THEN
    WRITE(CLERROR, *) &
     &  'Problems in RTTOV call for '//JOT(NSATEM)%jost(ksat)%sname
    IF( LABORT_RTTOV_FAILURE ) THEN
      CALL ABOR1(CLERROR)
    ELSE
      WRITE(NULERR,*) 'WARNING: '//CLERROR
      WRITE(NULERR,*) '  Setting FG to missing values'
    ENDIF
  ENDIF
  IF(IFAIL /= 0)THEN
    PF_LOOP_RO1: DO JJPF=1,IEND
      DO JCH=1,KNCH(JJPF+IDONE)
        PTBCLR(JJPF+IDONE,JCH)=RMDI
        PTBTOT(JJPF+IDONE,JCH)=RMDI
        PTAU(JJPF+IDONE,JCH,:)=RMDI
        PRADCLDLEV(JJPF+IDONE,JCH,:)=RMDI
        IF (LL_PTAUSFC) PTAUSFC(JJPF+IDONE,JCH)=RMDI
      ENDDO
    ENDDO PF_LOOP_RO1
  ELSE
    PF_LOOP_RO2: DO JJPF=1,IEND
      DO JCH=1,KNCH(JJPF+IDONE)
        PTBCLR(JJPF+IDONE,JCH)=ZTBCLR(ICHPF+JCH)
        PTBTOT(JJPF+IDONE,JCH)=ZTBTOT(ICHPF+JCH)
        PTAU(JJPF+IDONE,JCH,:)=ZTAU(:,ICHPF+JCH)
        PRADCLDLEV(JJPF+IDONE,JCH,:)=ZRADCLDLEV(:,ICHPF+JCH)
        IF (LL_PTAUSFC) PTAUSFC(JJPF+IDONE,JCH)=ZTAUSFC(ICHPF+JCH)
      ENDDO
      ICHPF=ICHPF+KNCH(JJPF+IDONE)
    ENDDO PF_LOOP_RO2
  ENDIF

!*    2.6 Construct output array containing surface emissivity

  ICHPF=0
  PF_LOOP_EMIS: DO JJPF=1,IEND
    DO JCH=1,KNCH(JJPF+IDONE)   
      PEMIS(JJPF+IDONE,JCH) = ZEM(ICHPF+JCH)
    ENDDO
    ICHPF=ICHPF+KNCH(JJPF+IDONE)
  ENDDO PF_LOOP_EMIS

!*    2.7  Preparation for AIRS and IASI cloud detection
  !     Ranking a. level determination (All channels)
  IF ( (KSENSOR == MSENSOR_AIRS .OR. KSENSOR == MSENSOR_IASI .OR. KSENSOR == MSENSOR_CRIS) &
   &   .AND. PRESENT(PCLDLEV) ) THEN
    ICHPF=0
    IF(IFAIL == 0)THEN
      DO JJPF=1,IEND
        DO JCH=1,KNCH(JJPF+IDONE)
          IFOUND=0
          Z_XLEVSAVE=0.0_JPRB
          Z_XINC=0.0_JPRB
          Z_INVRADCLR=1.0_JPRB / ZRADCLR(ICHPF+JCH)
        
          DO JLEV=NLSAT,1,-1
            IF (RADPRE(JLEV) > PPSSAT(JJPF+IDONE)) CYCLE
            Z_D0=ABS((ZRADCLDLEV(JLEV,ICHPF+JCH)-ZRADCLR(ICHPF+JCH))*Z_INVRADCLR)
            IF(IFOUND == 0.AND.Z_D0 > 0.01_JPRB)THEN
              Z_XLEVSAVE=REAL(JLEV)
  
              IF(JLEV < NLSAT)THEN
                IF (RADPRE(JLEV+1) <= PPSSAT(JJPF+IDONE)) THEN
                  Z_D1=ABS((ZRADCLDLEV(JLEV+1,ICHPF+JCH)-ZRADCLR(ICHPF+JCH))*Z_INVRADCLR)
                ELSE
                  Z_D1=0.0_JPRB
                ENDIF
              ELSE
                Z_D1=0.0_JPRB !ESSENTIALLY ASSUME ZERO AT LEVEL NLSAT+1=SURFACE
              ENDIF
  
              Z_XINC=(0.01_JPRB-Z_D0)/(Z_D0-Z_D1)
              IFOUND=1
            ENDIF
          ENDDO
          PCLDLEV(JJPF+IDONE,JCH)=Z_XLEVSAVE-Z_XINC
        ENDDO
        ICHPF=ICHPF+KNCH(JJPF+IDONE)
      ENDDO
    ENDIF
  ENDIF

! CO2-slicing 
  IF ( LL_RETR_EMIS_TSKIN .AND.&
    &(((KSENSOR == MSENSOR_AIRS) .AND. LCO2_DIAG_AIRS).OR.&
    & ((KSENSOR == MSENSOR_IASI) .AND. LCO2_DIAG_IASI)) ) THEN
     PCTOP(IDONE+1:IDONE+IEND)=RMDI
     PCAMT(IDONE+1:IDONE+IEND)=RMDI
     CALL CO2SLICING(KSENSOR,IEND,ZPPRES,ZZENANG(1:IEND),ZAZIANG(1:IEND),&
      & ZSOLZENANG(1:IEND),ZSOLAZIANG(1:IEND),ISURF(1:IEND),KSAT,ICHPF,ICHID,KNCH(IDONE+1:IDONE+IEND),&
      & ZPROF(:,:,1:IEND),ZT2SAT, ZH2SAT, ZPSSAT, ZUSSAT, ZVSSAT, &
      & ZTSSAT, ZCTOP, ZCAMT,&
      & ZEM,ZTAU,ZOBS, ZRADCLR,ZTBCLR, &
      & ZRADCLDLEV,&
      & ZLAT(1:IEND),ZLON(1:IEND), ZOROG(1:IEND),&
      & PCTOP(IDONE+1:IDONE+IEND), PCAMT(IDONE+1:IDONE+IEND))
  ENDIF

!          2.7   Output things from emissivity/skin temperature retrievals


  IF ( LL_RETR_EMIS_TSKIN ) THEN
    ICHPF=0
    DO JJPF=1,IEND
      DO JCH=1,KNCH(JJPF+IDONE)
        PVAROUT(JJPF+IDONE,JCH,:)=ZVAROUT(:,ICHPF+JCH)
      ENDDO
      ICHPF=ICHPF+KNCH(JJPF+IDONE)
    ENDDO
  ENDIF

  IDONE=IDONE+IEND
ENDDO PACKET_LOOP

!*    3.0  Deallocate RTTOV temporary arrays

CALL RTTOV_EC_ALLOC(IFAIL, KSAT, IMXCHPF, NJPPF, NLSAT, &
 &    EC_OPTS,                    &
 &    0_JPIM)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RADTR',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE RADTR
