SUBROUTINE CPG1S

USE YOMDPHY  ,  ONLY : NCSS     ,NLEV     ,NGPP     ,NPOI     ,NTILES   ,&
     &                 NTRAC   ,NVHILO    ,NCOM     !KPP  
USE YOMCDH1S  , ONLY : NLEVSN ,NLEVI  , &
     &  NDHVTLS,NDHFTLS,NDHVTSS,NDHFTSS, &
     &  NDHVTTS,NDHFTTS,NDHVTIS,NDHFTIS, &
     &  NDHVSSS,NDHFSSS,NDHVIIS,NDHFIIS, &
     &  NDHVWLS,NDHFWLS,NDHVRESS,NDHFRESS, &
     &  NDHVCO2S,NDHFCO2S, &
     &  NDHVBIOS,NDHFBIOS,NDHVVEGS,NDHFVEGS
 
USE YOMDYN1S , ONLY : NSTEP    ,TDT
USE YOMGPD1S , ONLY : VFZ0F    ,VFALBF   ,&
     &            VFALUVP  ,VFALUVD  ,VFALNIP  ,VFALNID  ,VFITM    , &
     &            VFZ0H    ,VFCVL    ,VFCVH    ,VFTVL    ,VFTVH    , &
     &            VFLAIL   ,VFLAIH   ,VFRSML   ,VFRSMH   , &
     &            VFSOTY   ,VFCI     ,VFSST    ,VFSDOR   , &
     &            VDALB    ,VDZ0F    ,VDZ0H    , &
     &            VDIEWSSTL,VDINSSSTL,VDISSHFTL,VDIETL   ,VDTSKTL,&
     &            VFLDEPTH,VFCLAKE   ,& ! FLAKE
     &            VFZO     ,VFHO     ,VFHO_INV ,VFDO     ,VFOCDEPTH, & !KPP 
     &            VFADVT ,VFADVS  ,VFTRI0   ,VFTRI1   ,VFSWDK_SAVE,&  !KPP
     &            VDANDAYVT,VDANFMVT , &
     &            VDRESPBSTR,VDRESPBSTR2,VDBIOMASS_LAST,&
     &            VDBLOSSVT,VDBGAINVT

USE YOMGF1S  , ONLY : UNLEV0   ,VNLEV0   ,TNLEV0   ,QNLEV0   , CNLEV0  ,&
     &            PNLP0    ,UNLEV1   ,VNLEV1   ,TNLEV1   ,QNLEV1   , &
     &            CNLEV1   ,FSSRD    ,FSTRD    ,FLSRF    ,FCRF     , &
     &            FLSSF    , &
     &            FCSF     ,RALT
USE YOMGP1S0 , ONLY : GP0      ,TSLNU0   ,QLINU0   ,FSNNU0   , &
     &            TSNNU0   ,ASNNU0   ,RSNNU0   , &
     &            TRENU0   ,WRENU0   ,TILNU0,&
     &            TLICENU0,TLMNWNU0,TLWMLNU0,TLBOTNU0,TLSFNU0,& ! FLAKE
     &            HLICENU0,HLMLNU0 ,&                           ! FLAKE
     &            UONU0    ,VONU0    ,TONU0    ,SONU0,&         ! KPP
!     &            UONUC    ,VONUC    ,USTRCNU  ,VSTRNUC,&       ! KPP
     &            LAINU0, BSTRNU0, BSTR2NU0
USE YOMGP1S1 , ONLY : GP1
USE PTRGP1S  , ONLY : MTSLNU   ,MQLINU   ,MFSNNU   , &
     &            MTSNNU   ,MASNNU   ,MRSNNU   , &
     &            MTRENU   ,MWRENU   ,MTILNU, & 
     &            MTLICENU,MTLMNWNU,MTLWMLNU,MTLBOTNU,MTLSFNU,& ! FLAKE
     &            MHLICENU,MHLMLNU,&                            ! FLAKE 
     &            MUONU    ,MVONU    ,MTONU    ,MSONU,&           !KPP
     &            MLAINU , MBSTRNU, MBSTR2NU


USE YOMGC1S  , ONLY : GEMU     ,GELAM
USE YOMCT01S , ONLY : NSTART
USE YOMCST   , ONLY : RG
USE YOERIP   , ONLY : RCODECM  ,RSIDECM  ,RCOVSRM  ,RSIVSRM
USE YOMDIM1S , ONLY : NPROMA

USE YOS_OCEAN_ML, ONLY : LEOCML
USE YOS_CST , ONLY : RTT

USE YOMRIP   , ONLY :  RCODEC  ,RSIDEC  ,RCOVSR  ,RSIVSR
USE YOEPHY   , ONLY :  RLAIINT

#ifdef DOC
!**** *CPG1S* - Grid point calculations.

!     Purpose.
!     --------
!           Grid point calculations .

!**   Interface.
!     ----------
!        *CALL* *CPG1S*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by STEPO1S.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the one column model

!     Author.
!     -------
!        Pedro Viterbo   *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-03-21
!        Bart vd Hurk (KNMI): multi-column setup
!     S. Boussetta/G.Balsamo May 2010 Add CTESSEL based on:
!        Marita Voogt (KNMI) "C-Tessel" 09/2005
!        Sebastien Lafont (ECMWF) "C-TESSEL"

!     ------------------------------------------------------------------
#endif
USE PARKIND1  ,ONLY : JPIM     ,JPRB
IMPLICIT NONE

CHARACTER*1 :: CDCONF 
REAL(KIND=JPRB) ::  ZAPRS(NPOI,0:NLEV),ZAPHIF(NPOI)
REAL(KIND=JPRB) ::  ZDIFTQ(NPOI,0:NLEV),ZDIFTS(NPOI,0:NLEV)
REAL(KIND=JPRB) ::  ZFRSO(NPOI,0:NLEV),ZFRTH(NPOI,0:NLEV)
REAL(KIND=JPRB) ::  ZSTRTU(NPOI,0:NLEV),ZSTRTV(NPOI,0:NLEV)

REAL(KIND=JPRB) ::  ZAN(NPOI),ZAG(NPOI),ZRD(NPOI) &
     &   , ZRSOIL_STR(NPOI),ZRECO(NPOI),ZCO2FLUX(NPOI)
REAL(KIND=JPRB) ::  ZLAI(NPOI),ZBIOM(NPOI),ZBLOSS(NPOI),ZBGAIN(NPOI) &
     &   , ZBIOMSTR(NPOI),ZBIOMSTR2(NPOI)


REAL(KIND=JPRB) ::  ZMU0M(NPOI)   ,ZEMIS(NPOI)   ,ZFTG12(NPOI)  &
     &   , ZFWEV(NPOI)   ,ZFWSB(NPOI)   ,ZFWG12(NPOI) &
     &   , ZFWMLT(NPOI)  ,ZFWROD(NPOI)  ,ZFWRO1(NPOI) &
     &   , ZFTLHEV(NPOI) ,ZFTLHSB(NPOI) ,ZVDIS(NPOI)  &
     &   , ZCFLX(NPOI,NTRAC)
REAL(KIND=JPRB) :: ZDHTLS(NPOI,NTILES,NDHVTLS+NDHFTLS) 
REAL(KIND=JPRB) :: ZDHTSS(NPOI,NLEVSN,NDHVTSS+NDHFTSS) 
REAL(KIND=JPRB) :: ZDHSSS(NPOI,NLEVSN,NDHVSSS+NDHFSSS) 
REAL(KIND=JPRB) :: ZDHTTS(NPOI,NCSS  ,NDHVTTS+NDHFTTS) 
REAL(KIND=JPRB) :: ZDHWLS(NPOI,NCSS  ,NDHVWLS+NDHFWLS) 
REAL(KIND=JPRB) :: ZDHTIS(NPOI,NLEVI ,NDHVTIS+NDHFTIS) 
REAL(KIND=JPRB) :: ZDHIIS(NPOI,       NDHVIIS+NDHFIIS)
REAL(KIND=JPRB) :: ZDHRESS(NPOI,2    ,NDHVRESS+NDHFRESS) 

REAL(KIND=JPRB) :: ZDIFM(NPOI,0:NCOM)     !KPP
REAL(KIND=JPRB) :: ZDIFT(NPOI,0:NCOM)     !KPP
REAL(KIND=JPRB) :: ZDIFS(NPOI,0:NCOM)     !KPP
REAL(KIND=JPRB) :: UONUC(NPOI,0:NCOM)     !KPP 
REAL(KIND=JPRB) :: VONUC(NPOI,0:NCOM)     !KPP
REAL(KIND=JPRB) :: USTRCNU(NPOI)          !KPP
REAL(KIND=JPRB) :: VSTRNUC(NPOI)          !KPP

REAL(KIND=JPRB) :: ZDHCO2S(NPOI,NVHILO,NDHVCO2S+NDHFCO2S)
REAL(KIND=JPRB) :: ZDHBIOS(NPOI,NVHILO,NDHVBIOS+NDHFBIOS)
REAL(KIND=JPRB) :: ZDHVEGS(NPOI,NVHILO,NDHVVEGS+NDHFVEGS)

REAL(KIND=JPRB) ::  ZLAIHI(NPOI)
REAL(KIND=JPRB) ::  ZLAILI(NPOI)


 
!    *ZU10M*        U-COMPONENT WIND AT 10 M                      M/S
!    *ZV10M*        V-COMPONENT WIND AT 10 M                      M/S
!    *ZT2M*         TEMPERATURE AT 2M                                K
!    *ZD2M*         DEW POINT TEMPERATURE AT 2M                      K
!    *ZQ2M*         SPECIFIC HUMIDITY AT 2M                       KG/KG
!    *ZMEAN*        AREA AVERAGED WIND SP. AT 10 M INT. FROM KLEV   M/S
!    *ZGUST*        GUST AT 10 M                                    M/S
!    *ZZIDLWV*      Zi/L used for gustiness in wave model           m/m
!                   (NOTE: Positive values of Zi/L are set to ZERO)
!    *ZBLH*         BOUNDARY LAYER HEIGHT                            M
REAL(KIND=JPRB) :: ZU10M(NPOI),ZV10M(NPOI),ZT2M(NPOI),ZD2M(NPOI),&
     &    ZQ2M(NPOI),ZMEAN(NPOI),ZGUST(NPOI),ZZIDLWV(NPOI),ZBLH(NPOI)
     
REAL(KIND=JPRB),ALLOCATABLE,TARGET:: ZGPE(:,:) 
REAL(KIND=JPRB), POINTER:: ZTSAE1(:,:),ZWSAE1(:,:) &
     &   , ZSNSE1(:)  , ZTSNE1(:)  , ZASNE1(:)  , ZRSNE1(:)  ,ZWLE1(:) &
     &   , ZTLE1(:)   ,ZTILE1(:,:)
REAL(KIND=JPRB),POINTER :: ZTLICENE1(:),ZTLMNWNE1(:),ZTLWMLNE1(:) &        ! FLAKE
     &   ,ZTLBOTNE1(:),ZTLSFNE1(:),ZHLICENE1(:),ZHLMLNE1(:)                ! FLAKE 
REAL(KIND=JPRB),POINTER :: ZUOE1(:,:),ZVOE1(:,:), ZTOE1(:,:), ZSOE1(:,:)   !KPP

REAL(KIND=JPRB), POINTER:: ZLAIE1(:,:) , ZBSTRE1(:,:) , ZBSTR2E1(:,:)

INTEGER(KIND=JPIM) :: IST,IEND,IPROMA,IFLEV, IBL
INTEGER(KIND=JPIM) :: JL
INTEGER(KIND=JPIM) OMP_GET_MAX_THREADS
!     ------------------------------------------------------------------

#include "surf_inq.h"

! Allocate variables
!ALLOCATE (GP0(1:NPOI,NGPP))
ALLOCATE (ZGPE(1:NPOI,NGPP))
ZTSAE1 => ZGPE(:,MTSLNU:MTSLNU+NCSS-1)
ZWSAE1 => ZGPE(:,MQLINU:MQLINU+NCSS-1)
ZSNSE1 => ZGPE(:,MFSNNU)
ZTSNE1 => ZGPE(:,MTSNNU)
ZASNE1 => ZGPE(:,MASNNU)
ZRSNE1 => ZGPE(:,MRSNNU)
ZTLE1  => ZGPE(:,MTRENU)
ZWLE1  => ZGPE(:,MWRENU)
ZTILE1 => ZGPE(:,MTILNU:MTILNU+NCSS-1)

!* < FLAKE
ZTLICENE1 => ZGPE(:,MTLICENU)
ZTLMNWNE1 => ZGPE(:,MTLMNWNU)
ZTLWMLNE1 => ZGPE(:,MTLWMLNU)
ZTLBOTNE1 => ZGPE(:,MTLBOTNU)
ZTLSFNE1  => ZGPE(:,MTLSFNU)
ZHLICENE1 => ZGPE(:,MHLICENU)
ZHLMLNE1  => ZGPE(:,MHLMLNU)
!* FLAKE > 

ZUOE1 => ZGPE(:,MUONU:MUONU+(NCOM+1)-1)  !KPP
ZVOE1 => ZGPE(:,MVONU:MVONU+(NCOM+1)-1)  !KPP
ZTOE1 => ZGPE(:,MTONU:MTONU+(NCOM+1)-1)  !KPP
ZSOE1 => ZGPE(:,MSONU:MSONU+(NCOM+1)-1)  !KPP
UONUC(:,:)=0.0     !KPP 
VONUC(:,:)=0.0     !KPP
USTRCNU(:)=0.0     !KPP
VSTRNUC(:)=0.0     !KPP

!* < CTESSEL
ZLAIE1 => ZGPE(:,MLAINU:MLAINU+NVHILO-1)
ZBSTRE1 => ZGPE(:,MBSTRNU:MBSTRNU+NVHILO-1)
ZBSTR2E1 => ZGPE(:,MBSTR2NU:MBSTR2NU+NVHILO-1)
!* CTESSEL >



!*       1.    INITIAL COMPUTATIONS.
!              ---------------------


!     TIME STEP




!*       1.1  INITIALIZING SURFACE VARIABLES AT T-DT (FIRST TIMESTEP).
!             --------------------------------------------------------    

! --- original setting without openMP
!IST=1
!IEND=NPOI
!IPROMA=NPOI
! ---
IFLEV=NLEV

!$OMP PARALLEL
 NPROMA=MAX(1,(NPOI+1)/OMP_GET_MAX_THREADS()) 
!$OMP END PARALLEL 
!print*,'nproma=',nproma

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(IST,IEND,IBL,IPROMA)
DO IST = 1, NPOI, NPROMA
IEND = MIN(IST+NPROMA-1,NPOI)
IBL = (IST-1)/NPROMA + 1
IPROMA = IEND-IST+1

GP1(IST:IEND,1:NGPP)=GP0(IST:IEND,1:NGPP)

!     STAFF FOR CALLPAR1S

ZAPHIF(IST:IEND)=RG*RALT
ZAPRS(IST:IEND,IFLEV)=PNLP0(IST:IEND)
ZAPRS(IST:IEND,IFLEV-1)=PNLP0(IST:IEND)-RALT*0.0065
ZMU0M(IST:IEND)=MAX( RSIDECM*GEMU(IST:IEND) &
     & -RCODECM*RCOVSRM*SQRT(1.-GEMU(IST:IEND)**2)*COS(GELAM(IST:IEND)) &
     & +RCODECM*RSIVSRM*SQRT(1.-GEMU(IST:IEND)**2)*SIN(GELAM(IST:IEND)) &
     & ,0._JPRB)
!WRITE(6,*)  'ZMU0=',ZMU0M
IF(LEOCML) THEN
! replace SST with the top layer temp. of the ocean mixed layer (~ 1m depth)
  VFSST(IST:IEND) = TONU0(IST:IEND,1) + RTT ! The unit of PSST(VFSST) is K.  
ENDIF


!*      2.   CALL PHYSICS.
!            -------------
CDCONF='F'
CALL CALLPAR1S (CDCONF &
     & , IST, IEND   , NPOI , NCSS  , NTILES, NVHILO & 
     & , IFLEV  ,NSTART ,NSTEP  ,NTRAC   &
     & , NLEVI  ,NCOM   ,NLEVSN          &                 !KPP
     & , NDHVTLS,NDHFTLS,NDHVTSS,NDHFTSS &
     & , NDHVTTS,NDHFTTS,NDHVTIS,NDHFTIS &
     & , NDHVSSS,NDHFSSS,NDHVIIS,NDHFIIS &
     & , NDHVWLS,NDHFWLS,NDHVRESS,NDHFRESS &
     & , NDHVCO2S,NDHFCO2S &
     & , NDHVBIOS,NDHFBIOS,NDHVVEGS,NDHFVEGS  &
     & , TDT &
!-----------------------------------------------------------------------
! - INPUT .
     & , ZAPHIF , ZAPRS &
     & , UNLEV0 , VNLEV0 , TNLEV0 , QNLEV0, CNLEV0 &
     & , FSNNU0 &
     & , ASNNU0 , RSNNU0 , TSNNU0 &
     & , TSLNU0 , WRENU0 , TRENU0 , QLINU0 &
     & , TILNU0 &
     & , TLICENU0,TLMNWNU0,TLWMLNU0,TLBOTNU0,TLSFNU0 & ! FLAKE
     & , HLICENU0,HLMLNU0,VFLDEPTH,VFCLAKE &   ! FLAKE 
     & , VFALBF &
     & , VFALUVP,VFALUVD ,VFALNIP ,VFALNID &
     & , VFCVL  , VFCVH  , VFTVL  , VFTVH  &
     & , VFLAIL , VFLAIH , VFRSML , VFRSMH &
     & , VFSOTY , VFSDOR &
     & , VFCI   , VFSST   , GEMU,  ZCFLX &
     & , VDIEWSSTL,VDINSSSTL,VDISSHFTL,VDIETL   ,VDTSKTL &
     & , VDANDAYVT,VDANFMVT &
     & , VDRESPBSTR,VDRESPBSTR2,VDBIOMASS_LAST,BSTRNU0,BSTR2NU0 & 
     & , VDBLOSSVT,VDBGAINVT &
     & , VFITM &
     & , VFZ0F  , ZMU0M &
     & , VFZ0H &
     & , VFZO     ,VFHO     ,VFHO_INV  ,VFDO      ,VFOCDEPTH  &!KPP
     & , VFADVT   ,VFADVS   ,VFTRI0    ,VFTRI1    ,VFSWDK_SAVE&!KPP
!     & , UONUC    ,VONUC    ,USTRCNU   ,VSTRNUC               &!KPP
     & , UONU0    ,VONU0    ,TONU0     ,SONU0                 &!KPP
! - INPUT AT T+1, AND/OR ATMOSPHERIC FORCING
     & , UNLEV1 , VNLEV1 , TNLEV1 , QNLEV1 , CNLEV1 &
     & , FSSRD  , FSTRD &
     & , FCRF   , FCSF   , FLSRF  , FLSSF &
! - OUTPUT .
     &  ,ZU10M  ,ZV10M   ,ZT2M    ,ZD2M  &
     &  ,ZQ2M   ,ZMEAN   ,ZGUST   ,ZZIDLWV   ,ZBLH  &
     & , ZDIFTQ , ZDIFTS &
     & , ZFRSO &
     & , ZFRTH &
     & , ZSTRTU , ZSTRTV &
     & , ZAN, ZAG, ZRD, ZRSOIL_STR, ZRECO, ZCO2FLUX &
     & , ZLAI,LAINU0(:,1),LAINU0(:,2), ZBIOM, ZBLOSS, ZBGAIN, ZBIOMSTR, ZBIOMSTR2 &
     & , VDALB &
     & , ZFTG12 , ZFWEV  , ZFWSB  , ZFWG12 , ZFWMLT , VDZ0F  , VDZ0H &
     & , ZFWROD , ZFWRO1 , ZFTLHEV, ZFTLHSB &
     & , ZVDIS &
     & , ZDIFM  , ZDIFT  , ZDIFS  &                    !KPP
     & , ZSNSE1 , ZASNE1 , ZRSNE1 , ZTSNE1 &
     & , ZTSAE1 &
     & , ZWLE1  , ZTLE1  , ZWSAE1 &
     & , ZTILE1 &
     & , ZTLICENE1,ZTLMNWNE1,ZTLWMLNE1&          ! FLAKE 
     & , ZTLBOTNE1,ZTLSFNE1,ZHLICENE1,ZHLMLNE1 & ! FLAKE 
     & , ZUOE1  , ZVOE1  , ZTOE1  , ZSOE1 &            !KPP
     & , ZLAIE1, ZBSTRE1, ZBSTR2E1 &
     & , ZDHTLS,ZDHTSS,ZDHTTS,ZDHTIS,ZDHIIS,ZDHSSS,ZDHWLS,ZDHRESS &
     & , ZDHCO2S,ZDHBIOS,ZDHVEGS)



!*           UPDATE DIAGNOSTICS
!     ------------------------------------------------------------------

CALL UPDDIAG( &
 & IST,IEND,NPOI,IFLEV,NCSS,NLEVSN,NTILES,NVHILO,&   !KPP IPROMA -> NPOI
 & NDHVTLS,NDHFTLS,NDHVTSS,NDHFTSS, &
 & NDHVTTS,NDHFTTS,NDHVSSS,NDHFSSS, &
 & NDHVIIS,NDHFIIS,NDHVWLS,NDHFWLS, &
 & NDHVRESS,NDHFRESS, &
 & NDHVCO2S,NDHFCO2S,NDHVBIOS,NDHFBIOS, &
 & NDHVVEGS,NDHFVEGS, & 
 & TDT, &
 & ZAN,ZAG,ZRD,ZRSOIL_STR,ZRECO,ZCO2FLUX, &
 & ZLAI,ZBIOM,ZBLOSS,ZBGAIN,ZBIOMSTR,ZBIOMSTR2, &
 & TNLEV1,QNLEV1,UNLEV1,VNLEV1, &
 & ZFRSO,FSSRD,ZFRTH,FSTRD,VDALB,ZFTLHEV,ZFTLHSB, &
 & ZDIFTQ,ZDIFTS,ZSTRTU,ZSTRTV,ZWSAE1,ZSNSE1,ZWLE1, &
 & FCRF    ,FCSF   ,FLSRF,FLSSF, ZFWRO1,ZFWROD,ZFWMLT,&
 & ZDHTLS,ZDHTSS,ZDHTTS,ZDHSSS,ZDHIIS,ZDHWLS,ZDHRESS,&
 & ZT2M,ZD2M,ZDHCO2S,ZDHBIOS,ZDHVEGS)


!*       3.  COMPUTATION OF T+DT VALUES FOR SURFACE VARIABLES.
!            -------------------------------------------------

!ZGPE(:,MTSLNU:MTSLNU+NCSS-1) = ZTSAE1(:,:)
!ZGPE(:,MQLINU:MQLINU+NCSS-1) = ZWSAE1(:,:)
!ZGPE(:,MFSNNU)               = ZSNSE1(:)
!ZGPE(:,MTSNNU)               = ZTSNE1(:)
!ZGPE(:,MASNNU)               = ZASNE1(:) 
!ZGPE(:,MRSNNU)               = ZRSNE1(:)
!ZGPE(:,MTRENU)               = ZTLE1(:)
!ZGPE(:,MWRENU)               = ZWLE1(:)
!ZGPE(:,MTILNU:MTILNU+NCSS-1) = ZTILE1(:,:)

!* < FLAKE
!ZGPE(:,MTLICENU) = ZTLICENE1(:)
!ZGPE(:,MTLMNWNU) = ZTLMNWNE1(:)
!ZGPE(:,MTLWMLNU) = ZTLWMLNE1(:)
!ZGPE(:,MTLBOTNU) = ZTLBOTNE1(:)
!ZGPE(:,MTLSFNU)  = ZTLSFNE1(:)
!ZGPE(:,MHLICENU) = ZHLICENE1(:)
!ZGPE(:,MHLMLNU)  = ZHLMLNE1(:)
!* FLAKE > 

!ZGPE(:,MUONU:MUONU+(NCOM+1)-1) = ZUOE1(:,:)  !KPP
!ZGPE(:,MVONU:MVONU+(NCOM+1)-1) = ZVOE1(:,:)  !KPP
!ZGPE(:,MTONU:MTONU+(NCOM+1)-1) = ZTOE1(:,:)  !KPP
!ZGPE(:,MSONU:MSONU+(NCOM+1)-1) = ZSOE1(:,:)  !KPP

GP1(IST:IEND,1:NGPP)=GP1(IST:IEND,1:NGPP)+ &
     &                TDT*ZGPE(IST:IEND,1:NGPP)
!*       4.  SWAPPING OF SURFACE VARIABLES.
!            ------------------------------

GP0(IST:IEND,1:NGPP)=GP1(IST:IEND,1:NGPP)

ENDDO !IST LOOP
!$OMP END PARALLEL DO 

!*       5.  WRITE OUT DIAGNOSTIC VARIABLES, FLUXES AND TENDENCIES.
!            ------------------------------------------------------

!CPEDIA1S includes WRTCDF and this subroutine is not parallelized.
IST=1
IEND=NPOI
CALL CPEDIA1S(IST,IEND)  

!     ------------------------------------------------------------------
!DEALLOCATE (GP0)
DEALLOCATE (ZGPE)
RETURN
END SUBROUTINE CPG1S
