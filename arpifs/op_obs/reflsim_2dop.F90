SUBROUTINE REFLSIM_2DOP(YDDIMV,ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, &
                      & KDLEN,KDBDY,KLEN,KHORIZ,KDCOUNT,KCOUNT,KPNLV,PTF5,PQF5,PCLWF5,&
 & PCIWF5,PCSWF5,PCRWF5,PCGWF5,PGEOPF5,KDPP,PXPP)

!SUBROUTINE REFLSIM will contain observator operator for
! radar reflectivity
! M.Jurasek & E. Wattrelot 04/05/27
! needs XRHOLW, PRHODREF ?, PCIT
! O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCST   , ONLY : RPI, RA, RG, RTT
USE YOMLUN   , ONLY : NULOUT
USE YOMANCS  , ONLY : RMDI, RDEGREES ! 180/PI
!USE YOMINTGT
!USE YOMGAMMA,   ONLY : GAMMA
USE ODB_INTERFACE, ONLY: AVIEW
USE YOMCLMICST, ONLY : RXCCR    ,RXAS     ,RXBS     ,RXCCS   ,RXCXS    ,RXBI&
 & ,RXAI     ,RXLBI   ,RXLBEXI  ,RXAG     ,RXBG     ,RXCCG   ,RXCXG    ,RXLBEXR&
 & ,RXLBR    ,RXLBEXS ,RXLBS    ,RXLBEXG  ,RXLBG    ,RXRTMIN&
 & ,RMOMG_RXALPHAR_RXNUR_6      ,RMOMG_RXALPHAI_RXNUI_ZEXP&
 & ,RMOMG_RXALPHAS_RXNUS_ZEXP   ,RMOMG_RXALPHAG_RXNUG_ZEXP

IMPLICIT NONE

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
TYPE(AVIEW), INTENT(INOUT)    :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
INTEGER(KIND=JPIM),INTENT(IN) :: KDLEN,KDBDY,KLEN,KDCOUNT,KHORIZ
INTEGER(KIND=JPIM),INTENT(IN) :: KDPP
INTEGER(KIND=JPIM),INTENT(IN),DIMENSION(KLEN) :: KCOUNT
INTEGER(KIND=JPIM),INTENT(IN),DIMENSION(KDLEN,KDBDY) :: KPNLV

REAL(KIND=JPRB),INTENT(IN),   DIMENSION(KDLEN,0:YDDIMV%NFLEVG,KHORIZ)     :: PTF5,PQF5
! the following line should actually be INTENT(IN), but it is so for debugging purposes
REAL(KIND=JPRB),INTENT(IN),DIMENSION(KDLEN,0:YDDIMV%NFLEVG,KHORIZ)     :: PCLWF5,PCIWF5,PCSWF5,PCRWF5,PCGWF5
REAL(KIND=JPRB),INTENT(OUT),  DIMENSION(KDLEN,KDCOUNT,KDPP,KHORIZ) :: PXPP 
REAL(KIND=JPRB),INTENT(IN),   DIMENSION(KDLEN,YDDIMV%NFLEVG,KHORIZ)       :: PGEOPF5
REAL(KIND=JPRB)           ,DIMENSION(KDLEN,0:YDDIMV%NFLEVG,KHORIZ)     :: ZCLWF5,ZCIWF5,ZCSWF5,ZCRWF5,ZCGWF5 ! AJGDB it really does have to be IN now
!REAL(KIND=JPRB),DIMENSION(:), ALLOCATABLE :: ZWKGEOPF5 ! working array for PGEOPF5
REAL(KIND=JPRB)               :: ZHOOK_HANDLE

REAL(KIND=JPRB),DIMENSION(KDLEN,0:YDDIMV%NFLEVG,KHORIZ) :: ZREFL,ZLBDA,ZREFL_MELT_CONV
!REAL(KIND=JPRB),DIMENSION(:), ALLOCATABLE :: ZWKREFL ! working array for ZREFL
REAL(KIND=JPRB) :: ZDTHETA  ! beamwidth
REAL(KIND=JPRB) :: ZINTEXP,ZTEMP1 ! intermediate variable
REAL(KIND=JPRB),DIMENSION(0:YDDIMV%NFLEVG) :: ZTHETA ! angle at each model level 
! (could have more dimensions for parallelization purposes) can be suppressed 
!REAL(KIND=JPRB),DIMENSION(:),ALLOCATABLE :: ZWKTHETA ! working array for ZTHETA
INTEGER(KIND=JPIM) :: JLEN,JCOUNT,JLEV,JPROF,JJ ! loop dummy counters 
!                                      for column, obs, level and working arrays
INTEGER(KIND=JPIM) :: IMIN,IMAX,IBODY ! min and max levels for 
!         vertical interpolation (grosso modo beam vertical extension at column)
!INTEGER(KIND=JPIM) :: ICON ! error code for TRAP

!!! constants
REAL(KIND=JPRB),PARAMETER :: XRHOLW=1000._JPRB ! density of liquid water (kg/m^3)
REAL(KIND=JPRB) :: ZXR=-1.0_JPRB
REAL(KIND=JPRB) :: ZFRAC_WATER
! replace constants below by homogeneisation with yomclmicst used in gpprs0d
!REAL(KIND=JPRB) :: XAR,XBR,XCCR,     XALPHAR,XNUR,XLBEXR,XLBR,XRTMINCLW
!REAL(KIND=JPRB) :: XAI,XBI,          XALPHAI,XNUI,XLBEXI,XLBI,XRTMINCIW
!REAL(KIND=JPRB) :: XAS,XBS,XCCS,XCXS,XALPHAS,XNUS,XLBEXS,XLBS,XRTMINCSW
!REAL(KIND=JPRB) :: XAG,XBG,XCCG,XCXG,XALPHAG,XNUG,XLBEXG,XLBG,XRTMINCGW
! end of hogeneisation
REAL(KIND=JPRB) :: ZEQICE=0.224_JPRB,ZDMELT_FACT,ZEXP

REAL(KIND=JPRB) :: Z_RAE ! Earth's effective radius (4a/3)
REAL(KIND=JPRB),PARAMETER :: ZCOOEF=1. ! width for vertical interpolation

!!!! REMPLISSAGE DES VARIABLES (TEMPORAIRE)
!REAL(KIND=JPRB),PARAMETER :: STALT=150._JPRB
!REAL(KIND=JPRB),PARAMETER :: ANTENHT=29._JPRB
REAL(KIND=JPRB), DIMENSION(KDLEN) :: Z_STALT,Z_ANTENHT ! radar station altitude and antena height
!REAL(KIND=JPRB),PARAMETER :: DISTANCE=30000._JPRB
REAL(KIND=JPRB), DIMENSION(KDLEN,KDCOUNT) :: Z_DISTANCE,Z_ELEVATION ! elevation en degres 
! a convertir
!REAL(KIND=JPRB),PARAMETER :: ELEVATION=1.2_JPRB
!!!! FIN REMPLISSAGE DES VARIABLES (TEMPORAIRE)

!#include "fcgeneralized_gamma.func.h"

IF (LHOOK) CALL DR_HOOK('REFLSIM_2DOP',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG)

!*********************************************************
! 0. Initialization of constants (should be done outside)*
!*********************************************************
Z_RAE=4._JPRB/3._JPRB*RA

ZREFL(:,:,:)=0._JPRB
PXPP(:,:,:,:)=RMDI
ZTHETA(:)=RPI/2._JPRB
! the following line should be removed (debug)
!PCLWF5(:,:)=6.E-3_JPRB
!*       0.1     CHARACTERISTICS OF THE SPECIES
!        ------------------------------
 
!*       0.1.1    Raindrops characteristics
 
!XAR = (RPI/6.0_JPRB)*XRHOLW
!XBR = 3.0_JPRB
 
!XCCR = 1.E7_JPRB    ! N0_r with XCXR = -1, implicitly
 
 
!*       0.1.2    Ice crystal characteristics
 
 
!XAI = 0.82_JPRB      ! Plates
!XBI = 2.5_JPRB       ! Plates 
 
!  Note that XCCI=N_i (a locally predicted value) and XCXI=0.0, implicitly
 
!*       0.1.3    Snowflakes/aggregates characteristics
 
 
!XAS = 0.02_JPRB
!XBS = 1.9_JPRB
  
!XCCS = 5.0_JPRB
!XCXS = 1.0_JPRB
 
!*       0.1.4    Heavily rimed crystals characteristics
 
 
!XAG = 19.6_JPRB  ! Lump graupel case
!XBG = 2.8_JPRB   ! Lump graupel case
 
!XCCG = 5.E5_JPRB
!XCXG = -0.5_JPRB
! XCCG = 4.E4 ! Test of Ziegler (1988)
! XCXG = -1.0 ! Test of Ziegler (1988)
 
!!*       0.2     DIMENSIONAL DISTRIBUTIONS OF THE SPECIES
!         ----------------------------------------
 
!*       0.2.1    Raindrops distribution
 
!XALPHAR = 1.0_JPRB  ! Exponential law
!XNUR    = 1.0_JPRB  ! Exponential law
 
!*       0.2.2    Ice crystal distribution
 
!XALPHAI = 3.0_JPRB  ! Gamma law for the ice crystal volume
!XNUI    = 3.0_JPRB  ! Gamma law with little dispersion
 
!XALPHAS = 1.0_JPRB  ! Exponential law
!XNUS    = 1.0_JPRB  ! Exponential law
 
!XALPHAG = 1.0_JPRB  ! Exponential law
!XNUG    = 1.0_JPRB  ! Exponential law
 
!*       0.2.3    Constants for shape parameter
 
!XLBEXR = 1.0_JPRB/(-1.0_JPRB-XBR)
!XLBR   = ( XAR*XCCR*MOMG(XALPHAR,XNUR,XBR) )**(-XLBEXR)
 
!XLBEXI = 1.0_JPRB/(-XBI)
!XLBI   = ( XAI*MOMG(XALPHAI,XNUI,XBI) )**(-XLBEXI)
 
!XLBEXS = 1.0_JPRB/(XCXS-XBS)
!XLBS   = ( XAS*XCCS*MOMG(XALPHAS,XNUS,XBS) )**(-XLBEXS)
 
!XLBEXG = 1.0_JPRB/(XCXG-XBG)
!XLBG   = ( XAG*XCCG*MOMG(XALPHAG,XNUG,XBG))**(-XLBEXG)
 
!*       0.2.4    Minimal values allowed for the mixing ratios
 
!ALLOCATE( XRTMIN(6) )
 
!XRTMIN(1) = 1.0E-20
!XRTMIN(2) = 1.0E-20
!XRTMINCLW = 1.0E-10_JPRB
!XRTMINCIW = 1.0E-10_JPRB
!XRTMINCSW = 1.0E-10_JPRB
!XRTMINCGW = 1.0E-10_JPRB

!**********************************************************************
! 1. Compute reflectivities on each model vertical level (0D operator)*
!**********************************************************************
! we can think of restricting computations to those actually needed.
! 1.1. Rain
! ajout eric wattrelot
!WHERE (PQF5(:,:,:)<=0.9_JPRB) 
!PCRWF5(:,:,:)=PCRWF5(:,:,:)/(1.0_JPRB-PQF5(:,:,:))*1.2_JPRB
!ENDWHERE
ZCRWF5=PCRWF5
DO JPROF=1,KHORIZ
   DO JLEN=1,KLEN
     DO JLEV=1,NFLEVG
     IF (PQF5(JLEN,JLEV,JPROF)<=0.9_JPRB) THEN
     ZCRWF5(JLEN,JLEV,JPROF)=PCRWF5(JLEN,JLEV,JPROF)/(1.0_JPRB-PQF5(JLEN,JLEV,JPROF))*1.2_JPRB
     ENDIF
     ENDDO
   ENDDO 
ENDDO
!WHERE(PCLWF5(:,:) > XRTMINCLW)
!   ZLBDA(:,:) = XLBR*( PCLWF5(:,:) )**XLBEXR
!   WHERE (ZLBDA(:,:) > 1.0E120_JPRB) 
!     WRITE(NULOUT,*)'ZLBDA, PCLWF5 et XLBR valent respectivement',&
!     &    ZLBDA(:,:),PCLWF5(:,:),XLBR
!   ENDWHERE
!   WHERE (ZLBDA(:,:) < 1.0E120_JPRB)
!     ZREFL(:,:) = XCCR*(ZLBDA(:,:)**(ZXR-6.0_JPRB))*MOMG(XALPHAR,XNUR,6.0_JPRB)
!   ENDWHERE
!ENDWHERE
!WHERE (ZLBDA(:,:) > 1.0E120_JPRB)
!   WRITE(NULOUT,*)'ZLBDA, PCLWF5 et XLBR valent respectivement', &
!   &    ZLBDA(:,:),PCLWF5(:,:),XLBR
!ENDWHERE
DO JPROF=1,KHORIZ
  DO JLEN=1,KLEN
    DO JLEV=1,NFLEVG
      IF (ZCRWF5(JLEN,JLEV,JPROF) > RXRTMIN(3)) THEN
      ZLBDA(JLEN,JLEV,JPROF) = RXLBR*( ZCRWF5(JLEN,JLEV,JPROF) )**RXLBEXR
        IF (ZLBDA(JLEN,JLEV,JPROF) < 1.0E120_JPRB) THEN
     ZREFL(JLEN,JLEV,JPROF) = RXCCR*(ZLBDA(JLEN,JLEV,JPROF)**(ZXR-6.0_JPRB))&
    &  *RMOMG_RXALPHAR_RXNUR_6
!        IF (JLEN==1) WRITE(NULOUT,*)"XLBR=",XLBR,"ZREFL=",ZREFL(JLEN,JLEV)&
!&     ,"MOMG=",MOMG(XALPHAR,XNUR,6.0_JPRB),"JLEV corresp=",JLEV &
!&     ,"et PCRWF5=",PCRWF5(JLEN,JLEV)
!      ELSE
!         WRITE(NULOUT,*)'ZLBDA, PCRWF5 et XLBR valent respectivement',&
!        &    ZLBDA(JLEN,JLEV),PCRWF5(JLEN,JLEV),XLBR
        ENDIF
      ENDIF
    ENDDO
  ENDDO
ENDDO 
! 1.2. Pristine ice (problematic because of PCIT)
ZCIWF5=PCIWF5
DO JPROF=1,KHORIZ
DO JLEN=1,KLEN
  DO JLEV=1,NFLEVG
   IF (PQF5(JLEN,JLEV,JPROF)<=0.9_JPRB) THEN
   ZCIWF5(JLEN,JLEV,JPROF)=PCIWF5(JLEN,JLEV,JPROF)/(1.0_JPRB-PQF5(JLEN,JLEV,JPROF))*1.2_JPRB
   ENDIF
  ENDDO
ENDDO
ENDDO
ZDMELT_FACT = ( (6.0_JPRB*RXAI)/(RPI*XRHOLW) )**2
ZEXP = 2.0_JPRB*RXBI
DO JPROF=1,KHORIZ
DO JLEN=1,KLEN
  DO JLEV=1,NFLEVG
    IF (ZCIWF5(JLEN,JLEV,JPROF) > RXRTMIN(4)) THEN
        ! CIT=800 m^(-3) (arbitrary value chosen because prognostic CIT not available)
       ZLBDA(JLEN,JLEV,JPROF) = RXLBI*( ZCIWF5(JLEN,JLEV,JPROF) / 800.0_JPRB )**RXLBEXI
       IF (ZLBDA(JLEN,JLEV,JPROF) < 1.0E120_JPRB) THEN
          ZREFL(JLEN,JLEV,JPROF) = ZREFL(JLEN,JLEV,JPROF)+ZEQICE*ZDMELT_FACT      &
        &    *800.0_JPRB*(ZLBDA(JLEN,JLEV,JPROF)**(-ZEXP))*RMOMG_RXALPHAI_RXNUI_ZEXP
       ENDIF
    ENDIF
  ENDDO
ENDDO
ENDDO

!!$WHERE(PCIWF5(:,:) > XRTMINCIW)
!!$   ZDMELT_FACT = ( XBI/3.0 )*( (6.0*XAI)/(RPI*XRHOLW) )**(7.0/3.0)
!!$   ZEXP = 7.0*XBI/3.0-1.0
!!$   ZLBDA(:,:) = XLBI*( PCLWF5(:,:)/PCIT(:,:) )**XLBEXI
!!$   ZREFL(:,:) = ZREFL(:,:)+ZEQICE*ZDMELT_FACT                 &
!!$      &  *PCIT(:,:)*(ZLBDA(:,:)**(-ZEXP))*MOMG(XALPHAI,XNUI,ZEXP)
!!$END WHERE

! 1.3. Snow ! ajout eric wattrelot pour rapports de melange
!WHERE (PQF5(:,:,:)<=0.9_JPRB) 
!PCSWF5(:,:,:)=PCSWF5(:,:,:)/(1.0_JPRB-PQF5(:,:,:))*1.2_JPRB
!ENDWHERE
ZCSWF5=PCSWF5
DO JPROF=1,KHORIZ
  DO JLEN=1,KLEN
    DO JLEV=1,NFLEVG
        IF (PQF5(JLEN,JLEV,JPROF)<=0.9_JPRB) THEN
        ZCSWF5(JLEN,JLEV,JPROF)=PCSWF5(JLEN,JLEV,JPROF)/(1.0_JPRB-PQF5(JLEN,JLEV,JPROF))*1.2_JPRB
        ENDIF
    ENDDO
  ENDDO
ENDDO
!ZDMELT_FACT = ( XBS/3.0_JPRB )*( (6.0_JPRB*XAS)/(RPI*XRHOLW) )**(7.0_JPRB/3.0_JPRB)
!ZEXP = 7.0_JPRB*XBS/3.0_JPRB-1.0_JPRB

ZDMELT_FACT = ( (6.0_JPRB*RXAS)/(RPI*XRHOLW) )**2
ZEXP = 2.0_JPRB*RXBS

!WHERE(PCSWF5(:,:) > XRTMINCSW)
!   ZLBDA(:,:) = XLBS*( PCSWF5(:,:) )**XLBEXS
!   WHERE (ZLBDA(:,:) > 1.0E120_JPRB) 
!     WRITE(NULOUT,*)'ZLBDA, PCSWF5 et XCCS valent respectivement',&
!     &    ZLBDA(:,:),PCSWF5(:,:),XCCS
!   ENDWHERE 
!    WHERE (ZLBDA(:,:) <= 1.0E120_JPRB)
!    ZREFL(:,:) = ZREFL(:,:)+ZEQICE*ZDMELT_FACT                &
!    &    *XCCS*(ZLBDA(:,:)**(XCXS-ZEXP))*MOMG(XALPHAS,XNUS,ZEXP)
!    ENDWHERE
!ENDWHERE
!WHERE (ZLBDA(:,:) > 1.0E120_JPRB)
!  WRITE(NULOUT,*)'ZLBDA, PCSWF5 et XCCS valent respectivement',&
!   &    ZLBDA(:,:),PCSWF5(:,:),XCCS
!ENDWHERE
DO JPROF=1,KHORIZ
  DO JLEN=1,KLEN
    DO JLEV=1,NFLEVG
      IF (ZCSWF5(JLEN,JLEV,JPROF) > RXRTMIN(5)) THEN
       ZLBDA(JLEN,JLEV,JPROF) = RXLBS*( ZCSWF5(JLEN,JLEV,JPROF) )**RXLBEXS
         IF (ZLBDA(JLEN,JLEV,JPROF) < 1.0E120_JPRB) THEN
          ZREFL(JLEN,JLEV,JPROF) = ZREFL(JLEN,JLEV,JPROF)+ZEQICE*ZDMELT_FACT      &
        &    *RXCCS*(ZLBDA(JLEN,JLEV,JPROF)**(RXCXS-ZEXP))*RMOMG_RXALPHAS_RXNUS_ZEXP
!        IF (JLEN==1) WRITE(NULOUT,*)"pour la neige ZREFL=",ZREFL(JLEN,JLEV)&
!&      ,"MOMG=",MOMG(XALPHAS,XNUS,ZEXP),"JLEV corresp=",JLEV &
!&      ,"PCSWF5=",PCSWF5(JLEN,JLEV)
!       ELSE
!         WRITE(NULOUT,*)'ZLBDA, PCSWF5 et XLBS valent respectivement',&
!      &  ZLBDA(JLEN,JLEV),PCSWF5(JLEN,JLEV),XLBS
         ENDIF
      ENDIF
    ENDDO
  ENDDO
ENDDO
  
! 1.4. Graupel
!WHERE (PQF5(:,:,:)<=0.9_JPRB) 
!PCGWF5(:,:,:)=PCGWF5(:,:,:)/(1.0_JPRB-PQF5(:,:,:))*1.2_JPRB
!ENDWHERE
ZCGWF5=PCGWF5
DO JPROF=1,KHORIZ
   DO JLEN=1,KLEN
     DO JLEV=1,NFLEVG
     IF (PQF5(JLEN,JLEV,JPROF)<=0.9_JPRB) THEN
     ZCGWF5(JLEN,JLEV,JPROF)=PCGWF5(JLEN,JLEV,JPROF)/(1.0_JPRB-PQF5(JLEN,JLEV,JPROF))*1.2_JPRB
     ENDIF
     ENDDO
   ENDDO
ENDDO
ZFRAC_WATER = 0.14 ! (only where PT(:,:) > RTT)
!ZDMELT_FACT = ( XBG/3.0_JPRB )*( (6.0_JPRB*XAG)/(RPI*XRHOLW) )**(7.0_JPRB/3.0_JPRB)
! new computation (Smith, 1984)
ZDMELT_FACT = ( (6.0_JPRB*RXAG)/(RPI*XRHOLW) )**2
ZEXP = 2.0_JPRB*RXBG
!WHERE( PTF5(:,:,:) > RTT )
!   ZREFL_MELT_CONV(:,:,:) = ((1.0-ZFRAC_WATER)*ZEQICE+ZFRAC_WATER)*ZDMELT_FACT
!ELSEWHERE
!   ZREFL_MELT_CONV(:,:,:) = ZEQICE*ZDMELT_FACT
!ENDWHERE
DO JPROF=1,KHORIZ
   DO JLEN=1,KLEN
      DO JLEV=1,NFLEVG 
      IF (PTF5(JLEN,JLEV,JPROF) > RTT ) THEN
      ! permittivity of pure water (if ZFRAC_WATER=1 -> same Z as for rain)
         ZREFL_MELT_CONV(JLEN,JLEV,JPROF) = ZDMELT_FACT/ &
              &((1.0_JPRB-ZFRAC_WATER)*.92_JPRB+ZFRAC_WATER)**2
!      ZREFL_MELT_CONV(JLEN,JLEV,JPROF) = ((1.0-ZFRAC_WATER)*ZEQICE+ZFRAC_WATER)*ZDMELT_FACT 
      ELSE
      ! permittivity of pure ice   (ZFRAC_WATER=0)
      ZREFL_MELT_CONV(JLEN,JLEV,JPROF) = ZEQICE*ZDMELT_FACT
      ENDIF
      ENDDO
   ENDDO
ENDDO
!ZEXP = 7.0_JPRB*XBG/3.0_JPRB-1.0_JPRB
!WHERE(PCGWF5(:,:) > XRTMINCGW)
!   ZLBDA(:,:) = XLBG*( PCGWF5(:,:) )**XLBEXG
!   ZREFL(:,:) = ZREFL(:,:)+ZREFL_MELT_CONV(:,:) &
!   &     *XCCG*(ZLBDA(:,:)**(XCXG-ZEXP))*MOMG(XALPHAG,XNUG,ZEXP)
!ENDWHERE
DO JPROF=1,KHORIZ
  DO JLEN=1,KLEN
    DO JLEV=1,NFLEVG
      IF (ZCGWF5(JLEN,JLEV,JPROF) > RXRTMIN(6)) THEN 
     ZLBDA(JLEN,JLEV,JPROF) = RXLBG*( ZCGWF5(JLEN,JLEV,JPROF) )**RXLBEXG
        IF (ZLBDA(JLEN,JLEV,JPROF) < 1.0E120_JPRB) THEN
          ZREFL(JLEN,JLEV,JPROF) = ZREFL(JLEN,JLEV,JPROF)+ZREFL_MELT_CONV(JLEN,JLEV,JPROF) &
        &     *RXCCG*(ZLBDA(JLEN,JLEV,JPROF)**(RXCXG-ZEXP))*RMOMG_RXALPHAG_RXNUG_ZEXP
!         if (JLEN==1) WRITE(NULOUT,*)'refl calculee pour graupel, ZLBDA, PCGWF5 &
!        &  et XLBG valent respectivement',&
!        &    ZLBDA(JLEN,JLEV,JPROF),PCGWF5(JLEN,JLEV,JPROF),XLBG
        ELSE 
!        WRITE(NULOUT,*)'ZLBDA, PCGWF5 et XLBG valent respectivement',&
!        &    ZLBDA(JLEN,JLEV,JPROF),PCGWF5(JLEN,JLEV,JPROF),XLBG
        ENDIF
      ENDIF 
   ENDDO
  ENDDO
ENDDO 

! 1.5. Unit conversion
!ZREFL(:,:) = 10.0*LOG10( 1.E18_JPRB*ZREFL(:,:) ) ! Z_e in dBZ


!*******************************************************
! 2. Weight reflectivities over the vertical (Gaussian)*
!*******************************************************
!2.1 
WRITE(NULOUT,*) SHAPE(SATBODY%DATA),SHAPE(SATHDR%DATA)
DO JPROF=1,KHORIZ
DO JLEN=1,KLEN ! loop over model columns of observations
   DO JCOUNT=1,KCOUNT(JLEN) ! loop over each observation data
      Z_STALT(JLEN)=SATHDR%DATA(JLEN,SATHDR%STALT_AT_RADAR_STATION)
      Z_ANTENHT(JLEN)=SATHDR%DATA(JLEN,SATHDR%ANTENHT_AT_RADAR_STATION)
      IBODY = ROBODY%MLNKH2B(JLEN)+ KPNLV(JLEN,JCOUNT) -1
      Z_DISTANCE(JLEN, JCOUNT)=SATBODY%DATA(IBODY,SATBODY%DISTANCE_AT_RADAR_BODY) 
      Z_ELEVATION(JLEN,JCOUNT)=SATBODY%DATA(IBODY,SATBODY%ELEVATION_AT_RADAR_BODY)
!      write(NULOUT,*) 'cette elevation vaut',JLEN,JCOUNT,Z_ELEVATION(JLEN,JCOUNT)
!       DISTANCE(JLEN, JCOUNT)=ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY)
      IMIN=1
      IMAX=1
      ZDTHETA=0.8_JPRB ! en degres a convertir directly from ODB (BEAMWIDTH)
      DO JLEV=1,NFLEVG
! ajout de la conversion si refl non nulle
!         IF (ZREFL(JLEN,JLEV) > 0) ZREFL(JLEN,JLEV)=10.0*LOG10( 1.E18_JPRB*ZREFL(JLEN,JLEV) ) ! Z_e in dBZ
         IF (Z_DISTANCE(JLEN,JCOUNT) > 0.) THEN
                IF ((((PGEOPF5(JLEN,JLEV,1)/RG-Z_STALT(JLEN)-Z_ANTENHT(JLEN)+Z_RAE)**2&
     &-Z_DISTANCE(JLEN,JCOUNT)**2-Z_RAE**2)/2._JPRB/Z_DISTANCE(JLEN,JCOUNT)/Z_RAE)&
&              < 1._JPRB) THEN

         ZTHETA(JLEV)=&
&           ASIN(((PGEOPF5(JLEN,JLEV,1)/RG-Z_STALT(JLEN)-Z_ANTENHT(JLEN)+Z_RAE)**2&
         &-Z_DISTANCE(JLEN,JCOUNT)**2-Z_RAE**2)/2/Z_DISTANCE(JLEN,JCOUNT)/Z_RAE) &
             & -Z_ELEVATION(JLEN,JCOUNT)/RDEGREES ! directly from ODB
                ELSE
! Level outside the beamwidth for reflectivities simulation. Angle > 1. ---> CYCLE
!               WRITE(NULOUT,*)"--------Level outside the beamwidth for&
!& reflectivities simulation:",JLEV
               CYCLE
                ENDIF
         ELSE
           ZTHETA(JLEV) = 0.
         ENDIF

         IF((ZTHETA(JLEV)*RDEGREES) >= .5_JPRB*ZCOOEF*ZDTHETA) IMIN=JLEV
         IF((ZTHETA(JLEV)*RDEGREES) >= (-0.5_JPRB)*ZCOOEF*ZDTHETA) IMAX=JLEV
!     WRITE(NULOUT,*)'IMIN et IMAX et ZTHETA et DISTANCE dans reflsim valent',IMIN,IMAX,ZTHETA(JLEV)+ &
!    & Z_ELEVATION(JLEN,JCOUNT)/RDEGREES,Z_DISTANCE(JLEN,JCOUNT)
      ENDDO
!     IF (JLEN==1) THEN 
!                   WRITE(NULOUT,*)'IMIN et IMAX et ZTHETA et DISTANCE dans reflsim valent',IMIN,IMAX, &
!                    & Z_ELEVATION(1,JCOUNT)/RDEGREES,Z_DISTANCE(1,JCOUNT)
!                   WRITE(NULOUT,*)'LAT, LON de l obs correspondante',ROBHDR%DATA(1,ROBHDR%LAT_AT_HDR)*RDEGREES,ROBHDR%DATA(1,ROBHDR%LON_AT_HDR)*RDEGREES
!                   WRITE(NULOUT,*)'IBODY=',IBODY,ROBODY%MLNKH2B(1)+(JCOUNT-1)
!     END IF
! next 2 lines to be removed
!IMIN=5
!IMAX=10
! we have to reshape arrays because of intrinsic TRAP - perhaps there exists a better method
      IF (IMIN < IMAX) THEN 
!      ALLOCATE(ZWKGEOPF5(IMIN:IMAX),ZWKREFL(IMIN:IMAX),ZWKTHETA(IMIN:IMAX))
!      DO JI=IMIN,IMAX
!         ZWKGEOPF5(JI)=PGEOPF5(JLEN,IMAX+IMIN-JI,1)
!          ZWKGEOPF5(JI)=PGEOPF5(JLEN,JI)
!         ZWKREFL(JI)=ZREFL(JLEN,IMAX+IMIN-JI,JPROF)
!          ZWKREFL(JI)=ZREFL(JLEN,JI)
!         ZWKTHETA(JI)=ZTHETA(IMAX+IMIN-JI)
!          ZWKTHETA(JI)=ZTHETA(JI)
!      ENDDO

!      CALL DTRAP(ZWKGEOPF5(:)/RG,ZWKREFL(:)* &
!         &  EXP(-8._JPRB*LOG(2._JPRB)*(ZWKTHETA(:)/ZDTHETA*RDEGREES)**2),&
!         &  IMAX-IMIN+1,PXPP(JLEN,JCOUNT,1),ICON)
!**********
! use new function from module YOMINTGT 
!*
!       PXPP(JLEN,JCOUNT,1,JPROF) = fcintgt(ZWKGEOPF5(:)/RG,ZWKREFL(:)* &
!          &  EXP(-8._JPRB*LOG(2._JPRB)*(ZWKTHETA(:)/ZDTHETA*RDEGREES)**2),&
!          &  IMAX-IMIN+1)
!        PXPP(JLEN,JCOUNT,1,JPROF) = fcintgt(ZWKGEOPF5(:)/RG,ZWKREFL(:)* &
!          &  EXP(-8._JPRB*LOG(2._JPRB)*(ZWKTHETA(:)/ZDTHETA*RDEGREES)**2))
        ZTEMP1 = 0.0_JPRB
        ZINTEXP = 0.0_JPRB

        DO JJ = IMIN, IMAX-1
          ZTEMP1 = ZTEMP1 &
           &  + (PGEOPF5(JLEN,JJ+1,1)-PGEOPF5(JLEN,JJ,1))/RG &
           &  * (ZREFL(JLEN,JJ+1,JPROF)*EXP(-8._JPRB*LOG(2._JPRB)*(ZTHETA(JJ+1) &
           &  / ZDTHETA*RDEGREES)**2)  &
           &  + ZREFL(JLEN,JJ,JPROF)*EXP(-8._JPRB*LOG(2._JPRB)*(ZTHETA(JJ) &
           &  / ZDTHETA*RDEGREES)**2))

          ZINTEXP = ZINTEXP &
           &  + (PGEOPF5(JLEN,JJ+1,1)-PGEOPF5(JLEN,JJ,1))/RG &
           &  * (EXP(-8._JPRB*LOG(2._JPRB)*(ZTHETA(JJ+1) &
           &  / ZDTHETA*RDEGREES)**2)  &
           &  + EXP(-8._JPRB*LOG(2._JPRB)*(ZTHETA(JJ) &
           &  / ZDTHETA*RDEGREES)**2))
        ENDDO
!*
!      IF(ICON/=0) THEN
!         WRITE(NULOUT,*)"ERROR IN TRAP (MODULE REFLSIM.F90) 1"
!         print*,"N, theta, jlen, ILEN, jcount",IMAX-IMIN+1,ZDTHETA,jlen,KLEN,jcount
!          WRITE(NULOUT,*)"N, theta, jlen, ILEN, jcount",IMAX-IMIN+1,ZDTHETA,jlen,KLEN,jcount
!         print*,"GEOP",ZWKGEOPF5(IMIN:IMAX)/RG
!          WRITE(NULOUT,*)"GEOP",ZWKGEOPF5(IMIN:IMAX)/RG
!         WRITE(NULOUT,*)"REFL",ZWKREFL(IMIN:IMAX)* &
!            &  EXP(-8._JPRB*LOG(2._JPRB)*(ZWKTHETA(IMIN:IMAX)/ZDTHETA*RDEGREES)**2)
!         WRITE(NULOUT,*)"THET",EXP(-8._JPRB*LOG(2._JPRB)*(ZWKTHETA(IMIN:IMAX)/ZDTHETA*RDEGREES)**2)
!      END IF
!      CALL DTRAP(ZWKGEOPF5(:)/RG,                       &
!        &   EXP(-8._JPRB*LOG(2._JPRB)*(ZWKTHETA(:)/ZDTHETA*RDEGREES)**2),&
!        &   IMAX-IMIN+1,ZINTEXP            ,ICON) 
! there are more efficient methods to integrate this, but we want to 
! keep consistency
!      IF(ICON/=0) PRINT*,"ERROR IN TRAP (MODULE REFLSIM.F90) 2"
!************
! use new function from module YOMINTGT
!*
! change of function
!            ZINTEXP = fcintgt(ZWKGEOPF5(:)/RG,                       &
!               &   EXP(-8._JPRB*LOG(2._JPRB)*(ZWKTHETA(:)/ZDTHETA*RDEGREES)**2),&
!               &   IMAX-IMIN+1)
!             ZINTEXP = fcintgt(ZWKGEOPF5(:)/RG,                       &
!                &   EXP(-8._JPRB*LOG(2._JPRB)*(ZWKTHETA(:)/ZDTHETA*RDEGREES)**2))       
               
!*
!************
!      DEALLOCATE(ZWKGEOPF5,ZWKREFL,ZWKTHETA)
!      PXPP(JLEN,JCOUNT,1,JPROF)=PXPP(JLEN,JCOUNT,1,JPROF)/ZINTEXP
       PXPP(JLEN,JCOUNT,1,JPROF)=ZTEMP1/ZINTEXP
! conversion des unites des reflectivites si sup a 1 mm6/m2
!         IF (PXPP(JLEN,JCOUNT,1,JPROF)>=1.E-18_JPRB) THEN 
          IF (PXPP(JLEN,JCOUNT,1,JPROF) > 0._JPRB) THEN
              PXPP(JLEN,JCOUNT,1,JPROF)=10.0*LOG10( 1.E18_JPRB*PXPP(JLEN,JCOUNT,1,JPROF))
            IF (PXPP(JLEN,JCOUNT,1,JPROF)>=2) THEN
!              WRITE(NULOUT,*)"REFL a la fin vaut",JLEN,JCOUNT,PXPP(JLEN,JCOUNT,1,JPROF)
!              WRITE(NULOUT,*)"IMIN, REFL DE IMIN,IMAX ET REFL DE IMAX= puis pclw",IMIN,ZREFL(JLEN,IMIN,1),IMAX,& 
!&             ZREFL(JLEN,IMAX,1),PCRWF5(JLEN,IMIN,1),PCRWF5(JLEN,IMAX,1)
            ENDIF
         ELSE 
!take into account negative reflectivity now but no impossible value...
!         PXPP(JLEN,JCOUNT,1,JPROF)=0._JPRB ! refl nulle si negative
          PXPP(JLEN,JCOUNT,1,JPROF)=-120._JPRB ! absence d hydrometeores refl marquee par du bruit 
         ENDIF      
      ENDIF ! end condition on imin,imax else refl egal a rmdi
   ENDDO
ENDDO
ENDDO
!WRITE(NULOUT,*)"altitude du radar et hauteur de l'antenne",Z_STALT(1), Z_ANTENHT(1) 

! other method: interpolation of Z on the column and analytic integration of Z*exp(...).

!PXPP(:,:,:)=0_JPRB

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('REFLSIM_2DOP',1,ZHOOK_HANDLE)


END SUBROUTINE  REFLSIM_2DOP
