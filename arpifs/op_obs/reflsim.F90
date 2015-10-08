SUBROUTINE REFLSIM(YDDIMV,ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, &
                 & KDLEN,KDBDY,KLEN,KDCOUNT,KCOUNT,KPNLV,PTF5,PQF5,PCLWF5,&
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
USE YOMANCS  , ONLY : RMDI, RDEGREES ! 180/PI
USE YOMCLMICST,ONLY : MOMG
USE ODB_INTERFACE, ONLY: AVIEW
!USE YOMLUN   , ONLY : NULOUT
IMPLICIT NONE

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
TYPE(AVIEW), INTENT(INOUT)    :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
INTEGER(KIND=JPIM),INTENT(IN) :: KDLEN,KDBDY,KLEN,KDCOUNT
INTEGER(KIND=JPIM),INTENT(IN) :: KDPP
INTEGER(KIND=JPIM),INTENT(IN),DIMENSION(KLEN) :: KCOUNT
INTEGER(KIND=JPIM),INTENT(IN),DIMENSION(KDLEN,KDBDY) :: KPNLV

REAL(KIND=JPRB),INTENT(IN),   DIMENSION(KDLEN,0:YDDIMV%NFLEVG)     :: PTF5,PQF5
! the following line should actually be INTENT(IN), but it is so for debugging purposes
REAL(KIND=JPRB),INTENT(IN),DIMENSION(KDLEN,0:YDDIMV%NFLEVG)     :: PCLWF5,PCIWF5,&
                                                         &PCSWF5,PCRWF5,PCGWF5
REAL(KIND=JPRB),INTENT(OUT),  DIMENSION(KDLEN,KDCOUNT,KDPP) :: PXPP 
REAL(KIND=JPRB),INTENT(IN),   DIMENSION(KDLEN,YDDIMV%NFLEVG)       :: PGEOPF5
REAL(KIND=JPRB), EXTERNAL :: FCINTGTRAP
REAL(KIND=JPRB),DIMENSION(KDLEN,0:YDDIMV%NFLEVG):: ZCSWF5,ZCRWF5,ZCGWF5
REAL(KIND=JPRB),DIMENSION(:), ALLOCATABLE :: ZWKGEOPF5 ! working array for PGEOPF5
REAL(KIND=JPRB)               :: ZHOOK_HANDLE

REAL(KIND=JPRB),DIMENSION(KDLEN,0:YDDIMV%NFLEVG) :: ZREFL,ZLBDA,ZREFL_MELT_CONV
REAL(KIND=JPRB),DIMENSION(:), ALLOCATABLE :: ZWKREFL ! working array for ZREFL
REAL(KIND=JPRB) :: ZDTHETA ! beamwidth
REAL(KIND=JPRB) :: ZINTEXP ! intermediate variable
REAL(KIND=JPRB),DIMENSION(0:YDDIMV%NFLEVG) :: ZTHETA ! angle at each model level 
!(could have more dimensions for parallelization purposes) can be suppressed 
REAL(KIND=JPRB),DIMENSION(:),ALLOCATABLE :: ZWKTHETA ! working array for ZTHETA
INTEGER(KIND=JPIM) :: JLEN,JCOUNT,JLEV,JI ! loop dummy counters for column, 
!obs, level and working arrays
INTEGER(KIND=JPIM) :: ILEVTOP  ! maximum model vertical level for reflectivities
INTEGER(KIND=JPIM) :: IMIN,IMAX,IBODY ! min and max levels for vertical
! interpolation (grosso modo beam vertical extension at column)
!INTEGER(KIND=JPIM) :: ICON ! error code for TRAP

!!! constants
REAL(KIND=JPRB),PARAMETER :: XRHOLW=1000._JPRB ! density of liquid water (kg/m^3)
REAL(KIND=JPRB) :: ZCXR=-1.0_JPRB
REAL(KIND=JPRB) :: ZFRAC_WATER
REAL(KIND=JPRB) :: Z_XAR,Z_XBR,Z_XCCR,     Z_XALPHAR,Z_XNUR,Z_XLBEXR,Z_XLBR,Z_XRTMINCLW
REAL(KIND=JPRB) :: Z_XAI,Z_XBI,          Z_XALPHAI,Z_XNUI,Z_XLBEXI,Z_XLBI,Z_XRTMINCIW
REAL(KIND=JPRB) :: Z_XAS,Z_XBS,Z_XCCS,Z_XCXS,Z_XALPHAS,Z_XNUS,Z_XLBEXS,Z_XLBS,Z_XRTMINCSW
REAL(KIND=JPRB) :: Z_XAG,Z_XBG,Z_XCCG,Z_XCXG,Z_XALPHAG,Z_XNUG,Z_XLBEXG,Z_XLBG,Z_XRTMINCGW
REAL(KIND=JPRB) :: ZEQICE=0.224_JPRB,ZDMELT_FACT,ZEXP

REAL(KIND=JPRB) :: Z_RAE ! Earth's effective radius (4a/3)
REAL(KIND=JPRB),PARAMETER :: ZCOEF=1. ! width for vertical interpolation

!!!! REMPLISSAGE DES VARIABLES (TEMPORAIRE)
!REAL(KIND=JPRB),PARAMETER :: STALT=150._JPRB
!REAL(KIND=JPRB),PARAMETER :: ANTENHT=29._JPRB
REAL(KIND=JPRB), DIMENSION(KDLEN) :: Z_STALT,Z_ANTENHT ! radar station altitude 
!and antena height
!REAL(KIND=JPRB),PARAMETER :: DISTANCE=30000._JPRB
REAL(KIND=JPRB), DIMENSION(KDLEN,KDCOUNT) :: Z_DISTANCE,Z_ELEVATION ! elevation 
!en degres 
! a convertir
!REAL(KIND=JPRB),PARAMETER :: ELEVATION=1.2_JPRB
!!!! FIN REMPLISSAGE DES VARIABLES (TEMPORAIRE)


IF (LHOOK) CALL DR_HOOK('REFLSIM',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG)

!*********************************************************
! 0. Initialization of constants (should be done outside)*
!*********************************************************
Z_RAE=4._JPRB/3._JPRB*RA

ZREFL(:,:)=0._JPRB
PXPP(:,:,:)=RMDI
ILEVTOP = 15
ZTHETA(:) = RPI/2._JPRB

!*       0.1     CHARACTERISTICS OF THE SPECIES
!        ------------------------------


!*       0.1.1    Raindrops characteristics

Z_XAR = (RPI/6.0_JPRB)*XRHOLW
Z_XBR = 3.0_JPRB

Z_XCCR = 1.E7_JPRB    ! N0_r with XCXR = -1, implicitly


!*       0.1.2    Ice crystal characteristics


Z_XAI = 0.82_JPRB      ! Plates
Z_XBI = 2.5_JPRB       ! Plates 

!  Note that XCCI=N_i (a locally predicted value) and XCXI=0.0, implicitly

!*       0.1.3    Snowflakes/aggregates characteristics


Z_XAS = 0.02_JPRB
Z_XBS = 1.9_JPRB

Z_XCCS = 5.0_JPRB
Z_XCXS = 1.0_JPRB

!*       0.1.4    Heavily rimed crystals characteristics


Z_XAG = 19.6_JPRB  ! Lump graupel case
Z_XBG = 2.8_JPRB   ! Lump graupel case

Z_XCCG = 5.E5_JPRB
Z_XCXG = -0.5_JPRB
! XCCG = 4.E4 ! Test of Ziegler (1988)
! XCXG = -1.0 ! Test of Ziegler (1988)

!!*       0.2     DIMENSIONAL DISTRIBUTIONS OF THE SPECIES
!         ----------------------------------------

!*       0.2.1    Raindrops distribution

Z_XALPHAR = 1.0_JPRB  ! Exponential law
Z_XNUR    = 1.0_JPRB  ! Exponential law

!*       0.2.2    Ice crystal distribution

Z_XALPHAI = 3.0_JPRB  ! Gamma law for the ice crystal volume
Z_XNUI    = 3.0_JPRB  ! Gamma law with little dispersion

Z_XALPHAS = 1.0_JPRB  ! Exponential law
Z_XNUS    = 1.0_JPRB  ! Exponential law

Z_XALPHAG = 1.0_JPRB  ! Exponential law
Z_XNUG    = 1.0_JPRB  ! Exponential law

!*       0.2.3    Constants for shape parameter

Z_XLBEXR = 1.0_JPRB/(-1.0_JPRB-Z_XBR)
Z_XLBR   = ( Z_XAR*Z_XCCR*MOMG(Z_XALPHAR,Z_XNUR,Z_XBR) )**(-Z_XLBEXR)

Z_XLBEXI = 1.0_JPRB/(-Z_XBI)
Z_XLBI   = ( Z_XAI*MOMG(Z_XALPHAI,Z_XNUI,Z_XBI) )**(-Z_XLBEXI)

Z_XLBEXS = 1.0_JPRB/(Z_XCXS-Z_XBS)
Z_XLBS   = ( Z_XAS*Z_XCCS*MOMG(Z_XALPHAS,Z_XNUS,Z_XBS) )**(-Z_XLBEXS)

Z_XLBEXG = 1.0_JPRB/(Z_XCXG-Z_XBG)
Z_XLBG   = ( Z_XAG*Z_XCCG*MOMG(Z_XALPHAG,Z_XNUG,Z_XBG))**(-Z_XLBEXG)

!*       0.2.4    Minimal values allowed for the mixing ratios

!ALLOCATE( XRTMIN(6) )

!XRTMIN(1) = 1.0E-20
!XRTMIN(2) = 1.0E-20
Z_XRTMINCLW = 1.0E-10_JPRB
Z_XRTMINCIW = 1.0E-10_JPRB
Z_XRTMINCSW = 1.0E-10_JPRB
Z_XRTMINCGW = 1.0E-10_JPRB

!**********************************************************************
! 1. Compute reflectivities on each model vertical level (0D operator)*
!**********************************************************************
! we can think of restricting computations to those actually needed.
! 1.1. Rain
ZCRWF5=PCRWF5
DO JLEN=1,KLEN
   DO JLEV=1,NFLEVG
     IF (PQF5(JLEN,JLEV)<=0.9_JPRB) THEN
     ZCRWF5(JLEN,JLEV)=PCRWF5(JLEN,JLEV)/(1.0_JPRB-PQF5(JLEN,JLEV))*1.2_JPRB
     ENDIF
   ENDDO
ENDDO
DO JLEN=1,KLEN
  DO JLEV=1,NFLEVG
    IF (ZCRWF5(JLEN,JLEV) > Z_XRTMINCLW) THEN
      ZLBDA(JLEN,JLEV) = Z_XLBR*( ZCRWF5(JLEN,JLEV) )**Z_XLBEXR
      IF (ZLBDA(JLEN,JLEV) < 1.0E120_JPRB) THEN
     ZREFL(JLEN,JLEV) = Z_XCCR*(ZLBDA(JLEN,JLEV)**(ZCXR-6.0_JPRB))*MOMG(Z_XALPHAR &
    &  ,Z_XNUR,6.0_JPRB)
      ENDIF
    ENDIF
  ENDDO
ENDDO
! 1.2. Pristine ice (problematic because of PCIT)
!!$WHERE(PCIWF5(:,:) > Z_XRTMINCIW)
!!$   ZDMELT_FACT = ( Z_XBI/3.0 )*( (6.0*Z_XAI)/(RPI*XRHOLW) )**(7.0/3.0)
!!$   ZEXP = 7.0*Z_XBI/3.0-1.0
!!$   ZLBDA(:,:) = Z_XLBI*( PCLWF5(:,:)/PCIT(:,:) )**Z_XLBEXI
!!$   ZREFL(:,:) = ZREFL(:,:)+ZEQICE*ZDMELT_FACT                 &
!!$      &  *PCIT(:,:)*(ZLBDA(:,:)**(-ZEXP))*MOMG(Z_XALPHAI,Z_XNUI,ZEXP)
!!$END WHERE

! 1.3. Snow ! ajout eric wattrelot pour rapports de melange
ZCSWF5=PCSWF5
DO JLEN=1,KLEN
  DO JLEV=1,NFLEVG
   IF (PQF5(JLEN,JLEV)<=0.9_JPRB) THEN
   ZCSWF5(JLEN,JLEV)=PCSWF5(JLEN,JLEV)/(1.0_JPRB-PQF5(JLEN,JLEV))*1.2_JPRB
   ENDIF
  ENDDO
ENDDO
ZDMELT_FACT = ( Z_XBS/3.0_JPRB )*( (6.0_JPRB*Z_XAS)/(RPI*XRHOLW) )**&
&(7.0_JPRB/3.0_JPRB)
ZEXP = 7.0_JPRB*Z_XBS/3.0_JPRB-1.0_JPRB

DO JLEN=1,KLEN
  DO JLEV=1,NFLEVG
    IF (ZCSWF5(JLEN,JLEV) > Z_XRTMINCSW) THEN
       ZLBDA(JLEN,JLEV) = Z_XLBS*( ZCSWF5(JLEN,JLEV) )**Z_XLBEXS
       IF (ZLBDA(JLEN,JLEV) < 1.0E120_JPRB) THEN
          ZREFL(JLEN,JLEV) = ZREFL(JLEN,JLEV)+ZEQICE*ZDMELT_FACT      &
        &    *Z_XCCS*(ZLBDA(JLEN,JLEV)**(Z_XCXS-ZEXP))*MOMG(Z_XALPHAS,Z_XNUS,ZEXP)
       ENDIF
    ENDIF
  ENDDO
ENDDO

! 1.4. Graupel
ZCGWF5=PCGWF5
DO JLEN=1,KLEN
    DO JLEV=1,NFLEVG
      IF (PQF5(JLEN,JLEV)<=0.9_JPRB) THEN
      ZCGWF5(JLEN,JLEV)=PCGWF5(JLEN,JLEV)/(1.0_JPRB-PQF5(JLEN,JLEV))*1.2_JPRB
      ENDIF
    ENDDO
ENDDO

ZFRAC_WATER = 0.14
ZDMELT_FACT = ( Z_XBG/3.0_JPRB )*( (6.0_JPRB*Z_XAG)/(RPI*XRHOLW) )**(7.0_JPRB/3.0_JPRB)

 DO JLEN=1,KLEN
      DO JLEV=1,NFLEVG
        IF (PTF5(JLEN,JLEV) > RTT ) THEN
        ZREFL_MELT_CONV(JLEN,JLEV) = ((1.0-ZFRAC_WATER)*ZEQICE+ZFRAC_WATER)*ZDMELT_FACT
        ELSE
        ZREFL_MELT_CONV(JLEN,JLEV) = ZEQICE*ZDMELT_FACT
        ENDIF
       ENDDO
 ENDDO

ZEXP = 7.0_JPRB*Z_XBG/3.0_JPRB-1.0_JPRB
!WHERE(PCGWF5(:,:) > Z_XRTMINCGW)
!   ZLBDA(:,:) = Z_XLBG*( PCGWF5(:,:) )**Z_XLBEXG
!   ZREFL(:,:) = ZREFL(:,:)+ZREFL_MELT_CONV(:,:) &
!   &     *Z_XCCG*(ZLBDA(:,:)**(Z_XCXG-ZEXP))*MOMG(Z_XALPHAG,Z_XNUG,ZEXP)
!ENDWHERE
DO JLEN=1,KLEN
  DO JLEV=1,NFLEVG
    IF (ZCGWF5(JLEN,JLEV) > Z_XRTMINCGW) THEN 
     ZLBDA(JLEN,JLEV) = Z_XLBG*( ZCGWF5(JLEN,JLEV) )**Z_XLBEXG
      IF (ZLBDA(JLEN,JLEV) < 1.0E120_JPRB) THEN
          ZREFL(JLEN,JLEV) = ZREFL(JLEN,JLEV)+ZREFL_MELT_CONV(JLEN,JLEV) &
        &     *Z_XCCG*(ZLBDA(JLEN,JLEV)**(Z_XCXG-ZEXP))*MOMG(Z_XALPHAG,Z_XNUG,ZEXP)
      ELSE 
      ENDIF
    ENDIF 
 ENDDO
ENDDO

! 1.5. Unit conversion
!ZREFL(:,:) = 10.0*LOG10( 1.E18_JPRB*ZREFL(:,:) ) ! Z_e in dBZ


!*******************************************************
! 2. Weight reflectivities over the vertical (Gaussian)*
!*******************************************************
!2.1 
DO JLEN=1,KLEN ! loop over model columns of observations
   DO JCOUNT=1,KCOUNT(JLEN) ! loop over each observation data
      Z_STALT(JLEN)=SATHDR%DATA(JLEN,SATHDR%STALT_AT_RADAR_STATION)
      Z_ANTENHT(JLEN)=SATHDR%DATA(JLEN,SATHDR%ANTENHT_AT_RADAR_STATION)
      IBODY = ROBODY%MLNKH2B(JLEN) + KPNLV(JLEN,JCOUNT)-1
      Z_DISTANCE(JLEN, JCOUNT)=SATBODY%DATA(IBODY,SATBODY%DISTANCE_AT_RADAR_BODY) 
      Z_ELEVATION(JLEN,JCOUNT)=SATBODY%DATA(IBODY,SATBODY%ELEVATION_AT_RADAR_BODY)
      IMIN=1
      IMAX=1
      ZDTHETA=0.8_JPRB ! en degres a convertir directly from ODB (BEAMWIDTH)
      DO JLEV=ILEVTOP,NFLEVG
! ajout de la conversion si refl non nulle
!         IF (ZREFL(JLEN,JLEV) > 0) THEN 
!            ZREFL(JLEN,JLEV)=&
!           &10.0*LOG10( 1.E18_JPRB*ZREFL(JLEN,JLEV) ) ! Z_e in dBZ
      IF (Z_DISTANCE(JLEN,JCOUNT) > 0.) THEN

         IF ((((PGEOPF5(JLEN,JLEV)/RG-Z_STALT(JLEN)-Z_ANTENHT(JLEN)+Z_RAE)**2&
     &-Z_DISTANCE(JLEN,JCOUNT)**2-Z_RAE**2)/2._JPRB/Z_DISTANCE(JLEN,JCOUNT)/Z_RAE)&
&              < 1._JPRB) THEN

           ZTHETA(JLEV)=&
&          ASIN(((PGEOPF5(JLEN,JLEV)/RG-Z_STALT(JLEN)-Z_ANTENHT(JLEN)+Z_RAE)**2&
           &-Z_DISTANCE(JLEN,JCOUNT)**2-Z_RAE**2)/2._JPRB/Z_DISTANCE(JLEN,JCOUNT)/Z_RAE) &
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
         IF((ZTHETA(JLEV)*RDEGREES) >= .5_JPRB*ZCOEF*ZDTHETA) IMIN=JLEV
         IF((ZTHETA(JLEV)*RDEGREES) >= (-0.5_JPRB)*ZCOEF*ZDTHETA) IMAX=JLEV
      ENDDO
! next 2 lines to be removed
!IMIN=5
!IMAX=10
! we have to reshape arrays because of intrinsic TRAP - perhaps there exists a better method
      IF (IMIN < IMAX) THEN 
      ALLOCATE(ZWKGEOPF5(IMIN:IMAX),ZWKREFL(IMIN:IMAX),ZWKTHETA(IMIN:IMAX))
      DO JI=IMIN,IMAX
         ZWKGEOPF5(JI)=PGEOPF5(JLEN,IMAX+IMIN-JI)
!          ZWKGEOPF5(JI)=PGEOPF5(JLEN,JI)
         ZWKREFL(JI)=ZREFL(JLEN,IMAX+IMIN-JI)
!          ZWKREFL(JI)=ZREFL(JLEN,JI)
         ZWKTHETA(JI)=ZTHETA(IMAX+IMIN-JI)
!          ZWKTHETA(JI)=ZTHETA(JI)
      ENDDO

!      CALL DTRAP(ZWKGEOPF5(:)/RG,ZWKREFL(:)* &
!         &  EXP(-8._JPRB*LOG(2._JPRB)*(ZWKTHETA(:)/ZDTHETA*RDEGREES)**2),&
!         &  IMAX-IMIN+1,PXPP(JLEN,JCOUNT,1),ICON)
!**********
! use new function from module YOMINTGT
!*
       PXPP(JLEN,JCOUNT,1) = FCINTGTRAP(ZWKGEOPF5(:)/RG,ZWKREFL(:)* &
          &  EXP(-8._JPRB*LOG(2._JPRB)*(ZWKTHETA(:)/ZDTHETA*RDEGREES)**2),&
          &  IMAX-IMIN+1)
!*
!      IF(ICON/=0) THEN
!         WRITE(NULOUT,*)"ERROR IN TRAP (MODULE REFLSIM.F90) 1"
!         print*,"N, theta, jlen, ILEN, jcount",IMAX-IMIN+1,ZDTHETA,jlen,KLEN,jcount
!          WRITE(NULOUT,*)"N, theta, jlen, ILEN, jcount",IMAX-IMIN+1,ZDTHETA,jlen,KLEN,jcount
!         print*,"GEOP",ZWKGEOPF5(IMIN:IMAX)/RG
!          WRITE(NULOUT,*)"GEOP",ZWKGEOPF5(IMIN:IMAX)/RG
!         WRITE(NULOUT,*)"REFL",ZWKREFL(IMIN:IMAX)* &
!            &  EXP(-8._JPRB*LOG(2._JPRB)*(ZWKTHETA(IMIN:IMAX)/ZDTHETA*RDEGREES)**2)
!         WRITE(NULOUT,*)"THET",&
!          &EXP(-8._JPRB*LOG(2._JPRB)*(ZWKTHETA(IMIN:IMAX)/ZDTHETA*RDEGREES)**2)
!      ENDIF
!      CALL DTRAP(ZWKGEOPF5(:)/RG,                       &
!        &   EXP(-8._JPRB*LOG(2._JPRB)*(ZWKTHETA(:)/ZDTHETA*RDEGREES)**2),&
!        &   IMAX-IMIN+1,ZINTEXP            ,ICON) 
! there are more efficient methods to integrate this, but we want to keep 
! consistency

!      IF(ICON/=0) PRINT*,"ERROR IN TRAP (MODULE REFLSIM.F90) 2"
!************
! use new function from module YOMINTGT
!*
            ZINTEXP = FCINTGTRAP(ZWKGEOPF5(:)/RG,                       &
               &   EXP(-8._JPRB*LOG(2._JPRB)*(ZWKTHETA(:)/ZDTHETA*RDEGREES)**2),&
               &   IMAX-IMIN+1)
!*
!************
      DEALLOCATE(ZWKGEOPF5,ZWKREFL,ZWKTHETA)
      PXPP(JLEN,JCOUNT,1)=PXPP(JLEN,JCOUNT,1)/ZINTEXP
! conversion des unites des reflectivites si sup a 1 mm6/m2
         IF (PXPP(JLEN,JCOUNT,1)>=1.E-18_JPRB) THEN 
              PXPP(JLEN,JCOUNT,1)=10.0*LOG10( 1.E18_JPRB*PXPP(JLEN,JCOUNT,1))
         ELSE
         PXPP(JLEN,JCOUNT,1)=0._JPRB ! refl nulle si negative
         ENDIF      
      ENDIF ! end condition on imin, imax else refl is rmdi
   ENDDO
ENDDO

! other method: interpolation of Z on the column and analytic integration of Z*exp(...).

!PXPP(:,:,:)=0_JPRB

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('REFLSIM',1,ZHOOK_HANDLE)


END SUBROUTINE  REFLSIM
