      SUBROUTINE ref_eqv

      use mod_kons
      use mod_radar, only : idim,jdim
      use mod_flds, only :  PPRESF5,PTF5,PQF5,PCIWF5,PSWF5,PRWF5,PGWF5,REF
      use mod_domain, only : nlevmod
 
      implicit none
!
!!
!
      integer(kind=jpim) :: i,j,k,l,status

!!! constants
REAL(KIND=JPRB),PARAMETER :: XRHOLW=1000._JPRB ! density of liquid water (kg/m^3)

REAL(KIND=JPRB) :: ZFRAC_WATER
REAL(KIND=JPRB) :: XAR,XBR,XCCR,ZCXR,XALPHAR,XNUR,XLBEXR,XLBR,XRTMINRW
REAL(KIND=JPRB) :: XAI,XBI,XCCI,XCXI,XALPHAI,XNUI,XLBEXI,XLBI,XRTMINCIW
REAL(KIND=JPRB) :: XAS,XBS,XCCS,XCXS,XALPHAS,XNUS,XLBEXS,XLBS,XRTMINSW
REAL(KIND=JPRB) :: XAG,XBG,XCCG,XCXG,XALPHAG,XNUG,XLBEXG,XLBG,XRTMINGW

REAL(KIND=JPRB), PARAMETER :: ZEQICE=0.224_JPRB
REAL(KIND=JPRB) :: ZDMELT_FACT,ZEXP

real(KIND=JPRB) :: ZLBDA, ZREFL_MELT_CONV 

real(KIND=JPRB) :: airdensity, aux, zrefl

#include "fcgeneralized_gamma.h"

!
!*       0.1     CHARACTERISTICS OF THE SPECIES
!   	        ------------------------------
!
!
!*       0.1.1    Raindrops characteristics
!
! mass/diameter coefficients for rain drops ( m=XAR* D ** XBR)
!
XAR = (RPI/6.0_JPRB)*XRHOLW
XBR = 3.0_JPRB
!
! concentration/size parameter  coefficients for rain drops (No=XCCR* Lambda **ZCXR)
!
XCCR = 1.E7_JPRB    
ZCXR =-1.0_JPRB
!
!
!*       0.1.2    Ice crystal characteristics
!
!
XAI = 0.82_JPRB      ! Plates
XBI = 2.5_JPRB       ! Plates 
!
!  Note that XCCI=N_i (a locally predicted value) and XCXI=0.0, implicitly
!  ! CI=800 m^(-3) (arbitrary value chosen because prognostic CIT not available)
!
XCCI=800.0_JPRB
XCXI=0.0_JPRB

!*       0.1.3    Snowflakes/aggregates characteristics
!
!
XAS = 0.02_JPRB
XBS = 1.9_JPRB
!
XCCS = 5.0_JPRB
XCXS = 1.0_JPRB
!
!*       0.1.4    Heavily rimed crystals characteristics
!
!
XAG = 19.6_JPRB  ! Lump graupel case
XBG = 2.8_JPRB   ! Lump graupel case
!
XCCG = 5.E5_JPRB
XCXG = -0.5_JPRB

!
!!*       0.2     DIMENSIONAL DISTRIBUTIONS OF THE SPECIES
!	            ----------------------------------------
!
!*       0.2.1    Raindrops distribution
!
XALPHAR = 1.0_JPRB  ! Exponential law
XNUR    = 1.0_JPRB  ! Exponential law
!
!*       0.2.2    Ice crystal distribution
!
XALPHAI = 3.0_JPRB  ! Gamma law for the ice crystal volume
XNUI    = 3.0_JPRB  ! Gamma law with little dispersion
!
XALPHAS = 1.0_JPRB  ! Exponential law
XNUS    = 1.0_JPRB  ! Exponential law
!
XALPHAG = 1.0_JPRB  ! Exponential law
XNUG    = 1.0_JPRB  ! Exponential law

!
!*       0.2.3    Constants for shape parameter
!
XLBEXR = 1.0_JPRB/(ZCXR-XBR)
XLBR   = ( XAR*XCCR*MOMG(XALPHAR,XNUR,XBR) )**(-XLBEXR)
!
XLBEXI = 1.0_JPRB/(XCXI-XBI)
XLBI   = ( XAI*XCCI*MOMG(XALPHAI,XNUI,XBI) )**(-XLBEXI)
!
XLBEXS = 1.0_JPRB/(XCXS-XBS)
XLBS   = ( XAS*XCCS*MOMG(XALPHAS,XNUS,XBS) )**(-XLBEXS)
!
XLBEXG = 1.0_JPRB/(XCXG-XBG)
XLBG   = ( XAG*XCCG*MOMG(XALPHAG,XNUG,XBG) )**(-XLBEXG)

!
!*       0.2.4    Minimal values allowed for the mixing ratios
!

XRTMINRW  = 1.0E-10_JPRB
XRTMINCIW = 1.0E-10_JPRB
XRTMINSW  = 1.0E-10_JPRB
XRTMINGW  = 1.0E-10_JPRB

do i=1,idim
  do j=1,jdim

       zrefl=0.0_jprb

       do k=1,nlevmod

! air density. Qhydro in (Kgr/Kgr) but radar simulator requires (Kgr/m3) 

       airdensity=PPRESF5(i,j,k)/((1000.0_JPRB*R/RMD)*PTF5(i,j,k))

! 1.1 rain drops

       aux=max(PRWF5(i,j,k)*airdensity,XRTMINRW)

! the PQF5 is specific humidity, always very small compared to 1.
! then, this increases water phase contents (Kgr/m3) by 20%, why ?
! q in (kgr/kgr) -> always smaller than 0.9

! This maybe because PRWF5 is actually Kgr/kgr. In order to have Kgr/m3 = Kgr/kgr * air_density (~ 1.2 Kgr/m3 )

!       if ( PQF5(i,j,k) <= 0.9 .and. PQF5(i,j,k) > 0. ) aux=(aux/(1.0-PQF5(i,j,k)))*1.2_JPRB 

       ZLBDA = XLBR*aux**XLBEXR 

       zrefl = XCCR*(ZLBDA**(ZCXR-6.0_JPRB))*MOMG(XALPHAR,XNUR,6.0_JPRB)
 
! 1.2. Pristine ice 

ZDMELT_FACT = ( (6.0_JPRB*XAI)/(RPI*XRHOLW) )**2
ZEXP = 2.0_JPRB*XBI

       aux=max(PCIWF5(i,j,k)*airdensity,XRTMINCIW)

!       if ( PQF5(i,j,k) <= 0.9 .and. PQF5(i,j,k) > 0. ) aux=(aux/(1.0-PQF5(i,j,k)))*1.2_JPRB 

       ZLBDA = XLBI*aux**XLBEXI 

       zrefl = zrefl + ZEQICE*ZDMELT_FACT*XCCI*(ZLBDA**(XCXI-ZEXP))*MOMG(XALPHAI,XNUI,ZEXP) 

! 1.3. Snow 

ZDMELT_FACT = ( (6.0_JPRB*XAS)/(RPI*XRHOLW) )**2
ZEXP = 2.0_JPRB*XBS

       aux=max(PSWF5(i,j,k)*airdensity,XRTMINSW) 

!       if ( PQF5(i,j,k) <= 0.9 .and. PQF5(i,j,k) > 0. ) aux=(aux/(1.0-PQF5(i,j,k)))*1.2_JPRB

       ZLBDA = XLBS*aux**XLBEXS

       zrefl = zrefl + ZEQICE*ZDMELT_FACT*XCCS*(ZLBDA**(XCXS-ZEXP))*MOMG(XALPHAS,XNUS,ZEXP) 

! 1.4. Graupel

ZFRAC_WATER = 0.14 
ZDMELT_FACT = ( (6.0_JPRB*XAG)/(RPI*XRHOLW) )**2
ZEXP = 2.0_JPRB*XBG

      aux=max(PGWF5(i,j,k)*airdensity,XRTMINGW) 

!      if ( PQF5(i,j,k) <= 0.9 .and. PQF5(i,j,k) > 0. ) aux=(aux/(1.0-PQF5(i,j,k)))*1.2_JPRB

      ZLBDA = XLBG*aux**XLBEXG

      IF ( PTF5(i,j,k) > RTT ) THEN
      ZREFL_MELT_CONV = ZDMELT_FACT / ( (1.0_JPRB-ZFRAC_WATER)*.92_JPRB + ZFRAC_WATER)**2
      ELSE
      ZREFL_MELT_CONV = ZDMELT_FACT*ZEQICE 
      ENDIF

      zrefl = zrefl + ZREFL_MELT_CONV*XCCG*(ZLBDA**(XCXG-ZEXP))*MOMG(XALPHAG,XNUG,ZEXP)

      if ( zrefl < 0. ) then
      write(*,*) 'ref_eqv: error zrefl=',zrefl
      call abort
      endif

! Change to mm6/m3 
     
      zrefl=1.E18_JPRB*zrefl 

      if ( zrefl < epsilon(missing) ) zrefl=epsilon(missing)
 
      REF(i,j,k)=zrefl

     enddo ! on nlevmod 
  enddo ! on idim 
enddo ! on jdim 

      END SUBROUTINE ref_eqv
