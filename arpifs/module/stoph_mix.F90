MODULE STOPH_MIX

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------

!*    control parameters for stochastic physics

!      Variables for stochastic physics: option PDT
!      NFRSTOPH   : time frequency (number of time steps) between
!                   each random number generation
!      NFRSTOPH_SPBS   : time frequency (number of time steps) between
!                        each call to spectral backscatter
!      NFRSTOPH_VC     : time frequency (number of time steps) between
!                        each call to vorticity confinement
!      NSTOCHOPT  : =1 dissipation rate based on massflux-formulation;
!      NSTOCHOPT  : =0 dissipation rate based on updraft-formulation
!      AMAGSTOPH  : magnitude of stochastic diabatic perturbation
!      ADLATSTOPH : latitudinal size of the box of grid points with the
!                   same random number (in degrees)
!      ADLONSTOPH : longitudinal size of the box of grid points with the
!                   same random number (in degrees)
!      LSTOPH     : .T. to add stochastic diabatic tendencies
!      RSTOPHx    : matrix of random numbers for variables x=U,V,T,Q
!      SQRTCORR   : sqrt of vertical correlation matrix for SPBS perturbations

!      LFORCENL   : add perturbations to model tendencies during forecast
!                   period NFORCESTART and NFORCEEND (in hours)

!      Variables for stochastic physics: common to CASBS and SPBS
!      GPSTREAM        : Gridpoint field for streamfunction perturbations
!      GPTOTDISS       : Gridpoint field for total dissipation rates
!      GPVORTGRAD      : gridpoint field for grad(vorticity) (used in numerical
!                        dissipation rate calculation and vorticity confinement
!      RSMOOTH         : Spectral filter for dissipation rate field
!      ALPHA_DEEP_CONV : Entrainment cloud fraction for deep convection
!      ALPHA_SHAL_CONV : Entrainment cloud fraction for shallow and mid-level convection
!      LEXTRAFIELDS    : .T. to print extrafields

!      Variables for stochastic physics: option SPBS
!      SPSTREAM        : Spectral field for streamfunction perturbations
!      SPSTREAM_FORC   : Spectral field for streamfunction forcing field
!      SPVELPOT        : Spectral field for velocity potential pattern field
!      SPVELPOT_FORC   : Spectral field for velocity potential forcing field
!      SPG_AMP         : Noise amplitude of streamfunction forcing 
!      ALPHA_STO       : Autoregressive parameter 
!      RATIO_BACKSCAT  : Backscatter ratio
!      TOT_BACKSCAT    : Total amount of backscattered energy
!      LSTOPH_SPBS     : .T. to add spectral backscatter streamfunction perturbations
!      LSTOPH_TAPER    : .T. to suppress stream function forcing in the PBL
!      LSTOPH_JBCOR    : .T. to make SPBS perturbations vertically correlated similar to Jb statistics for vorticity
!      LSTOPH_UNCORR   : .T. to make SPBS perturbations vertically uncorrelated 
!      LSTOPH_UNIFORM  : .T. to make SPBS perturbations uniformly distributed, instead 
!                        of Gaussian distributed
!      LSTOPH_RVP      : .T. to use random vertical profiles in SPBS
!      NIMRAN          : address in a spectral array of (m, n=m) for m in increasing order
!                        ([m=0,n=0], [0,1], [0,2],...,[1,1], [1,2],...,[2,2], [2,3],..,[NSMAX,NSMAX])

!      Variables for stochastic physics: option SPBS with random vertical profiles
!      NRVP_GAMMA      : order of gamma-distribution
!      RVP_MULMIN      : parameter for wavemode dependent vertical correlation
!      RVP_MULMAX      : parameter for wavemode dependent vertical correlation
!      RVP_MULEXP      : parameter for wavemode dependent vertical correlation
!      RVP_MULNSMAX    : parameter for wavemode dependent vertical correlation
     
!      Variables for stochastic physics: option CASBS
!      LSTOPH_CASBS    : .T. to add cellular automaton streamfunction perturbations
!      MCELL           : Lat-lon grid holding the 'number of lives' for each CA cell
!      RWGHT           : Weighted and smoothed CA pattern
!      AMAGSTOPH_CASBS : Magnitude of forcing 
!      ADLATSTOPH_CA   : Gridsize of cellular automaton in zonal direction
!      ADLONSTOPH_CA   : Gridsize of cellular automaton in meridional direction
!      RFLUX_DET_CLIP  : upper limit for convective mass flux detrainment rate

!      Variables for vorticity confinement 
!      LVORTCON        : .T. to switch on vorticity confinement
!      VC_CON          :  value of the 'epsilon' parameter in Steinhoff's type 1 vorticity confinement


REAL(KIND=JPRB),ALLOCATABLE:: RSTOPHU(:)
REAL(KIND=JPRB),ALLOCATABLE:: RSTOPHV(:)
REAL(KIND=JPRB),ALLOCATABLE:: RSTOPHT(:)
REAL(KIND=JPRB),ALLOCATABLE:: RSTOPHQ(:)
REAL(KIND=JPRB),ALLOCATABLE:: RSTOPHCA(:)

REAL(KIND=JPRB),ALLOCATABLE:: SQRTCORR(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: SPSTREAM(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: SPVELPOT(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: SPSTREAM_FORC(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: SPVELPOT_FORC(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: SPG_AMP(:)
REAL(KIND=JPRB),ALLOCATABLE:: ALPHA_STO(:)
REAL(KIND=JPRB),ALLOCATABLE:: RSMOOTH(:)

REAL(KIND=JPRB),ALLOCATABLE:: GPSTREAM(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: GPVELPOT(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: GPTOTDISS(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: GPTOTDISS_SMOOTH(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: GPVORTGRAD(:,:,:)

INTEGER(KIND=JPIM),ALLOCATABLE:: MCELL(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: RWGHT(:,:)

INTEGER(KIND=JPIM) :: NFRSTOPH
INTEGER(KIND=JPIM) :: NFRSTOPH_SPBS
INTEGER(KIND=JPIM) :: NFRSTOPH_VC
INTEGER(KIND=JPIM) :: NFORCESTART
INTEGER(KIND=JPIM) :: NFORCEEND
INTEGER(KIND=JPIM) :: NSTOCHOPT

REAL(KIND=JPRB) :: AMAGSTOPH
REAL(KIND=JPRB) :: ADLATSTOPH
REAL(KIND=JPRB) :: ADLONSTOPH

REAL(KIND=JPRB) :: ALPHA_DEEP_CONV
REAL(KIND=JPRB) :: ALPHA_SHAL_CONV
REAL(KIND=JPRB) :: SLDISSFAC
REAL(KIND=JPRB) :: RATIO_BACKSCAT
REAL(KIND=JPRB) :: RATIO_BACKSCAT_CON2NUM
REAL(KIND=JPRB) :: TOT_BACKSCAT
REAL(KIND=JPRB) :: REXPONENT
REAL(KIND=JPRB) :: VC_CON
REAL(KIND=JPRB) :: RFLUX_DET_CLIP
REAL(KIND=JPRB) :: BIHARM

INTEGER(KIND=JPIM) :: INCUT

REAL(KIND=JPRB) :: AMAGSTOPH_CASBS
REAL(KIND=JPRB) :: ADLATSTOPH_CA
REAL(KIND=JPRB) :: ADLONSTOPH_CA

LOGICAL :: LSTOPH
LOGICAL :: LSTOPH_SPBS,LEXTRAFIELDS,LSTOPH_JBCOR,LSTOPH_UNCORR,LSTOPH_UNIFORM
LOGICAL :: LSTOPH_RVP
LOGICAL :: LSTOPH_TAPER
LOGICAL :: LSTOPH_INI
LOGICAL :: LSTOPH_CASBS
LOGICAL :: LVORTCON
LOGICAL :: LFORCENL

INTEGER(KIND=JPIM),ALLOCATABLE:: NIMRAN(:)

INTEGER(KIND=JPIM) :: NRVP_GAMMA
REAL(KIND=JPRB) ::    RVP_MULMIN
REAL(KIND=JPRB) ::    RVP_MULMAX
REAL(KIND=JPRB) ::    RVP_MULEXP
REAL(KIND=JPRB) ::    RVP_MULNSMAX
REAL(KIND=JPRB) ::    TAPER_SIGMATOP, TAPER_SIGMABOT, TAPER0, TAPER1, &
                    & TAPER2, TAPER3


!     ------------------------------------------------------

CONTAINS

SUBROUTINE INITIALIZE_CELLS(KCELL,PWGHT,KIIP,KJJP)
USE RANDOM_NUMBERS_MIX, ONLY: UNIFORM_DISTRIBUTION
USE YOMRANDOM_STREAMS, ONLY: YD_RANDOM_STREAM_STOCHPHYS_CABS
use YOMLUN, only : NULOUT
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK 

IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)    :: KIIP
INTEGER(KIND=JPIM),INTENT(IN)    :: KJJP
INTEGER(KIND=JPIM),INTENT(INOUT) :: KCELL(KIIP*4,KJJP*4)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWGHT(KIIP,KJJP)

INTEGER(KIND=JPIM)            :: IC,JC
INTEGER(KIND=JPIM), PARAMETER :: INCLUMPS=200
INTEGER(KIND=JPIM), PARAMETER :: ILIVES=10
INTEGER(KIND=JPIM)            :: I,ICLUMP,JCLUMP
REAL(KIND=JPRB)               :: ZRAND_NOS(2*INCLUMPS+10)   ! define the random numbers
REAL(KIND=JPRB)               :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('STOPH_MIX:INITIALIZE_CELLS',0,ZHOOK_HANDLE)

IC=KIIP*4
JC=KJJP*4

CALL UNIFORM_DISTRIBUTION(ZRAND_NOS,YD_RANDOM_STREAM_STOCHPHYS_CABS)

KCELL=0    ! array initialization
WRITE(NULOUT,*) 'initializing KCELLs'

DO I=1,2*INCLUMPS,2
  ICLUMP= 2 + NINT((IC-3)*ZRAND_NOS(I))
  JCLUMP= 2 + NINT((JC-3)*ZRAND_NOS(I+1))
  KCELL(ICLUMP,JCLUMP)= ILIVES
  KCELL(ICLUMP+1,JCLUMP)= ILIVES
  KCELL(ICLUMP-1,JCLUMP)= ILIVES
  KCELL(ICLUMP,JCLUMP+1)= ILIVES
  KCELL(ICLUMP,JCLUMP-1)= ILIVES
  KCELL(ICLUMP+1,JCLUMP-1)= ILIVES
  KCELL(ICLUMP-1,JCLUMP-1)= ILIVES
ENDDO

CALL FLUSH(NULOUT)
PWGHT=0.0  ! array initialization

IF (LHOOK) CALL DR_HOOK('STOPH_MIX:INITIALIZE_CELLS',1,ZHOOK_HANDLE)
END SUBROUTINE INITIALIZE_CELLS

!     ------------------------------------------------------
SUBROUTINE WEIGHTING_FIELD(KCELL,PWGHT,KIIP,KJJP)
!     ------------------------------------------------------

!     square the KCELL values (on range 0->31); average over
!     4x4 KCELL blocks, and then normalize

USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK 
IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)    :: KIIP
INTEGER(KIND=JPIM),INTENT(IN)    :: KJJP
INTEGER(KIND=JPIM),INTENT(INOUT) :: KCELL(KIIP*4,KJJP*4)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWGHT(KIIP,KJJP)
INTEGER(KIND=JPIM), PARAMETER    :: ILIVES=10
INTEGER(KIND=JPIM), PARAMETER    :: ISMOOTH=1
INTEGER(KIND=JPIM)               :: I,J,II,JJ
REAL(KIND=JPRB)                  :: ZSUM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('STOPH_MIX:WEIGHTING_FIELD',0,ZHOOK_HANDLE)

ZSUM= 0.0
DO II=0,KIIP-1
   DO JJ=0,KJJP-1
      PWGHT(II+1,JJ+1)= 0.0
      DO I=1,4
        DO J=1,4
          PWGHT(II+1,JJ+1)= PWGHT(II+1,JJ+1) + KCELL(II*4+I,JJ*4+J)
        ENDDO
      ENDDO
       ZSUM= ZSUM + PWGHT(II+1,JJ+1)
   ENDDO
ENDDO

DO I=1,ISMOOTH
  CALL SMOOTH121(PWGHT,KIIP,KJJP)
ENDDO

DO II=1,KIIP
  DO JJ=1,KJJP
    PWGHT(II,JJ)=(KIIP*KJJP)*PWGHT(II,JJ)/ZSUM - 1._JPRB
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('STOPH_MIX:WEIGHTING_FIELD',1,ZHOOK_HANDLE)
END SUBROUTINE WEIGHTING_FIELD

SUBROUTINE SMOOTH121(PFLD,KIIP,KJJP)

!    apply 1-2-1 smoothing in both directions, first in i followed by j then
!    j followed by i... average the resulting values for symmetry

USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK 
IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)    :: KIIP
INTEGER(KIND=JPIM),INTENT(IN)    :: KJJP
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFLD(KIIP,KJJP)
INTEGER(KIND=JPIM)               :: I,J,IM1,IP1,JM1,JP1
REAL(KIND=JPRB), DIMENSION(KIIP,KJJP) :: ZFLD_SMOOTH
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('STOPH_MIX:SMOOTH121',0,ZHOOK_HANDLE)

DO I=1,KIIP
  IM1= I - 1
  IP1= I + 1
  IF (I==1)   IM1= KIIP
  IF (I==KIIP) IP1= 1
  DO J=1,KJJP
    JM1= J - 1
    JP1= J + 1
    IF (J==1)   JM1= KJJP
    IF (J==KJJP) JP1= 1
    ZFLD_SMOOTH(I,J)= 0.0625*(                                               &
    &      PFLD(IM1,JP1) + PFLD(IP1,JP1) + PFLD(IM1,JM1) + PFLD(IP1,JM1) +   &
    &  2*( PFLD(I,JP1)   + PFLD(IM1,J)   + PFLD(IP1,J)   + PFLD(I,JM1) ) +   &
    &  4*  PFLD(I,J) )
  ENDDO
ENDDO

PFLD= ZFLD_SMOOTH
IF (LHOOK) CALL DR_HOOK('STOPH_MIX:SMOOTH121',1,ZHOOK_HANDLE)
END SUBROUTINE SMOOTH121

SUBROUTINE UPDATE_CELLS(KCELL,KCELLS,KIIP,KJJP)
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK 
IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)    :: KIIP
INTEGER(KIND=JPIM),INTENT(IN)    :: KJJP
INTEGER(KIND=JPIM),INTENT(INOUT) :: KCELL(KIIP*4,KJJP*4)
INTEGER(KIND=JPIM),INTENT(INOUT) :: KCELLS(0:KIIP*4+1,0:KJJP*4+1)
INTEGER(KIND=JPIM)               :: IC,JC
INTEGER(KIND=JPIM), PARAMETER    :: ILIVES=10
INTEGER(KIND=JPIM)               :: I,J
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('STOPH_MIX:UPDATE_CELLS',0,ZHOOK_HANDLE)
IC=KIIP*4
JC=KJJP*4
DO I=1,IC
  DO J=1,JC
    KCELLS(I,J)= KCELL(I,J)
  ENDDO
ENDDO

CALL WRAP_CELLS(KCELLS,KIIP,KJJP)

IF (LHOOK) CALL DR_HOOK('STOPH_MIX:UPDATE_CELLS',1,ZHOOK_HANDLE)
END SUBROUTINE UPDATE_CELLS

SUBROUTINE WRAP_CELLS(KCELLS,KIIP,KJJP)
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK 
IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)    :: KIIP
INTEGER(KIND=JPIM),INTENT(IN)    :: KJJP
INTEGER(KIND=JPIM),INTENT(INOUT) :: KCELLS(0:KIIP*4+1,0:KJJP*4+1)
INTEGER(KIND=JPIM)               :: IC,JC
INTEGER(KIND=JPIM), PARAMETER    :: ILIVES=10
INTEGER(KIND=JPIM)               :: I,J
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('STOPH_MIX:WRAP_CELLS',0,ZHOOK_HANDLE)

IC=KIIP*4
JC=KJJP*4
DO I= 0,IC+1
  KCELLS(I,0)= KCELLS(I,JC)
  KCELLS(I,JC+1)= KCELLS(I,1)
ENDDO

DO J= 0,JC+1
  KCELLS(0,J)= KCELLS(IC,J)
  KCELLS(IC+1,J)= KCELLS(1,J)
ENDDO
IF (LHOOK) CALL DR_HOOK('STOPH_MIX:WRAP_CELLS',1,ZHOOK_HANDLE)
END SUBROUTINE WRAP_CELLS

FUNCTION NEIGHBOUR_COUNT(KCOL,KROW,KCELLS,KIIP,KJJP)
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK 
IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)    :: KIIP
INTEGER(KIND=JPIM),INTENT(IN)    :: KJJP
INTEGER(KIND=JPIM),INTENT(IN)    :: KCOL
INTEGER(KIND=JPIM),INTENT(IN)    :: KROW
INTEGER(KIND=JPIM),INTENT(INOUT) :: KCELLS(0:KIIP*4+1,0:KJJP*4+1)
INTEGER(KIND=JPIM), PARAMETER    :: ILIVES=10
INTEGER(KIND=JPIM)               :: ICOUNT,II,JJ
INTEGER(KIND=JPIM)               :: NEIGHBOUR_COUNT
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('STOPH_MIX:NEIGHBOUR_COUNT',0,ZHOOK_HANDLE)

ICOUNT= 0
DO II= -1,1
  DO JJ= -1,1
    IF (.NOT.(II==0.AND.JJ==0)) THEN
      IF (KCELLS(KCOL-II,KROW-JJ) /= 0) ICOUNT=  ICOUNT+1
    ENDIF
  ENDDO
ENDDO

NEIGHBOUR_COUNT= ICOUNT
IF (LHOOK) CALL DR_HOOK('STOPH_MIX:NEIGHBOUR_COUNT',1,ZHOOK_HANDLE)
END FUNCTION NEIGHBOUR_COUNT

FUNCTION FERTILE_NEIGHBOUR_COUNT(KCOL,KROW,KCELLS,KIIP,KJJP)

!  count those neighbours that are youngest i.e. those whose KCELL value is ILIVES

USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK 
IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)    :: KIIP
INTEGER(KIND=JPIM),INTENT(IN)    :: KJJP
INTEGER(KIND=JPIM),INTENT(IN)    :: KCOL
INTEGER(KIND=JPIM),INTENT(IN)    :: KROW
INTEGER(KIND=JPIM),INTENT(INOUT) :: KCELLS(0:KIIP*4+1,0:KJJP*4+1)
INTEGER(KIND=JPIM), PARAMETER    :: ILIVES=10
INTEGER(KIND=JPIM)               :: ICOUNT,II,JJ
INTEGER(KIND=JPIM)               :: FERTILE_NEIGHBOUR_COUNT
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('STOPH_MIX:FERTILE_NEIGHBOUR_COUNT',0,ZHOOK_HANDLE)

ICOUNT= 0
DO II= -1,1
  DO JJ= -1,1
     IF (.NOT.(II==0.AND.JJ==0)) THEN
       IF (KCELLS(KCOL+II,KROW+JJ)==ILIVES) ICOUNT= ICOUNT+1
     ENDIF
  ENDDO
ENDDO

FERTILE_NEIGHBOUR_COUNT= ICOUNT
IF (LHOOK) CALL DR_HOOK('STOPH_MIX:FERTILE_NEIGHBOUR_COUNT',1,ZHOOK_HANDLE)
END FUNCTION FERTILE_NEIGHBOUR_COUNT

SUBROUTINE GAMMA_DISTRIBUTION(PX,KGAMMA,YD_STREAM)
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK 
USE RANDOM_NUMBERS_MIX, ONLY: UNIFORM_DISTRIBUTION, randomNumberStream
IMPLICIT NONE
type(randomNumberStream), intent(inout) :: yd_stream
INTEGER(KIND=JPIM),INTENT(IN)    :: KGAMMA
REAL(KIND=JPRB),   INTENT(  OUT) :: PX(:)

 !------------------------------------------------------------------------------
 ! compute array of random numbers for a gamma distribution of order KGAMMA
 ! this routine maps unified distributed random numbers calculated by
 ! UNIFORM_DISTRIBUTION on a gamma distribution
 ! following chapter 7.3 in Numerical Recipies in Fortran Scd. Edition
 !------------------------------------------------------------------------------

INTEGER(KIND=JPIM)                :: IN
INTEGER(KIND=JPIM)                :: J, JO
REAL(KIND=JPRB)                   :: ZXS
REAL(KIND=JPRB)                   :: ZN1, ZN2, ZYS, ZAS, ZSS,ZES

REAL(KIND=JPRB)                   :: ZUD(KGAMMA)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('STOPH_MIX:GAMMA_DISTRIBUTION',0,ZHOOK_HANDLE)

IF (KGAMMA < 1_JPIM) CALL abor1 ('requested order of gamma distribution < 1')

IN=SIZE(PX)

DO JO=1,IN
  IF (KGAMMA < 6_JPIM) THEN
     ZXS=1
     DO
       ZXS=1
       CALL uniform_distribution (ZUD, YD_STREAM)
       DO J=1,KGAMMA
          ZXS=ZXS*ZUD(J)
       ENDDO
       IF ( ZXS > 1.0E-250_JPRB ) EXIT   !to avoid infinit LOG(ZXS) -> there are for sure better ways to do that
     ENDDO
     ZXS=-LOG(ZXS)
  ELSE
     DO
        CALL uniform_distribution (ZUD, YD_STREAM)
        ZN1=2._JPRB*ZUD(1)-1._JPRB
        ZN2=2._JPRB*ZUD(2)-1._JPRB

        IF (ZN1**2_JPIM+ZN2**2_JPIM > 1._JPRB) CYCLE

        ZYS=ZN2/ZN1
        ZAS=KGAMMA-1_JPIM
        ZSS=SQRT(2._JPRB*ZAS+1._JPRB)
        ZXS=ZSS*ZYS+ZAS

        IF (ZXS < 0._JPRB) CYCLE

        ZES=(1._JPRB+ZYS**2_JPIM)*EXP(ZAS*LOG(ZXS/ZAS)-ZSS*ZYS)

        IF (ZUD(3) <= ZES) EXIT
     ENDDO
  ENDIF
  PX(JO)=ZXS
ENDDO

IF (LHOOK) CALL DR_HOOK('STOPH_MIX:GAMMA_DISTRIBUTION',1,ZHOOK_HANDLE)
END SUBROUTINE GAMMA_DISTRIBUTION

END MODULE STOPH_MIX
