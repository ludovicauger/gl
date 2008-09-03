MODULE STOPH_MIX

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------

!*    control parameters for stochastic physics

!      Variables for stochastic physics: option PDT
!      NFRSTOPH   : time frequency (number of time steps) between
!                   each random number generation
!      NSTOCPHY   : =1 if LSTOPH, otherwise =0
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
!      GPDIFF          : Gridpoint field for u- and v- increments 
!                        used for calculating numerical dissipation
!      GPTOTDISS       : Gridpoint field for total dissipation rates
!      PSMOOTH         : Spectral filter field
!      ALPHA_DEEP_CONV : Entrainment cloud fraction for deep convection
!      ALPHA_SHAL_CONV : Entrainment cloud fraction for shallow and mid-level convection
!      LEXTRAFIELDS    : .T. to print extrafields

!      Variables for stochastic physics: option SPBS
!      SPSTREAM        : Spectral field for streamfunction perturbations
!      SPG_AMP         : Noise amplitude of streamfunction forcing 
!      NMINFORC        : Lowest wavenumber of streamfunction forcing
!      NMAXFORC        : Highest wavenumber of streamfunction forcing
!      ALPHA           : Autoregressive parameter 
!      RATIO_BACKSCAT  : Backscatter ratio
!      TOT_BACKSCAT    : Total amount of backscattered energy
!      LSTOPH_CASBS    : .T. to add cellular automaton streamfunction perturbations
     
!      Variables for stochastic physics: option CASBS
!      PCELL           : Lat-lon grid for cellular automaton
!      PWGHT           : Weighted and smoothed CA pattern
!      AMAGSTOPH_CASBS : Magnitude of forcing 
!      ADLATSTOPH_CA   : Gridsize of cellular automaton in zonal direction
!      ADLONSTOPH_CA   : Gridsize of cellular automaton in meridional direction
!      LSTOPH_SPBS     : .T. to add spectral backscatter streamfunction perturbations
!      LSTOPH_JBCOR    : .T. to make SPBS perturbations vertically correlated similar to Jb statistics for vorticity
!      LSTOPH_UNCORR   : .T. to make SPBS perturbations vertically uncorrelated 
!      LSTOPH_UNIFORM  : .T. to make SPBS perturbations uniformly distributed, instead 
!                        of Gaussian distributed



REAL(KIND=JPRB),ALLOCATABLE:: RSTOPHU(:)
REAL(KIND=JPRB),ALLOCATABLE:: RSTOPHV(:)
REAL(KIND=JPRB),ALLOCATABLE:: RSTOPHT(:)
REAL(KIND=JPRB),ALLOCATABLE:: RSTOPHQ(:)
REAL(KIND=JPRB),ALLOCATABLE:: RSTOPHCA(:)

REAL(KIND=JPRB),ALLOCATABLE:: SQRTCORR(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: SPSTREAM(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: SPG_AMP(:)
REAL(KIND=JPRB),ALLOCATABLE:: PSMOOTH(:)

REAL(KIND=JPRB),ALLOCATABLE:: GPSTREAM(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: GPDIFF(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: GPTOTDISS(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: GPTOTDISS_SMOOTH(:,:,:)

INTEGER(KIND=JPIM),ALLOCATABLE:: PCELL(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: PWGHT(:,:)

INTEGER(KIND=JPIM) :: NFRSTOPH
INTEGER(KIND=JPIM) :: NFRSTOPH_SPBS
INTEGER(KIND=JPIM) :: NSTOCPHY
INTEGER(KIND=JPIM) :: NFORCESTART
INTEGER(KIND=JPIM) :: NFORCEEND
INTEGER(KIND=JPIM) :: NMINFORC,NMAXFORC
INTEGER(KIND=JPIM) :: NSTOCHOPT

REAL(KIND=JPRB) :: AMAGSTOPH
REAL(KIND=JPRB) :: ADLATSTOPH
REAL(KIND=JPRB) :: ADLONSTOPH

REAL(KIND=JPRB) :: ALPHA
REAL(KIND=JPRB) :: ALPHA_DEEP_CONV
REAL(KIND=JPRB) :: ALPHA_SHAL_CONV
REAL(KIND=JPRB) :: SLDISSFAC
REAL(KIND=JPRB) :: RATIO_BACKSCAT
REAL(KIND=JPRB) :: TOT_BACKSCAT
REAL(KIND=JPRB) :: REXPONENT

REAL(KIND=JPRB) :: AMAGSTOPH_CASBS
REAL(KIND=JPRB) :: ADLATSTOPH_CA
REAL(KIND=JPRB) :: ADLONSTOPH_CA

LOGICAL :: LSTOPH
LOGICAL :: LSTOPH_SPBS,LEXTRAFIELDS,LSTOPH_JBCOR,LSTOPH_UNCORR,LSTOPH_UNIFORM
LOGICAL :: LSTOPH_CASBS
LOGICAL :: LFORCENL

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
INTEGER(KIND=JPIM), PARAMETER :: ILIVES=32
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
INTEGER(KIND=JPIM), PARAMETER    :: ILIVES=32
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
INTEGER(KIND=JPIM), PARAMETER    :: ILIVES=32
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
INTEGER(KIND=JPIM), PARAMETER    :: ILIVES=32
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
INTEGER(KIND=JPIM), PARAMETER    :: ILIVES=32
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
INTEGER(KIND=JPIM), PARAMETER    :: ILIVES=32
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

END MODULE STOPH_MIX
