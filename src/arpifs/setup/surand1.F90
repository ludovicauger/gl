SUBROUTINE SURAND1

!**** *SURAND1*  - Initialize stochastic physics parameters - part 1

!     Purpose.
!     --------
!           Initialize stochastic physics

!**   Interface.
!     ----------
!        *CALL* *SURAND1

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        COMMON YOMSTOPH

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
!        R Buizza and L Isaksen - ECMWF - 

!     Modifications.
!     --------------
!        Original : 98-01-01
!        M. Fisher: 99-04-16 Use SETRAN to set the random number seeds
!        J. Barkmeijer:00-11-06 Use LFORCENL to use perturbed tendencies
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        J.Berner 06-08-11 added stoch phys options for cellular automaton 
!                          backscatter and  spectral AR backscatter 

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LALLOPR, NPRINTLEV
USE YOMCST   , ONLY : RPI,RA,RDAY
USE YOMGEM   , ONLY : NGPTOT
USE YOMGRB   , ONLY : NENSFNB
USE YOMLUN   , ONLY : NULOUT, NULNAM
USE YOMDIM   , ONLY : NPROMA,NFLEVG,NGPBLKS,NSMAX,NSPEC2,NFLSUR
USE YOMDYN   , ONLY : TDT
USE YOMSTOPH , ONLY : LSTOPH, NSTOCPHY, NFRSTOPH, NFRSTOPH_SPBS, NSTOCHOPT, AMAGSTOPH,&
 & ADLATSTOPH, ADLONSTOPH, RSTOPHU, RSTOPHV, RSTOPHT,&
 & RSTOPHQ,  LFORCENL, NFORCESTART, NFORCEEND, & 
 & LSTOPH_SPBS,LEXTRAFIELDS,&
 & SPSTREAM, SPG_AMP, PSMOOTH, ALPHA, NMINFORC, NMAXFORC,  &
 & GPDIFF,  GPTOTDISS, GPTOTDISS_SMOOTH, GPSTREAM, &
 & SLDISSFAC, ALPHA_DEEP_CONV,ALPHA_SHAL_CONV,RATIO_BACKSCAT,TOT_BACKSCAT, & 
 & LSTOPH_CASBS, RSTOPHCA, AMAGSTOPH_CASBS, ADLATSTOPH_CA, REXPONENT, &
 & ADLONSTOPH_CA,  PCELL, PWGHT, INITIALIZE_CELLS
USE RANDOM_STREAMS, ONLY : YD_RANDOM_STREAM_STOCHPHYS, YD_RANDOM_STREAM_STOCHPHYS_CABS, & 
 & YD_RANDOM_STREAM_STOCHPHYS_SPBS

IMPLICIT NONE

#include "namstoph.h"

#include "fcttim.h"

!     ------------------------------------------------------------------

REAL(KIND=JPRB) ,DIMENSION(0:NSMAX) :: ZCHI

INTEGER(KIND=JPIM) :: IFIELDS,IN,IFILT,ICUTOFF,IIP,JJP
INTEGER(KIND=JPIM) :: JN, I, IU, ISPINUP, ISTEP

LOGICAL :: LLP
REAL(KIND=JPRB) :: ZGAMMAN,ZTAU,ZCONSTF0,ZSIGMA2_EPS,ZFACT
REAL(KIND=JPRB) :: Zafilt
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "posnam.intfb.h"
#include "setran.intfb.h"
#include "surand2.intfb.h"

!*    1. Set default values.
!     ----------------------

!     1.1 Set implicit default values for stochastic diabatic tendencies
!     LSTOPH     : logical, if .T. physical tendencies are perturbed
!     NSTOCPHY   : =1 if LSTOPH, otherwise =0
!     NFRSTOPH   : frequency (number of time steps) between two random 
!                  number generation calls
!     AMAGSTOPH  : magnitute of stochastic perturbation: denoting by
!                  p the tendency and by dp the tendency perturbation, then
!                  (1-AMAGSTOPH)<dp/p<(1+AMAGSTOPH)
!     ADLATSTOPH : latitudinal size of the box of grid points with the
!                  same random number (in degrees)
!     ADLONSTOPH : longitudinal size of the box of grid points with the
!                  same random number (in degrees)

!     1.2 Set implicit default values for CASBS and/or SPBS
!     NMINFORC        : Lowest wavenumber of streamfunction forcing
!     NMAXFORC        : Highest wavenumber of streamfunction forcing
!     ALPHA           : Autoregressive parameter 
!     ALPHA_DEEP_CONV : Entrainment cloud fraction for deep convection
!     ALPHA_SHAL_CONV : Entrainment cloud ascent fraction for shallow and mid-level convection
!     AMAGSTOPH_CASBS : Magnitude of forcing 
!     ADLATSTOPH_CA   : Gridsize of cellular automaton in zonal direction
!     ADLONSTOPH_CA   : Gridsize of cellular automaton in meridional direction
!     RATIO_BACKSCAT  : Backscatter ratio
!     TOT_BACKSCAT    : Total amount of backscattered energy
!     LSTOPH_CASBS    : .T. to add cellular automaton streamfunction perturbations
!     LSTOPH_SPBS     : .T. to add spectral backscatter streamfunction perturbations
!     LEXTRAFIELDS    : .T. to print extrafields


IF (LHOOK) CALL DR_HOOK('SURAND1',0,ZHOOK_HANDLE)
!     -----------------------------------------------------------------
!*    1.1 Set default values for stochastic diabatic tendencies
!     -----------------------------------------------------------------
LSTOPH=.FALSE.
NSTOCPHY=0
NFRSTOPH=6
AMAGSTOPH=0.5_JPRB
ADLATSTOPH=10._JPRB
ADLONSTOPH=10._JPRB
LFORCENL=.FALSE.
NFORCESTART=0
NFORCEEND=240

!     -----------------------------------------------------------------
!*    1.2 Set default values for spectral backscatter
!     -----------------------------------------------------------------
LSTOPH_SPBS=.FALSE.
LEXTRAFIELDS=.FALSE.

REXPONENT=-1.66_JPRB
TOT_BACKSCAT = 1.E-04_JPRB 
RATIO_BACKSCAT=5.E-03_JPRB 
NMINFORC=10
NMAXFORC=NSMAX-10 
ZTAU    =  2.E04_JPRB !decorrelation time scale !~6h => alpha=0.09
ALPHA   =  1._JPRB-TDT/ZTAU  
ZSIGMA2_EPS=1._JPRB/(12.0_JPRB*ALPHA)
ISPINUP=200

!     -----------------------------------------------------------------
!*    1.3 Set default values for cellular automaton stochastic backscatter
!     -----------------------------------------------------------------
LSTOPH_CASBS=.FALSE.
AMAGSTOPH_CASBS=2.0_JPRB
ADLATSTOPH_CA= 180._JPRB/NINT(90._JPRB*NSMAX/159) !do you want the integer division here?
ADLONSTOPH_CA= ADLATSTOPH_CA
IIP= NINT(360._JPRB/ADLONSTOPH_CA)
JJP= NINT(180._JPRB/ADLATSTOPH_CA)

	!     -----------------------------------------------------------------
!*    1.4 Set default values common to spectral backscatter and CASBS
!     -----------------------------------------------------------------
NFRSTOPH_SPBS=1
NSTOCHOPT=2  !updraft -scheme
SLDISSFAC= 3._JPRB

!     -----------------------------------------------------------------

IU = NULOUT

!*    2. Read Namelist
!     ----------------

CALL POSNAM(NULNAM,'NAMSTOPH')
READ(NULNAM,NAMSTOPH)

IF (NSTOCHOPT==1) THEN
  ALPHA_SHAL_CONV=2.6E-02_JPRB !changed from 2.2E-02_JPRB for CY31R1 
  ALPHA_DEEP_CONV=2.1E-03_JPRB !changed from 2.1E-03_JPRB 1/11/06
ELSEIF (NSTOCHOPT==2) THEN
  ALPHA_SHAL_CONV=2.0_JPRB
  ALPHA_DEEP_CONV=2.0_JPRB 
ENDIF


WRITE(NULOUT,'('' >> Sub SURAND1 ,,'')')

IF (LFORCENL) WRITE(NULOUT,'('' >> add perturbation to model tendencies '')')

!     -----------------------------------------------------------------
!     2.1  If LSTOPH=.T. stochastic physics, option:  stochastic diabatic tendencies
!     -----------------------------------------------------------------

LLP = NPRINTLEV >= 1.OR. LALLOPR

IF (LSTOPH) THEN
  WRITE(NULOUT,'('' Logical to control stochastic physics, LSTOPH='',L1)') LSTOPH  
  WRITE(NULOUT,'('' >> initializing stochastic physics, option: stochastic diabatic tendencies,'')')

  NSTOCPHY=1

  WRITE(NULOUT,'('' >> Setup for stochastic physics '')')
  WRITE(NULOUT,'('' Variables in common YOMSTOPH'')')
  WRITE(NULOUT,'('' Frequency of random generation NFRSTOPH ='',I10)')  NFRSTOPH  
  WRITE(NULOUT,'(&
   & '' Magnitude of stochastic perturbation AMAGSTOPH ='',E12.5)')&
   & AMAGSTOPH  
  WRITE(NULOUT,'('' Box size in lat (deg) ADLATSTOPH ='',E12.5)') ADLATSTOPH
  WRITE(NULOUT,'('' Box size in long (deg) ADLONSTOPH='',E12.5)') ADLONSTOPH

!*    2.1.1  Allocate 
!     ---------------

  ALLOCATE(RSTOPHU(NGPTOT))
  IF(LLP)WRITE(IU,9) 'RSTOPHU  ',SIZE(RSTOPHU  ),SHAPE(RSTOPHU  )
  ALLOCATE(RSTOPHV(NGPTOT))
  IF(LLP)WRITE(IU,9) 'RSTOPHV  ',SIZE(RSTOPHV  ),SHAPE(RSTOPHV  )
  ALLOCATE(RSTOPHT(NGPTOT))
  IF(LLP)WRITE(IU,9) 'RSTOPHT  ',SIZE(RSTOPHT  ),SHAPE(RSTOPHT  )
  ALLOCATE(RSTOPHQ(NGPTOT))
  IF(LLP)WRITE(IU,9) 'RSTOPHQ  ',SIZE(RSTOPHQ  ),SHAPE(RSTOPHQ  )

!*    2.1.2  Seed for random number generation
!       Generate a unique number from the date and the ensemble member
!       number (NENSFNB from yomgrb.h)
!     ----------------------------------------

  CALL SETRAN (NENSFNB,YD_RANDOM_STREAM_STOCHPHYS)

!       Generate first set of random numbers

ELSE
  ALLOCATE(RSTOPHU(NGPTOT))
  IF(LLP)WRITE(IU,9) 'RSTOPHU  ',SIZE(RSTOPHU  ),SHAPE(RSTOPHU  )
  ALLOCATE(RSTOPHV(NGPTOT))
  IF(LLP)WRITE(IU,9) 'RSTOPHV  ',SIZE(RSTOPHV  ),SHAPE(RSTOPHV  )
  ALLOCATE(RSTOPHT(NGPTOT))
  IF(LLP)WRITE(IU,9) 'RSTOPHT  ',SIZE(RSTOPHT  ),SHAPE(RSTOPHT  )
  ALLOCATE(RSTOPHQ(NGPTOT))
  IF(LLP)WRITE(IU,9) 'RSTOPHQ  ',SIZE(RSTOPHQ  ),SHAPE(RSTOPHQ  )
9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
ENDIF

!     -----------------------------------------------------------------
!     2.2  If LSTOPH_SPBS=.T. stochastic physics, option:  CASBS
!     -----------------------------------------------------------------
IF (LSTOPH_CASBS) THEN
  WRITE(NULOUT,'('' Logical to control stochastic physics, LSTOPH_CASBS='',L1)') LSTOPH_CASBS  
  WRITE(NULOUT,'('' >> initializing stochastic physics, option:  CASBS ,,'')')

  WRITE(NULOUT,'('' >> Setup for stochastic physics '')')
  WRITE(NULOUT,'('' Variables in common YOMSTOPH'')')
  WRITE(NULOUT,'(&
   & '' Magnitude of stochastic perturbation AMAGSTOPH_CASBS ='',E12.5)')&
   & AMAGSTOPH_CASBS
  WRITE(NULOUT,'('' Box size in lat (deg) ADLATSTOPH_CA ='',E12.5)') ADLATSTOPH_CA
  WRITE(NULOUT,'('' Box size in long (deg) ADLONSTOPH_CA='',E12.5)') ADLONSTOPH_CA

!*    2.1.1  Allocate 
!     ---------------

!*    2.2.1  Allocate CASBS only
!     --------------------------
  ALLOCATE(RSTOPHCA(NGPTOT))
  RSTOPHCA=0.0
  ALLOCATE(PCELL(IIP*4,JJP*4))
  ALLOCATE(PWGHT(IIP,JJP))

!*   2.2.2  Seed for random number generation
!       Generate a unique number from the date and the ensemble member
!       number (NENSFNB from yomgrb.h) and the processor element PE
!       initialise the cellular automaton by randomly seeding with living cell clumps
!     ----------------------------------------

  CALL SETRAN (NENSFNB,YD_RANDOM_STREAM_STOCHPHYS_CABS)
  CALL INITIALIZE_CELLS(PCELL,PWGHT,IIP,JJP)

ENDIF

!     -----------------------------------------------------------------
!     2.3  If LSTOPH_SPBS=.T. stochastic physics, option:  SPBS
!     -----------------------------------------------------------------
IF (LSTOPH_SPBS) THEN
  IF (NMINFORC>NMAXFORC) then 
    WRITE(NULOUT,'('' NMINFORC>NMAXFORC in surand1.F90'')')
  ENDIF

  WRITE(NULOUT,'('' Logical to control new stochastic physics, LSTOPH_SPBS='',L1)') LSTOPH_SPBS
  WRITE(NULOUT,'('' >> initializing stochastic physics, option:  SPBS ,,'')')

  WRITE(NULOUT,'('' >> Setup for stochastic physics '')')
  WRITE(NULOUT,'('' Variables in common YOMSTOPH'')')
  WRITE(NULOUT,'('' Backscatter ratio, RATIO_BACKSCAT '',E12.5)') RATIO_BACKSCAT
  WRITE(NULOUT,'('' Total backscattered energy, TOT_BACKSCAT '',E12.5)') TOT_BACKSCAT
  WRITE(NULOUT,'('' Exponent for energy spectra, REXPONENT ='',E12.5)') REXPONENT
  WRITE(NULOUT,'('' Minimal wavenumber of streamfunction forcing, NMINFORC ='',I10)') NMINFORC
  WRITE(NULOUT,'('' Maximal wavenumber of streamfunction forcing, NMAXFORC ='',I10)') NMAXFORC
  WRITE(NULOUT,'('' Decorrelation time of noise, ZTAU ='',E12.5)') ZTAU
  WRITE(NULOUT,'('' Variance of noise, ZSIGMA2_EPS  ='',E12.5)') ZSIGMA2_EPS
  IF (NSTOCHOPT==1) THEN
    WRITE(NULOUT,'('' massflux-scheme for calculation of dissipation rates'')') 
  ELSEif (NSTOCHOPT==2) THEN
    WRITE(NULOUT,'('' updraft scheme for calculation of dissipation rates'')') 
  ENDIF
  WRITE(NULOUT,'('' Frequency of random generation NFRSTOPH_SPBS ='',I10)')  NFRSTOPH  


!*    2.3.1  Allocate SPBS only
!     -------------------------
  ALLOCATE( SPSTREAM(NFLSUR, NSPEC2) ) 
  ALLOCATE( SPG_AMP(0:NSMAX) )
  ALLOCATE(RSTOPHCA(NGPTOT))
  SPSTREAM=  0._JPRB 
  WRITE(NULOUT,'(''autoregressive parameter ALPHA ='',E12.5)') ALPHA

!*    2.3.2.  More setup for stochastic backscatter: Set up forcing spectrum
!     ---------------------------------------------------------------------------
  ZCHI    =  0._JPRB
  do IN=NMINFORC,NMAXFORC !FORCE all wavenumber
    ZCHI(IN)=IN**REXPONENT 
  enddo
  
  ZGAMMAN  =  0._JPRB
  DO IN=NMINFORC,NMAXFORC
    ZGAMMAN= ZGAMMAN + IN*(IN+1)*(2*IN+1)*ZCHI(IN)**2
  ENDDO

  ZFACT=ALPHA
  ZCONSTF0=RA*SQRT(ZFACT*4._JPRB*RPI*TOT_BACKSCAT/(TDT*ZSIGMA2_EPS*ZGAMMAN))


  SPG_AMP(0) = 0.0
  DO JN=1,NSMAX
    IF ((JN>=NMINFORC).and.(JN<=NMAXFORC)) then 
      SPG_AMP(JN) = ZCONSTF0*ZCHI(JN)
    ELSE
      SPG_AMP(JN) = 0.0 !act here as initialisation
    ENDIF
  ENDDO   
  
   

!*   2.2.2  Seed for random number generation
!       Generate a unique number from the date and the ensemble member
!       number (NENSFNB from yomgrb.h) and the processor element PE
!       initialise the cellular automaton by randomly seeding with living cell clumps
!     ----------------------------------------

  CALL SETRAN (NENSFNB,YD_RANDOM_STREAM_STOCHPHYS_SPBS)
ENDIF


IF (LSTOPH_SPBS.OR.LSTOPH_CASBS) THEN
!     -----------------------------------------------------------------
!*    2.x.1  Allocate  fields common to SPBS and CASBS
!     -----------------------------------------------------------------
  WRITE(NULOUT,'('' Entrainment cloud fraction for deep convection, ALPHA_DEEP_CONV  ='',E12.5)') & 
    &  ALPHA_DEEP_CONV
  WRITE(NULOUT,'('' Entrainment cloud fraction for shallow convection, ALPHA_DEEP_CONV  ='',E12.5)') & 
    &  ALPHA_SHAL_CONV
  WRITE(NULOUT,'('' Factor for numerical dissipation from semi-Lagrangian scheme, SLDISSFAC  ='',E12.5)') & 
    &  SLDISSFAC

  IFIELDS= 2*NFLEVG  !  u and v 
  ALLOCATE( GPDIFF(NPROMA,IFIELDS,NGPBLKS) )
  ALLOCATE( GPTOTDISS(NPROMA,NFLEVG,NGPBLKS) )
  ALLOCATE( GPTOTDISS_SMOOTH(NPROMA,NFLEVG,NGPBLKS) )
  ALLOCATE( GPSTREAM(NPROMA,NFLEVG,NGPBLKS) )
  ALLOCATE( PSMOOTH(0:NSMAX) )
  
  GPTOTDISS= 0._JPRB
  GPSTREAM = 0._JPRB
  GPDIFF   = 0._JPRB

!*    2.x.2  More setup: Spectral filter for dissipation rates 
!     ---------------------------------------------------------
  IFILT= 30
  ICUTOFF= IFILT + 10
  Zafilt= 3._JPRB/(ICUTOFF*(ICUTOFF+1) - IFILT*(IFILT+1))
  WRITE(NULOUT,*) 'IFILT=',IFILT,'   ICUTOFF=',ICUTOFF

  DO IN=0,NSMAX
    IF(IN>=IFILT.AND.IN<=ICUTOFF) THEN
      PSMOOTH(IN)= EXP(-Zafilt*(IN*(IN+1)-IFILT*(IFILT+1)))
    ELSEIF (IN<IFILT) THEN
      PSMOOTH(IN)= 1._JPRB
    ELSE
      PSMOOTH(IN)= 0._JPRB
    ENDIF
  ENDDO

ENDIF

!SPIN UP
ISTEP=0_JPIM
IF (LSTOPH) THEN
   CALL SURAND2(ISTEP)
ENDIF
IF (LSTOPH_CASBS) THEN
  do i=1,2*ISPINUP
   CALL SURAND2(ISTEP)
  enddo
ELSEIF (LSTOPH_SPBS) THEN
  do i=1,ISPINUP
    CALL SURAND2(ISTEP)
  enddo
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SURAND1',1,ZHOOK_HANDLE)
END SUBROUTINE SURAND1
