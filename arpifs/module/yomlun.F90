MODULE YOMLUN


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Logical units used by code

!     NULOUT :   output unit
!     NULNAM :   unit number for namelist
!     NCMAFL :   UNIT NUMBERS FOR OCEAN COUPLER FILES
!     NULCL1 :   unit number for climatological fields (month before)
!     NULCL2 :   unit number for climatological fields (month after)
!     NTRJSH :   unit number for trajectory spectral data          WRTRA
!     NINMSH :   unit number for initial point of the minimization SUVAZX
!     NINISH :   unit number for initial spectral data             SUSPEC
!     NINIGG :   unit number for initial grid-point data           SUSPEC
!     NFGISH :   unit number for first-guess spectral data
!     NFGIGG :   unit number for first-guess grid-point data
!     NPOSSH :   output unit number (spectral fields)              CPREP1
!     NFREQ2 :   unit number for freqencies arrays FREQ and FREQ2 (YOMNMI)
!     NSAVSP :   unit number for saving spectral arrays           (CNMI)
!     NTIDE  :   unit number for the LFI file containing the total tendencies
!     NLTYPE :   unit number for LTYPGR, LTYPDB and LTYPTD arrays (YOMNMI)
!     NPDIRL :   unit number for post-processing directory listing
!     NPPPSH :   unit number for post-processed spherical harmonics WRPLPP

!     NFFUNC :   unit number for Fspalt(1,jlev,jvar) and Fspsur(1,1) with the
!                number of simulations.                             EVCOST
!     NFSPNC :   unit number for Fspalt(jlev,jvar,jn) and Fspsur(1,jn)
!                with the number of simulations.                    EVCOST
!     NFDIT0 :   unit number for global distance at t0 with the
!                number of simulations.                              SIM4D
!     NFSPT0 :   unit number for distance at t0 (by field and wave number)
!                at the begining and at the end of the minimisation COSTRA


!     NULDILA:   unit number for dilatation matrix (SUDIL,DILAT,SPDILA)
!     NULCONT:   unit number for contraction matrix (SUDIL,DILAT,SPDILA)
!     NULROTC:   unit number for upper troncature rotation matrix (SUROT,SPORTS)

!     NULLEG :   unit number for Legendre polynomials
!     NULCO  :   unit number for coupled fields (ICMCO)
!     NPODDH :   unit number for mask diagnostic files (DDH)
!     NULRCF :   unit number for restart control file
!     NULHWF :   unit number for history witness file
!     NBIAS  :   unit number for bias (dig. filt. guess - guess)

!     NEFLS  :   unit number for coupling ALADIN file
!     NEFLSS :   unit number for coupling ALADIN file (initialisation)

!     NULUSR1:   unit numbers for user defined files
!     NULDISP:   unit number for display file
!     NULSTAT:   unit number for status  file

!     NULASE :   unit number for CANARI statistics (forecast error s.d.)
!     NULASS :   unit number for CANARI statistics (analysis error s.d.)

!     NULUSR2
!     NULUSR3
!     NULUSR4
!     NULUSR5
!     NULTMP :   unit numbers for file opened and closed in the same routine

!     NULFPxx    unit numbers for Full-POS output files
!     NSCRTCH:   unit number for Full-POS scratch file (for in-line post-proc.)
!     NULFPOS:   unit number for Full-POS control file (end of post-processing
!                in conf. 001 ; auxilary namelist file in conf. 927)
!     NULERR :   unit number for comparison with reference run
!     NULREF :   unit number for storing reference run
!     NULRAD :   unit number for writing radiation diagnostics
!     NUO3CH1:   unit number for reading ozone chemistry file 1
!     NUO3CH2:   unit number for reading ozone chemistry file 2
!     NTCSR  :   unit number for fields of radiation coefficients
!     NSCATAB    SCAT. SIGMA0 TABLE
!     NSCASIG    SCAT. SIGMA0 BIAS CORRECTION
!     NSCASPE    SCAT. SPEED BIAS CORRECTION

INTEGER_M :: NULOUT
INTEGER_M :: NULNAM
INTEGER_M :: NCMAFL(10)
INTEGER_M :: NPOSSH
INTEGER_M :: NFREQ2
INTEGER_M :: NLTYPE
INTEGER_M :: NTIDE
INTEGER_M :: NTRJSH
INTEGER_M :: NINMSH
INTEGER_M :: NINISH
INTEGER_M :: NINIGG
INTEGER_M :: NFGISH
INTEGER_M :: NFGIGG
INTEGER_M :: NPPPSH
INTEGER_M :: NULTMP
INTEGER_M :: NPODDH
INTEGER_M :: NULLEG
INTEGER_M :: NSAVSP
INTEGER_M :: NFFUNC
INTEGER_M :: NFSPNC
INTEGER_M :: NFDIT0
INTEGER_M :: NFSPT0
INTEGER_M :: NULCL1
INTEGER_M :: NULCL2
INTEGER_M :: NULASE
INTEGER_M :: NULASS
INTEGER_M :: NULDILA
INTEGER_M :: NULCONT
INTEGER_M :: NULROTC
INTEGER_M :: NULRCF
INTEGER_M :: NULHWF
INTEGER_M :: NULUSR1
INTEGER_M :: NULUSR2
INTEGER_M :: NULUSR3
INTEGER_M :: NULUSR4
INTEGER_M :: NULUSR5
INTEGER_M :: NULCO
INTEGER_M :: NEFLS
INTEGER_M :: NEFLSS
INTEGER_M :: NBIAS
INTEGER_M :: NPDIRL
INTEGER_M :: NULDISP
INTEGER_M :: NULSTAT
INTEGER_M :: NULFP01
INTEGER_M :: NULFP02
INTEGER_M :: NULFP03
INTEGER_M :: NULFP04
INTEGER_M :: NULFP05
INTEGER_M :: NULFP06
INTEGER_M :: NULFP07
INTEGER_M :: NULFP08
INTEGER_M :: NULFP09
INTEGER_M :: NULFP10
INTEGER_M :: NULFP11
INTEGER_M :: NULFP12
INTEGER_M :: NULFP13
INTEGER_M :: NULFP14
INTEGER_M :: NULFP15
INTEGER_M :: NULFPOS
INTEGER_M :: NSCRTCH
INTEGER_M :: NULERR
INTEGER_M :: NULREF
INTEGER_M :: NULRAD
INTEGER_M :: NUO3CH1
INTEGER_M :: NUO3CH2
INTEGER_M :: NTCSR
INTEGER_M :: NSCATAB
INTEGER_M :: NSCASIG
INTEGER_M :: NSCASPE
!     ------------------------------------------------------------------
END MODULE YOMLUN
