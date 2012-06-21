      MODULE YOMLUN

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Logical units used by code

!     NULOUT :   output unit
!     NULNAM :   unit number for namelist
!     NORZUN :   UNIT NO. FOR TEMP HEIGHT ERROR CORRELATION
!     NCMAFL :   UNIT NUMBERS FOR CMA FILES
!     NULCL1 :   unit number for climatological fields (month before)
!     NULCL2 :   unit number for climatological fields (month after)
!     NTRJSH :   unit number for trajectory spectral data          WRTRA
!     NTRJGG :   unit number for trajectory grid-point data        WRTRA
!     NINMSH :   unit number for initial point of the minimization SUVAZX
!     NINMGG :   unit number for initial point of the minimization SUVAZX
!     NINISH :   unit number for initial spectral data             SUSPEC
!     NINIGG :   unit number for initial grid-point data           SUSPEC
!     NFGISH :   unit number for first-guess spectral data
!     NFGIGG :   unit number for first-guess grid-point data
!     NPOSSH :   output unit number (spectral fields)              CPREP1
!     NPOSGG :   output unit number (grid point fields)            CPREP1
!     NSPHMO :   unit number for conversion matrix (to normal mode space)
!     NHOUMO :   unit number for conversion matrix (from normal mode space)
!     NPINMI :   unit number for partially implicit NMI help arrays
!     NFREQ2 :   unit number for freqencies arrays FREQ and FREQ2 (YOMNMI)
!     NSAVSP :   unit number for saving spectral arrays           (CNMI)
!     NTIDE  :   unit number for the LFI file containing the total tendencies
!     NLTYPE :   unit number for LTYPGR, LTYPDB and LTYPTD arrays (YOMNMI)
!     NPDIRL :   unit number for post-processing directory listing
!     NPPPSH :   unit number for post-processed spherical harmonics WRPLPP
!     NPPGG  :   unit number for post-processed grid-point fields   WRPLPP
!     NFCER0 :   unit number for forecast errors on standard error grid
!     NFCERZ :   unit number for horizontally interpolated forecast errors
!                in field form.
!     NFCERH :   unit number for horizontally interpolated forecast errors
!                in line form.
!     NFCEVC :   unit number for compressed error climatology file
!     NFCSPG :   unit number for spectral first guess field

!     NFFUNC :   unit number for Fspalt(1,jlev,jvar) and Fspsur(1,1) with the
!                number of simulations.                             EVCOST
!     NFSPNC :   unit number for Fspalt(jlev,jvar,jn) and Fspsur(1,jn)
!                with the number of simulations.                    EVCOST
!     NFDIT0 :   unit number for global distance at t0 with the
!                number of simulations.                              SIM4D
!     NFSPT0 :   unit number for distance at t0 (by field and wave number)
!                at the begining and at the end of the minimisation COSTRA

!     NULZDID:   unit number for zonal diagnostics of dynamics (ZODIA).
!     NULZDIF:   unit number for zonal diagnostics of physical fluxes (ZODIA).

!     NULDILA:   unit number for dilatation matrix (SUDIL,DILAT,SPDILA)
!     NULCONT:   unit number for contraction matrix (SUDIL,DILAT,SPDILA)
!     NULROTS:   unit number for lower troncature rotation matrix (SUROT,SPORTS)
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
!     NULDIA :   unit number for error diagnostics
!     NULERR :   unit number for comparison with reference run
!     NULREF :   unit number for storing reference run
!     NULTIM :   unit number for storing timing information for DM run
!     NULRAD :   unit number for writing radiation diagnostics
!     NUO3CH1:   unit number for reading ozone chemistry file 1
!     NUO3CH2:   unit number for reading ozone chemistry file 2
!     NTCSR  :   unit number for fields of radiation coefficients
      INTEGER NULOUT 
      INTEGER NULNAM 
      INTEGER NCMAFL(26) 
      INTEGER NPOSSH 
      INTEGER NPOSGG 
      INTEGER NSPHMO 
      INTEGER NHOUMO 
      INTEGER NPINMI 
      INTEGER NFREQ2 
      INTEGER NLTYPE 
      INTEGER NTIDE 
      INTEGER NTRJSH 
      INTEGER NTRJGG 
      INTEGER NINMSH 
      INTEGER NINMGG 
      INTEGER NINISH 
      INTEGER NINIGG 
      INTEGER NFGISH 
      INTEGER NFGIGG 
      INTEGER NPPPSH 
      INTEGER NPPGG 
      INTEGER NULTMP 
      INTEGER NFCER0 
      INTEGER NFCERZ 
      INTEGER NFCERH 
      INTEGER NFCEVC 
      INTEGER NFCSPG 
      INTEGER NPODDH 
      INTEGER NULLEG 
      INTEGER NORZUN 
      INTEGER NSAVSP 
      INTEGER NFFUNC 
      INTEGER NFSPNC 
      INTEGER NFDIT0 
      INTEGER NFSPT0 
      INTEGER NULZDID 
      INTEGER NULZDIF 
      INTEGER NULCL1 
      INTEGER NULCL2 
      INTEGER NULASE 
      INTEGER NULASS 
      INTEGER NULDILA 
      INTEGER NULCONT 
      INTEGER NULROTS 
      INTEGER NULROTC 
      INTEGER NULRCF 
      INTEGER NULHWF 
      INTEGER NULUSR1 
      INTEGER NULUSR2 
      INTEGER NULUSR3 
      INTEGER NULUSR4 
      INTEGER NULUSR5 
      INTEGER NULCO 
      INTEGER NEFLS 
      INTEGER NEFLSS 
      INTEGER NBIAS 
      INTEGER NPDIRL 
      INTEGER NULDISP 
      INTEGER NULSTAT 
      INTEGER NULFP01 
      INTEGER NULFP02 
      INTEGER NULFP03 
      INTEGER NULFP04 
      INTEGER NULFP05 
      INTEGER NULFP06 
      INTEGER NULFP07 
      INTEGER NULFP08 
      INTEGER NULFP09 
      INTEGER NULFP10 
      INTEGER NULFP11 
      INTEGER NULFP12 
      INTEGER NULFP13 
      INTEGER NULFP14 
      INTEGER NULFP15 
      INTEGER NULFPOS 
      INTEGER NSCRTCH 
      INTEGER NULDIA 
      INTEGER NULERR 
      INTEGER NULREF 
      INTEGER NULTIM 
      INTEGER NULRAD 
      INTEGER NUO3CH1 
      INTEGER NUO3CH2 
      INTEGER NTCSR 
!     ------------------------------------------------------------------
      END MODULE YOMLUN
