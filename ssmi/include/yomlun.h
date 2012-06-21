C     ------------------------------------------------------------------
#ifdef DOC
C
C*    Logical units used by code
C
C     NULOUT :   output unit
C     NULNAM :   unit number for namelist
C     NORZUN :   UNIT NO. FOR TEMP HEIGHT ERROR CORRELATION
C     NCMAFL :   UNIT NUMBERS FOR CMA FILES
C     NULCL1 :   unit number for climatological fields (month before)
C     NULCL2 :   unit number for climatological fields (month after)
C     NTRJSH :   unit number for trajectory spectral data          WRTRA
C     NTRJGG :   unit number for trajectory grid-point data        WRTRA
C     NINMSH :   unit number for initial point of the minimization SUVAZX
C     NINMGG :   unit number for initial point of the minimization SUVAZX
C     NINISH :   unit number for initial spectral data             SUSPEC
C     NINIGG :   unit number for initial grid-point data           SUSPEC
C     NFGISH :   unit number for first-guess spectral data
C     NFGIGG :   unit number for first-guess grid-point data
C     NPOSSH :   output unit number (spectral fields)              CPREP1
C     NPOSGG :   output unit number (grid point fields)            CPREP1
C     NSPHMO :   unit number for conversion matrix (to normal mode space)
C     NHOUMO :   unit number for conversion matrix (from normal mode space)
C     NPINMI :   unit number for partially implicit NMI help arrays
C     NFREQ2 :   unit number for freqencies arrays FREQ and FREQ2 (YOMNMI)
C     NSAVSP :   unit number for saving spectral arrays           (CNMI)
C     NTIDE  :   unit number for the LFI file containing the total tendencies
C     NLTYPE :   unit number for LTYPGR, LTYPDB and LTYPTD arrays (YOMNMI)
C     NPDIRL :   unit number for post-processing directory listing
C     NPPPSH :   unit number for post-processed spherical harmonics WRPLPP
C     NPPGG  :   unit number for post-processed grid-point fields   WRPLPP
C     NFCER0 :   unit number for forecast errors on standard error grid
C     NFCERZ :   unit number for horizontally interpolated forecast errors
C                in field form.
C     NFCERH :   unit number for horizontally interpolated forecast errors
C                in line form.
C     NFCEVC :   unit number for compressed error climatology file
C     NFCSPG :   unit number for spectral first guess field
C
C     NFFUNC :   unit number for Fspalt(1,jlev,jvar) and Fspsur(1,1) with the
C                number of simulations.                             EVCOST
C     NFSPNC :   unit number for Fspalt(jlev,jvar,jn) and Fspsur(1,jn)
C                with the number of simulations.                    EVCOST
C     NFDIT0 :   unit number for global distance at t0 with the
C                number of simulations.                              SIM4D
C     NFSPT0 :   unit number for distance at t0 (by field and wave number)
C                at the begining and at the end of the minimisation COSTRA
C
C     NULZDID:   unit number for zonal diagnostics of dynamics (ZODIA).
C     NULZDIF:   unit number for zonal diagnostics of physical fluxes (ZODIA).
C
C     NULDILA:   unit number for dilatation matrix (SUDIL,DILAT,SPDILA)
C     NULCONT:   unit number for contraction matrix (SUDIL,DILAT,SPDILA)
C     NULROTS:   unit number for lower troncature rotation matrix (SUROT,SPORTS)
C     NULROTC:   unit number for upper troncature rotation matrix (SUROT,SPORTS)
C
C     NULLEG :   unit number for Legendre polynomials
C     NULCO  :   unit number for coupled fields (ICMCO)
C     NPODDH :   unit number for mask diagnostic files (DDH)
C     NULRCF :   unit number for restart control file
C     NULHWF :   unit number for history witness file
C     NBIAS  :   unit number for bias (dig. filt. guess - guess)
C
C     NEFLS  :   unit number for coupling ALADIN file
C     NEFLSS :   unit number for coupling ALADIN file (initialisation)
C
C     NULUSR1:   unit numbers for user defined files
C     NULDISP:   unit number for display file
C     NULSTAT:   unit number for status  file
C
C     NULASE :   unit number for CANARI statistics (forecast error s.d.)
C     NULASS :   unit number for CANARI statistics (analysis error s.d.)
C
C     NULUSR2
C     NULUSR3
C     NULUSR4
C     NULUSR5
C     NULTMP :   unit numbers for file opened and closed in the same routine
C
C     NULFPxx    unit numbers for Full-POS output files
C     NSCRTCH:   unit number for Full-POS scratch file (for in-line post-proc.)
C     NULFPOS:   unit number for Full-POS control file (end of post-processing
C                in conf. 001 ; auxilary namelist file in conf. 927)
C     NULDIA :   unit number for error diagnostics
C     NULERR :   unit number for comparison with reference run
C     NULREF :   unit number for storing reference run
C     NULTIM :   unit number for storing timing information for DM run
C     NULRAD :   unit number for writing radiation diagnostics
C     NUO3CH1:   unit number for reading ozone chemistry file 1
C     NUO3CH2:   unit number for reading ozone chemistry file 2
#endif
      COMMON /YOMLUNI/ 
     & NULOUT   , NULNAM   , NCMAFL(26), NPOSSH   , NPOSGG   ,
     & NSPHMO   , NHOUMO   , NPINMI   , NFREQ2   , NLTYPE   , NTIDE    ,
     & NTRJSH   , NTRJGG   , NINMSH   , NINMGG   , NINISH   , NINIGG   ,
     & NFGISH   , NFGIGG   , NPPPSH   , NPPGG    , NULTMP   , NFCER0   ,
     & NFCERZ   , NFCERH   , NFCEVC   , NFCSPG   , NPODDH   , NULLEG   ,
     & NORZUN   , NSAVSP   , NFFUNC   , NFSPNC   , NFDIT0   , NFSPT0   ,
     & NULZDID  , NULZDIF  , NULCL1   , NULCL2   , NULASE   , NULASS   ,
     & NULDILA  , NULCONT  , NULROTS  , NULROTC  , NULRCF   , NULHWF   ,
     & NULUSR1  , NULUSR2  , NULUSR3  , NULUSR4  , NULUSR5  , NULCO    ,
     & NEFLS    , NEFLSS   , NBIAS    , NPDIRL   , NULDISP  , NULSTAT  ,
     & NULFP01  , NULFP02  , NULFP03  , NULFP04  , NULFP05  , NULFP06  ,
     & NULFP07  , NULFP08  , NULFP09  , NULFP10  , NULFP11  , NULFP12  ,
     & NULFP13  , NULFP14  , NULFP15  , NULFPOS  , NSCRTCH  , NULDIA   ,
     & NULERR   , NULREF   , NULTIM   , NULRAD   , NUO3CH1  , NUO3CH2
C     ------------------------------------------------------------------
