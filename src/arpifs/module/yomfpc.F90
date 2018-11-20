MODULE YOMFPC

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE PARFPOS, ONLY : JPOS2DF  ,JPOS3DF  ,JPOS3H   ,JPOS3P   ,JPOS3PV  , &
 & JPOS3S   ,JPOS3TH  ,JPOSCFU  ,JPOSDIR  ,JPOSLEN  ,JPOSDOM  , &
 & JPOSSGP  ,JPOSXFU  ,JPOS3I   ,JPOS3F

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Scientific and technical variables

! === TECHNICAL VARIABLES ===

!     CFPDIR : prefix (path) for the output files
!     CFPIDEN: identificator of the output files
!     CFPFMT : format of the output files ('MODEL','GAUSS','LELAM' or 'LALON')
!     CFPDOM, C1FPDOM : names of the subdomains
!     CFP3DF, C1FP3DF : names 3D dynamics fields to compute
!     CFP3DFS,C1FP3DFS: names 3D dynamics fields to compute on model levels
!     CFP3DFP,C1FP3DFP: names 3D dynamics fields to compute on Pressure levels
!     CFP3DFH,C1FP3DFH: names 3D dynamics fields to compute on H levels
!     CFP3DFT,C1FP3DFT: names 3D dynamics fields to compute on THETA levels
!     CFP3DFV,C1FP3DFV: names 3D dynamics fields to compute on PV levels
!     CFP3DFI,C1FP3DFI: names 3D dynamics fields to compute on T levels
!     CFP3DFF,C1FP3DFF: names 3D dynamics fields to compute on F levels
!     CFP2DF, C1FP2DF : names 2D dynamics fields to compute
!     CFPPHY, C1FPPHY : names of physical fields to be post-processed
!     CFPCFU, C1FPCFU : names of cumulated fluxes fields to be post-processed
!     CFPXFU, C1FPXFU : names of instantaneous fluxes fields to be post-proc
!     Remark: C1FPXXX=CFPXXX(1)//CFPXXX(2)//...//CFPXXX(JPOSXXX)
!      for XXX=DOM,3DF,2DF,PHY,CFU,XFU.

!     Variables used for ECMWF

!     MFP3DFS: Gribcodes of  3D dynamics fields to compute on model levels
!     MFP3DFH: Gribcodes of  3D dynamics fields to compute on H levels
!     MFP3DFT: Gribcodes of  3D dynamics fields to compute on THETA levels
!     MFP3DFV: Gribcodes of  3D dynamics fields to compute on PV levels
!     MFP3DFP: Gribcodes of  3D dynamics fields to compute on P levels
!     MFP3DFI: Gribcodes of  3D dynamics fields to compute on T levels
!     MFP3DFF: Gribcodes of  3D dynamics fields to compute on Flight levels
!     MFP2DF : Gribcodes of  2D dynamics fields to compute
!     MFPPHY : Gribcodes of  physical fields to processed

!     RFP3P  : post-processing pressure levels
!     RFP3H  : post-processing height (above orography) levels
!     RFP3TH : post-processing potential temperature levels
!     RFP3PV : post-processing potential vorticity levels
!     RFP3I : post-processing temperature levels
!     RFP3F  : post-processing height (above sea) levels
!     NRFP3S : post-processing eta levels (CONF. 927 only)

!     LFPCNT : control varying output variables according to time step
!     LTRACEFP: trace for Full-POS computations
!     LALLOFP : trace for Full-POS allocations/deallocations
!     NFPGRIB : level of GRIB coding in output file ARPEGE/ALADIN.
!               0 : no packing at all
!               1 : standart GRIB encoding
!               2 : modified GRIB encoding

!     NFPDOM : useful dimension of CFPDOM
!     NFP3DF : useful dimension of CFP3DF
!     NFP3DFS: useful dimension of CFP3DFS
!     NFP3DFH: useful dimension of CFP3DFH
!     NFP3DFT: useful dimension of CFP3DFT
!     NFP3DFV: useful dimension of CFP3DFV
!     NFP3DFP: useful dimension of CFP3DFP
!     NFP3DFI: useful dimension of CFP3DFI
!     NFP3DFF: useful dimension of CFP3DFF
!     NFP2DF : useful dimension of CFP2DF
!     NFPPHY : useful dimension of CFPPHY
!     NFPCFU : useful dimension of CFPCFU
!     NFPXFU : useful dimension of CFPXFU
!     NFP3P  : useful dimension of RFP3P
!     NFP3H  : useful dimension of RFP3H
!     NFP3I  : useful dimension of RFP3I
!     NFP3F  : useful dimension of RFP3F
!     NFP3TH : useful dimension of RFP3TH
!     NFP3PV : useful dimension of RFP3PV
!     NFP3S  : useful dimension of NRFP3S
!     NFP3I  : useful dimension of NRFP3I
!     NFPXLEV: max. number of pp. levels
!     NFPDPHY : maximum number of physical fields
!     NFPCHKDAT: date control of an existing post-precessing file
!                =0 no abort if date differs
!                =1 abort (default)
!     L_READ_MODEL_DATE: if: .TRUE. read date from the model
!     The next keys force variables to be primitive for the post-processing :
!     LFPNHPD : .TRUE. if pp of NH pressure departure
!     LFPNHVD : .TRUE. if pp of NH vertical divergence
!     LFPNHVW : .TRUE. if pp of NH true vertical velocity

!     LFPLOSP : .TRUE. = Fill Ps array with Log(Ps)
!     LFPRH100 : .TRUE. to convert relative humidity in percent

!     NMAXFPHOLD : Max dimension for FPHOLD cache, should correspond to the
!     number of different data streams. > 0 avoids readind the namelists over
!     and over again

! === SCIENTIFIC VARIABLES ===

!     NFIT*  : keys for spectral fit of post-processed fields
!              =0 if no spectral fit on this post-processing surface
!              =1 if spectral fit in the model geometry
!              =2 if spectral fit in the target geometries
!     NFITP  : P levels
!     NFITT  : THETA levels
!     NFITV  : PV levels
!     NFITI  : T levels
!     NFITF  : Flight levels
!     NFITH  : height levels
!     NFITS  : eta levels

!     LFITBETWEEN : Spectral fit between horizontal and lagged vertical interpolation
!                   which was implicitly done in the old 927 configuration.
!     LSATURCAP : Cap humididy to saturation between horizontal and lagged vertical interpolation
!                 which was done for ECMWF in the old 927 configuration.

!     NFPCLI : usage level for climatology
!              =0 no climatology
!              =1 orography and land-sea mask of output only
!              =2 all available climatological fields of the current month
!              =3 shifting mean from the climatological fields of the current
!                 month to the ones of the closest month

!     NFPINDYN : type of interpolations for dynamical fields
!     NFPINPHY : type of interpolations for  physical fields
!                4 for bilinear, 12 for quadratic

!     LFPQ   : =.TRUE. if specific humidity is interpolated
!            : =.FALSE. if relative humidity is interpolated

!     WSXI   : max. surface moisture in input
!     WDXI   : max. deep soil moisture in input
!     WSXO   : max. surface moisture in output
!     WDXO   : max. deep soil moisture in output

!     FPBL   : Critical Thickness of PBL
!     RFPCORR: Critical orography difference for correcting surface
!              temperature through standart profile.
!     RFPCSAB: Critical sand percentage difference for computing relative
!              soil moisture in ISBA
!     RFPCD2 : Critical soil depth difference for computing relative
!              soil moisture in ISBA
!     RFPVCAP: Minimum pressure of model level to provide an equatorial
!              cap in the computation of variables on constant PV surfaces
!     LFPISOPV : .T. => new diagnostic for computing an iso-PV level
!     NITERPV : Nb of vertical iter (1, 2 or 3) used in iso-PV level computing
!     LFPMOIS: Month allowed for climatology usage :
!               .F. => month of the model (forecast)
!               .T. => month of the file
!     NFPLAKE : To overwrite created lakes or islands by specific data :
!               0 => do not overwrite
!              -1 => overwrite with rhoughly interpolated data
!              +1 => overwrite with climatology
!     NFPCAPE : Kind of computation for CAPE & CIN :
!               1 => from bottom model layer
!               2 => from the most unstable layer
!               3 => from mto standart height (2 meters) as recomputed values
!               4 => from mto standart height (2 meters) out of fluxes
!                    (used for analysis)
!     LFPCAPEX : if true XFU fields used for CAPE&CIN computation (with NFPCAPE)
!     NFPSURFEX : Subcontract surface fields to SURFEX
!               0 => no subcontract
!               1 => transform native arp/ald surface fields to surfex fields
!                    and write out by surfex
!     LPUTZS    : if true "atmospheric" orography is imposed to surfex
!     NFPMASK   : number of masks for the interpolation of surface fields
!                 0 => no mask
!                 1 => land-sea mask
!                 2 => land mask, sea mask
!     LMOCONVAR  : if true mocon is computed from N-1 level parameters (for varpack use)
!     RENTRA     : entrainement coefficient, if 0, (default) no entrainement is performed,
!                  allows to have an even more complicated choice of options for cape computation
!     FPRHMIN,FPRHMAX: min and max allowed values for relative humidity in pp.
!     LFPML_STD  : multi-linear interpolations if T for interpolations using weights WSTD...
!     LFPML_LAN  : multi-linear interpolations if T for interpolations using weights WLAN...
!     LFPML_SEA  : multi-linear interpolations if T for interpolations using weights WSEA...
!     LFPML_SFX  : multi-linear interpolations if T for interpolations using weights for SURFEX...
!     RFPCR_STD  : coefficients for the ratio of mesh-sizes used if LFPML_STD=T
!     RFPCR_LAN  : coefficients for the ratio of mesh-sizes used if LFPML_LAN=T
!     RFPCR_SEA  : coefficients for the ratio of mesh-sizes used if LFPML_SEA=T
!     RFPCR_SFX  : coefficients for the ratio of mesh-sizes used if LFPML_SFX=T
!     LCRITSNOWTEMP: Use a critical surface temperature (0 C) to remove existing snow in input field
!     LISOT_ABOVEG: Set K[TB][NNN]ISOT_ALTIT to missing value when below the
!                   orography
!
!
! Options for Boyd biperiodization (daand, 02/2012)
!     NFPBOYD    : periodization with Boyd's windowing method
!                  0 = splines
!                  1 = Boyd's windowing method
!
! Options to validate the move of the biperiodicization code :
!     NFPSFXINT  : 0 = 4 point interpolation for PREP fields, 1 = boxed average
!     NFPSFXWRT  : 0 = Write PREP fields; 1 = write interpolated fields
!     LFPPACKING : Enable/disable packing/unpacking of model fields before doing inline post-processing
!     LWIDER_DOM : key in order to allow post-processing over wider arrival domains
!                  than the departure domain. 
!     RWIDOM

! Options for Interoperability IFS+TESSEL -> ARPEGE/AROME+ISBA
!     TSRESERV1  : Icing temperature for surface soil frost
!     TSRESERV2  : Icing temperature for deep    soil frost
!     TDELTA1    : Threshold of icing temperature for surface soil frost
!     TDELTA2    : Threshold of icing temperature for deep    soil frost
!     NFPSWI     : Soil water or frost interpolation method for interoperability (from TESSEL to ISBA)
!                  0 = Interpolate relative soil water content
!                      Interpolate frost from soil water, according to the following formula :
!                      p = 3*Teta**2 + 2*Teta**3
!                      where p denotes the proportion of frost inside the whole soil wetness
!                      Teta  = (Tlue-T0)/(2*delta) - 0.5
!                      Tlue  = temperature of the layer (surface or deep soil) 
!                      T0    = Icing temperature of the layer (resp. TSRESERV1 or TSRESERV2)
!                      delta = threshold of T0 (resp. TDELTA1 or TDELTA2)
!                  1 = Interpolate Soil Wetness Index then scale following the so-called "OI trick"
!                  2 = Interpolate Soil Wetness Index then scale with Leaf Area Index
!                      Interpolate frost from Soil Wetness Index, according to the following formula :
!                      p = (1-sin(Teta))/2
!                      where p denotes the proportion of frost inside the whole soil wetness
!                      Teta     = Pi * (Tlue-T0)/(2*delta)
!                      Tlue  = temperature of the layer (surface or deep soil) 
!                      T0    = Icing temperature of the layer (resp. TSRESERV1 or TSRESERV2)
!                      delta = threshold of T0 (resp. TDELTA1 or TDELTA2)

! Options for Interoperability SURFEX -> ISBA
!    RWPITPN : minimum deep soil temperature for melting of frozen water
!    RWPITPX : maximum deep soil temperature for melting of frozen water
!    RSNSTPN : minimum deep soil temperature for melting of snow
!    RSNSTPX : minimum deep soil temperature for melting of snow
!    RSNSMOD : Reference snow depth for normalization

CHARACTER (LEN = JPOSDIR) ::  CFPDIR
CHARACTER (LEN = 5) ::  CFPFMT
CHARACTER (LEN = 8) ::  CFPIDEN
CHARACTER (LEN = JPOSLEN) ::  CFPDOM(JPOSDOM)
CHARACTER (LEN = 12) ::  CFP3DF(JPOS3DF)
CHARACTER (LEN = 12) ::  CFP3DFS(JPOS3DF)
CHARACTER (LEN = 12) ::  CFP3DFP(JPOS3DF)
CHARACTER (LEN = 12) ::  CFP3DFH(JPOS3DF)
CHARACTER (LEN = 12) ::  CFP3DFT(JPOS3DF)
CHARACTER (LEN = 12) ::  CFP3DFV(JPOS3DF)
CHARACTER (LEN = 12) ::  CFP3DFI(JPOS3DF)
CHARACTER (LEN = 12) ::  CFP3DFF(JPOS3DF)
CHARACTER (LEN = 16) ::  CFP2DF(JPOS2DF)
CHARACTER (LEN = 16) ::  CFPPHY(JPOSSGP)
CHARACTER (LEN = 16) ::  CFPCFU(JPOSCFU)
CHARACTER (LEN = 16) ::  CFPXFU(JPOSXFU)
CHARACTER (LEN = 12*JPOS3DF) :: C1FP3DF
CHARACTER (LEN = 12*JPOS3DF) :: C1FP3DFS
CHARACTER (LEN = 12*JPOS3DF) :: C1FP3DFP
CHARACTER (LEN = 12*JPOS3DF) :: C1FP3DFH
CHARACTER (LEN = 12*JPOS3DF) :: C1FP3DFT
CHARACTER (LEN = 12*JPOS3DF) :: C1FP3DFV
CHARACTER (LEN = 12*JPOS3DF) :: C1FP3DFI
CHARACTER (LEN = 12*JPOS3DF) :: C1FP3DFF
CHARACTER (LEN = 16*JPOS2DF) :: C1FP2DF
CHARACTER (LEN = 16*JPOSSGP) :: C1FPPHY
CHARACTER (LEN = 16*JPOSCFU) :: C1FPCFU
CHARACTER (LEN = 16*JPOSXFU) :: C1FPXFU
CHARACTER (LEN = JPOSLEN*JPOSDOM) :: C1FPDOM
LOGICAL :: L_READ_MODEL_DATE
INTEGER(KIND=JPIM) :: MFP3DFS(JPOS3DF)
INTEGER(KIND=JPIM) :: MFP3DFP(JPOS3DF)
INTEGER(KIND=JPIM) :: MFP3DFH(JPOS3DF)
INTEGER(KIND=JPIM) :: MFP3DFT(JPOS3DF)
INTEGER(KIND=JPIM) :: MFP3DFV(JPOS3DF)
INTEGER(KIND=JPIM) :: MFP3DFI(JPOS3DF)
INTEGER(KIND=JPIM) :: MFP3DFF(JPOS3DF)
INTEGER(KIND=JPIM) :: MFP2DF(JPOS2DF)
INTEGER(KIND=JPIM) :: MFPPHY(JPOSSGP)

REAL(KIND=JPRB) :: RFP3P(JPOS3P)
REAL(KIND=JPRB) :: RFP3H(JPOS3H)
REAL(KIND=JPRB) :: RFP3TH(JPOS3TH)
REAL(KIND=JPRB) :: RFP3PV(JPOS3PV)
REAL(KIND=JPRB) :: RFP3I(JPOS3I)
REAL(KIND=JPRB) :: RFP3F(JPOS3F)
INTEGER(KIND=JPIM) :: NRFP3S(JPOS3S)

INTEGER(KIND=JPIM) :: NFPDOM
INTEGER(KIND=JPIM) :: NFP3DF
INTEGER(KIND=JPIM) :: NFP3DFS
INTEGER(KIND=JPIM) :: NFP3DFP
INTEGER(KIND=JPIM) :: NFP3DFH
INTEGER(KIND=JPIM) :: NFP3DFT
INTEGER(KIND=JPIM) :: NFP3DFV
INTEGER(KIND=JPIM) :: NFP3DFI
INTEGER(KIND=JPIM) :: NFP3DFF
INTEGER(KIND=JPIM) :: NFP2DF
INTEGER(KIND=JPIM) :: NFPPHY
INTEGER(KIND=JPIM) :: NFPCFU
INTEGER(KIND=JPIM) :: NFPXFU
INTEGER(KIND=JPIM) :: NFP3P
INTEGER(KIND=JPIM) :: NFP3H
INTEGER(KIND=JPIM) :: NFP3TH
INTEGER(KIND=JPIM) :: NFP3PV
INTEGER(KIND=JPIM) :: NFP3I
INTEGER(KIND=JPIM) :: NFP3S
INTEGER(KIND=JPIM) :: NFP3F
INTEGER(KIND=JPIM) :: NFPGRIB
INTEGER(KIND=JPIM) :: NFPCLI
INTEGER(KIND=JPIM) :: NFPINDYN
INTEGER(KIND=JPIM) :: NFPINPHY
INTEGER(KIND=JPIM) :: NFPCAPE
REAL(KIND=JPRB) :: WSXI
REAL(KIND=JPRB) :: WDXI
REAL(KIND=JPRB) :: WSXO
REAL(KIND=JPRB) :: WDXO
REAL(KIND=JPRB) :: FPBL
REAL(KIND=JPRB) :: RFPCORR
REAL(KIND=JPRB) :: RFPCSAB
REAL(KIND=JPRB) :: RFPCD2
REAL(KIND=JPRB) :: RFPVCAP
REAL(KIND=JPRB) :: RENTRA
REAL(KIND=JPRB) :: FPRHMIN
REAL(KIND=JPRB) :: FPRHMAX
INTEGER(KIND=JPIM) :: NFITP
INTEGER(KIND=JPIM) :: NFITT
INTEGER(KIND=JPIM) :: NFITV
INTEGER(KIND=JPIM) :: NFITI
INTEGER(KIND=JPIM) :: NFITF
INTEGER(KIND=JPIM) :: NFITH
INTEGER(KIND=JPIM) :: NFITS
INTEGER(KIND=JPIM) :: NFPSWI
LOGICAL :: LFITBETWEEN
LOGICAL :: LSATURCAP
LOGICAL :: LFPQ
LOGICAL :: LTRACEFP
LOGICAL :: LALLOFP
LOGICAL :: LFPCNT
LOGICAL :: LFPNHPD
LOGICAL :: LFPNHVD
LOGICAL :: LFPNHVW
LOGICAL :: LFPMOIS
LOGICAL :: LFPLOSP
LOGICAL :: LFPRH100
LOGICAL :: LMOCONVAR
LOGICAL :: LPUTZS
LOGICAL :: LFPISOPV
LOGICAL :: LFPCAPEX
LOGICAL :: LFPML_STD
LOGICAL :: LFPML_LAN
LOGICAL :: LFPML_SEA
LOGICAL :: LFPML_SFX
LOGICAL :: LFPCLSTOGMV
INTEGER(KIND=JPIM) :: NFPBOYD
LOGICAL :: LCRITSNOWTEMP
LOGICAL            :: LWIDER_DOM
REAL(KIND=JPRB)    :: RWIDOM
REAL(KIND=JPRB) :: RWPITPN
REAL(KIND=JPRB) :: RWPITPX
REAL(KIND=JPRB) :: RSNSTPN
REAL(KIND=JPRB) :: RSNSTPX
REAL(KIND=JPRB) :: RSNSMOD
REAL(KIND=JPRB) :: TSRESERV1
REAL(KIND=JPRB) :: TSRESERV2
REAL(KIND=JPRB) :: TDELTA1
REAL(KIND=JPRB) :: TDELTA2
LOGICAL :: LISOT_ABOVEG
REAL(KIND=JPRB) :: RFPCR_STD(2)
REAL(KIND=JPRB) :: RFPCR_LAN(2)
REAL(KIND=JPRB) :: RFPCR_SEA(2)
REAL(KIND=JPRB) :: RFPCR_SFX(2,4)
INTEGER(KIND=JPIM) :: NFPLAKE
INTEGER(KIND=JPIM) :: NFPXLEV
INTEGER(KIND=JPIM) :: NFPDPHY
INTEGER(KIND=JPIM) :: NFPSURFEX
INTEGER(KIND=JPIM) :: NFPMASK
INTEGER(KIND=JPIM) :: NFPCHKDAT
INTEGER(KIND=JPIM) :: NITERPV
INTEGER(KIND=JPIM) :: NFPSFXINT = 0
INTEGER(KIND=JPIM) :: NFPSFXWRT = 0
INTEGER(KIND=JPIM) :: NMAXFPHOLD
LOGICAL            :: LFPPACKING


!     ------------------------------------------------------------------
END MODULE YOMFPC

