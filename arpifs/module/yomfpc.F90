MODULE YOMFPC



#include "tsmbkind.h"

USE PARFPOS


IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Scientific and technical variables

! === TECHNICAL VARIABLES ===

!     CFPDIR : prefix (path) for the output files
!     CFPIDEN: identificator of the output files
!     CFPFMT : format of the output files ('MODEL', 'GAUSS', 'LELAM' or 'LALON')
!     CFPDOM, C1FPDOM : names of the subdomains
!     CFP3DF, C1FP3DF : names of the 3D dynamics fields to be post-processed
!     CFP3DFS,C1FP3DFS: names of the 3D dynamics fields to be post-processed on model levels
!     CFP3DFP,C1FP3DFP: names of the 3D dynamics fields to be post-processed on Pressure levels
!     CFP3DFH,C1FP3DFH: names of the 3D dynamics fields to be post-processed on H levels
!     CFP3DFT,C1FP3DFT: names of the 3D dynamics fields to be post-processed on THETA levels
!     CFP3DFV,C1FP3DFV: names of the 3D dynamics fields to be post-processed on PV levels
!     CFP2DF, C1FP2DF : names of the 2D dynamics fields to be post-processed
!     CFPPHY, C1FPPHY : names of the physical fields to be post-processed
!     CFPCFU, C1FPCFU : names of the cumulated fluxes fields to be post-processed
!     CFPXFU, C1FPXFU : names of the instantaneous fluxes fields to be post-proc
!     Remark: C1FPXXX=CFPXXX(1)//CFPXXX(2)//...//CFPXXX(JPOSXXX)
!      for XXX=DOM,3DF,2DF,PHY,CFU,XFU.

!     Variables used for ECMWF 

!     MFP3DFS: Gribcodes of the 3D dynamics fields to be post-processed on model levels (LFITS=true)
!     MFP3DFH: Gribcodes of the 3D dynamics fields to be post-processed on H levels (LFITH=true)
!     MFP3DFT: Gribcodes of the 3D dynamics fields to be post-processed on THETA levels (LFITT=true)
!     MFP3DFV: Gribcodes of the 3D dynamics fields to be post-processed on PV levels (LFITV=true)
!     MFP3DFP: Gribcodes of the 3D dynamics fields to be post-processed on P levels (LFITP=true)
!     MFP2DF : Gribcodes of the 2D dynamics fields to be post-processed
!     MFPPHY : Gribcodes of the physical fields to be post-processed 
!     MFPCFU : Gribcodes of the accumulated fields/fluxes to be post-proc.
!     MFPXFU : Gribcodes of the instantaneous fields/fluxes to be post-proc.

!     RFP3P  : post-processing pressure levels
!     RFP3H  : post-processing height (above orography) levels
!     RFP3TH : post-processing potential temperature levels
!     RFP3PV : post-processing potential vorticity levels
!     NRFP3S : post-processing eta levels (CONF. 927 only)

!     LFPCNT : control varying output variables according to time step
!     LFPNORM: print out the mean of each post-processed field for each
!              subdomain
!     LTRACEFP: trace for Full-POS
!     NFPGRIB : level of GRIB coding in output file ARPEGE/ALADIN.
!               0 : no packing at all
!               1 : standart GRIB encoding
!               2 : modified GRIB encoding 

!     LFPBACK : .TRUE. to return to initial geometry (case LFPSPEC)

!     NFPDOM : useful dimension of CFPDOM
!     NFP3DF : useful dimension of CFP3DF
!     NFP3DFS: useful dimension of CFP3DFS
!     NFP3DFH: useful dimension of CFP3DFH
!     NFP3DFT: useful dimension of CFP3DFT
!     NFP3DFV: useful dimension of CFP3DFV
!     NFP3DFP: useful dimension of CFP3DFP
!     NFP2DF : useful dimension of CFP2DF
!     NFPPHY : useful dimension of CFPPHY
!     NFPCFU : useful dimension of CFPCFU
!     NFPXFU : useful dimension of CFPXFU
!     NFP3P  : useful dimension of RFP3P
!     NFP3H  : useful dimension of RFP3H
!     NFP3TH : useful dimension of RFP3TH
!     NFP3PV : useful dimension of RFP3PV
!     NFP3S  : useful dimension of NRFP3S
!     LFPSPLIT:.TRUE. if split of fpos-postprocessing of dynamic fields
!     NFPSPLIT: number of dynamic fields to be postprocessed at a time
!     MFP3DYN : max. number of 3D-dynamic fields neeeded for LFPART2
!     MFP2DYN : max. number of 2D-dynamic fields neeeded for LFPART2
!     NFPTRSPLIT: ptr to actual postprocessing package of dyn. fields

!     The next keys are telling to create the primitive variables
!     it the don t exist in the model :
!     LFPNHPD : .TRUE. if pp of NH pressure departure is requested   
!     LFPNHVD : .TRUE. if pp of NH vertical divergence is requested
!     LFPNHVW : .TRUE. if pp of NH true vertical velocity is requested   
!     LFPHUM  : .TRUE. if pp of humidity is reqested
!     LFPWAT  : .TRUE. if pp of liquid water is reqested
!     LFPICE  : .TRUE. if pp of ice is reqested
!     LFPCFR  : .TRUE. if pp of cloud fraction is reqested
!     LFPO3   : .TRUE. if pp of ozone mixing ratio is requested

!     LFPGPQ : .TRUE. to compute gridpoint humidity rather than spectral
!     LFPGPL : .TRUE. to compute gridpoint liquid water rather than spectral
!     LFPGPI : .TRUE. to compute gridpoint ice rather than spectral
!     LFPGPA : .TRUE. to compute gridpoint cloud fraction rather than spectral
!     LFPGPO3: .TRUE. to compute gridpoint ozone rather than spectral

!     LFPLOSP: .TRUE. = Fill Ps array with Ps or Log(Ps), according to NLOSP ; 
!                       Fill Log(Ps) array always with Log(Ps)
!              .FALSE.= Fill Ps array always with Ps ;
!                       Fill Log(Ps) array with Ps or Log(Ps), according to NLOSP
!     LFPRH100 : .TRUE. to convert relative humidity in percent


! === SCIENTIFIC VARIABLES ===

!     LFPSPEC: =.T. if pp. dyn. fields are written out as spectral coefficients
!              =.F. if pp. dyn. fields are written out as grid point values.
!     LFIT2D : =1 if 2D dyn. pp. fields should be fited ; =0 otherwise
!     LFITP  : =1 if pp. fields on P levels should be fited ; =0 otherwise
!     LFITH  : =1 if pp. fields on H levels should be fited ; =0 otherwise
!     LFITT  : =1 if pp. fields on THETA levels should be fited ; =0 otherwise
!     LFITV  : =1 if pp. fields on PV levels should be fited ; =0 otherwise
!     LFITS  : =1 if pp. fields on eta levels should be fited ; =0 otherwise

!     LFPUVDZ: =.TRUE. if divergence and vorticity should be post-processed with
!                      respect to the wind components.
!     LFPUVKP: =.TRUE. if stream function and potential velocity should be
!                      post-processed with respect to the wind components ;
!                      other wise they are post-processed with respect to the
!                      divergence and the vorticity
!     NFPCLI : usage level for climatology
!              =0 no climatology
!              =1 orography and land-sea mask of output only
!              =2 all available climatological fields of the current month
!              =3 shifting mean from the climatological fields of the current
!                 month to the ones of the closest month
!     NDOMFP : Domain written on output file (for ALADIN only) :
!              = 1 for (C+I)+E with spectral fit
!              =-1 for (C+I)+E without spectral fit
!              = 0 for (C+I) only without spectral fit

!     NFPINDYN : type of interpolations for dynamical fields
!     NFPINPHY : type of interpolations for  physical fields
!                4 for bilinear, 12 for quadratic

!     LFPQ   : =.TRUE. if specific humidity is interpolated
!            : =.FALSE. if relative humidity is interpolated
!     LASQ   : =.TRUE. if ASQ set to 80% saturation

!     WSXI   : max. surface moisture in input
!     WDXI   : max. deep soil moisture in input
!     WSXO   : max. surface moisture in output
!     WDXO   : max. deep soil moisture in output
!     WCXO   : max. "climatological" moisture in output

!     LSNOWI : snow in the input file
!     LSNOWO : snow in the output file

!     FPBL   : Critical Thickness of PBL
!     RFPCORR: Critical orography difference for correcting surface
!              temperature through standart profile.
!     RFPCSAB: Critical sand percentage difference for computing relative 
!              soil moisture in ISBA
!     RFPCD2 : Critical soil depth difference for computing relative
!              soil moisture in ISBA
!     RFPMXZ : Non-critical maximum difference between interpolated
!              orography and output orography.
!     RFPVCAP: Minimum pressure of model level to provide an equatorial
!              cap in the computation of variables on constant PV surfaces
!     NFPLNPR : 0 => conventional formulation of (delta P), i.e. ln(P(l)/P(l-1))
!               1 => formulation of (delta P) used in non hydrostatic model,
!                    i.e. (P(l)-P(l-1))/SQRT(P(l)*P(l-1))
!     LFPRUBC : use radiative upper boundary condition in post-processing
!     LFPMOIS: Month allowed for climatology usage : 
!               .F. => month of the model (forecast)
!               .T. => month of the file
!     NFPINCR : Bogussing indicator ; =0 for no bogussing ; =1 for bogussing
!     LFPLAKE : .T. to overwrite created lakes or islands by climatology data.
!     NFPWIDMAX : Max. width for interpolation buffers

CHARACTER*(JPOSDIR) CFPDIR
CHARACTER*5 CFPFMT
CHARACTER*8 CFPIDEN
CHARACTER*(JPOSLEN) CFPDOM(JPOSDOM)
CHARACTER*12 CFP3DF(JPOS3DF)
CHARACTER*12 CFP3DFS(JPOS3DF)
CHARACTER*12 CFP3DFP(JPOS3DF)
CHARACTER*12 CFP3DFH(JPOS3DF)
CHARACTER*12 CFP3DFT(JPOS3DF)
CHARACTER*12 CFP3DFV(JPOS3DF)
CHARACTER*16 CFP2DF(JPOS2DF)
CHARACTER*16 CFPPHY(JPOSPHY)
CHARACTER*16 CFPCFU(JPOSCFU)
CHARACTER*16 CFPXFU(JPOSXFU)
CHARACTER*(12*JPOS3DF) C1FP3DF
CHARACTER*(12*JPOS3DF) C1FP3DFS
CHARACTER*(12*JPOS3DF) C1FP3DFP
CHARACTER*(12*JPOS3DF) C1FP3DFH
CHARACTER*(12*JPOS3DF) C1FP3DFT
CHARACTER*(12*JPOS3DF) C1FP3DFV
CHARACTER*(16*JPOS2DF) C1FP2DF
CHARACTER*(16*JPOSPHY) C1FPPHY
CHARACTER*(16*JPOSCFU) C1FPCFU
CHARACTER*(16*JPOSXFU) C1FPXFU
CHARACTER*(JPOSLEN*JPOSDOM) C1FPDOM
INTEGER_M :: MFP3DF(JPOS3DF)
INTEGER_M :: MFP3DFS(JPOS3DF)
INTEGER_M :: MFP3DFP(JPOS3DF)
INTEGER_M :: MFP3DFH(JPOS3DF)
INTEGER_M :: MFP3DFT(JPOS3DF)
INTEGER_M :: MFP3DFV(JPOS3DF)
INTEGER_M :: MFP2DF(JPOS2DF)
INTEGER_M :: MFPPHY(JPOSPHY)
INTEGER_M :: MFPCFU(JPOSCFU)
INTEGER_M :: MFPXFU(JPOSXFU)

REAL_B :: RFP3P(JPOS3P)
REAL_B :: RFP3H(JPOS3H)
REAL_B :: RFP3TH(JPOS3TH)
REAL_B :: RFP3PV(JPOS3PV)
INTEGER_M :: NRFP3S(JPOS3S)

INTEGER_M :: NFPDOM
INTEGER_M :: NFP3DF
INTEGER_M :: NFP3DFS
INTEGER_M :: NFP3DFP
INTEGER_M :: NFP3DFH
INTEGER_M :: NFP3DFT
INTEGER_M :: NFP3DFV
INTEGER_M :: NFP2DF
INTEGER_M :: NFPPHY
INTEGER_M :: NFPCFU
INTEGER_M :: NFPXFU
INTEGER_M :: NFP3P
INTEGER_M :: NFP3H
INTEGER_M :: NFP3TH
INTEGER_M :: NFP3PV
INTEGER_M :: NFP3S
INTEGER_M :: NFPGRIB
INTEGER_M :: NFPCLI
INTEGER_M :: NDOMFP
INTEGER_M :: NFPSPLIT
INTEGER_M :: MFP3DYN
INTEGER_M :: MFP2DYN
INTEGER_M :: NFPTRSPLIT
INTEGER_M :: NFPLNPR
INTEGER_M :: NFPINCR
INTEGER_M :: NFPINDYN
INTEGER_M :: NFPINPHY
REAL_B :: WSXI
REAL_B :: WDXI
REAL_B :: WSXO
REAL_B :: WDXO
REAL_B :: WCXO
REAL_B :: FPBL
REAL_B :: RFPCORR
REAL_B :: RFPCSAB
REAL_B :: RFPCD2
REAL_B :: RFPMXZ
REAL_B :: RFPVCAP
LOGICAL LFPBACK
LOGICAL LFPSPEC
LOGICAL LFIT2D
LOGICAL LFITP
LOGICAL LFITH
LOGICAL LFITT
LOGICAL LFITV
LOGICAL LFITS
LOGICAL LFPUVDZ
LOGICAL LFPUVKP
LOGICAL LFPQ
LOGICAL LSNOWI
LOGICAL LSNOWO
LOGICAL LFPNORM
LOGICAL LTRACEFP
LOGICAL LFPCNT
LOGICAL LASQ
LOGICAL LFPSPLIT
LOGICAL LFPNHPD
LOGICAL LFPNHVD
LOGICAL LFPNHVW
LOGICAL LFPMOIS
LOGICAL LFPHUM
LOGICAL LFPWAT
LOGICAL LFPICE
LOGICAL LFPCFR
LOGICAL LFPO3
LOGICAL LFPGPQ
LOGICAL LFPGPL
LOGICAL LFPGPI
LOGICAL LFPGPA
LOGICAL LFPGPO3
LOGICAL LFPRUBC
INTEGER_M :: NFPWIDMAX
LOGICAL LFPLOSP
LOGICAL LFPRH100
LOGICAL LFPLAKE
!     ------------------------------------------------------------------
END MODULE YOMFPC
