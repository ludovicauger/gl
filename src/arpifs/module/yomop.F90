MODULE YOMOP

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

! NFDBREF:   data base reference number

! CNAMDB : data base name
! CIDDB  : data base id
! CNAMFS : file name in FDB (spectral fields)
! CNAMFG : file name in FDB (grid point fields)
! CNAMFD : field name in FDB

! CFNSH : pfn for trajectory spectral data file
! CFNTLSH : pfn for tangent linear trajectory spectral data file
! CFNPL : PFN FOR PRESSURE LEVEL SPECTRAL DATA FILE
! CFNVAREPS : pfn for accumulated fields for VAREPS
! CFNGG : pfn for trajectory grid point data file
! CFNRF : pfn for background=first guess/reference spectral data file
! CFNAN : pfn for analysis field during simulation spectral data file
! CFNGR : pfn for gradient field during simulation spectral data file
! CFNINSH : pfn for spectral part of increment field during simulation 
! CFNINGG : pfn for grid point part of increment field during simulation
! CFNFUN : pfn for total 4-D cost function (by simulations)
! CFNSNC : pfn for 4-D cost function (by wave number and simulations)
! CFNIT0 : pfn for total 4-D distance at t0 (by simulations)
! CFNPT0 : pfn for 4-D distance (at the begining, end of the minimisation
!                                and by wave number)
! CFNOPA : pfn for ECMWF operational analysis
! CFNDEP : pfn for model-ECMWF op. analysis departures.
! CFNISH : pfn for initial spectral data file
! CFNIGG : pfn for initial grid point data file
! CFNGSH : pfn for initial point of the minimization spectral data file
! CFNGGG : pfn for initial point of the minimization grid point data file
! CFNDDH : pfn for files produced by the DDH diagnostics.
! CFNHWF : pfn for history witness file
! CFNBS  : pfn for bias spectral data file (dig. filtered guess - guess)
! CFANS  : pfn for files containing only surface fields assimilation.
! CFNBGV : pfn for random background vector file
! CFNCGL : pfn for (scaled) eigenvector of the Hessian (CGL algorithm)
! CFNSKFY: pfn for 'y' vector of the simplified Kalman filter
! CFNSKFZ: pfn for 'z' vector of the simplified Kalman filter
! CFNFGI : pfn for background low resolution (incremental) SH
! CFNANI : pfn for analysis low resolution (incremental) SH
! CFNFGIG: pfn for background low resolution (incremental) GP
! CFNANIG: pfn for analysis low resolution (incremental) GP
! CFNTC  : pfn for radiation coefficients file for simplified radiation scheme
! CFNTRAJHRGRID: pfn for files containing the high resolution trajectory:
!                GRIB grid-point fields.
! CFNTRAJHRSPEC: pfn for files containing the high resolution trajectory:
!                GRIB upper air spectral fields.
! CFNTRAJHRSURF: pfn for files containing the high resolution trajectory:
!                GRIB surface fields.
! CFNTRAJHR    : pfn for files containing the high resolution trajectory:
!                ARPEGE files.
! CFNTRAJBGGRID: pfn for files containing the background:
!                GRIB grid-point fields.
! CFNTRAJBGSPEC: pfn for files containing the background:
!                GRIB upper air spectral fields.
! CFNTRAJBG    : pfn for files containing the background:
!                ARPEGE files.

! CNMCA  : name of standard frame of *FA*
! LINC   : incremental switch for files (true : hour, false : time step)
! LTIMEP0: switch for time written out on FA files : .t. => like a forecast.
! CFPATH : prefix for trajectory spectral data filename in output
! NLPATH : length of CFPATH
! NAGDIO : to read arpege DM grid point fields
! NADCIO : to read arpege DM matcont matdila fields
! NAROIO : to read arpege DM matrotc fields
! NBGOUT : number of grid points file for OUTPUT
! NBSOUT : number of spectral file for OUTPUT
! NCADFORM:format of *FA* frames in new limited area files
!          0=old format, 1=new format

CHARACTER :: CNAMDB*14
CHARACTER :: CIDDB*4
CHARACTER :: CNAMFS*11
CHARACTER :: CNAMFG*11
CHARACTER :: CNAMFD*16
CHARACTER :: CFNSH*210
CHARACTER :: CFNTLSH*16
CHARACTER :: CFNGG*16
CHARACTER :: CFNISH*16
CHARACTER :: CFNIGG*16
CHARACTER :: CFNPL*16
CHARACTER :: CFNVAREPS*16
CHARACTER :: CNMCA*16
CHARACTER :: CFNRF*16
CHARACTER :: CFANS*16
CHARACTER :: CFNAN*16
CHARACTER :: CFNGR*16
CHARACTER :: CFNINSH*16
CHARACTER :: CFNINGG*16
CHARACTER :: CFNFUN*16
CHARACTER :: CFNSNC*16
CHARACTER :: CFNIT0*16
CHARACTER :: CFNPT0*16
CHARACTER :: CFNHWF*16
CHARACTER :: CFNOPA*16
CHARACTER :: CFNDEP*20
CHARACTER :: CFNGSH*16
CHARACTER :: CFNGGG*16
CHARACTER :: CFNDDH*16
CHARACTER :: CFPATH*200
CHARACTER :: CFNBS*16
CHARACTER :: CFNBGV*16
CHARACTER :: CFNCGL*16
CHARACTER :: CFNFGI*16
CHARACTER :: CFNANI*16
CHARACTER :: CFNFGIG*16
CHARACTER :: CFNANIG*16
CHARACTER :: CFNSKFY*16
CHARACTER :: CFNSKFZ*16
CHARACTER :: CFNTC*16
CHARACTER :: CFNTRAJHRGRID*17
CHARACTER :: CFNTRAJHRSPEC*17
CHARACTER :: CFNTRAJHRSURF*20
CHARACTER :: CFNTRAJHR*16
CHARACTER :: CFNTRAJBGGRID*17
CHARACTER :: CFNTRAJBGSPEC*17
CHARACTER :: CFNTRAJBG*16

INTEGER(KIND=JPIM),ALLOCATABLE:: NAGDIO(:,:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NADCIO(:,:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NAROIO(:,:)

LOGICAL :: LINC
INTEGER(KIND=JPIM) :: NFDBREF
INTEGER(KIND=JPIM) :: NLPATH
INTEGER(KIND=JPIM) :: MAXFIELD
INTEGER(KIND=JPIM) :: NBGOUT
INTEGER(KIND=JPIM) :: NBSOUT
LOGICAL :: LTIMEP0

INTEGER(KIND=JPIM) :: NCADFORM

!     ------------------------------------------------------------------
END MODULE YOMOP
