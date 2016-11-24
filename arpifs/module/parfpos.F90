MODULE PARFPOS

USE PARKIND1  ,ONLY : JPIM

USE PARDIM, ONLY : JPMXLE, JPMXGL

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

! === basic dimensions for Full POST-PROCESSING ===

!     JPOSDOM : Maximum number of horizontal (sub)domains
!     JPOSLEN : Maximum length of a (sub)domain name
!     JPOSDIR : Maximum length of the path (or prefix) for the output files
!     JPOSLE  : Maximum number of eta levels on the output subdomain
!     JPOSGL  : Maximum number of latitude rows of the output gaussian grid

!     JPOSSCVA: Maximum number of post-processable passive scalars
!     JPOSPHY : Maximum number of physical fields
!     JPOSSGP : Maximum number of surface gridpoint fields
!     JPOSCFU : Maximum number of cumulated fluxes
!     JPOSXFU : Maximum number of instantaneous fluxes
!     JPOS3P  : Maximum number of pp. pressure levels
!     JPOS3H  : Maximum number of pp. height (above orography) levels
!     JPOS3TH : Maximum number of pp. potential temperature levels
!     JPOS3PV : Maximum number of pp. potential vorticity levels
!     JPOS3S  : Maximum number of pp. eta levels
!     JPOS3I  : Maximum number of pp. temperature levels
!     JPOSSCVA: Maximum number of passive scalars
!     JPOSVX2 : Maximum number of free gp/sp upper air fields or extra surface fields
!     JPOSFSU : Maximum number of free gp/sp surface fields
!     JPOS3DF : Maximum number of 3D dynamic fields
!     JPOS2DF : Maximum number of 2D dynamic fields
!     JPOSDYN : Maximum number of dynamic fields
!     JPOSGHGFLX : Maximum number of post-processable greenhouse gases
!     JPOSTRACFLX : Maximum number of post-processable tracers (used for diagnostics only)
!     JPOSGHG : Maximum number of post-processable greenhouse gases
!     JPOSTRAC : Maximum number of post-processable tracers (used for diagnostics only)
!     JPOSAERO: Maximum number of post-processable aerosols
!     JPOSAOD:  Maximum number of post-processable Aerosol Optical Depths
!     JPOSPM:  Maximum number of post-processable Particulate Matter
!     JPOSERA40 : Maximum number of post-processable ERA40 GFL fields
!     JPOSNOGW  : Maximum number of post-processable noro gwd scheme fields
!     JPOSUVP : Maximum number of post-processable fields from UV processor
!     JPOSAEROUT: Maximum number of post-processable output aerosol fields
!     JPOSSAT   : Maximum number of post-processable simulated satellite fields
!     JPOSSFX   : Maximum number of PREP fields
!     JPOSEZDIAG: Maximum number of post-processable diag fields (EZDIAG)

!     JPFPWIDE : minimum width of halos for horizontal interpolations

INTEGER(KIND=JPIM), PARAMETER :: JPOSERA40=14
INTEGER(KIND=JPIM), PARAMETER :: JPOSNOGW=2
INTEGER(KIND=JPIM), PARAMETER :: JPOSDOM=15
INTEGER(KIND=JPIM), PARAMETER :: JPOSLEN=20
INTEGER(KIND=JPIM), PARAMETER :: JPOSDIR=180
INTEGER(KIND=JPIM), PARAMETER :: JPOSLE=JPMXLE
INTEGER(KIND=JPIM), PARAMETER :: JPOSGL=JPMXGL
INTEGER(KIND=JPIM), PARAMETER :: JPFPWIDE=3

INTEGER(KIND=JPIM), PARAMETER :: JPOSCFU=81
INTEGER(KIND=JPIM), PARAMETER :: JPOSXFU=64
INTEGER(KIND=JPIM), PARAMETER :: JPOS3P=75
INTEGER(KIND=JPIM), PARAMETER :: JPOS3H=127
INTEGER(KIND=JPIM), PARAMETER :: JPOS3TH=75
INTEGER(KIND=JPIM), PARAMETER :: JPOS3PV=75
INTEGER(KIND=JPIM), PARAMETER :: JPOS3I=75
INTEGER(KIND=JPIM), PARAMETER :: JPOS3F=75
INTEGER(KIND=JPIM), PARAMETER :: JPOS3S=JPOSLE
INTEGER(KIND=JPIM), PARAMETER :: JPOSSCVA=5
INTEGER(KIND=JPIM), PARAMETER :: JPOSGHG=3
INTEGER(KIND=JPIM), PARAMETER :: JPOSGHGFLX=6
INTEGER(KIND=JPIM), PARAMETER :: JPOSTRAC=10
INTEGER(KIND=JPIM), PARAMETER :: JPOSTRACFLX=10
INTEGER(KIND=JPIM), PARAMETER :: JPOSCHEM=66
INTEGER(KIND=JPIM), PARAMETER :: JPOSAERO=19
INTEGER(KIND=JPIM), PARAMETER :: JPOSAERO2=2*JPOSAERO
INTEGER(KIND=JPIM), PARAMETER :: JPOSAEROUT=17
INTEGER(KIND=JPIM), PARAMETER :: JPOSSAT=20
INTEGER(KIND=JPIM), PARAMETER :: JPOSAOD=12
INTEGER(KIND=JPIM), PARAMETER :: JPOSPM=3
INTEGER(KIND=JPIM), PARAMETER :: JPOSUVP=2
INTEGER(KIND=JPIM), PARAMETER :: JPOSVX2=70
INTEGER(KIND=JPIM), PARAMETER :: JPOSEZDIAG=20
! 15 + 1 (Soiltype) +2 (lai) +2(runoff)
! + 2 (Non-Hydro) + 4 (Modis-Albedo) + 3 (ocean T)
! 14 = 5 + 2 Anton + 5 Philippe + 2 (direct SW)
! + 5 for Tomas + 6 for land carbon
! + 7 for convective diagnostics
! + 3 downward clearsky SWand LW and direct beam radiation at sfc
! + 9 lakes (7 prognostics, 2 ancillary, GpB)
! + 15 acc precips3/6hr, inst:precip,ptype,pfrac,gust potevap,totcolSLW(RForbes)
! + 2 GPP/REC flux adjustment coefficients + 4 lightning (Lopez)
INTEGER(KIND=JPIM), PARAMETER :: JPOSFSU=28
INTEGER(KIND=JPIM), PARAMETER :: JPOSSFX=1000
INTEGER(KIND=JPIM), PARAMETER :: &
 & JPOSSGP=177+JPOSVX2+JPOSFSU+JPOSGHGFLX+JPOSTRACFLX+JPOSCHEM+JPOSAERO+ &
 & JPOSAOD+JPOSPM+JPOSUVP+10+5+2+2+3+2+5+6+7+3+1+9+16+2+4 
INTEGER(KIND=JPIM), PARAMETER :: JPOSPHY=JPOSSGP+JPOSCFU+JPOSXFU+JPOSSFX
INTEGER(KIND=JPIM), PARAMETER :: &
 & JPOS3DF=101+JPOSSCVA+JPOSVX2+JPOSAERO+JPOSGHG+JPOSTRAC+JPOSERA40+JPOSNOGW &
 &+JPOSUVP+JPOSAEROUT
INTEGER(KIND=JPIM), PARAMETER :: JPOS2DF=100+JPOSFSU+JPOSAERO2
INTEGER(KIND=JPIM), PARAMETER :: JPOSDYN=JPOS3DF+JPOS2DF+JPOSEZDIAG

!     ------------------------------------------------------------------
END MODULE PARFPOS
