MODULE YOMPRAD

USE PARKIND1 , ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!----------------------------------------------------------------
!*    new radiation grid data structures
!----------------------------------------------------------------

! NRESOL_ID : transformation package resolution identifier
! NSMAX     : spectral truncation
! NASM0     : address in a spectral array of (m, n=m)
! MYMS      : actual wave numbers handled by this processor
! NDGLG     : number of latitude rows
! NDLON     : length of a row of latitude near equator
! NDGSAL    : Local version of NDGSA , always 1
! NDGENL    : Number of latitude rows for which this process has grid points
! NDGSAH    : 1-NROWIDE
! NDGENH    : NDGENL+NROWIDE
! NDGSAG    : Global version of NDGSA
! NDGENG    : Global version of NDGEN
! NDSUR1    : over dimensioning of NDLON for technical reasons (at least 2)
! NDLSUR    : NDLON+NDSUR1
! NDGSUR    : number of additional rows at each pole for semi-lagrangian
!           : interpolation
! MYFRSTACTLAT : first actual lat on this PE in grid-point space,
!              : it is nfrstlat(my_region_ns)
! MYLSTACTLAT  : last actual lat on this PE in grid-point space,
!              : it is nlstlat(my_region_ns)
! NGPTOT    : number of local grid points
! NGPTOTG   : total number of grid points
! NRGRI     : number of grid points on a latitude row
! NLOENG    : as above but extended at poles for SL interpolation
! GELAM     : radiation grid geographic longitude "lambda"
! GELAT     : radiation grid geographic latitude "theta"
! GESLO     : sine of geographic longitude "sin(lambda)"
! GECLO     : cosine of geographic longitude "cos(lambda)
! GEMU      : sine of geographic latitude "sin(theta)"
! RMU       : mu              sin(theta)
! RSQM2     : SQRT(R1MU2)     cos(theta)
! RLATIG    : arcsin(mu)      theta  GLOBAL VIEW
! RLATI     : arcsin(mu)      theta
! RIPI      : bi-cubic interpolation coefficients

TYPE RADIATION_GRID_STRUCT
INTEGER(KIND=JPIM)                            :: NRESOL_ID, NGPTOT, NGPTOTG, &
 & NGPTOTMX, NSPEC2, NSMAX, &
 & NPTRFLOFF, NUMP, NDLON, &
 & NDGSAL, NDGENL, NDGSAH, NDGENH, &
 & NDGLG, NDGSAG, NDGENG, NDLSUR, &
 & NFRSTLOFF, NDSUR1,NDGSUR, &
 & MYFRSTACTLAT, MYLSTACTLAT  
INTEGER(KIND=JPIM), POINTER, DIMENSION(:)     :: NRGRI, NLOENG, NPTRFRSTLAT, NFRSTLAT, &
 & NLSTLAT, MYMS, NASM0  
INTEGER(KIND=JPIM), POINTER, DIMENSION(:,:):: NSTA, NONL
REAL(KIND=JPRB),    POINTER, DIMENSION(:)  :: GELAM, GELAT, GECLO, GESLO, GEMU,&
                                             & RMU, RSQM2, RLATIG, RLATI
REAL(KIND=JPRB),    POINTER, DIMENSION(:,:):: RIPI
!----------------------------------------------------------------------------
CONTAINS
  PROCEDURE, PASS :: PRINT => PRINT_CONFIGURATION 
END TYPE RADIATION_GRID_STRUCT
!============================================================================

CONTAINS

SUBROUTINE PRINT_CONFIGURATION(SELF, KDEPTH, KOUTNO)
IMPLICIT NONE
CLASS(RADIATION_GRID_STRUCT), INTENT(IN) :: SELF
INTEGER                     , INTENT(IN) :: KDEPTH
INTEGER                     , INTENT(IN) :: KOUTNO

INTEGER :: IDEPTHLOC

IDEPTHLOC = KDEPTH+2

WRITE(KOUTNO,*) REPEAT(' ',KDEPTH   ) // 'model%yrml_phy_rad%radgrid : '
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NGPTOTMX = ', SELF%NGPTOTMX
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NSPEC2 = ', SELF%NSPEC2
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NSMAX = ', SELF%NSMAX
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NPTRFLOFF = ', SELF%NPTRFLOFF
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NUMP = ', SELF%NUMP
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NDLON = ', SELF%NDLON
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NDGSAL = ', SELF%NDGSAL
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NDGENL = ', SELF%NDGENL
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NDGSAH = ', SELF%NDGSAH
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NDGENH = ', SELF%NDGENH
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NDGLG = ', SELF%NDGLG
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NDGSAG = ', SELF%NDGSAG
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NDGENG = ', SELF%NDGENG
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NDLSUR = ', SELF%NDLSUR
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NFRSTLOFF = ', SELF%NFRSTLOFF
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NDSUR1 = ', SELF%NDSUR1
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NDGSUR = ', SELF%NDGSUR
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'MYFRSTACTLAT = ', SELF%MYFRSTACTLAT
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'MYLSTACTLAT = ', SELF%MYLSTACTLAT
IF (ASSOCIATED(SELF%NRGRI)) WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NRGRI ASSOCIATED OF SHAPE ', SHAPE(SELF%NRGRI), &
 &       ' SUM = ', SUM(SELF%NRGRI)
IF (ASSOCIATED(SELF%NLOENG)) WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NLOENG ASSOCIATED OF SHAPE ', SHAPE(SELF%NLOENG), &
 &       ' SUM = ', SUM(SELF%NLOENG)
IF (ASSOCIATED(SELF%NPTRFRSTLAT)) WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NPTRFRSTLAT ASSOCIATED OF SHAPE ', &
SHAPE(SELF%NPTRFRSTLAT), ' SUM = ', SUM(SELF%NPTRFRSTLAT)
IF (ASSOCIATED(SELF%NFRSTLAT)) WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NFRSTLAT ASSOCIATED OF SHAPE ', &
SHAPE(SELF%NFRSTLAT), ' SUM = ', SUM(SELF%NFRSTLAT)
IF (ASSOCIATED(SELF%NLSTLAT)) WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NLSTLAT ASSOCIATED OF SHAPE ', SHAPE(SELF%NLSTLAT), &
 &       ' SUM = ', SUM(SELF%NLSTLAT)
IF (ASSOCIATED(SELF%MYMS)) WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'MYMS ASSOCIATED OF SHAPE ', SHAPE(SELF%MYMS), &
 &       ' SUM = ', SUM(SELF%MYMS)
IF (ASSOCIATED(SELF%NASM0)) WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NASM0 ASSOCIATED OF SHAPE ', SHAPE(SELF%NASM0), &
 &       ' SUM = ', SUM(SELF%NASM0)
IF (ASSOCIATED(SELF%NSTA)) WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NSTA ASSOCIATED OF SHAPE ', SHAPE(SELF%NSTA), &
 &       ' SUM = ', SUM(SELF%NSTA)
IF (ASSOCIATED(SELF%NONL)) WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NONL ASSOCIATED OF SHAPE ', SHAPE(SELF%NONL), &
 &       ' SUM = ', SUM(SELF%NONL)
IF (ASSOCIATED(SELF%GELAM)) WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'GELAM ASSOCIATED OF SHAPE ', SHAPE(SELF%GELAM), &
 &       ' SUM = ', SUM(SELF%GELAM)
IF (ASSOCIATED(SELF%GELAT)) WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'GELAT ASSOCIATED OF SHAPE ', SHAPE(SELF%GELAT), &
 &       ' SUM = ', SUM(SELF%GELAT)
IF (ASSOCIATED(SELF%GECLO)) WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'GECLO ASSOCIATED OF SHAPE ', SHAPE(SELF%GECLO), &
 &       ' SUM = ', SUM(SELF%GECLO)
IF (ASSOCIATED(SELF%GESLO)) WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'GESLO ASSOCIATED OF SHAPE ', SHAPE(SELF%GESLO), &
 &       ' SUM = ', SUM(SELF%GESLO)
IF (ASSOCIATED(SELF%GEMU)) WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'GEMU ASSOCIATED OF SHAPE ', SHAPE(SELF%GEMU), &
 &       ' SUM = ', SUM(SELF%GEMU)
IF (ASSOCIATED(SELF%RMU)) WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'RMU ASSOCIATED OF SHAPE ', SHAPE(SELF%RMU), &
 &       ' SUM = ', SUM(SELF%RMU)
IF (ASSOCIATED(SELF%RSQM2)) WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'RSQM2 ASSOCIATED OF SHAPE ', SHAPE(SELF%RSQM2), &
 &       ' SUM = ', SUM(SELF%RSQM2)
IF (ASSOCIATED(SELF%RLATIG)) WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'RLATIG ASSOCIATED OF SHAPE ', SHAPE(SELF%RLATIG), &
 &       ' SUM = ', SUM(SELF%RLATIG)
IF (ASSOCIATED(SELF%RLATI)) WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'RLATI ASSOCIATED OF SHAPE ', SHAPE(SELF%RLATI), &
 &       ' SUM = ', SUM(SELF%RLATI)
IF (ASSOCIATED(SELF%RIPI)) WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'RIPI ASSOCIATED OF SHAPE ', SHAPE(SELF%RIPI), &
 &       ' SUM = ', SUM(SELF%RIPI)

END SUBROUTINE PRINT_CONFIGURATION

END MODULE YOMPRAD
