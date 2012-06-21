MODULE YOMPRAD


#include "tsmbkind.h"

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
!              : it is nfrstlat(myseta)
! MYLSTACTLAT  : last actual lat on this PE in grid-point space,
!              : it is nlstlat(myseta)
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
! RIPI0     : bi-cubic interpolation coefficients
! RIPI1     : bi-cubic interpolation coefficients
! RIPI2     : bi-cubic interpolation coefficients


TYPE RADIATION_GRID_STRUCT
  INTEGER_M                            :: NRESOL_ID, NGPTOT, NGPTOTG, &
                                        & NGPTOTMX, NSPEC2, NSMAX, &
                                        & NPTRFLOFF, NUMP, NDLON, &
                                        & NDGSAL, NDGENL, NDGSAH, NDGENH, &
                                        & NDGLG, NDGSAG, NDGENG, NDLSUR, &
                                        & NFRSTLOFF, NDSUR1,NDGSUR, &
                                        & MYFRSTACTLAT, MYLSTACTLAT
  INTEGER_M, POINTER, DIMENSION(:)     :: NRGRI, NLOENG, NPTRFRSTLAT, NFRSTLAT, &
                                        & NLSTLAT, MYMS, NASM0
  INTEGER_M, POINTER, DIMENSION(:,:)   :: NSTA, NONL
  REAL_B,    POINTER, DIMENSION(:)     :: GELAM, GELAT, GECLO, GESLO, GEMU, &
                                        & RMU, RSQM2, RLATIG, RLATI, &
                                        & RIPI0, RIPI1, RIPI2
END TYPE RADIATION_GRID_STRUCT

TYPE(RADIATION_GRID_STRUCT) :: RADGRID

!----------------------------------------------------------------
!*    radiation on demand comms data structures
!----------------------------------------------------------------

LOGICAL LRADONDEM
LOGICAL LRADONDEM_ACTIVE
INTEGER_M :: NFIXRADFLD(2)
INTEGER_M,ALLOCATABLE :: MASK_RI1(:)
INTEGER_M,ALLOCATABLE :: MASK_RI2(:)
INTEGER_M,ALLOCATABLE :: MASK_RO1(:)
INTEGER_M,ALLOCATABLE :: MASK_RO2(:)

!----------------------------------------------------------------
!*    radiation interpolation/load balancing data structures
!----------------------------------------------------------------

! NRIRINT  : INTERPOLATION INTERVAL FOR LOCAL LATITUDES
! NRFRSTOFF: OFFSET TO FIRST COURSE POINT FROM FIRST FINE POINT
! NRLASTOFF: OFFSET TO FIRST COURSE POINT FROM LAST  FINE POINT
! NRIMAX   : NUMBER OF COURSE POINTS FOR LOCAL LATITUDES
! NRIMAXT  : TOTAL NUMBER OF COURSE POINTS IN THIS PROCESSOR
! NRIMAXLT : TOTAL NUMBER OF COURSE POINTS TO BE PROCESSED BY THIS PROC
! NRLPRCS  : NUMBER OF PROCESSORS REQUIRED FOR LOAD BALANCING
! NRIMAXLA : LOAD BALANCING DATA - SETA OF PROCESSOR TO COMMUNICATE WITH
! NRIMAXLB : LOAD BALANCING DATA - SETB OF PROCESSOR TO COMMUNICATE WITH
! NRIMAXLN : LOAD BALANCING DATA - NUMBER OF COURSE POINTS TO SND/RCV
! NRCNEEDW : NUMBER OF COURSE POINTS NEEDED ON WESTERN END OF LOCAL LATS
! NRCNEEDE : NUMBER OF COURSE POINTS NEEDED ON EASTERN END OF LOCAL LATS
! NRCSNDW  : NUMBER OF WESTERN COURSE POINTS TO SEND TO LOCAL PROCS
! NRCSNDE  : NUMBER OF EASTERN COURSE POINTS TO SEND TO LOCAL PROCS
! NRCRCVW  : NUMBER OF WESTERN COURSE POINTS TO RCV FROM LOCAL PROCS
! NRCRCVE  : NUMBER OF WESTERN COURSE POINTS TO RCV FROM LOCAL PROCS
! NRCSNDT  : TOTAL NUMBER OF COURSE POINTS TO SEND TO LOCAL PROCESSORS
! NRCRCVT  : TOTAL NUMBER OF COURSE POINTS TO RCV FROM LOCAL PROCESSORS
! NRCRCVWO : OFFSET OF WESTERN BOUNDARY COURSE POINTS IN BOUNDARY ARRAY
! NRCRCVEO : OFFSET OF EASTERN BOUNDARY COURSE POINTS IN BOUNDARY ARRAY

! LODBGRADI: DEBUGGING FLAG, EACH PROCESSOR WILL DUMP ABOVE INFO TO A
!            PER PROCESSOR FILE CALLED 'debug_aaa_bbb' 
!            where aaa=MYSETA and bbb=MYSETB
! LODBGRADL: DEBUGGING FLAG, EACH PROCESSOR WILL DUMP LOAD BALANCING
!            ARRAYS as above

! NRLBCHUNKS: NUMBER OF BLOCKING LOOPS FOR LOAD-BALANCING COMMS
! NRLRCHUNKS: NUMBER OF BLOCKING LOOPS FOR LOAD-BALANCING COMMS (RESTORING)
! NRLBPOINTS: MAX NUMBER OF POINTS FOR LOAD-BALANCING COMMS
! NRLRPOINTS: MAX NUMBER OF POINTS FOR LOAD-BALANCING COMMS (RESTORING)
! NRLBDATA  : NUMBER OF DATA VALUES PER LOAD-BALANCING POINT 
! NRLRDATA  : NUMBER OF DATA VALUES PER LOAD-BALANCING POINT (RESTORING)

LOGICAL LODBGRADI
LOGICAL LODBGRADL
INTEGER_M :: NRLBCHUNKS
INTEGER_M :: NRLRCHUNKS
INTEGER_M :: NRLBPOINTS
INTEGER_M :: NRLRPOINTS
INTEGER_M :: NRLBDATA
INTEGER_M :: NRLRDATA
INTEGER_M, PARAMETER :: JPMAXLOADP=32
INTEGER_M,ALLOCATABLE:: NRIRINT(:)
INTEGER_M,ALLOCATABLE:: NRFRSTOFF(:,:)
INTEGER_M,ALLOCATABLE:: NRLASTOFF(:,:)
INTEGER_M,ALLOCATABLE:: NRIMAX(:,:)
INTEGER_M :: NRIMAXT
INTEGER_M :: NRIMAXLT
INTEGER_M :: NRLPRCS
INTEGER_M :: NRIMAXLA(JPMAXLOADP)
INTEGER_M :: NRIMAXLB(JPMAXLOADP)
INTEGER_M :: NRIMAXLN(JPMAXLOADP)
INTEGER_M,ALLOCATABLE:: NRCNEEDW(:,:)
INTEGER_M,ALLOCATABLE:: NRCNEEDE(:,:)
INTEGER_M,ALLOCATABLE:: NRCSNDW(:,:,:)
INTEGER_M,ALLOCATABLE:: NRCSNDE(:,:,:)
INTEGER_M,ALLOCATABLE:: NRCRCVW(:,:,:)
INTEGER_M,ALLOCATABLE:: NRCRCVE(:,:,:)
INTEGER_M,ALLOCATABLE:: NRCSNDT(:,:)
INTEGER_M,ALLOCATABLE:: NRCRCVT(:,:)
INTEGER_M,ALLOCATABLE:: NRCRCVWO(:,:,:)
INTEGER_M,ALLOCATABLE:: NRCRCVEO(:,:,:)
END MODULE YOMPRAD
