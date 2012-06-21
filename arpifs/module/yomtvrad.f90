      MODULE YOMTVRAD

      IMPLICIT NONE
      SAVE

!*

!     /YOMTVRAD/  J. PAILLEUX 90/11/30

! Rose Munro (Dec 1997) Add pointers for multiple satellite series, 
!                       id's and subtypes 
! Rose Munro (Jun 1998) Add QMAXRT, O3MAXRT and O3MINRT for new RT model
!

!     TABLES DEFINING ALL THE LOGISTICS FOR TOVS RADIANCE COMPUTATION.

!   COMMENTS:
!   --------

!     NIDSAT  : SAT. ID OF THE TWO SATELLITES TO BE PROCESSED
!     NIDSATS : SIMILAR TO NIDSAT, BUT FOR SATEM DATA
!     CIDSAT  : CORRESPONDING CHARECTER FORM
!     RADPRE  : PRESSURE LEVELS USED IN THE RAD. TRANSF. MODEL
!     MNRCH   : ACTUAL NUMBER OF CHANNELS USED FOR EACH TOVS CATEGORY
!     MCHNUM  : CHANNEL NUMBERS (NUMEROS) USED FOR EACH TOVS CATEGORY
!               FOR CLEAR RADIANCES IN EACH TOVS CATEGORY.
!     MSATIDLIST: LIST OF SAT BUFR ID AND CMA CODE TYPE, FOUND IN GLOBAL CMA.
!     VDZCOR  : SATEM THICKNESS CORRELATION MATRIX
!     OERRDZ  : SATEM THICKNESS OBSERVATION ERRORS
!     OERRPWCREL: SATEM PWC OBSERVATION ERROR, relative to SPWC
!     ORERPWC : SATEM PWC ROUND-OFF OBSERVATION ERROR
!     NJPPF   : number of tovs that the tovs-code is processing in one go
!     TMAXRT  : Validity bounds of RT-regression, MAX(T)
!     TMINRT  : Validity bounds of RT-regression, min(T)
!     QMAXRT  : Validity bounds of RT-regression, MAX(Q)
!     QMINRT  : Validity bounds of RT-regression, min(Q)
!     O3MAXRT : Validity bounds of RT-regression, MAX(O3)
!     O3MINRT : Validity bounds of RT-regression, min(O3)
!     O3CLRT  : OZONE climatology.
!     TOVSCVBG: TOVS control variable, background
!     TOVSCVER: TOVS control variable, standard deviation of error in bg
!     TOVSCVX : TOVS control variable, value
!     TOVSCVX5: TOVS control variable, trajectory
!     NVATOVINDX: Index to TOVS data in control variable
!     NVATOVOFF:  Offset to TOVS data in control variable
!     TVTSBGE_LAND : TOVS Ts background error, land
!     TVTSBGE_SEA  : TOVS Ts background error, sea
!     TVTSBGE_ICE  : TOVS Ts background error, ice

!  VARIABLES AND PARAMETERS USED AS DIMENSIONS IN THESE ARRAYS ARE
!  RESPECTIVELY DEFINED IN COMDECKS "YOMDIMO" AND "PARDIMO".

!      REAL RADPRE (NLSAT)
!      INTEGER MNRCH  (NMXSOBT,NMXAREA)
!      INTEGER MCHNUM (NMXTCHU,NMXSOBT,NMXAREA)

!      INTEGER MNDZL  (NMXSOBT,NMXAREA)
!      INTEGER MDZLNH (NDZLAY,NMXSOBT,NMXAREA)
!      INTEGER MDZLNL (NDZLAY,NMXSOBT,NMXAREA)
!      REAL VDZCOR(NDZLAY,NDZLAY,NMXSOBT,NMXAREA)
!      REAL OERRDZ(NDZLAY,2*JPSRET)
!      INTEGER MNPWCL  (NMXSOBT,NMXAREA)
!      INTEGER MPWCLNH (NDZLAY,NMXSOBT,NMXAREA)

      REAL,ALLOCATABLE:: RADPRE(:) 
      INTEGER,ALLOCATABLE:: MNRCH(:,:) 
      INTEGER,ALLOCATABLE:: MCHNUM(:,:,:) 
      INTEGER,ALLOCATABLE:: MSATIDLIST(:,:) 

      INTEGER,ALLOCATABLE:: MNDZL(:,:) 
      INTEGER,ALLOCATABLE:: MDZLNH(:,:,:) 
      INTEGER,ALLOCATABLE:: MDZLNL(:,:,:) 
      REAL,ALLOCATABLE:: VDZCOR(:,:,:,:) 
      REAL,ALLOCATABLE:: OERRDZ(:,:) 
      INTEGER,ALLOCATABLE:: MNPWCL(:,:) 
      INTEGER,ALLOCATABLE:: MPWCLNH(:,:,:) 
      INTEGER,ALLOCATABLE:: MPWCLNL(:,:,:) 

      REAL,ALLOCATABLE:: TMINRT(:) 
      REAL,ALLOCATABLE:: TMAXRT(:) 
      REAL,ALLOCATABLE:: QMAXRT(:) 
      REAL,ALLOCATABLE:: QMINRT(:) 
      REAL,ALLOCATABLE:: O3MAXRT(:) 
      REAL,ALLOCATABLE:: O3MINRT(:) 
      REAL,ALLOCATABLE:: O3CLRT(:) 
      REAL,ALLOCATABLE:: TOVSCVBG(:,:) 
      REAL,ALLOCATABLE:: TOVSCVER(:,:) 
      REAL,ALLOCATABLE:: TOVSCVX(:,:) 
      REAL,ALLOCATABLE:: TOVSCVX5(:,:) 
      INTEGER,ALLOCATABLE:: NVATOVINDX(:)
      INTEGER,ALLOCATABLE:: NVATOVOFF(:)
      INTEGER,ALLOCATABLE:: NVALCHAN(:,:)
      REAL TVTSBGE_LAND
      REAL TVTSBGE_SEA
      REAL TVTSBGE_ICE

      INTEGER, PARAMETER :: JPSATID=6 
      INTEGER NIDSAT(JPSATID) 
      INTEGER NIDSATS(JPSATID) 
      CHARACTER(LEN=8) CIDSAT(JPSATID,2) 
      CHARACTER(LEN=8) CIDSATS(JPSATID) 

      INTEGER NHULAY 
      INTEGER NJPPF , NJPNSAT
      REAL OERRPWCREL 
      REAL ORERPWC 

      INTEGER, PARAMETER :: JPFLAY=14 
      INTEGER, PARAMETER :: JPSLAY=7 
      INTEGER, PARAMETER :: JPSRET=3 
      INTEGER, PARAMETER :: JPSATL=30 

! Add pointer arrays which define which satellite series, id's and 
! subtypes are in the CMA. Also variables for passing dimension 
! information into SUADVAR. An id_list array is also included
! which contains corresponding pointers for rttov/area numbers.

      INTEGER  :: MSATDIM, MSUBDIM, MIDDIM
      INTEGER  :: MNSERIES
      INTEGER, ALLOCATABLE :: MKSERIES(:)
      INTEGER, ALLOCATABLE :: MNSATID(:),   MNSUBTYPE(:)
      INTEGER, ALLOCATABLE :: MKSATID(:,:), MKSUBTYPE(:,:)
      INTEGER, ALLOCATABLE :: MBSATID(:,:), MBSUBTYPE(:,:)
      INTEGER, ALLOCATABLE :: MID_LIST(:,:)  

!     ------------------------------------------------------------------

      END MODULE YOMTVRAD
