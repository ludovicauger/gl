      MODULE YOMFPEZO


      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------


!*    variables related to postprocessing on ezone of output geometry

! NFPEL    : number of gridpoints  in local ezone
! NFPEX    : maximum number of gridpoints  in local ezone
! NFPEG    : number of gridpoints  in global ezone
! NFPSTAE  : start indexes of local extension zones within global extension zone
! NSTREFP  : number of processors for the DM computations of pp. ext. zone
! NFPEBLKS : number of blocks in local extension zone buffer
! NFPROMEL : max; lenght of a block in local extension zone buffer
! NSTAEFPB : start adresses of blocs in local extension zone buffer
! NLENEFPBL: lenght of local extension zone buffer
! EFPGM    : map-factor over local/global extension zone  
! EFPNORX  : compass (first component)  over local/global extension zone
! EFPNORY  : compass (second component)  over local/global extension zon
! EFPBUF   : ezone buffer of climatology (local)

! NSTAFPAUX: starting addresses of packets in fullpos auxilliary buffer
! NLENAUXFPBL: length of fullpos aux. buffer
! GFPAUXBUF: fullpos aux buffer 
! EZOBUF   : main ezone buffer
! EZOBUFAUX: auxilliary ezone buffer

! NSTAEDFPB : start adresses of blocs in local Ezone buffer of dynamical fields
! NSTAEPFPB : start adresses of blocs in local Ezone buffer of physical fields
! NLENEDFPBL: buffer lenght of Ezone dynamical fields
! NLENEPFPBL: buffer lenght of Ezone physical fields

! LMLEZO   : multitasking switch for ext zone computations

      INTEGER NFPEL
      INTEGER NFPEX
      INTEGER NFPEG
      INTEGER NSTREFP
      INTEGER NFPEBLKS
      INTEGER NFPROMEL
      INTEGER NLENEFPBL
      INTEGER NLENAUXFPBL
      INTEGER NLENEDFPBL
      INTEGER NLENEPFPBL
      LOGICAL LMLEZO
 
      INTEGER, ALLOCATABLE:: NFPSTAE(:)
      INTEGER, ALLOCATABLE:: NSTAFPAUX(:)
      INTEGER, ALLOCATABLE:: NSTAEFPB(:)
      INTEGER, ALLOCATABLE:: NSTAEDFPB(:)
      INTEGER, ALLOCATABLE:: NSTAEPFPB(:)
      REAL, ALLOCATABLE:: EFPGM(:)
      REAL, ALLOCATABLE:: EFPNORX(:)
      REAL, ALLOCATABLE:: EFPNORY(:)
      REAL, ALLOCATABLE:: EFPBUF(:)
      REAL, ALLOCATABLE:: GFPAUXBUF(:)
      REAL, ALLOCATABLE:: EZOBUF(:)
      REAL, ALLOCATABLE:: EZOBUFAUX(:)
!     ------------------------------------------------------------------
      END MODULE YOMFPEZO
