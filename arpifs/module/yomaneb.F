      MODULE YOMANEB

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Buffer for gridpoint workfile for analysis and new forecast errors

! NLENANEB              : length of buffer
! ANEBUF(NLENANEB)      : buffer
! NSTAANEB(NDGSA:NDGEN) : start adresses for packets within buffer
! NANEBU                : locates u errors in buffer
! NANEBV                : locates v errors in buffer
! NANEBZ                : locates geopotential errors in buffer
! NANEBQ                : locates Q errors in buffer
! NANEBT                : locates T errors in buffer
! NANEBVO               : locates vorticity errors in buffer
! NANEBO3               : locates ozone errors in buffer
! NANEBSP               : locates surface pressure errors in buffer
! NANEVARS              : number of analysis error variables

      INTEGER NLENANEB 
      INTEGER NANEBU 
      INTEGER NANEBV 
      INTEGER NANEBZ 
      INTEGER NANEBQ 
      INTEGER NANEBT 
      INTEGER NANEBVO 
      INTEGER NANEBO3
      INTEGER NANEBSP 
      INTEGER NANEVARS 

      REAL,ALLOCATABLE:: ANEBUF(:) 
      INTEGER,ALLOCATABLE:: NSTAANEB(:) 

!      containing pointers


!     ------------------------------------------------------------------
      END MODULE YOMANEB
