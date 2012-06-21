      MODULE YOMGC

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------
!*    Grid point boundaries

      REAL,ALLOCATABLE:: RCORI(:) 
      REAL,ALLOCATABLE:: GEMU(:) 
      REAL,ALLOCATABLE:: GSQM2(:) 
      REAL,ALLOCATABLE:: GELAM(:) 
      REAL,ALLOCATABLE:: GELAT(:) 
      REAL,ALLOCATABLE:: GECLO(:) 
      REAL,ALLOCATABLE:: GESLO(:) 
      REAL,ALLOCATABLE:: GM(:) 
      REAL,ALLOCATABLE:: GOMVRL(:) 
      REAL,ALLOCATABLE:: GOMVRM(:) 
      REAL,ALLOCATABLE:: GNORDL(:) 
      REAL,ALLOCATABLE:: GNORDM(:) 
      REAL,ALLOCATABLE:: OROG(:) 
      REAL,ALLOCATABLE:: OROGL(:) 
      REAL,ALLOCATABLE:: OROGM(:) 
      REAL,ALLOCATABLE:: OROGLL(:) 
      REAL,ALLOCATABLE:: OROGMM(:) 
      REAL,ALLOCATABLE:: OROGLM(:) 
      REAL,ALLOCATABLE:: GAW(:) 
      INTEGER,ALLOCATABLE:: NGPLAT(:) 

! -    containing pointers

      REAL GCS 

!      ----------------------------------------------------------------
      END MODULE YOMGC
