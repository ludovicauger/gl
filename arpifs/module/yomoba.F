      MODULE YOMOBA

      USE PARDIMO

      IMPLICIT NONE
      SAVE

!-----------------------------------------------------------------------
! CD YOMOBA : Observations arrays definition
! ---------   
! authors : Ph. CAILLE                   10/04/90
!           D. VASILJEVIC                20/04/90
!           Ph. CAILLE                   20/04/90
!           J. PAILLEUX                  22/04/90
!           J. PAILLEUX & D. VASILJEVIC  15/06/90
!           Ph. CAILLE                   01/04/96
!-----------------------------------------------------------------------
! ROBSAR : observations array
! ROBDD1 : real first data description record array
! ROBDD2 : real second data description record array
! MOBDD1 : integer first data description record array
! MOBDD2 : integer second data description record array
! COBDD1 : character first data description record array
! COBDD2 : character second data description record array
! MCMRLS : record length array ( for latitude rows ) 
! MOBPNT : pseudo-address of observations in robsar
! MPROTP : first obs. pseudo-obs. number in ROBSAR array for each obs. type
! MNBOTP : number of  observations in ROBSAR  for each observation type
! MUTILW : number of uses in CANARI for each observed parameter
! MAPOMM : for each obs., position number in ROBSAR depending on its category
!          (TOVS or non-TOVS)

! nota bene : pseudo-XXXXX = XXXXX - 1
!-----------------------------------------------------------------------
      INTEGER, PARAMETER :: JPDDRCH=1024 
      REAL,ALLOCATABLE:: ROBSAR(:) 
      REAL,ALLOCATABLE:: ROBDD1(:,:) 
      REAL,ALLOCATABLE:: ROBDD2(:,:) 

      INTEGER,ALLOCATABLE:: MOBDD1(:,:) 
      INTEGER,ALLOCATABLE:: MOBDD2(:,:) 

      CHARACTER(LEN=JPDDRCH),ALLOCATABLE:: COBDD1(:) 
      CHARACTER(LEN=JPDDRCH),ALLOCATABLE:: COBDD2(:) 

      INTEGER,ALLOCATABLE:: MCMRLS(:) 
      INTEGER,ALLOCATABLE:: MOBPNT(:) 
      INTEGER,ALLOCATABLE:: MAPOMM(:) 
      INTEGER,ALLOCATABLE:: MUTILW(:) 
      INTEGER MPROTP(JPNOTP) 
      INTEGER MNBOTP(JPNOTP) 


!-----------------------------------------------------------------------
      END MODULE YOMOBA
