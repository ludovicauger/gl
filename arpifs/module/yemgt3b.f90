      MODULE YEMGT3B

      IMPLICIT NONE
      SAVE

! ------------------------------------------------------
!   GT3BUF (NLENGT3B) : Buffer for lateral boundary fields.
!         it is just a local buffer          
!   NLENGT3B : Length of the  buffer for lateral boundary fields.
!   NEDLST   : Nb. of points in E+I area (local var.) 

!   NBZONLW,NBZONLE (JGL,MYSETB) = Number of x points in a row of I
!   NELOENG ((JGL,MYSETB)        = Number of points in a row of E
! *****************************************************************************


      INTEGER,ALLOCATABLE:: NBZONLW(:) 
      INTEGER,ALLOCATABLE:: NBZONLE(:) 
      INTEGER,ALLOCATABLE:: NELOEN(:) 
      INTEGER,ALLOCATABLE:: NBZONC(:) 

!*   Buffer for Lateral boundary field arrays.

      INTEGER NLENGT3B 
      INTEGER NEDLST 

      REAL,ALLOCATABLE:: GT3BUF(:) 

!     POINTER statements :


!      containing pointers

!  ------------------------------------------------------------
      END MODULE YEMGT3B
