      MODULE YOMGT0B

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Buffer for fourier array time t

! NLENGT0B : length of buffer
! GT0BUF   : buffer
! NSTAGT0B : start adresses for segments within buffer (according to
!            to processors to whom data is gonna be sent)
! NSTAGT1B : start adresses for segments within buffer - same as NSTAGT0B
! NLTSGTB  : length of segments within buffer (for GT1BUF - which is
!            actually smaller than GT0BUF) - the lengths for GT0BUF
!            can be extracted from NSTAGT0B
! NFLDSGT0 : number of fields in GT0BUF
! NFLDSGT1 : number of fields in GT1BUF
! NLENGT0B1: length of GT0BUF for 1 field (for speree, reespe, speuv)
! NLENGT1B1: length of GT1BUF for 1 field (for speree, reespe, speuv)

      INTEGER NLENGT0B 
      INTEGER NLENGT1B 
      INTEGER NFLDSGT0 
      INTEGER NFLDSGT1 
      INTEGER NLENGT0B1 
      INTEGER NLENGT1B1 

      REAL,ALLOCATABLE:: GT0BUF(:) 
      INTEGER,ALLOCATABLE:: NSTAGT0B(:) 
      INTEGER,ALLOCATABLE:: NSTAGT1B(:) 
      INTEGER,ALLOCATABLE:: NLTSGTB(:) 
      INTEGER,ALLOCATABLE:: NLTSFTB(:) 

!      containing pointers


!     common containing auxiliary pointers to handle GT0BUF

      INTEGER,ALLOCATABLE:: MSTABF(:) 
      INTEGER,ALLOCATABLE:: NLENGB(:,:) 
      INTEGER,ALLOCATABLE:: NPNTGTB0(:,:) 
      INTEGER,ALLOCATABLE:: NPNTGTB1(:,:) 

!     ------------------------------------------------------------------
      END MODULE YOMGT0B
