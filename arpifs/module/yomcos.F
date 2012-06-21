      MODULE YOMCOS

      IMPLICIT NONE

!     ------------------------------------------------------------------

!*    Cost functions' pointers/parameters (for data assimilation)


!     COST FNCTIONS' RELEVANT POINTERS
!     WORD NO./ VARIABLE      / TYPE /                MEANING          /
!     --------  --------       ----                  -------
!     SELF-DEF. NGMCOS  (3,10)  I     SPACE IN WHICH CONSTRAINT IS TO
!                                     BE CALCULATED
!         "     NJSPACE (  10)  I     NJSPACE(1)= CALC. NOT CARRIED OUT
!                                             2 = GRID POINT SPACE
!                                             3 = SPECTRAL SPACE
!                                             4 = HOUGH SPACE
!                                             5 = NOT DEFINED
!                                             6 = NOT DEFINED
!                                             7 = NOT DEFINED
!                                             8 = NOT DEFINED
!                                             9 = NOT DEFINED
!                                            10 = NOT DEFINED
!         "     NGSJCPNT        I     JC POINTER IN NGMCOS
!         "     NGSJGPNT        I     JG POINTER IN NGMCOS
!         "     NGSJOPNT        I     JO POINTER IN NGMCOS
!         "     NGSVRPNT        I     VORTICITY FIELD POINTER
!         "     NGSDVPNT        I     DIVERGENCE FIELD POINTER
!         "     NGSTTPNT        I     T FIELD POINTER
!         "     NGSQQPNT        I     Q FIELD POINTER
!         "     NGSPSPNT        I     PS FIELD POINTER
!         "     NGSUUPNT        I     U FIELD POINTER
!         "     NGSVVPNT        I     V FIELD POINTER
!         "     NGSX1PNT        I     UNDEFINED FIELD
!         "     NGSX2PNT        I     UNDEFINED FIELD
!         "     NGSX3PNT        I     UNDEFINED FIELD

      INTEGER NGMCOS(3,10) 
      INTEGER NJSPACE(10) 

      INTEGER NGSJCPNT 
      INTEGER NGSJGPNT 
      INTEGER NGSJOPNT 
      INTEGER NGSVRPNT 
      INTEGER NGSDVPNT 
      INTEGER NGSTTPNT 
      INTEGER NGSQQPNT 
      INTEGER NGSPSPNT 
      INTEGER NGSUUPNT 
      INTEGER NGSVVPNT 
      INTEGER NGSX1PNT 
      INTEGER NGSX2PNT 
      INTEGER NGSX3PNT 

!     ------------------------------------------------------------------
      END MODULE YOMCOS
