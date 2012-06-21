!     ------------------------------------------------------------------
!*    NAMELIST NAMCOS - GENERAL COST FUNCTION CONTROL PARAMETERS
!
!     W. HECKLEY   ECMWF   91-02-20
!
#ifdef DOC
!
!*    Cost functions' pointers/parameters (for data assimilation)
!
! NGSCOS = 1 ===> COST FUNCTION COMPUTED IN GRID POINT SPACE
!        = 2 ===>          - " -            SPECTRAL SPACE
!
!     COST FNCTIONS' RELEVANT POINTERS
!     WORD NO./ VARIABLE      / TYPE /                MEANING          /
!     --------  --------       ----                  -------
!     SELF-DEF. NGMCOS  (3,8)   I     SPACE IN WHICH CONSTRAINT IS TO
!                                     BE CALCULATED
!         "     NJSPACE (  4)   I     NJSPACE(1)= CALC. NOT CARRIED OUT
!                                             2 = GRID POINT SPACE
!                                             3 = SPECTRAL SPACE
!                                             4 = HOUGH SPACE
!         "     NGSJCPNT        I     JC POINTER IN NGMCOS
!         "     NGSJGPNT        I     JG POINTER IN NGMCOS
!         "     NGSJOPNT        I     JO POINTER IN NGMCOS
!         "     NGSVRPNT        I     VORTICITY FIELD POINTER
!         "     NGSDVPNT        I     DIVERGENCE FIELD POINTER
!         "     NGSTTPNT        I     T FIELD POINTER
!         "     NGSQQPNT        I     Q FIELD POINTER
!         "     NGSO3PNT        I     O3 FIELD POINTER
!         "     NGSPSPNT        I     PS FIELD POINTER
!         "     NGSUUPNT        I     U FIELD POINTER
!         "     NGSVVPNT        I     V FIELD POINTER
!
#endif
!
      NAMELIST/NAMCOS/
     & NGSCOS
     &,NGMCOS  ,NJSPACE
     &,NGSJCPNT,NGSJGPNT,NGSJOPNT
     &,NGSVRPNT,NGSDVPNT,NGSTTPNT,NGSQQPNT
     &,NGSO3PNT,NGSPSPNT,NGSUUPNT,NGSVVPNT
!
!     ------------------------------------------------------------------
