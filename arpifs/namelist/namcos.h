C     ------------------------------------------------------------------
C*    NAMELIST NAMCOS - GENERAL COST FUNCTION CONTROL PARAMETERS
C
C     W. HECKLEY   ECMWF   91-02-20
C
#ifdef DOC
C
C*    Cost functions' pointers/parameters (for data assimilation)
C
C NGSCOS = 1 ===> COST FUNCTION COMPUTED IN GRID POINT SPACE
C        = 2 ===>          - " -            SPECTRAL SPACE
C
C     COST FNCTIONS' RELEVANT POINTERS
C     WORD NO./ VARIABLE      / TYPE /                MEANING          /
C     --------  --------       ----                  -------
C     SELF-DEF. NGMCOS  (3,10)  I     SPACE IN WHICH CONSTRAINT IS TO
C                                     BE CALCULATED
C         "     NJSPACE (  10)  I     NJSPACE(1)= CALC. NOT CARRIED OUT
C                                             2 = GRID POINT SPACE
C                                             3 = SPECTRAL SPACE
C                                             4 = HOUGH SPACE
C                                             5 = NOT DEFINED
C                                             6 = NOT DEFINED
C                                             7 = NOT DEFINED
C                                             8 = NOT DEFINED
C                                             9 = NOT DEFINED
C                                            10 = NOT DEFINED
C         "     NGSJCPNT        I     JC POINTER IN NGMCOS
C         "     NGSJGPNT        I     JG POINTER IN NGMCOS
C         "     NGSJOPNT        I     JO POINTER IN NGMCOS
C         "     NGSVRPNT        I     VORTICITY FIELD POINTER
C         "     NGSDVPNT        I     DIVERGENCE FIELD POINTER
C         "     NGSTTPNT        I     T FIELD POINTER
C         "     NGSQQPNT        I     Q FIELD POINTER
C         "     NGSPSPNT        I     PS FIELD POINTER
C         "     NGSUUPNT        I     U FIELD POINTER
C         "     NGSVVPNT        I     V FIELD POINTER
C         "     NGSX1PNT        I     UNDEFINED FIELD
C         "     NGSX2PNT        I     UNDEFINED FIELD
C         "     NGSX3PNT        I     UNDEFINED FIELD
C
#endif
C
      NAMELIST/NAMCOS/
     1 NGSCOS
     2,NGMCOS  ,NJSPACE
     3,NGSJCPNT,NGSJGPNT,NGSJOPNT
     4,NGSVRPNT,NGSDVPNT,NGSTTPNT,NGSQQPNT,NGSPSPNT
     5,NGSUUPNT,NGSVVPNT,NGSX1PNT,NGSX2PNT,NGSX3PNT
C
C     ------------------------------------------------------------------
