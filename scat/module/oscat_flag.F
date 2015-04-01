      MODULE OSCAT_FLAG
C
C**** *OSCAT_FLAG*
C
C     AUTHOR.
C     -------
C          H. HERSBACH      *ECMWF*       05/05/10
C
C     MODIFICATIONS.
C     --------------
C         G. DE CHIARA      *ECMWF*       19/04/11
C            Cheks based on the KNMI Quality flags
C 
C 
      IMPLICIT NONE

      INTEGER, PARAMETER :: NBFLAG = 15
      INTEGER            :: ISFLAG(0:NBFLAG,3)=0, COUNTLAND
      CHARACTER*60       :: AAFLAG(0:NBFLAG)

      DATA AAFLAG/
     + "-   Regardless of any flag- - - - - - - - - - - - - - - - >",
     + "01: Ascending orbit                                        ", 
     + "02: Descending orbit- - - - - - - - - - - - - - - - - - - >",
     + "03: Outer antenna beam                                     ",
     + "04: Inner antenna beam- - - - - - - - - - - - - - - - - - >",
     + "05: Sigma-0 cell forward of spacecraft                     ",
     + "06: Sigma-0 cell aft of spacecraft- - - - - - - - - - - - >",
     + "07: Sigma-0 is negative                                    ",
     + "08  Sigma-0 is positive - - - - - - - - - - - - - - - - - >",
     + "09: KNMI Ice                                               ", 
     + "10: KNMI Land - - - - - - - - - - - - - - - - - - - - - - >",
     + "11: Monitoring Flag                                        ",
     + "12: Monitoring Value- - - - - - - - - - - - - - - - - - - >",
     + "13: Variational QC is set                                  ",
     + "14: Wind Vector Cell Quality Flag is set - Wind not OK- - >",
     + "15: Wind Vector Cell Quality Flag is not set - Wind OK     "/
          
     
      END MODULE OSCAT_FLAG
