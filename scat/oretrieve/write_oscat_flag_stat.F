      SUBROUTINE WRITE_OSCAT_FLAG_STAT

C**** *WRITE_OSCAT_FLAG_STAT*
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
C         G. DE CHIARA      *ECMWF*      Feb 2015
C            Extracted from OSCAT_FLAG.F file!!!  

      USE OSCAT_FLAG
      IMPLICIT NONE

      INTEGER :: I

      WRITE(*,'(86A1)')("-",I=1,86)
      WRITE(*,'(A60,A2,3A8)')"Oceansat-2 quality flag statistics",
     +                       ": ","ALL","QC OK","NOT OK"
      DO I=0,NBFLAG
         WRITE(*,'(A60,A2,3I8)')AAFLAG(I),": ",ISFLAG(I,1:3)
      ENDDO
      WRITE(*,'(86A1)')("-",I=1,86)
      END
