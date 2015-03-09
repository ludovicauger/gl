      subroutine reset_stat(d,rvind)

C     AUTHOR.
C     -------
C          H. HERSBACH      *ECMWF*       
C
C     MODIFICATIONS.
C     --------------
C         G. DE CHIARA      *ECMWF*   Feb 2015
C            Extracted from DATSTAT_SCAT.F file C 

      use datstat_scat
      implicit none

      type (dstat) :: d
      real         :: rvind

      d%nd    =0
      d%dm    =0.0
      d%ds    =0.0
      d%xm    =rvind
      d%xs    =rvind
      d%xms(:)=rvind
      
      end
