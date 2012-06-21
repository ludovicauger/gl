      MODULE YOETHF

      IMPLICIT NONE

!     ------------------------------------------------------------------
!*     *YOETHF* DERIVED CONSTANTS SPECIFIC TO ECMWF THERMODYNAMICS
!     ------------------------------------------------------------------

      REAL R2ES 
      REAL R3LES 
      REAL R3IES 
      REAL R4LES 
      REAL R4IES 
      REAL R5LES 
      REAL R5IES 
      REAL RVTMP2 
      REAL RHOH2O 
      REAL R5ALVCP 
      REAL R5ALSCP 
      REAL RALVDCP 
      REAL RALSDCP 
      REAL RALFDCP 
      REAL RTWAT 
      REAL RTBER 
      REAL RTICE 

!     J.-J. MORCRETTE                   91/07/14  ADAPTED TO I.F.S.

!      NAME     TYPE      PURPOSE
!      ----     ----      -------

!     *R__ES*   REAL      *CONSTANTS USED FOR COMPUTATION OF SATURATION
!                         MIXING RATIO OVER LIQUID WATER(*R_LES*) OR
!                         ICE(*R_IES*).
!     *RVTMP2*  REAL      *RVTMP2=RCPV/RCPD-1.
!     *RHOH2O*  REAL      *DENSITY OF LIQUID WATER.   (RATM/100.)
!     *R5ALVCP* REAL      *R5LES*RLVTT/RCPD
!     *R5ALSCP* REAL      *R5IES*RLSTT/RCPD
!     *RALVDCP* REAL      *RLVTT/RCPD
!     *RALSDCP* REAL      *RLSTT/RCPD
!     *RALFDCP* REAL      *RLMLT/RCPD
!     *RTWAT*   REAL      *RTWAT=RTT
!     *RTBER*   REAL      *RTBER=RTT-5.
!     *RTICE*   REAL      *RTICE=RTT-23.
!       ----------------------------------------------------------------
      END MODULE YOETHF
