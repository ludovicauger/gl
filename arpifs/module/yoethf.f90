      MODULE YOETHF

      IMPLICIT NONE
      SAVE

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
      REAL RTBERCU 
      REAL RTICE 
      REAL RTICECU 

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
!     *RTBER*   REAL      *RTBER=RTT-0.05
!     *RTBERCU  REAL      *RTBERCU=RTT-5.0
!     *RTICE*   REAL      *RTICE=RTT-0.1
!     *RTICECU* REAL      *RTICECU=RTT-23.0
!       ----------------------------------------------------------------
      END MODULE YOETHF
