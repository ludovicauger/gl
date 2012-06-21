      MODULE YEMCT0



      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------
#ifdef DOC

!*    Control variables for the job - constant within job

!========== TECHNICAL SWITCH   ======================
! LEIOLS   : .TRUE. IF IO ON LATERAL BOUNDARY FIELDS

!========== ALADIN SWITCH   =========================
!   NLAM   : INTEGER SWITCH FOR ALADIN
!             1  -- IF LELAM=.TRUE.
!             0  -- IF LELAM=.FALSE.

!   == NUMERICAL SWITCHES FOR COUPLING CONTROL ==
!   NBICOU : SWITCH FOR COUPLING OF DYNAMICAL VARIABLES
!   NBICOT :    -    -      -    OF TEMPERATURE
!   NBICOQ :    -    -      -    OF SPECIFIC HUMIDITY
!   NBICOP :    -    -      -    OF SURFACE PRESSURE

!   NBICPD :    -    -      -    OF PRESSURE DEPARTURE
!   NBICVD :    -    -      -    OF VERTICAL DIVERGENCE

!   READING OF NBICx SWITCHES: NBICx = 0: NO COUPLING
!                                    = 1: DEFAULT COUPLING
!                                    = 2: SPECIFIC COUPLING FUNCTION

!   NECRIPL: SWITCH FOR TIMELEVEL OF COUPLING
!           NECRIPL = 0    COUPLING AT T0
!                   = 1    COUPLING AT T1
!                   = 2    COUPLING AT BOTH TIME LEVELS
!   NGRSP: level of spectral packing for history files
!            0: no packing
!            1: not implemented!!!!
!            2: standard packing 

!       LQCPL : Logical option, if TRUE, then LBC are intrpolated
!               quadratic, if FALSE, then linear
!       NDD01 : Indikation of proper part of gt3buf for writing of lbc
!               in 0*NEFRCL and 1*NEFRCL

#endif


      INTEGER NLAM
      INTEGER NBICOU
      INTEGER NBICOT
      INTEGER NBICOQ
      INTEGER NBICOP
      INTEGER NBICPD
      INTEGER NBICVD
      INTEGER NECRIPL
      INTEGER NGRSP
      INTEGER NDD01
      LOGICAL LEIOLS
      LOGICAL LQCPL


!     ------------------------------------------------------------------
      END MODULE YEMCT0
