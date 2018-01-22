SUBROUTINE COMPO_DIURNAL &
  &( YDRIP,KIDIA, KFDIA, KLON, PGELAM , PAMPL, PSHIFT, PSCALE, PLSM)

!*** * COMPO_DIURNAL* - COMPUTE SCALING FACTOR BASED ON DIURNAL CYCLE

!**   INTERFACE.
!     ----------
!          *COMPO_DIURNAL* IS CALLED FROM *AER_SRC*, *AER_DRYDEP*, *AER_SO2SO4*
!          and
!          *CHEM_INITFLUX*

!* INPUTS:
!  -------
! PGELAM - Geographic longitude in radians
! PAMPL  - Amplitude of the scaling factor
! PAMPL  - PSHIFT delay of peak in hours w.r.t 12 Local time 
! PLSM   - See Mask , if present only over LSM, 0.5

!* OUTPUTS:
!  --------
! PSCALE         DIURNAL CYCLE SCALING FACTOR

!     AUTHOR.
!     -------
!        SAMUEL REMY, from chemical sources
!        Johannes Flemming: general for all BB emission tracers, PSHIFT  


!     MODIFICATIONS.
!     --------------
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM, JPRB
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK
USE YOMCST    ,ONLY : RPI
USE YOMRIP    ,ONLY : TRIP

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(TRIP)        ,INTENT(INOUT):: YDRIP
INTEGER(KIND=JPIM),INTENT(IN)  :: KLON, KIDIA, KFDIA 
REAL(KIND=JPRB)   ,INTENT(IN)  :: PGELAM(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)  :: PAMPL
REAL(KIND=JPRB)   ,INTENT(IN)  :: PSHIFT 
REAL(KIND=JPRB)   ,INTENT(OUT) :: PSCALE(KLON)
REAL(KIND=JPRB)   ,INTENT(IN), OPTIONAL  :: PLSM(KLON) 

!-----------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZHOURLT
INTEGER(KIND=JPIM) :: JL

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('COMPO_DIURNAL',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------

! The integral of thse fucntion is suposed to be 1 * 2RPI, i.e. the daily average is not chnaged  
PSCALE(KIDIA:KFDIA) = 1.0_JPRB 
IF ( PSHIFT .LT. 0.0_JPRB .AND. PAMPL .LE. -24.0_JPRB ) THEN 
! "zero night" 12 to 12 
  DO JL=KIDIA, KFDIA 
    ZHOURLT  =  (RPI - YDRIP%RWSOVR) - PGELAM(JL)
    PSCALE(JL) = RPI * MAX(0._JPRB, COS(ZHOURLT) )
  ENDDO
ELSE  
! symmentrical cosine   
  DO JL=KIDIA, KFDIA 
    ZHOURLT  =  (RPI - YDRIP%RWSOVR) - PGELAM(JL)
    ! Difference w.r.t to longitude of sza max
    PSCALE(JL) = 1.0 + COS(ZHOURLT + PSHIFT/12.0_JPRB * RPI  ) * PAMPL
  ENDDO
ENDIF
IF (PRESENT(PLSM) ) THEN 
  DO JL=KIDIA, KFDIA 
    IF (PLSM (JL) < 0.5 ) PSCALE(JL) = 1.0 
  ENDDO 
ENDIF 
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('COMPO_DIURNAL',1,ZHOOK_HANDLE)
END SUBROUTINE COMPO_DIURNAL
