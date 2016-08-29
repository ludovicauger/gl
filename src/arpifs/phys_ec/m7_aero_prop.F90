SUBROUTINE M7_AERO_PROP &
  &( KIDIA, KFDIA, KLON, KLEV, & ! ECMWF indices
  &  PXTM1       , PXTTE     , & !   "   tracers
  &  PDENSAER    , PRWET     , & 
  &  PTSPHY                    &
  &)

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM  , JPRB
USE YOMHOOK   ,ONLY : LHOOK , DR_HOOK

!  USE mo_kind,         ONLY: dp
!  USE mo_time_control, ONLY: time_step_len
!  USE mo_tracer,       ONLY: AEROSOLNUMBER, AEROSOLMASS, ntrac, &
!                             trlist,   flag
!  USE mo_aero,         ONLY: cmode
!  USE mo_aero_m7,      ONLY: ram2cmr, nmod
!  USE mo_constants,    ONLY: api
!  USE mo_aero_mem,     ONLY: rwet, densaer

USE YOMCST    ,ONLY : RPI
USE YO_AERO_M7,ONLY : NTRAC  , NMOD , NMODE, &
  &                   RAM2CMR, RDENS,        & 
  &                   CPHAS, CTRAC


  IMPLICIT NONE

  !--- Parameters:

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA, KFDIA, KLON, KLEV

REAL(KIND=JPRB),INTENT(IN)    :: PXTM1(KLON ,KLEV,NTRAC)

REAL(KIND=JPRB), INTENT(IN)   :: PTSPHY

REAL(KIND=JPRB),INTENT(INOUT) :: PXTTE(KLON ,KLEV,NTRAC)

REAL(KIND=JPRB),INTENT(OUT)   :: PDENSAER(KLON ,KLEV,NMOD), PRWET(KLON ,KLEV,NMOD)

  !--- Streams and stream elements:

!  REAL(KIND=JPRB),      POINTER :: rwet_p(:,:,:)
!  REAL(KIND=JPRB),      POINTER :: densaer_p(:,:,:)

  !--- Local Variables:

INTEGER(KIND=JPIM) :: IMOD, JT, JMOD

REAL(KIND=JPRB)    :: ZEPS

REAL(KIND=JPRB)    :: ZMASSSUM(KLON ,KLEV,NMOD),  ZDENSSUM(KLON ,KLEV,NMOD)

REAL(KIND=JPRB)    :: ZXTP1(KLON ,KLEV,NTRAC)

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!     ----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7_AERO_PROP',0,ZHOOK_HANDLE)

  !--- 0) Initializations:

!!  zeps=EPSILON(1._JPRB)
!  zeps=100._JPRB*TINY(1._JPRB)
  ZEPS=1.E-32_JPRB 

  ZMASSSUM(:,:,:)=0._JPRB
  ZDENSSUM(:,:,:)=0._JPRB

  !--- Calculate tracer mixing ratios at t=t+1
  !    Convert sulfuric species from kg(S)/kg(air) to kg(tracer)/kg(air):

  DO JT=1, NTRAC

!     SELECT CASE (trlist%ti(jt)%basename)
     IF (CTRAC(JT) == 'SO2') THEN
!     CASE('SO2')
        ZXTP1(KIDIA:KFDIA,:,JT)=PXTM1(KIDIA:KFDIA,:,JT)+PXTTE(KIDIA:KFDIA,:,JT)*PTSPHY * 2.0_JPRB   ! * M(SO2)/M(S)=64/32
     ELSEIF (CTRAC(JT) == 'SO4') THEN
!     CASE('SO4')
        ZXTP1(KIDIA:KFDIA,:,JT)=PXTM1(KIDIA:KFDIA,:,JT)+PXTTE(KIDIA:KFDIA,:,JT)*PTSPHY * 3.06_JPRB  ! * M(H2SO4)/M(S)
     ELSE
!     CASE DEFAULT
        ZXTP1(KIDIA:KFDIA,:,JT)=PXTM1(KIDIA:KFDIA,:,JT)+PXTTE(KIDIA:KFDIA,:,JT)*PTSPHY
!     END SELECT
     ENDIF

  ENDDO

  !--- 1) Calculate accumulated properties:

  DO  JT=1, NTRAC

!     IF (trlist%ti(jt)%nphase==AEROSOLMASS) THEN
     IF (CPHAS(JT) == 'AMS') THEN 

!        imod=trlist%ti(jt)%mode
        IMOD=NMODE(JT)

        !--- Sum mass mixing ratio for each mode:

        ZMASSSUM(KIDIA:KFDIA,:,IMOD)=ZMASSSUM(KIDIA:KFDIA,:,IMOD)+ZXTP1(KIDIA:KFDIA,:,JT)

        !--- Average density of each compound weighted with the mass mixing ratio:

        ZDENSSUM(KIDIA:KFDIA,:,IMOD)=ZDENSSUM(KIDIA:KFDIA,:,IMOD)+ZXTP1(KIDIA:KFDIA,:,JT)*RDENS(JT)

     ENDIF

  ENDDO

  !--- 2) Compute average density for each mode:

  DO JMOD=1, NMOD

!     densaer_p => densaer(jmod)%ptr

     WHERE(ZMASSSUM(KIDIA:KFDIA,:,JMOD) > ZEPS) 

        PDENSAER(KIDIA:KFDIA,:,JMOD)=ZDENSSUM(KIDIA:KFDIA,:,JMOD)/ZMASSSUM(KIDIA:KFDIA,:,JMOD)

     ELSEWHERE

        PDENSAER(KIDIA:KFDIA,:,JMOD)=0._JPRB

     ENDWHERE

  ENDDO

  !--- 3) Computation of the number median diameter of the modes and store in stream:

  DO JT=1, NTRAC
!     IF(trlist%ti(jt)%nphase==AEROSOLNUMBER) THEN
     IF (CPHAS(JT) == 'ANU') THEN

!        imod=trlist%ti(jt)%mode
        IMOD=NMODE(JT)

!        rwet_p    => rwet(imod)%ptr
!        densaer_p => densaer(imod)%ptr

        WHERE (ZXTP1(KIDIA:KFDIA,:,JT) > 1.E-30_JPRB .AND. PDENSAER(KIDIA:KFDIA,:,IMOD) > 1.E-30_JPRB)

           PRWET(KIDIA:KFDIA,:,IMOD)=((3._JPRB/(4._JPRB*RPI))*(ZMASSSUM(KIDIA:KFDIA,:,IMOD)/ZXTP1(KIDIA:KFDIA,:,JT))/ &
             &                       PDENSAER(KIDIA:KFDIA,:,IMOD) )**(1._JPRB/3._JPRB) * RAM2CMR(IMOD)

        ELSEWHERE

           PRWET(KIDIA:KFDIA,:,IMOD)=0._JPRB

        ENDWHERE

     ENDIF
  ENDDO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7_AERO_PROP',1,ZHOOK_HANDLE)
END SUBROUTINE M7_AERO_PROP
