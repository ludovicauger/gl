SUBROUTINE UPDCAL2(KD0,KM0,KY0,KINC,KD1,KM1,KY1)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)   :: KD0,KM0,KY0
INTEGER(KIND=JPIM), intent(in)   :: KINC
INTEGER(KIND=JPIM), intent(out)  :: KD1,KM1,KY1

!**** *UPDCAL*

!     PURPOSE.
!     --------

!     Updates the calendar values.

!**   INTERFACE.
!     ----------

!     CALL UPDCAL(KD0,KM0,KY0,KINC,KD1,KM1,KY1)
!          KD0,KM0,KY0 : initial date
!          KINC        : number of days to increment (or decrement)
!          KD1,KM1,KY1 : final date

!     METHOD.
!     -------

!     Increases day by day the date, updates if necessary the month and the
!     year.
!     Now also decrease is possible.

!     EXTERNALS.
!     ----------

!         NONE

!     AUTHORS.
!     --------

!         M. DEQUE    JAN 91 .
!         S. SAARINEN JUN 96 : Decrement feature added

! === END OF INTERFACE BLOCK ===      
INTEGER(KIND=JPIM) :: ILMO(12), JM, JD

!*
!     1. LENGTH OF THE MONTHS.
!     ------------------------

100 CONTINUE

DO 101 JM=1,12
  ILMO(JM)=31
  IF(JM == 4.OR.JM == 6.OR.JM == 9.OR.JM == 11)ILMO(JM)=30
  IF(JM == 2)THEN
!-- non-Y2K compliant leap year check:
!     IF(MOD(KY0,4) == 0)THEN  ---> removed by S.Saarinen 17-Sep-1998
!-- Y2K compliant leap year check follows:
    IF ( MOD(KY0,400) == 0.or.&
     &(MOD(KY0,  4) == 0.and. &
     &MOD(KY0,100) /= 0) ) THEN
      ILMO(JM)=29
    ELSE
      ILMO(JM)=28
    ENDIF
  ENDIF
101 CONTINUE
KD1=KD0
KM1=KM0
KY1=KY0

!*
!     2. LOOP ON THE DAYS.
!     --------------------

200 CONTINUE

if (KINC  >=  0) then
  DO 201 JD=1,KINC
    KD1=KD1+1
    IF(KD1 <= ILMO(KM1)) GO TO 201
    KD1=1
    KM1=KM1+1
    IF(KM1 <= 12)GO TO 201
    KM1=1
    KY1=KY1+1
!-- Y2K compliant leap year check follows:
    IF ( MOD(KY1,400) == 0.or.&
     &(MOD(KY1,  4) == 0.and. &
     &MOD(KY1,100) /= 0) ) THEN
      ILMO(2)=29
    ELSE
      ILMO(2)=28
    ENDIF
  201 CONTINUE
else                      ! Decrement
  DO 202 JD=KINC,-1,-1
    KD1=KD1-1
    IF(KD1 > 0) GO TO 202
    KM1=KM1-1
!           IF(KM1 < 0) THEN
    IF(KM1 <= 0) THEN
      KM1=12
      KY1=KY1-1
    ENDIF
!-- Y2K compliant leap year check follows:
    IF ( MOD(KY1,400) == 0.or.&
     &(MOD(KY1,  4) == 0.and. &
     &MOD(KY1,100) /= 0) ) THEN
      ILMO(2)=29
    ELSE
      ILMO(2)=28
    ENDIF
    KD1=ILMO(KM1)
  202 CONTINUE
endif

RETURN
END SUBROUTINE UPDCAL2





