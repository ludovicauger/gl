SUBROUTINE RGB_DATES(KTADDE, KTADFI, KTADPA, KLISDA, KDIDAT)

IMPLICIT NONE

!**** *RGB_DATES*  - GIVES THE "KDIDAT" DATES BETWEEN "KTADDE" AND "KTADFI"
!                    EVERY "KTADPA"
!  NB: controls and computations are based on interval 1950-2100 for the years
!

!        EXPLICIT ARGUMENTS
!        --------------------

INTEGER KTADDE(5)          ! input: first date (AAAA, MM, JJ, HH, mm)
INTEGER KTADFI(5)          ! input: last date (AAAA, MM, JJ, HH, mm)
INTEGER KTADPA(3)          ! input: time step (days nb, hours nb, minutes nb),
                           !        all positive values are allowed
INTEGER KLISDA(KDIDAT,5)   ! output: dates list between KTADDE and KTADFI
                           !   with a timestep of KTADPA (AAAA, MM, JJ, HH, mm)
INTEGER KDIDAT             ! input: exact number of dates between KTADDE and
                           !              KTADFI with a timestep of KTADPA
                           !        and, first dimension of array KLISDA
!     EXTERNALS.
!     ----------
!        NONE

!     AUTHOR.
!     -------
!        Denis Paradis Meteo France, DSI/DEV

!     MODIFICATIONS.
!     --------------
!        ORIGINAL      :2003-02-04
!        2004-03-09    : introduction of the minutes mm
!     ------------------------------------------------------------------

!
!
!  Local variables
!
INTEGER IDATDE, IDATFI, IAN, IMO, IJO, IHE, IMINU
INTEGER ILOOP, ITEMP
LOGICAL LLERROR
INTEGER IMOIS_NJ(12)
DATA IMOIS_NJ /31,28,31,30,31,30,31,31,30,31,30,31/

#ifdef DEBUG
WRITE(*,*) '---------------'
WRITE(*,*) 'RGB_DATES: CALL'
WRITE(*,*) '---------------'
#endif
!
! Controle
!
LLERROR = .FALSE.

IF (KTADDE(1).LT.1950 .OR. KTADFI(1).LT.1950) LLERROR = .TRUE.
IF (KTADDE(1).GT.2100 .OR. KTADFI(1).GT.2100) LLERROR = .TRUE.
IF (KTADDE(2).LT.   1 .OR. KTADFI(2).LT.   1) LLERROR = .TRUE.
IF (KTADDE(2).GT.  12 .OR. KTADFI(2).GT.  12) LLERROR = .TRUE.
IF (KTADDE(3).LT.   1 .OR. KTADFI(3).LT.   1) LLERROR = .TRUE.
IF (KTADDE(3).GT.  31 .OR. KTADFI(3).GT.  31) LLERROR = .TRUE.
IF (KTADDE(4).LT.   0 .OR. KTADFI(4).LT.   0) LLERROR = .TRUE.
IF (KTADDE(4).GT.  23 .OR. KTADFI(4).GT.  23) LLERROR = .TRUE.
IF (KTADDE(5).LT.   0 .OR. KTADFI(5).LT.   0) LLERROR = .TRUE.
IF (KTADDE(5).GT.  59 .OR. KTADFI(5).GT.  59) LLERROR = .TRUE.
IDATDE = 1000000 * KTADDE(2) + 10000 * KTADDE(3) + &
       &     100 * KTADDE(4) +         KTADDE(5)
IDATFI = 1000000 * KTADFI(2) + 10000 * KTADFI(3) + &
       &     100 * KTADFI(4) +         KTADFI(5)
IF (KTADDE(1).GT.KTADFI(1)) THEN
  LLERROR = .TRUE.
ELSEIF (KTADDE(1).EQ.KTADFI(1)) THEN
  IF (IDATDE.GT.IDATFI) LLERROR = .TRUE.
ENDIF

IF (LLERROR) THEN
  WRITE(*,*) 'RGB_DATES: Incoherency in dates (AAAA MM JJ HH mm) !'
  WRITE(*,*) 'RGB_DATES: ( 1950 =< AA =< 2100   ;   0 =< HH =< 23 )'
  WRITE(*,*) 'RGB_DATES: (    0 =< mm =< 59                       )'
  WRITE(*,*) 'RGB_DATES: first date = ',KTADDE
  WRITE(*,*) 'RGB_DATES: last  date = ',KTADFI
  WRITE(*,*)
  KLISDA = -1
  RETURN
ENDIF

IF (KTADPA(1).LT.0 .OR. KTADPA(2).LT.0 .OR. KTADPA(3).LT.0 ) &
   & THEN
  WRITE(*,*) 'RGB_DATES: ERROR, time step (JJ, HH, mm) is negative !!'
  WRITE(*,*) '           KTADPA(:) = ',KTADPA(:)
  WRITE(*,*)
  KLISDA = -1
  RETURN
ENDIF
!
! LOOP ON TIMESTEP
!
KLISDA(1,:) = KTADDE
DO ILOOP = 2, KDIDAT
  IAN = KLISDA(ILOOP-1,1)
  IF (MOD(IAN,4).EQ.0) THEN
    IMOIS_NJ(2)=29         ! leap year (ok for the range 1950-2100)
  ELSE
    IMOIS_NJ(2)=28
  ENDIF
  IMO = KLISDA(ILOOP-1,2)

  IMINU = KLISDA(ILOOP-1,5) + KTADPA(3)
  ITEMP = IMINU/60                       ! ITEMP=hours number included in IMINU
  KLISDA(ILOOP,5) = IMINU - ITEMP*60

  IHE = KLISDA(ILOOP-1,4) + ITEMP + KTADPA(2)
  ITEMP = IHE/24                         ! ITEMP=days number included in IHE
  KLISDA(ILOOP,4) = IHE - ITEMP*24

  IJO = KLISDA(ILOOP-1,3) + ITEMP + KTADPA(1)

  DO
    IF (IJO.GT.IMOIS_NJ(IMO)) THEN
      IJO = IJO - IMOIS_NJ(IMO)
      IMO = IMO + 1
      IF (IMO .GT. 12) THEN
        IAN = IAN + 1
        IF (MOD(IAN,4).EQ.0) THEN
          IMOIS_NJ(2)=29         ! leap year (ok for the range 1950-2100)
        ELSE
          IMOIS_NJ(2)=28
        ENDIF
        IMO = 1
      ENDIF
    ELSE
      KLISDA(ILOOP,1) = IAN
      KLISDA(ILOOP,2) = IMO
      KLISDA(ILOOP,3) = IJO
      EXIT
    ENDIF
  ENDDO
ENDDO
!
IF (   KLISDA(KDIDAT,1) .NE. KTADFI(1) .OR. &
   &   KLISDA(KDIDAT,2) .NE. KTADFI(2) .OR. &
   &   KLISDA(KDIDAT,3) .NE. KTADFI(3) .OR. &
   &   KLISDA(KDIDAT,4) .NE. KTADFI(4) .OR. &
   &   KLISDA(KDIDAT,5) .NE. KTADFI(5)           ) THEN
  WRITE(*,*) 'RGB_DATES: ERROR, final calculated date  (AAAA MM JJ HH mm) = ',&
             &     KLISDA(KDIDAT,:)
  WRITE(*,*) 'RGB_DATES: first date (AAAA MM JJ HH mm) = ',KTADDE
  WRITE(*,*) 'RGB_DATES: last date (AAAA MM JJ HH mm) = ',KTADFI
  WRITE(*,*) 'RGB_DATES: time step (JJ HH mm) = ',KTADPA
  WRITE(*,*) 'RGB_DATES: given dates number between first and last date = ',&
             &       KDIDAT
  WRITE(*,*)
  KLISDA = -1
ENDIF
!
!
RETURN
END
